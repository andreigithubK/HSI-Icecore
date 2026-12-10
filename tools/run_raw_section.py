#!/usr/bin/env python3
"""RC4 portable single-section pilot: reviewed fresh calibration, fixed spectral grid."""
import argparse, base64, hashlib, html, io, json, os, shutil, subprocess, sys, tarfile, traceback
from pathlib import Path
from types import SimpleNamespace
ROOT = Path(__file__).resolve().parents[1]
UPSTREAM = 'upstream/v13_fullwell'
sys.path.insert(0, str(ROOT))

def sha(p):
    with Path(p).open('rb') as f: return hashlib.file_digest(f, 'sha256').hexdigest()

def read(p): return json.loads(Path(p).read_text())
def write(p, o):
    p = Path(p); p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(o, indent=2, default=str, allow_nan=False)+'\n')

def grid(base, coef, allow_partial_spectrum=False):
    import numpy as np
    b=base.sort_values('band'); c=coef.sort_values('band')
    if not np.array_equal(b.band,np.arange(224)) or not np.array_equal(c.band,b.band): raise ValueError('Invalid native band indices')
    w=b.wavelength_nm.to_numpy(float)
    if not np.isfinite(w).all() or not (np.diff(w)>0).all() or not np.allclose(c.wavelength_nm,w,rtol=0,atol=1e-8): raise ValueError('Band wavelength mismatch')
    for z in (b.usable_common_gain,c.strict_band):
        if not z.isin([0,1]).all(): raise ValueError('Invalid eligibility flag')
    u=b.usable_common_gain.to_numpy(bool); s=c.strict_band.to_numpy(bool)
    g=b.common_gain_DN_per_unit_white_at_exposure1.to_numpy(float); k=c.strict_transfer.to_numpy(float); p=c.preview_transfer.to_numpy(float)
    if (s&~u).any() or not np.all(np.isfinite(g[u])&(g[u]>0)) or not np.all(np.isfinite(k[s])&(k[s]>0)) or not np.all(np.isfinite(p[u])&(p[u]>0)) or not np.allclose(k[s],p[s]): raise ValueError('Invalid measured gain/transfer')
    eligible=np.flatnonzero(u&(w>=550)&(w<=900)); layer=np.flatnonzero(u&(w>=600)&(w<=750)); vis=u&(w>=430)&(w<=700)
    if (not allow_partial_spectrum and (s.sum()<100 or not vis.any() or (s&vis).sum()<.8*vis.sum())) or not s.any() or len(eligible)<24 or not len(layer): raise ValueError('Insufficient strict radiometric coverage')
    det=eligible[np.linspace(0,len(eligible)-1,24).round().astype(int)]
    if not s[det].all() or not s[layer].all(): raise ValueError('HOLD: required grid lacks strict radiometric support; noise fallback cannot override')
    return det,layer

def noise_decision(passed, policy):
    if policy not in ('measured_or_default','require_measured'): raise ValueError('Unknown noise policy')
    return 'MEASURED_FIXED_GRID' if passed else 'DEFAULT_FIXED_GRID' if policy=='measured_or_default' else 'HOLD_NOISE'

def approve_status(a, did):
    hits=[r for r in a['scans'] if r['DataID']==did]
    if len(hits)!=1: raise ValueError('Missing/ambiguous calibration status')
    s=hits[0]
    if s.get('status')!='REVIEW_REQUIRED' or s.get('large_same_settings_scale_discrepancy') or s.get('coefficient_error') or not s.get('detector_grid_supported') or not s.get('layer_grid_supported'): raise ValueError('Calibration not eligible: '+did)
    return s

def replace_once(p, old, new):
    s=p.read_text()
    if s.count(old)!=1: raise ValueError('Unexpected upstream contract: '+str(p))
    p.write_text(s.replace(old,new))

def stage_source(dest):
    """Use committed public Python source only, never a historical run tree."""
    commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip()
    # Archive by immutable commit, including no untracked working-tree files.
    blob=subprocess.check_output(['git','archive',commit,UPSTREAM],cwd=ROOT)
    dest.mkdir(parents=True)
    hashes={}
    with tarfile.open(fileobj=io.BytesIO(blob)) as t:
        for m in t:
            if not m.isfile() or not m.name.endswith('.py'): continue
            rel=Path(m.name).relative_to(UPSTREAM)
            if '..' in rel.parts or rel.is_absolute(): raise ValueError('Unsafe source path')
            p=dest/rel; p.parent.mkdir(parents=True,exist_ok=True); p.write_bytes(t.extractfile(m).read()); hashes[str(rel)]=sha(p)
    # Same generic-identity adaptations as existing tools/run_well_section.py;
    # remove historical saturation count assertions from this independent pilot.
    replace_once(dest/'science.py',"sample=root/'ALHIC-2501'/did","sample=root/r.CoreDir/did")
    replace_once(dest/'science.py',"if did=='HSIUM-2216' and sat.sum()!=12488:raise ValueError('Known native saturation count mismatch')","# Historical saturation benchmark deferred.")
    replace_once(dest/'parallel.py',"if did=='HSIUM-2216' and sat.sum()!=12488:raise ValueError('Known saturation count changed')","# Historical saturation benchmark deferred.")
    replace_once(dest/'src/rc4_native_rerun.py',"def inspect_outputs(root,did,geometry,require_marker=True):\n    sample=root/'ALHIC-2501'/did","def inspect_outputs(root,did,geometry,require_marker=True,core_dir='ALHIC-2501'):\n    sample=root/core_dir/did")
    # The old workflow gets explicit manual-window opt-in, with a deliberately
    # absent legacy recommendation; the real detector uses contract indices.
    for p in dest.rglob('*.py'): compile(p.read_bytes(),str(p),'exec')
    return {'commit':commit,'original_sha256':hashes,'staged_sha256':{str(p.relative_to(dest)):sha(p) for p in dest.rglob('*.py')}}

def measured_noise(r, caldir, det, out):
    import numpy as np, pandas as pd, spectral
    from render_gamma_pilot import wavelengths_nm,check_image
    from hsi_bubble_detector_rc3.estimate_hsi_band_noise_rc3 import build_reference_snr_table, make_reference_snr_plot
    cap=Path(r.hsi_scan_dir)/'capture'; hdr=cap/(r.DirName+'.hdr'); dh=cap/('DARKREF_'+hdr.name)
    im=spectral.open_image(str(hdr)); di=spectral.open_image(str(dh)); w=wavelengths_nm(im); check_image(di,w)
    roi=pd.read_csv(caldir/'panels'/r.DataID/'rois.csv'); q=roi[roi.panel.eq('white')]
    if len(q)!=1: raise ValueError('Expected one reviewed white ROI')
    y0,y1,x0,x1=map(int,q.iloc[0][['row0','row1','col0','col1']])
    if not (0<=y0<y1<=r.r0 and 0<=x0<x1<=im.shape[1]): raise ValueError('Invalid panel coordinates')
    white=np.asarray(im.open_memmap(interleave='bip')[y0:y1,x0:x1,:],dtype=np.float32)
    dark=np.asarray(di.open_memmap(interleave='bip')[:,x0:x1,:],dtype=np.float32)
    args=SimpleNamespace(ref_noise_filter_size=9,ref_stride=2,verbose=False,saturation_value=4095)
    t=build_reference_snr_table(white,dark,w,args)
    # Original reference quality criteria, used diagnostically; no band reselection.
    ok=(t.instrument_snr>=20)&(t.throughput_fraction>=.15)&(t.white_ref_saturation_fraction<=.001)&(t.lamp_signal_white_minus_dark>0)
    t['rc4_detector_band']=False;t.loc[det,'rc4_detector_band']=True;t['diagnostic_pass']=ok
    t.to_csv(out/'panel_noise.csv',index=False)
    make_reference_snr_plot(t,{'recommended':False},out/'panel_noise.png',r.DataID+' — in-image white panel / DARKREF (diagnostic)')
    return {'source':'in_image_white_panel_and_matching_dark_columns','diagnostic_pass':bool(ok.iloc[det].all()),'detector_bands_passing':int(ok.iloc[det].sum()),'detector_bands_total':len(det),'criteria':{'SNR_min':20,'throughput_min':.15,'white_saturation_max':.001,'median_filter':9,'stride':2},'limitation':'Spatial high-pass estimate includes target texture and illumination; not pure temporal sensor noise.'}

def render_review(out, r, product, sample, noise):
    import pandas as pd, numpy as np
    from PIL import Image
    import matplotlib.pyplot as plt
    def embed(p): return '<img alt="Measured diagnostic" src="data:image/png;base64,'+base64.b64encode(p.read_bytes()).decode()+'">'
    profile=pd.read_csv(product/'bubble_physics_profiles_rc3.csv'); opt=pd.read_csv(product/'optical_profiles_5mm.csv'); spec=pd.read_csv(product/'section_spectrum.csv'); obj=pd.read_csv(product/'bubble_object_table_rc3.csv'); layers=pd.read_csv(product/'tilted_layer_candidates_topbottom.csv')
    fig,ax=plt.subplots(1,3,figsize=(12,7),sharey=True)
    ax[0].plot(profile.rc4_density_bubbles_cm2,profile.depth_center_m);ax[0].set(xlabel='Bubbles / cm²',ylabel='Depth (m)')
    ax[1].plot(opt.background_visible,opt.depth_center_m,label='Background');ax[1].plot(opt.bubble_visible,opt.depth_center_m,label='Bubble pixels');ax[1].set_xlabel('Visible relative response');ax[1].legend()
    ax[2].plot(opt.background_nir,opt.depth_center_m);ax[2].set_xlabel('NIR background response');ax[0].invert_yaxis();fig.tight_layout();fig.savefig(out/'measured_profiles.png',dpi=140);plt.close(fig)
    fig,ax=plt.subplots(figsize=(10,4));ax.plot(spec.wavelength_nm,spec.background_median_of_bins,label='Background');ax.plot(spec.wavelength_nm,spec.bubble_median_of_bins,label='Bubble pixels');ax.set(xlabel='Wavelength (nm)',ylabel='Relative response');ax.legend();fig.tight_layout();fig.savefig(out/'measured_spectrum.png',dpi=140);plt.close(fig)
    imgs=[]
    for label, p in [('HDR',product/'HDR.png'),('Saturation flags',product/'HDR_flags.png'),('Detector boundaries',next((sample/'bubbles').glob('*_boundaries.png'))),('Bubble mask',product/'bubble_mask.png')]:
        with Image.open(p) as im:
            im.thumbnail((420,2600));b=io.BytesIO();im.convert('RGB').save(b,format='PNG');imgs.append('<div><h3>'+label+'</h3><img src="data:image/png;base64,'+base64.b64encode(b.getvalue()).decode()+'"></div>')
    report='<h1>'+html.escape(r.DataID)+' — measured RC4 section pilot</h1><p>Independent execution; provisional relative calibration, no historical numerical comparison.</p><p>Noise policy: '+html.escape(noise['decision'])+'</p><div class="images">'+''.join(imgs)+'</div><h2>Physical and spectral profiles</h2>'+embed(out/'measured_profiles.png')+embed(out/'measured_spectrum.png')
    if (out/'panel_noise.png').is_file():report+='<h2>Panel noise diagnostic</h2>'+embed(out/'panel_noise.png')
    report+='<h2>Layer candidates</h2>'+layers.head(30).to_html(index=False,escape=True)+'<p>All candidates in CSV; geological interpretation not validated.</p>'
    (out/'measured_section.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:15px system-ui;margin:24px}img{max-width:100%}.images{display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:12px}table{font-size:11px}</style>'+report)
    return {'bubble_objects':len(obj),'physical_windows':len(profile),'optical_bins':len(opt),'layer_candidates':len(layers)}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--metadata',type=Path,required=True);p.add_argument('--hsi-root',type=Path,required=True);p.add_argument('--calibration',type=Path,required=True);p.add_argument('--scan',required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--pixel-size-um',type=float,required=True,help='Nominal across-track pitch, independently confirmed by user')
    p.add_argument('--noise-policy',choices=['measured_or_default','require_measured'],default='measured_or_default');p.add_argument('--approve-calibration-for-test',action='store_true',help='Confirm visual review of both registration overlays; provisional pilot only');p.add_argument('--plan-only',action='store_true')
    p.add_argument('--allow-partial-spectrum',action='store_true',help='Provisional regime test only: retain mandatory detector/layer bands, allow incomplete aggregate spectral coverage')
    a=p.parse_args()
    if not a.approve_calibration_for_test:p.error('Review both calibration registrations first; explicit test approval required')
    import math
    if not math.isfinite(a.pixel_size_um) or a.pixel_size_um<=0:p.error('Positive finite pixel pitch required')
    root,meta,caldir,out=map(lambda x:x.expanduser().resolve(),(a.hsi_root,a.metadata,a.calibration,a.output))
    if out.exists() or any(out==x or out in x.parents or x in out.parents for x in (root,meta,caldir,ROOT)):p.error('Output must be fresh and disjoint from input trees')
    os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',MPLBACKEND='Agg',PYTHONNOUSERSITE='1')
    import numpy as np,pandas as pd
    from rc4_general.planner import load_metadata,prepare,safe_component
    a.scan=safe_component(a.scan,'DataID'); audit=read(caldir/'calibration_audit.json');anchor=safe_component(audit['anchor'],'anchor')
    if audit['metadata_sha256']!=sha(meta):p.error('Metadata changed since calibration')
    for did in (anchor,a.scan):approve_status(audit,did)
    rows=load_metadata(meta); selected=[r for r in rows if str(r.get('DataID','')).strip()==a.scan]
    if len(selected)!=1:p.error('Missing/duplicate scan metadata')
    row=selected[0];plan=prepare(selected,row['CoreID'],root,{row['Tube_Section']:a.scan},True,'metadata');row=plan[0]
    if row['status']!='READY':p.error('Geometry not READY: '+row['reason'])
    for did in (anchor,a.scan):
        e=read(caldir/'panels'/did/'metadata_evidence.json'); hits=[r for r in rows if str(r.get('DataID','')).strip()==did]
        if len(hits)!=1:raise ValueError('Ambiguous calibration acquisition')
        stem=safe_component(hits[0]['DirName'],'DirName');hdr=(root/stem/'capture'/(stem+'.hdr')).resolve()
        if root not in hdr.parents or sha(hdr)!=e['header_sha256'] or sha(hdr.with_name('DARKREF_'+hdr.name))!=e['dark_header_sha256']:raise ValueError('Calibration source header changed')
    basefile=caldir/'provisional_common_gain.csv';coefpath=caldir/'panels'/a.scan/'provisional_coefficients.csv';base=pd.read_csv(basefile).sort_values('band');coef=pd.read_csv(coefpath).sort_values('band')
    if set(coef.DataID.astype(str))!={a.scan}:raise ValueError('Coefficient identity mismatch')
    det,layer=grid(base,coef,allow_partial_spectrum=a.allow_partial_spectrum);r=SimpleNamespace(**row)
    out.mkdir(parents=True);write(out/'status.json',{'status':'RUNNING','scan':a.scan})
    try:
        code=out/'public_engine';source=stage_source(code);sys.path[:0]=[str(code),str(code/'engine')]
        write(out/'source_provenance.json',source)
        write(out/'inputs.json',{'scan':a.scan,'anchor':anchor,'metadata_sha256':sha(meta),'calibration_audit_sha256':sha(caldir/'calibration_audit.json'),'gain_sha256':sha(basefile),'coefficient_sha256':sha(coefpath),'detector_band_indices':det.tolist(),'layer_band_indices':layer.tolist(),'pixel_size_um':a.pixel_size_um,'partial_spectrum_eligibility':a.allow_partial_spectrum,'calibration':'approved for provisional test only','config_basis':'published detector and workflow defaults, RC4 10 mm / 5 mm physical profile; historical configuration equivalence not asserted'})
        try: noise=measured_noise(r,caldir,det,out)
        except Exception as exc:
            noise={'diagnostic_pass':False,'source':'unavailable','error':str(exc)};traceback.print_exc()
        noise['decision']=noise_decision(noise['diagnostic_pass'],a.noise_policy);noise['policy']=a.noise_policy;noise['fixed_grid']=True;noise['detector_band_policy']='rc4_fixed';noise['allow_uncalibrated_science']=False;write(out/'noise_diagnostics.json',noise);print('[NOISE]',noise,flush=True)
        if noise['decision']=='HOLD_NOISE':raise ValueError('Measured noise criterion not met; policy requires HOLD')
        if a.plan_only:write(out/'status.json',{'status':'PREFLIGHT_PASS_REVIEW_REQUIRED','scan':a.scan});return 0
        import parallel as engine,science
        cfg={'metadata_csv':str(out/'metadata.csv'),'output_root':str(out/r.CoreDir),'hsi_root':str(root),'python':sys.executable,'core_id':r.CoreID,'core_dir':r.CoreDir,'allow_bottom_aligned_fallback':False,'detector':{'pixel_size_um':a.pixel_size_um,'core_aoi_mode':'metadata','no_core_mask_auto':True,'allow_core_aoi_full_frame_fallback':False,'reference_select':'current','threshold_mad':.7,'max_bands':24,'det_min_nm':430,'det_max_nm':960,'spec_min_nm':430,'spec_max_nm':960,'spectral_calibration':'none','verbose':True},'shape':{'coord_mode':'image'},'profile':{'window_m':.01,'step_m':.005}}
        pd.DataFrame([dict(row,DataDir=str(root),DirName=r.DirName)]).to_csv(out/'metadata.csv',index=False);write(out/'native_config.json',cfg)
        panel=out/'panels'/a.scan;panel.mkdir(parents=True);shutil.copy2(coefpath,panel/'coefficients.csv');shutil.copy2(basefile,out/'common_gain.csv')
        engine.prepare_cube(r,base,coef,out)
        geom=engine.Geometry(a.scan,float(row['TopDepth']),float(row['BottomDepth']),r.RC4_physical_y0,r.RC4_physical_y1,r.r0,r.r1,r.c0,r.c1);geom.validate()
        env=engine.native.native_roi_environment(os.environ.copy(),geom);env.pop('PYTHONPATH',None);env['RC4_V11_SHARED']=str(out/'shared'/a.scan);env['PYTHONUNBUFFERED']='1'
        # Intentionally absent legacy recommendation. RC4 native detector uses the
        # measured strict contract grid, and local residual MAD, not RC3 window JSON.
        legacy=out/'legacy_rc3_window_NOT_USED.json'
        cmd=[sys.executable,str(code/'engine/run_new_core_workflow_rc3.py'),'--config',str(out/'native_config.json'),'--dataid',a.scan,'--noise-params-json',str(legacy),'--allow-manual-detector-window','--skip-overview','--skip-preview']
        write(out/'native_command.json',cmd)
        with (out/'native.log').open('w') as log:
            child=subprocess.Popen(cmd,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,bufsize=1)
            for line in child.stdout:log.write(line);log.flush();print(line,end='',flush=True)
            if child.wait():raise RuntimeError('Native workflow failed: '+str(child.returncode))
        sample=out/r.CoreDir/a.scan;hashes=engine.native.inspect_outputs(out,a.scan,geom,require_marker=False,core_dir=r.CoreDir);marker=sample/'logs/.rc3_done';marker.write_text('Independent native outputs verified\n');hashes[marker.name]=sha(marker)
        engine.write(out/'_batch/rc4/scan_states'/f'{a.scan}.json',dict(status='completed',fingerprint=dict(geometry=list(geom.roi_tuple())),products_sha256=hashes))
        product=out/'scans'/a.scan;product.mkdir(parents=True);science.copy_bubbles(r,out,product);science.run_scan(r,base,coef,out,product)
        from joint_layers import search_layers,FIELDS
        shared=out/'shared'/a.scan;cube=np.load(shared/'calibrated.npy',mmap_mode='r');sat=np.load(shared/'quality.npz')['sat'];indices=read(shared/'contract.json')['layer_band_indices'];lum=np.empty(cube.shape[:2],np.float32);valid=np.empty(cube.shape[:2],bool)
        for i in range(0,len(cube),128):
            block=np.asarray(cube[i:i+128,...,indices]);valid[i:i+128]=np.isfinite(block).all(-1)&~sat[i:i+128];lum[i:i+128]=block.mean(-1)
        step=(r.d1-r.d0)/(r.r1-r.r0);records,lc=search_layers(lum,valid,step);df=pd.DataFrame(records,columns=FIELDS);df['DataID']=a.scan;df['section']=r.Tube_Section;df['native_original_y_px']=r.r0+df.intercept_y_px;df['depth_center_m']=r.d0+df.intercept_y_px*step;df['depth_left_m']=r.d0+df.y0_px*step;df['depth_right_m']=r.d0+df.y1_px*step;df.to_csv(product/'tilted_layer_candidates_topbottom.csv',index=False);write(product/'layer_config.json',lc);np.savez_compressed(product/'layer_linear_source.npz',signal=lum,valid=valid)
        counts=render_review(out,r,product,sample,noise);write(out/'status.json',{'status':'COMPLETE_REVIEW_REQUIRED','scan':a.scan,'noise_decision':noise['decision'],**counts});print('[COMPLETE]',out/'measured_section.html',flush=True)
    except BaseException as exc:
        write(out/'status.json',{'status':'HOLD_OR_FAILED','scan':a.scan,'error':str(exc)});raise
    return 0
if __name__=='__main__':raise SystemExit(main())
