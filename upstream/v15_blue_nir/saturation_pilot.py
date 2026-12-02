#!/usr/bin/env python3
"""Read-only RC4 v13 native saturation A/B, at detector seed stage only."""
import argparse, base64, concurrent.futures as cf, copy, hashlib, html, io, json, sys, time, traceback, tarfile
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pandas as pd
from PIL import Image
from scipy import ndimage as ndi
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
PILOT=['HSIUM-1044','HSIUM-1048','HSIUM-1072','HSIUM-1073','HSIUM-1189','HSIUM-1229','HSIUM-1234','HSIUM-1423','HSIUM-1465','HSIUM-1682','HSIUM-1728']
REFERENCE='HSIUM-1073'
def read(p): return json.loads(p.read_text())
def require(ok,msg):
    if not ok: raise RuntimeError(msg)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def one(d,pat):
    f=list(d.glob(pat));require(len(f)==1,f'Expected one {pat} in {d}, got {f}');return f[0]
def load_engine(code,root):
    ctx=read(root/'context.json');require(Path(ctx['native_args']['rc3_code']).resolve()==(code/'engine').resolve(),'Wrong v13 engine location')
    for name in ['parallel.py','calibrate.py','render_gamma_pilot.py','engine/hsi_bubble_detector_rc3/hsi_bubble_detector_core_rc3.py','bubble_area.py']:
        require(sha(code/name)==ctx['source'][name],'v13 source changed: '+name)
    sys.path.insert(0,str(code));sys.path.insert(0,str(code/'engine/hsi_bubble_detector_rc3'))
    import parallel as p
    import hsi_bubble_detector_core_rc3 as det
    return p,det

def seed_stage(cube, external, cfg0, det):
    """Exact v13 source, eligibility and peak stage; no spectral or shape acceptance."""
    cfg=copy.deepcopy(cfg0); idx=np.arange(cube.shape[-1]); src,_=det.make_source_image(cube,idx,cfg,external)
    h,w=src.shape;safety=max(12,int(cfg.shape_patch_radius_px),int(cfg.spectral_background_outer_px))
    cfg.ignore_left_px=max(safety,min(int(cfg.ignore_left_px),int(np.floor(.10*w))))
    cfg.ignore_right_px=max(safety,min(int(cfg.ignore_right_px),int(np.floor(.10*w))))
    require(w>cfg.ignore_left_px+cfg.ignore_right_px,'ROI too narrow')
    valid=det.auto_core_mask(src,cfg);bad=np.asarray(external,bool)|~np.isfinite(cube).all(axis=-1);valid&=~bad
    support=valid&~ndi.maximum_filter(bad,size=2*safety+1,mode='constant',cval=0)
    em=max(safety,int(cfg.edge_margin_px)); support[:em]=False;support[-em:]=False
    support[:,:cfg.ignore_left_px]=False;support[:,-cfg.ignore_right_px:]=False
    if not valid.any() or not support.any():return src,support,np.empty((0,2),int),np.nan
    if bad.any():
        ii=ndi.distance_transform_edt(bad,return_distances=False,return_indices=True);src=np.where(bad,src[tuple(ii)],src)
    resid,sigma=det.residual_image(src,valid,cfg);coords=det.local_maxima_spots(resid,support,sigma,cfg)
    return src,support,coords,sigma

def config(root,did,det):
    f=one(root/'ALHIC-2501'/did/'bubbles','*_summary.json');j=read(f); kw=j['config'].copy();kw['ignore_left_px'],kw['ignore_right_px']=j['summary']['rc4_side_margin_original_px'];cfg=det.BottomDetectorConfig(**kw);require(not cfg.core_mask_auto,'Unexpected auto mask');return cfg,j

def raw_scan(p,r,base,coef=None):
    w=base.wavelength_nm.to_numpy();u=base.usable_common_gain.to_numpy()==1;eligible=np.flatnonzero(u&(w>=550)&(w<=900));idx=eligible[np.linspace(0,len(eligible)-1,24).round().astype(int)]
    im,di=p.cal.open_scan(r,w);r0,r1,c0,c1=p.cal.roi(r);h,bw=r1-r0,c1-c0; mm=im.open_memmap(interleave='bip',writable=False)
    sat=np.zeros((h,bw),bool);sat24=sat.copy();counts=np.zeros(len(w),np.int64);cube=None; rgb=None
    if coef is not None:
        k=coef.sort_values('band');require(np.array_equal(k.band,base.band) and np.allclose(k.wavelength_nm,w),'Coefficient wavelength mismatch');strict=k.strict_band.to_numpy()==1;require(np.allclose(k.preview_transfer.to_numpy()[strict],k.strict_transfer.to_numpy()[strict]),'Strict/preview gain differs');require(strict[idx].all(),'Fixed detector grid lacks measured strict gains');g=base.common_gain_DN_per_unit_white_at_exposure1.to_numpy()*k.strict_transfer.to_numpy();require(np.isfinite(g[idx]).all() and (g[idx]>0).all(),'Invalid strict detector gain');dark=p.setup(im,di,p.cal.roi(r),w);cube=np.empty((h,bw,len(idx)),np.float32);rgb=np.empty((h,bw,3),np.float32);kr=p.weights(w,u);gp=base.common_gain_DN_per_unit_white_at_exposure1.to_numpy()*k.preview_transfer.to_numpy()
    for i in range(0,h,32):
        j=min(h,i+32);raw=np.asarray(mm[r0+i:r0+j,c0:c1,:],np.float32);require(not np.any(raw>4095),'Raw DN exceeds 4095');clipped=raw==4095;sat[i:j]=clipped.any(-1);sat24[i:j]=clipped[...,idx].any(-1);counts+=clipped.sum((0,1))
        if cube is not None:
            # Same calibration expression as v13, no clipping or reconstruction of missing science samples.
            a,s,_=p.calibrate_block(raw,dark,gp,u,float(r.Exposure),kr);cube[i:j]=s[...,idx];rgb[i:j]=a
    return sat,sat24,counts,idx,cube,rgb

def coords_set(c):return set(map(tuple,c.tolist()))
def data_uri(fig):
    b=io.BytesIO();fig.savefig(b,format='png',dpi=100,bbox_inches='tight');plt.close(fig);return 'data:image/png;base64,'+base64.b64encode(b.getvalue()).decode()
def preview(r,rgb,sat,sa,sb,ca,cb,counts,w,idx,prof):
    from gamma_curve import gamma_tone
    # Fixed calibrated display for both policies. Choose the 200-row crop with maximum recovered support (explicitly diagnostic).
    h,bw=sat.shape;length=min(200,h);gain=(sb&~sa).sum(1);start=int(np.argmax(np.convolve(gain,np.ones(length,dtype=int),mode='valid')));end=start+length
    d0=r.d0;step=(r.d1-r.d0)/h;extent=[0,bw*.1,(d0+end*step)*1000,(d0+start*step)*1000]
    # Use mm from section top in figures for readable axes.
    extent=[0,bw*.1,end*step*1000,start*step*1000]
    im=np.nan_to_num(gamma_tone(rgb[start:end],2.1,1.0274677276611328,60.),nan=0.)
    fig,axs=plt.subplots(1,4,figsize=(13,4.2),sharey=True)
    for ax,title in zip(axs,['Calibrated HDR','Native saturation (all bands)','A: original support / seeds','B: 24-band support / seeds']):
        ax.imshow(im,extent=extent,aspect='equal');ax.set_title(title,fontsize=9);ax.set_xlabel('Across ROI (mm)')
    axs[0].set_ylabel('Depth from ROI top (mm)');overlay=np.zeros((length,bw,4));overlay[sat[start:end]]=[1.,0.,0.,.8];axs[1].imshow(overlay,extent=extent,aspect='equal')
    for ax,mask,cc in [(axs[2],sa,ca),(axs[3],sb,cb)]:
        overlay=np.zeros((length,bw,4));overlay[~mask[start:end]]=[.9,.1,.1,.25];ax.imshow(overlay,extent=extent,aspect='equal');c=cc[(cc[:,0]>=start)&(cc[:,0]<end)];ax.scatter((c[:,1]+.5)*.1,(c[:,0]+.5)*step*1000,s=4,c='#00ffff',linewidths=0)
    fig.suptitle(f'{r.DataID} · measured crop {d0+start*step:.4f}–{d0+end*step:.4f} m · largest support gain; red = unavailable, cyan = seed')
    pic=data_uri(fig)
    fig,axs=plt.subplots(1,2,figsize=(11,3.1));axs[0].plot(w,counts/sat.size*100);axs[0].scatter(w[idx],counts[idx]/sat.size*100,s=10,label='Fixed detector grid');axs[0].set(xlabel='Wavelength (nm)',ylabel='Clipped samples (%)');axs[0].legend();axs[1].plot(prof.depth_center_m,prof.support_A,label='A');axs[1].plot(prof.depth_center_m,prof.support_B,label='B');axs[1].axhline(.5,ls=':',color='grey');axs[1].set(xlabel='Depth (m)',ylabel='Center support fraction',ylim=(-.03,1.03));axs[1].legend();fig.tight_layout();return pic,data_uri(fig)

def run_one(code,root,out,r):
    p,det=load_engine(code,root);did=r.DataID;d=out/did;d.mkdir();base,manual=p.standards();old= r.science_state=='PROVISIONAL_PASS';cfg,j=config(root,did if old else REFERENCE,det)
    # Alternatives must use their own reference panels, never the selected scan's coefficients.
    if old:
        cfpath=root/'panels'/did/'coefficients.csv';co=pd.read_csv(cfpath);contract=read(root/'shared'/did/'contract.json');require(sha(cfpath)==contract['coefficients_sha256'],'Coefficient hash mismatch');require(contract['roi']==list(p.cal.roi(r)),'ROI mismatch');require(np.isclose(contract['exposure'],r.Exposure),'Exposure mismatch'); require(sha(Path(contract['native_header']))==contract['source_header_sha256'] and sha(Path(contract['dark_header']))==contract['dark_header_sha256'],'Native header hash mismatch')
    else:
        t=p.panel(r,base,d);z,_=p.cal.transfer(t,base,manual);co=p.cal.coefficients(did,z,base);co.to_csv(d/'coefficients.csv',index=False)
    sat,sat24,counts,idx,cube,rgb=raw_scan(p,r,base,co)
    if old:
        require(np.array_equal(idx,contract['detector_band_indices']),'Detector grid changed');quality=root/'shared'/did/'quality.npz';require(sha(quality)==contract['quality_sha256'],'Quality hash mismatch');q=np.load(quality);require(np.array_equal(q['sat'],sat) and np.array_equal(q['sat_counts'],counts),'Native saturation replay mismatch')
    print(f'[{did}] A: all-band saturation',flush=True);_,sa,ca,sigma_a=seed_stage(cube,sat,cfg,det)
    if old:
        sd=root/'ALHIC-2501'/did/'bubbles';mask=np.asarray(Image.open(one(sd,'*_center_support.png')).convert('L'))>0;orig=pd.read_csv(one(sd,'*_bubbles.csv'),usecols=['row_px','col_px']);require(np.array_equal(mask,sa),'A baseline support mismatch');require(np.isclose(sigma_a,j['summary']['sigma_residual'],rtol=1e-7,atol=1e-10),'A baseline residual sigma mismatch');require(len(ca)==j['summary']['n_spots'] and coords_set(ca)==coords_set(orig.to_numpy(int)),'A baseline seed mismatch')
    print(f'[{did}] B: unchanged grid; only detector-band saturation excludes pixels',flush=True);_,sb,cb,sigma_b=seed_stage(cube,sat24,cfg,det);require(not np.any(sa&~sb),'B unexpectedly lost A search area')
    # Use original profile windows (or matched same-section reference windows for the E4 alternative).
    pp=pd.read_csv(root/'scans'/(did if old else REFERENCE)/'bubble_physics_profiles_rc3.csv');h,bw=sa.shape;step=(r.d1-r.d0)/h;depth=r.d0+np.arange(h)*step;safety=max(12,cfg.shape_patch_radius_px,cfg.spectral_background_outer_px);nom=bw-max(safety,min(cfg.ignore_left_px,int(.10*bw)))-max(safety,min(cfg.ignore_right_px,int(.10*bw))); prof=[]
    for row in pp.itertuples(index=False):
        i,k=np.searchsorted(depth,[row.depth_left_m-1e-10,row.depth_right_m-1e-10]);den=(k-i)*nom;edge=row.rc4_density_status=='EDGE_EXCLUDED';a=sa[i:k].sum()/den if den else 0.;b=sb[i:k].sum()/den if den else 0.;prof.append((row.depth_center_m,a,b,edge))
    prof=pd.DataFrame(prof,columns=['depth_center_m','support_A','support_B','edge']);prof.to_csv(d/'support_profiles.csv',index=False)
    if old:require(np.allclose(prof.support_A,pp.rc4_center_support_fraction,rtol=0,atol=1e-10),'Baseline profile support mismatch')
    interior=~prof.edge;aset=coords_set(ca);bset=coords_set(cb);b_in_old=int(sa[cb[:,0],cb[:,1]].sum()); summary=dict(DataID=did,section=r.Tube_Section,Exposure=r.Exposure,TopLight=r.TopLight,BottomLight=r.BottomLight,FrameRate=r.FrameRate,depth_top_m=r.d0,depth_bottom_m=r.d1,baseline_verified=old,native_sat_all_fraction=float(sat.mean()),native_sat_detector_fraction=float(sat24.mean()),A_centers=int(sa.sum()),B_centers=int(sb.sum()),A_seed_count=len(ca),B_seed_count=len(cb),exact_common_seeds=len(aset&bset),B_seeds_on_A_support=b_in_old,B_seeds_on_new_support=len(cb)-b_in_old,A_valid_interior=int((interior&(prof.support_A>=.5)).sum()),B_valid_interior=int((interior&(prof.support_B>=.5)).sum()),interior_windows=int(interior.sum()),sigma_A=float(sigma_a),sigma_B=float(sigma_b),status='PASS_DIAGNOSTIC_ONLY');
    np.savez_compressed(d/'native_masks.npz',all_sat=sat,detector_sat=sat24,support_A=sa,support_B=sb,seeds_A=ca,seeds_B=cb);pd.DataFrame({'wavelength_nm':base.wavelength_nm,'clipped_count':counts,'detector_band':np.isin(np.arange(len(base)),idx),'roi_pixels':sat.size}).to_csv(d/'band_saturation.csv',index=False)
    pic,plots=preview(r,rgb,sat,sa,sb,ca,cb,counts,base.wavelength_nm.to_numpy(),idx,prof);(d/'fragment.html').write_text('<h2>'+html.escape(did)+' · E'+str(r.Exposure)+'</h2><img src="'+pic+'"><img src="'+plots+'">');(d/'summary.json').write_text(json.dumps(summary,indent=2));return summary

def work(code,root,out,row):
    r=SimpleNamespace(**row,manual_control=False);r.configuration=f"{r.TopLight:g}/{r.BottomLight:g}/{r.Exposure:g}/{r.FrameRate:g}"
    try:return run_one(code,root,out,r)
    except Exception as e:
        (out/r.DataID).mkdir(exist_ok=True);(out/r.DataID/'error.txt').write_text(traceback.format_exc());return dict(DataID=r.DataID,section=r.Tube_Section,Exposure=r.Exposure,status='HOLD',reason=str(e))

def survey_one(code,root,row):
    r=SimpleNamespace(**row,manual_control=False);r.configuration=f"{r.TopLight:g}/{r.BottomLight:g}/{r.Exposure:g}/{r.FrameRate:g}"
    try:
        p,_=load_engine(code,root);base,_=p.standards();sat,det,c,idx,*_=raw_scan(p,r,base);return dict(DataID=r.DataID,section=r.Tube_Section,Exposure=r.Exposure,status='NATIVE_READ_PASS',all_sat_fraction=sat.mean(),detector_sat_fraction=det.mean(),roi_pixels=sat.size)
    except Exception as e:return dict(DataID=r.DataID,section=r.Tube_Section,Exposure=r.Exposure,status='HOLD',reason=str(e))

def main():
    a=argparse.ArgumentParser();a.add_argument('--code',type=Path,required=True);a.add_argument('--root',type=Path,required=True);a.add_argument('--out',type=Path,required=True);a.add_argument('--workers',type=int,default=3);a.add_argument('--survey-pairs',action='store_true');x=a.parse_args();code=x.code.resolve();root=x.root.resolve();out=x.out.resolve();require(out!=root and root not in out.parents,'New output must be outside frozen v13 tree');require(x.workers>0,'workers must be positive');load_engine(code,root);out.mkdir(parents=True,exist_ok=False)
    inv=pd.read_csv(HERE/'upper150_exposures.csv');require(len(inv)==189 and inv.DataID.is_unique,'Unexpected inventory');inv.to_csv(out/'upper150_exposures.csv',index=False);controls=pd.read_csv(HERE/'highfps_controls.csv');controls.to_csv(out/'highfps_controls.csv',index=False);rows=pd.concat([inv,controls],ignore_index=True).set_index('DataID',drop=False);require(rows.index.is_unique,'Duplicate pilot IDs');plan=[rows.loc[d].to_dict() for d in PILOT];require(all(r['geometry']=='GEOMETRY_PASS' for r in plan),'Pilot geometry blocked')
    results=[];start=time.monotonic()
    with cf.ProcessPoolExecutor(max_workers=x.workers) as ex:
        fs={ex.submit(work,code,root,out,r):r['DataID'] for r in plan}
        while fs:
            done,_=cf.wait(fs,timeout=10,return_when=cf.FIRST_COMPLETED)
            if not done:print(f'[HEARTBEAT] {len(results)}/{len(plan)} elapsed={time.monotonic()-start:.0f}s active/queued={list(fs.values())}',flush=True)
            for f in done:
                did=fs.pop(f)
                try:res=f.result()
                except Exception as e:res=dict(DataID=did,status='HOLD',reason=str(e))
                results.append(res);print('[PILOT]',res,flush=True);pd.DataFrame(results).to_csv(out/'pilot_summary.csv',index=False)
    if x.survey_pairs:
        pairs=inv[inv.n_exposures.gt(1)];s=[]
        with cf.ProcessPoolExecutor(max_workers=x.workers) as ex:
            fs={ex.submit(survey_one,code,root,r):r['DataID'] for r in pairs.to_dict('records')}
            while fs:
                done,_=cf.wait(fs,timeout=10,return_when=cf.FIRST_COMPLETED)
                if not done:print(f'[PAIR HEARTBEAT] {len(s)}/{len(pairs)}',flush=True)
                for f in done:
                    did=fs.pop(f)
                    try:z=f.result()
                    except Exception as e:z=dict(DataID=did,status='HOLD',reason=str(e))
                    s.append(z);print('[PAIR]',z,flush=True);pd.DataFrame(s).to_csv(out/'pair_native_saturation.csv',index=False)
    q=pd.DataFrame(results);parts=['<!doctype html><meta charset="utf-8"><title>RC4 saturation A/B measured pilot</title><style>body{font:15px system-ui;max-width:1250px;margin:auto;padding:20px}img{max-width:100%}table{border-collapse:collapse;font-size:12px}td,th{border:1px solid #ccc;padding:5px}h2{border-top:1px solid #aaa;padding-top:20px}</style><h1>Native saturation experiment A/B — detector seed stage only</h1><p>A: any native band saturated. B: same fixed 24 bands, all 24 must be valid, same detector settings and patch neighborhood. Clipped spectral samples are not reconstructed. Recovered seeds are not validated bubbles; original v13 remains unchanged. The displayed crop was selected by largest support gain, not randomly.</p>',q.to_html(index=False)]
    for did in PILOT:
        f=out/did/'fragment.html';
        if f.exists():parts.append(f.read_text())
        elif (out/did/'error.txt').exists():parts.append('<h2>'+did+' HOLD</h2><pre>'+html.escape((out/did/'error.txt').read_text())+'</pre>')
    if (out/'pair_native_saturation.csv').exists():parts.extend(['<h2>Native repeat-exposure survey (uncalibrated clipping only)</h2>',pd.read_csv(out/'pair_native_saturation.csv').to_html(index=False)])
    (out/'measured_saturation_review.html').write_text('\n'.join(parts));archive=out.with_suffix('.tar.gz');require(not archive.exists(),'Archive already exists')
    with tarfile.open(archive,'x:gz') as t:
        for f in out.rglob('*'):
            if f.is_file() and f.name not in ['native_masks.npz','fragment.html'] and f.suffix in ['.csv','.json','.txt','.html']:t.add(f,arcname=str(f.relative_to(out)))
    print('[REVIEW]',archive,flush=True);print(q.status.value_counts().to_string(),flush=True)
if __name__=='__main__':main()
