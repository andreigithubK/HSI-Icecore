#!/usr/bin/env python3
"""Full-well extension of frozen RC4 v12.1; independent workers and partitioned outputs."""
import argparse, base64, html, io, json, os, shutil, sys, tarfile, time
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pandas as pd
from PIL import Image
import parallel as p
HERE=Path(__file__).resolve().parent

def require(ok,msg):
    if not ok: raise RuntimeError(msg)

def grouped_gate(root,plan,ret):
    result={}
    for top in (50,100):
        ids=plan.loc[plan.manual_control & plan.TopLight.eq(top),'DataID'].tolist()
        frames=[pd.read_csv(root/'panels'/d/'control_qc.csv') for d in ids if ret.get(d)==0]
        q=pd.concat(frames,ignore_index=True) if frames else pd.DataFrame(columns=['DataID','status'])
        good=q[q.status.eq('PASS')].groupby('DataID').size()
        ok=all(ret.get(d)==0 for d in ids) and not q.status.eq('FAIL').any()
        if top==50: ok=ok and good.get('HSIUM-2195',0)>=2 and (good>=1).sum()>=8
        else: ok=ok and all(good.get(d,0)>=1 for d in ids) and len(ids)==4
        result[str(top)]=dict(pass_gate=bool(ok),controls=ids,passed_panels=int(q.status.eq('PASS').sum()),insufficient_panels=int(q.status.eq('INSUFFICIENT').sum()),failed_panels=int(q.status.eq('FAIL').sum()),worker_failures=[d for d in ids if ret.get(d)!=0])
    return result

def thumb(path,size):
    with Image.open(path) as img:
        img=img.convert('RGB');img.thumbnail(size);b=io.BytesIO();img.save(b,'JPEG',quality=82)
    return 'data:image/jpeg;base64,'+base64.b64encode(b.getvalue()).decode()

def lean_segment(root,r):
    # Avoid embedding full object/spectral tables and duplicate full-size images in every segment report.
    d=root/'scans'/r.DataID; f=d/'segment_review.html'; 
    import report
    tracks,spectrum=report.plot_scan(d,r)
    # Keep original HDR files as relative local links in the segment report.
    note='100/100 group — relative response is provisional; cross-illumination transfer to ice not established.' if r.TopLight==100 else '50/100 group — acquisition-specific panel correction; relative optical response.'
    reg=root/'panels'/r.DataID/'registration.png'
    f.write_text(f'<!doctype html><meta charset="utf-8"><title>{r.DataID} measured review</title><style>body{{font:15px system-ui;max-width:1200px;margin:auto;padding:20px}}img{{max-width:100%}}.ice{{max-height:80vh;overflow:auto}}.ice img{{width:200px;height:auto}}</style><h1>{r.DataID} · {r.Tube_Section}</h1><p>{note}</p><p>Gamma 2.1; red saturation on. Science uses calibrated linear data.</p><img src="{thumb(reg,(400,440))}"><div class="ice"><img src="HDR_flags.png" alt="Native calibrated image with saturation"></div><img src="{tracks}"><img src="{spectrum}"><p>'+' '.join(f'<a href="{n}" download>{n}</a>' for n in ['HDR.png','HDR_flags.png','native_flags.png','bubble_physics_profiles_rc3.csv','optical_profiles_5mm.csv','spectra_5mm.csv.gz','bubble_object_table_rc3.csv','tilted_layer_candidates_topbottom.csv'])+'</p>')
    return f

def dispatch(root,ids,workers,control=False):
    old=p.__file__;p.__file__=str(Path(__file__).resolve())
    try:return p.launch_jobs(root,ids,workers,control)
    finally:p.__file__=old

def prepare(a,root):
    old=a.old_output_root.resolve(); frozen=a.frozen.resolve()
    require(root.parent==frozen.parent and root!=frozen,'Use new sibling of frozen v12.1 directory')
    root.mkdir(parents=True,exist_ok=True);(root/'panels').mkdir(exist_ok=True);(root/'progress').mkdir(exist_ok=True)
    plan=p.cal.plan_table(); ids=plan.DataID.tolist(); deep=plan[plan.deepest20].DataID.tolist()
    require(len(ids)==309 and len(deep)==22,'Unexpected full-well plan')
    ctxold=p.read(frozen/'replay_context.json');require(set(ctxold['ids'])==set(deep),'Frozen selection differs from plan')
    require(p.read(frozen/'calibration_gate.json')['control_gate'],'Frozen calibration gate not accepted')
    require(set(p.read(frozen/'batch_completion.json'))==set(deep) and not any(p.read(frozen/'batch_completion.json').values()),'Frozen batch incomplete')
    ns=SimpleNamespace(old_output_root=old,new_output_root=root,old_config=a.old_config,operational_metadata=old/'_batch/metadata/operational_metadata.csv',rc3_code=HERE/'engine',rc3_python=Path(sys.executable),noise_params=a.noise_params,hsi_root=a.hsi_root,roi_audit=HERE/'data/Maine_ROI_depth_audit_snapshot.csv',selection=HERE/'data/RC3_prior_topbottom_selection.csv',sections=None,retry_failed=False)
    sel,chosen,meta,config,manifest=p.native.prep(ns)
    require(set(chosen.DataID)==set(ids),'Runtime and archived full-well selections differ')
    dm=pd.read_csv(meta,low_memory=False);p.cal.verify_metadata(plan,dm)
    # Check exact native path identity, not a guessed path for historical files.
    d=dm.set_index('DataID');
    for r in plan.itertuples(index=False):
        require(str(d.loc[r.DataID,'hsi_scan_dir'])==str(r.hsi_scan_dir),f'Native directory changed: {r.DataID}')
    cfg=p.read(config); fc=p.read(Path(ctxold['config']))
    for k in ('detector','shape','profile'):
        require(cfg.get(k)==fc.get(k),f'Native settings differ from frozen v12.1: {k}')
    require(cfg['detector']['no_core_mask_auto'] is True,'Automatic masking must be OFF')
    # Verify frozen outputs in place. Do not copy or modify the accepted numerical products.
    checkpoints={}
    for i,did in enumerate(deep,1):
        f=frozen/'scans'/did/'complete.json';record=p.read(f)
        require(record['files']==p.fingerprint(frozen,did),f'Frozen science checkpoint differs: {did}')
        r=plan[plan.DataID.eq(did)].iloc[0]; co=p.read(frozen/'shared'/did/'contract.json')
        require(co['roi']==list(p.cal.roi(next(plan[plan.DataID.eq(did)].itertuples(index=False)))),f'Frozen ROI differs: {did}')
        geo=p.Geometry.from_audit(chosen[chosen.DataID.eq(did)].iloc[0]);p.native.inspect_outputs(frozen,did,geo)
        checkpoints[did]=p.sha(f);print(f'[FROZEN VERIFIED] {i}/22 {did}',flush=True)
    source={str(f.relative_to(HERE)):p.sha(f) for f in HERE.rglob('*') if f.is_file() and f.suffix in ('.py','.csv','.sh','.html') and '__pycache__' not in f.parts}
    ctx=dict(native_args={k:str(v) if isinstance(v,Path) else v for k,v in vars(ns).items() if k in ('new_output_root','rc3_code','rc3_python','noise_params','retry_failed')},config=str(config),ids=ids,source=source,frozen=str(frozen),frozen_checkpoints=checkpoints)
    if (root/'context.json').exists():require(p.read(root/'context.json')==ctx,'Changed full-well run identity; use new root')
    else:p.write(root/'context.json',ctx)
    chosen.to_csv(root/'chosen.csv',index=False)
    blocked=sel[sel['Geometry snapshot']!='GEOMETRY_PASS'];blocked.to_csv(root/'geometry_blocked.csv',index=False)
    prior=pd.read_csv(HERE/'data/RC3_prior_topbottom_selection.csv');prior[prior.status!='selected'].to_csv(root/'selection_unresolved.csv',index=False)
    return plan

def native_preflight(root,plan,workers):
    """Cheap actual ENVI header and ROI check; a bad scan never blocks its neighbors."""
    from concurrent.futures import ThreadPoolExecutor, as_completed
    base,_=p.standards();w=base.wavelength_nm.to_numpy()
    # Validate dependency once in parent; a missing environment is not a science HOLD.
    import spectral
    def check(r):
        ans=dict(DataID=r.DataID,section=r.Tube_Section,TopLight=r.TopLight,status='HOLD',reason='')
        try:
            im,di=p.cal.open_scan(r,w);mm=im.open_memmap(interleave='bip',writable=False);r0,r1,c0,c1=p.cal.roi(r)
            require(mm.shape==im.shape,'Native memmap/header shape mismatch')
            require(np.isfinite(np.asarray(mm[r0,c0,:])).any() and np.isfinite(np.asarray(mm[r1-1,c1-1,:])).any(),'Unreadable native corner pixels')
            ans.update(status='PASS',native_rows=int(im.shape[0]),native_cols=int(im.shape[1]),native_bands=int(im.shape[2]));del mm
        except Exception as e:ans['reason']=repr(e)
        return ans
    rows=[];start=time.monotonic();new=plan[~plan.deepest20]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        jobs=[pool.submit(check,r) for r in new.itertuples(index=False)]
        for j,job in enumerate(as_completed(jobs),1):
            row=job.result();rows.append(row)
            if row['status']!='PASS':print('[NATIVE PREFLIGHT HOLD]',row,flush=True)
            if j%10==0 or j==len(jobs):print(f'[NATIVE PREFLIGHT] {j}/{len(jobs)} elapsed={time.monotonic()-start:.1f}s ETA={(time.monotonic()-start)*(len(jobs)-j)/j:.1f}s',flush=True)
    df=pd.DataFrame(rows).sort_values('DataID');df.to_csv(root/'native_preflight.csv',index=False);return df

def resource_check(root,plan,workers):
    # Scratch plus a conservative persistent-output allowance (not a measured full-well size).
    pix=(plan.r1-plan.r0)*(plan.c1-plan.c0);scratch=float((pix.nlargest(min(len(pix),workers))*224*4).sum());need=scratch*1.5+35*2**30;free=shutil.disk_usage(root).free
    print(f'[RESOURCE] workers={workers} cube scratch upper estimate={scratch/2**30:.1f} GiB free={free/2**30:.1f} GiB suggested reserve={need/2**30:.1f} GiB',flush=True)
    if len(plan):require(free>=need,'Insufficient disk reserve; free storage or reduce workers')

def optical_index(s,op,expected):
    require(not s.duplicated(['bin_index','band']).any() and s.groupby('bin_index').size().eq(224).all(),'Incomplete or duplicate spectral bins')
    require(set(s.bin_index)==set(op.bin_index),'Optical bin mismatch')
    meta=s.drop_duplicates('bin_index').set_index('bin_index');require(np.allclose(meta.loc[op.bin_index,'depth_center_m'],op.depth_center_m,atol=1e-9,rtol=0),'Optical depth registration mismatch')
    q=s[s.band.isin(expected)&s.strict_band.eq(1)].copy();q['ratio']=(q.background_median/q.bubble_pixel_median).where(q.background_median.gt(0)&q.bubble_pixel_median.gt(0));z=q.groupby('bin_index').ratio.agg(['median','count']).rename(columns={'median':'paired_bg_bubble_ratio_550_700','count':'paired_positive_bands'});z=z.reindex(op.bin_index).reset_index();z['paired_positive_bands']=z.paired_positive_bands.fillna(0).astype(int);z['paired_expected_bands']=len(expected);z.loc[z.paired_positive_bands<np.ceil(.9*len(expected)),'paired_bg_bubble_ratio_550_700']=np.nan;z['relative_optical_index_550_700']=z.paired_bg_bubble_ratio_550_700/(1+z.paired_bg_bubble_ratio_550_700)
    ans=op.merge(z,on='bin_index',validate='one_to_one')
    for name,num,den in [('bubble_background_visible_ratio','bubble_visible','background_visible'),('background_nir_visible_ratio','background_nir','background_visible')]:ans[name]=(ans[num]/ans[den]).where(ans[num].gt(0)&ans[den].gt(0))
    ans['relative_optical_index_broadband']=(ans.background_visible/(ans.background_visible+ans.bubble_visible)).where(ans.background_visible.gt(0)&ans.bubble_visible.gt(0))
    return ans

def aggregate(root,plan):
    ctx=p.read(root/'context.json');frozen=Path(ctx['frozen']);gate=p.read(root/'fullwell_calibration_gate.json') if (root/'fullwell_calibration_gate.json').exists() else {}; out=root/'review';out.mkdir(exist_ok=True)
    base,_=p.standards();expected=base.loc[base.usable_common_gain.eq(1)&base.wavelength_nm.between(550,700),'band'].tolist();require(len(expected)==56,'Fixed optical index grid changed')
    pf=pd.read_csv(root/'native_preflight.csv').set_index('DataID') if (root/'native_preflight.csv').exists() else pd.DataFrame(); rows=[]; product=[]; parts={n:[] for n in ['bubble_physics_profiles_rc3.csv','tilted_layer_candidates_topbottom.csv','section_spectrum.csv','strict_depth_map_rc3.csv','optical_profiles_final.csv','coefficients.csv']};good=[]
    assemble_start=time.monotonic()
    for j,r in enumerate(plan.itertuples(index=False),1):
        src=frozen if r.deepest20 else root;d=src/'scans'/r.DataID;st=p.read(d/'status.json') if (d/'status.json').exists() else {}; cp=d/'complete.json'; ok=cp.is_file(); rec=dict(DataID=r.DataID,section=r.Tube_Section,top_m=r.d0,bottom_m=r.d1,TopLight=r.TopLight,BottomLight=r.BottomLight,Exposure=r.Exposure,FrameRate=r.FrameRate,illumination_group=f'{r.TopLight:g}/{r.BottomLight:g}',science_state='FROZEN_REUSED' if ok and r.deepest20 else 'PROVISIONAL_PASS' if ok else 'HOLD',reason='' if ok else st.get('error','Calibration gate held or not processed'),source_root=str(src))
        if not ok and not pf.empty and r.DataID in pf.index and pf.loc[r.DataID,'status']=='HOLD':rec['reason']=str(pf.loc[r.DataID,'reason'])
        if ok:
            c=p.read(cp);require(c['files']==p.fingerprint(src,r.DataID),f'Segment checkpoint differs: {r.DataID}')
            require(st.get('bubble_status')=='PASS' and st.get('layer_status')=='PASS' and st.get('radiometric_status')=='PROVISIONAL_PASS','Completed segment has inconsistent scientific status')
            op=pd.read_csv(d/'optical_profiles_5mm.csv');s=pd.read_csv(d/'spectra_5mm.csv.gz');co=pd.read_csv(src/'panels'/r.DataID/'coefficients.csv');grid=s[['band','wavelength_nm','strict_band']].drop_duplicates().sort_values('band');require(len(grid)==224 and np.array_equal(grid.strict_band,co.sort_values('band').strict_band),'Strict band mismatch')
            require(s.loc[s.strict_band.eq(0),['background_median','bubble_pixel_median']].isna().all().all(),'Excluded spectral band contains science')
            oo=optical_index(s,op,expected);rec.update(strict_bands=int(co.strict_band.sum()),valid_optical_bins=int(oo.relative_optical_index_550_700.notna().sum()),median_optical_index=float(oo.relative_optical_index_550_700.median()),native_saturated_pixels=st.get('native_saturated_pixels'))
            for n in parts:
                frame=oo if n=='optical_profiles_final.csv' else co if n=='coefficients.csv' else pd.read_csv(d/n,low_memory=False);frame=frame.assign(RC4_scan_id=r.DataID,RC4_section_id=r.Tube_Section,RC4_illumination_group=rec['illumination_group'],RC4_transfer_scope='PROVISIONAL_HIGH_LIGHT_NO_CROSS_GROUP_EQUIVALENCE' if r.TopLight==100 else 'RELATIVE_PANEL_CALIBRATED');parts[n].append(frame)
            for n in ['spectra_5mm.csv.gz','bubble_object_table_rc3.csv','HDR.png','HDR_flags.png','native_flags.png','bubble_center_support.png','bubble_mask.png','layer_linear_source.npz']:
                f=d/n;require(f.is_file(),f'Missing product {f}');product.append(dict(DataID=r.DataID,product=n,path=str(f),bytes=f.stat().st_size,sha256=c['files'][str(f.relative_to(src))]))
            good.append((r,d,src));rec['median_density']=float(parts['bubble_physics_profiles_rc3.csv'][-1].rc4_density_bubbles_cm2.median());rec['layer_candidates']=len(parts['tilted_layer_candidates_topbottom.csv'][-1]);del s
        rows.append(rec)
        elapsed=time.monotonic()-assemble_start;print(f'[ASSEMBLE] {j}/{len(plan)} {r.DataID}; complete={len(good)} elapsed={elapsed:.1f}s ETA={elapsed*(len(plan)-j)/j:.1f}s',flush=True)
    status=pd.DataFrame(rows);status.to_csv(out/'fullwell_status.csv',index=False);pd.DataFrame(product).to_csv(out/'partition_manifest.csv',index=False)
    for n,frames in parts.items():
        if frames:pd.concat(frames,ignore_index=True).to_csv(out/('fullwell_'+n),index=False)
    if parts['bubble_physics_profiles_rc3.csv']:
        corecols=['RC4_scan_id','RC4_section_id','RC4_illumination_group','depth_center_m','rc4_density_status','rc4_center_support_fraction','rc4_usable_projected_area_cm2','rc4_valid_bubble_count','rc4_density_bubbles_cm2','rc4_projected_bubble_fraction','rc4_volume_proxy_mm3_per_cm2','rc4_display_bubble_elongation_median','rc4_display_O_orientation_strength','O_orientation_angle_deg_from_vertical'];compact=pd.concat([f.reindex(columns=corecols) for f in parts['bubble_physics_profiles_rc3.csv']],ignore_index=True);compact.loc[~compact.rc4_density_status.eq('PASS'),'O_orientation_angle_deg_from_vertical']=np.nan;compact.to_csv(out/'fullwell_bubble_primary.csv',index=False)
    # Overview with separate illumination strata and untouched physical gaps.
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    fig,axes=plt.subplots(4,1,figsize=(14,8),sharex=True,layout='constrained');labels=['Bubble density (bubbles/cm²)','Relative optical index','Visible background response','Bubble elongation']
    for r,d,src in good:
        b=pd.read_csv(d/'bubble_physics_profiles_rc3.csv',low_memory=False);op=next((q for q in parts['optical_profiles_final.csv'] if q.RC4_scan_id.iloc[0]==r.DataID),None);col='#a45c26' if r.TopLight==100 else '#236b86'
        for ax,frame,key in [(axes[0],b,'rc4_density_bubbles_cm2'),(axes[1],op,'relative_optical_index_550_700'),(axes[2],op,'background_visible'),(axes[3],b,'rc4_display_bubble_elongation_median')]:
            if frame is not None and key in frame:ax.plot(frame.depth_center_m,frame[key],color=col,lw=.6)
    for ax,l in zip(axes,labels):ax.set_ylabel(l);ax.grid(alpha=.18);ax.set_xlim(0,326.8)
    axes[-1].set_xlabel('Physical depth (m)');fig.suptitle('ALHIC-2501 full-well measured results · blue 50/100 · brown 100/100 (provisional; do not compare across lighting groups)');fig.savefig(out/'fullwell_profiles.png',dpi=130);plt.close(fig)
    overview='data:image/png;base64,'+base64.b64encode((out/'fullwell_profiles.png').read_bytes()).decode();h=['<!doctype html><meta charset="utf-8"><title>RC4 full-well QC</title><style>body{font:15px system-ui;color:#173340;max-width:1300px;margin:auto;padding:20px}img{max-width:100%}table{border-collapse:collapse;font-size:12px}td,th{border-bottom:1px solid #ccd6dd;padding:5px;text-align:left}article{display:inline-block;vertical-align:top;width:220px;margin:8px}h1,h2{line-height:1.2}</style><h1>ALHIC-2501 · full-well RC4 processing review</h1>',f'<p>{len(good)}/309 geometry-passing acquisitions complete, including 22 verified frozen sections if available. Ten geometry-blocked and five unresolved selections excluded. All 100/100 optical responses are provisional; differences across lighting groups cannot be interpreted as ice changes. Optical index is relative contrast, not absolute transmissivity.</p><p>Calibration gates: {html.escape(str(gate.get("groups",{})))}</p><img src="{overview}"><h2>Actual measured panel and ice previews</h2>']
    # At most 12 actual sample previews, spanning both lighting strata.
    if good:
        ix=np.unique(np.linspace(0,len(good)-1,min(12,len(good))).round().astype(int));
        for k in ix:
            r,d,src=good[k];reg=src/'panels'/r.DataID/'registration.png'
            h.append(f'<article><b>{r.Tube_Section} · {r.TopLight:g}/100</b><p>{r.d0:.2f}–{r.d1:.2f} m</p><img src="{thumb(reg,(210,250))}" alt="Measured reference strip"><img src="{thumb(d/"HDR_flags.png",(190,450))}" alt="Measured ice preview"></article>')
    h+=['<h2>All planned acquisitions</h2>',status.drop(columns=['source_root']).to_html(index=False,escape=True),'<h2>Known geometry and selection gaps</h2>',pd.read_csv(root/'geometry_blocked.csv')[['section','DataID','Review flags']].to_html(index=False),pd.read_csv(root/'selection_unresolved.csv')[['section','selection_reason']].to_html(index=False)]
    (out/'fullwell_measured_QC.html').write_text(''.join(h));archive=Path.home()/f'RC4_fullwell_QC_{time.strftime("%Y%m%dT%H%M%SZ",time.gmtime())}.tar.gz'
    with tarfile.open(archive,'w:gz') as t:
        for f in out.iterdir():
            # Keep profiles/code summaries only; numerical object/spectral partitions remain on Jetstream.
            if f.name not in {'fullwell_bubble_physics_profiles_rc3.csv','fullwell_coefficients.csv'}:t.add(f,arcname=f.name)
        for f in ['geometry_blocked.csv','selection_unresolved.csv','fullwell_calibration_gate.json','context.json','native_preflight.csv']:
            if (root/f).exists():t.add(root/f,arcname=f)
    print(f'[REVIEW] {archive} ({archive.stat().st_size/2**20:.1f} MiB)',flush=True)
    return status

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--root',required=True,type=Path);ap.add_argument('--job');ap.add_argument('--control',action='store_true');ap.add_argument('--workers',type=int,default=12);ap.add_argument('--old-output-root',type=Path);ap.add_argument('--old-config',type=Path);ap.add_argument('--hsi-root',type=Path);ap.add_argument('--noise-params',type=Path);ap.add_argument('--frozen',type=Path);ap.add_argument('--plan-only',action='store_true');ap.add_argument('--report-only',action='store_true');ap.add_argument('--retry-holds',action='store_true');a=ap.parse_args();root=a.root.resolve()
    if a.job:
        import report;report.segment_preview=lean_segment;p.one(root,a.job,a.control);return
    require(a.workers>0 and all(x is not None for x in [a.old_output_root,a.old_config,a.hsi_root,a.noise_params,a.frozen]),'Missing run arguments')
    plan=prepare(a,root)
    if a.plan_only:print('[PLAN ONLY] 309 geometry-passing acquisitions; 22 frozen; 287 new',flush=True);return
    if a.report_only:aggregate(root,plan);return
    pf=native_preflight(root,plan,a.workers);eligible=set(pf.loc[pf.status.eq('PASS'),'DataID']);resource_check(root,plan[plan.DataID.isin(eligible)&~plan.deepest20 & ~plan.DataID.map(lambda d:(root/'scans'/d/'complete.json').exists())],a.workers)
    gf=root/'fullwell_calibration_gate.json';controls=plan[plan.manual_control].DataID.tolist()
    if gf.exists():
        gate=p.read(gf)
        for rel,digest in gate['files'].items():require(p.sha(root/rel)==digest,'Calibration control file changed')
    else:
        ret=dispatch(root,controls,a.workers,True);groups=grouped_gate(root,plan,ret);files={str(f.relative_to(root)):p.sha(f) for d in controls for f in (root/'panels'/d).glob('*') if f.is_file()};gate=dict(groups=groups,files=files,controls=ret);p.write(gf,gate)
    print('[CALIBRATION GROUP GATES]',gate['groups'],flush=True)
    ids=[]
    for r in plan[~plan.deepest20].itertuples(index=False):
        if r.DataID not in eligible or not gate['groups'][str(int(r.TopLight))]['pass_gate']:continue
        out=root/'scans'/r.DataID
        if (out/'complete.json').exists():continue
        if (out/'status.json').exists() and not a.retry_holds:continue
        # Archive incomplete attempts before retry. Panel results from successful control job are retained.
        dest=root/'failed_attempts'/r.DataID/str(time.time_ns())
        for f,name in [(out,'science'),(root/'ALHIC-2501'/r.DataID,'native'),(root/'shared'/r.DataID,'shared'),(root/'_batch/rc4/scan_states'/f'{r.DataID}.json','state.json')]:
            if f.exists():dest.mkdir(parents=True,exist_ok=True);shutil.move(str(f),str(dest/name))
        ids.append(r.DataID)
    ret=dispatch(root,ids,a.workers);p.write(root/'latest_dispatch.json',ret);status=aggregate(root,plan);print(status.science_state.value_counts().to_string(),flush=True)
    if status.science_state.eq('HOLD').any():
        print('[HOLD] Inspect fullwell_status.csv; successful sections retained. No automatic fallback or geometry clipping.',flush=True)
if __name__=='__main__':main()
