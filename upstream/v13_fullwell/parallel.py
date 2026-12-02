#!/usr/bin/env python3
"""RC4 v11: shared immutable standards, independent segment pipelines, no stage barriers among science scans."""
import argparse, concurrent.futures as cf, hashlib, json, os, shutil, subprocess, sys, time, traceback, warnings
from pathlib import Path
from types import SimpleNamespace
import numpy as np, pandas as pd
from PIL import Image
import calibrate as cal
import science
from register import quicklook,register,overlay
from measure_panels import measure_scan
from render_gamma_pilot import setup,weights,calibrate_block
from joint_layers import search_layers as search_coherent, benchmark, FIELDS
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'src'))
import rc4_native_rerun as native
from rc4_geometry import Geometry

def write(p,obj): native.writejson(p,obj)
def read(p): return json.loads(p.read_text())
def sha(p): return native.sha(p)
def standards():
    base=pd.read_csv(HERE/'common_gain_and_reference_diagnostics.csv').sort_values('band'); manual=pd.read_csv(HERE/'manual_panel_spectra_v7.csv'); return base,manual

def stage(root,did,name):
    write(root/'progress'/f'{did}.json',dict(DataID=did,stage=name,at=time.time(),pid=os.getpid()));print(f'[{did}] [STAGE] {name}',flush=True)

def panel(r,base,root):
    d=root/'panels'/r.DataID; d.mkdir(parents=True,exist_ok=True)
    w=base.wavelength_nm.to_numpy(); im,di=cal.open_scan(r,w); rgb,rs,cs=quicklook(im,cal.roi(r)[0],w); Image.fromarray(rgb).save(d/'margin.png')
    rois=register(rgb,rs,cs);rois['DataID']=r.DataID;overlay(rgb,rois,rs,cs,d/'registration.png');rois.to_csv(d/'rois.csv',index=False)
    if r.manual_control:
        m=pd.read_csv(HERE/'panel_rois.csv'); z=rois.merge(m[m.DataID.eq(r.DataID)],on=['DataID','panel'],suffixes=('_a','_m'),validate='one_to_one');ok=(z.row0_a>=z.row0_m)&(z.row1_a<=z.row1_m)&(z.col0_a>=z.col0_m)&(z.col1_a<=z.col1_m)
        if len(z)!=3 or not ok.all():raise ValueError('Automatic strip outside manual control interior')
    t=measure_scan(r,rois,w);t.to_csv(d/'spectra.csv',index=False);return t

def prepare_cube(r,base,coef,root):
    """One native core ROI pass; strict scientific cube, independent preview estimates."""
    did=r.DataID; d=root/'shared'/did;d.mkdir(parents=True,exist_ok=True)
    w=base.wavelength_nm.to_numpy();u=base.usable_common_gain.to_numpy()==1;k=coef.sort_values('band');strict=k.strict_band.to_numpy()==1
    if not np.array_equal(k.band,base.band) or not np.allclose(k.wavelength_nm,w):raise ValueError('Calibration band identity mismatch')
    g=base.common_gain_DN_per_unit_white_at_exposure1.to_numpy(); gp=g*k.preview_transfer.to_numpy();gs=g*k.strict_transfer.to_numpy()
    if not np.allclose(gp[strict],gs[strict]) or not np.all(np.isfinite(gs[strict])&(gs[strict]>0)):raise ValueError('Invalid strict gain')
    # Fixed 24-band grid from usable anchor, restricted to well-supported wavelengths.
    # HOLD rather than change detection weights between acquisitions.
    eligible=np.flatnonzero(u & (w>=550)&(w<=900)); det=eligible[np.linspace(0,len(eligible)-1,24).round().astype(int)]
    layer=np.flatnonzero(u&(w>=600)&(w<=750))
    if not strict[det].all() or not strict[layer].all():raise ValueError('HOLD: fixed detector/layer bands lack strict measured gain; do not substitute preview estimates')
    im,di=cal.open_scan(r,w);r0,r1,c0,c1=cal.roi(r);h,bw=r1-r0,c1-c0;dark=setup(im,di,cal.roi(r),w);mm=im.open_memmap(interleave='bip',writable=False)
    cube=np.lib.format.open_memmap(d/'calibrated.npy',mode='w+',dtype=np.float32,shape=(h,bw,len(w)));rgb=np.lib.format.open_memmap(d/'preview_rgb.npy',mode='w+',dtype=np.float32,shape=(h,bw,3));good=np.zeros((h,bw),bool);sat=good.copy();sat_rgb=good.copy();above=np.zeros(len(w),np.int64)
    depth=r.d0+np.arange(h)*(r.d1-r.d0)/h;bins=np.floor((depth-r.d0)/.005+1e-8).astype(int);edges=np.r_[0,np.flatnonzero(np.diff(bins))+1,h];counts=[];k_rgb=weights(w,u);rgb_support=(k_rgb>0).any(1);start=time.monotonic();last=0
    for i,j in zip(edges[:-1],edges[1:]):
        raw=np.asarray(mm[r0+i:r0+j,c0:c1,:],np.float32);a,s,v=calibrate_block(raw,dark,gp,u,float(r.Exposure),k_rgb);rgb[i:j]=a;good[i:j]=v;s[...,~strict]=np.nan;cube[i:j]=s
        clipped=raw==4095;sat[i:j]=clipped.any(-1);sat_rgb[i:j]=clipped[...,rgb_support].any(-1);counts.append(clipped.sum((0,1)));above+=(np.isfinite(raw)&(raw>4095)).sum((0,1));now=time.monotonic()
        if now-last>=10 or j==h:print(f'[{did}] [LINEAR CUBE] {j}/{h} ETA={(now-start)*(h-j)/j:.1f}s',flush=True);last=now
    cube.flush();rgb.flush();del cube,rgb;counts=np.asarray(counts);np.savez(d/'quality.npz',sat=sat,sat_rgb=sat_rgb,good_rgb=good,above=above,sat_counts=counts.sum(0),edges=edges,bin_sat_counts=counts)
    if did=='HSIUM-2216' and sat.sum()!=12488:raise ValueError('Known saturation count changed')
    if above.sum():raise ValueError('Native samples above DN4095; verify sensor clipping/scale')
    cap=Path(r.hsi_scan_dir)/'capture';hdr=cap/(str(r.DirName)+'.hdr');darkhdr=cap/('DARKREF_'+str(r.DirName)+'.hdr')
    write(d/'contract.json',dict(DataID=did,roi=list(cal.roi(r)),wavelength_nm=w.tolist(),strict_band=strict.tolist(),detector_band_indices=det.tolist(),layer_band_indices=layer.tolist(),native_header=str(hdr),dark_header=str(darkhdr),source_header_sha256=sha(hdr),dark_header_sha256=sha(darkhdr),exposure=float(r.Exposure),coefficients_sha256=sha(root/'panels'/did/'coefficients.csv'),calibrated_sha256=sha(d/'calibrated.npy'),quality_sha256=sha(d/'quality.npz'),preview_rgb_sha256=sha(d/'preview_rgb.npy'),unit='relative optical response; not absolute transmissivity'))

def layers(r,root,out):
    d=root/'shared'/r.DataID;c=read(d/'contract.json');cube=np.load(d/'calibrated.npy',mmap_mode='r');sat=np.load(d/'quality.npz')['sat'];inds=c['layer_band_indices'];lum=np.empty(cube.shape[:2],np.float32);valid=np.empty(cube.shape[:2],bool)
    for i in range(0,len(cube),128):
        block=np.asarray(cube[i:i+128,...,inds]);valid[i:i+128]=np.isfinite(block).all(-1)&~sat[i:i+128];lum[i:i+128]=np.mean(block,axis=-1)
    step=(r.d1-r.d0)/(r.r1-r.r0);records,config=search_coherent(lum,valid,step);df=pd.DataFrame(records,columns=FIELDS)
    b,g=benchmark(lum,valid,r.d0,step,records,r.DataID)
    if b is not None:
        write(out/'layer_benchmark.json',b);pd.DataFrame(g,columns=FIELDS).to_csv(out/'layer_guided_benchmark.csv',index=False)
    df=df.rename(columns={'response_display_units':'response_calibrated_units'});df['DataID']=r.DataID;df['section']=r.Tube_Section;df['native_original_y_px']=r.r0+df.intercept_y_px;df['depth_center_m']=r.d0+df.intercept_y_px*(r.d1-r.d0)/(r.r1-r.r0);df['depth_left_m']=r.d0+df.y0_px*step;df['depth_right_m']=r.d0+df.y1_px*step;df['depth_status']='ROI_NATIVE_MAP_0_BASED_HALF_OPEN';df.to_csv(out/'tilted_layer_candidates_topbottom.csv',index=False);write(out/'layer_config.json',dict(**config,band_indices=inds,response_unit='relative calibrated optical response'))
    # Preserve numerical source and validity, no display/gamma in detection.
    np.savez_compressed(out/'layer_linear_source.npz',signal=lum,valid=valid)

def fingerprint(root,did):
    out=root/'scans'/did; sample=root/'ALHIC-2501'/did
    paths=[p for folder in [out,root/'panels'/did,sample/'shape',sample/'bubbles',sample/'physics',root/'shared'/did] for p in folder.rglob('*') if p.is_file() and p.name!='complete.json' and p.suffix not in ('.npy',)]
    # Temporary calibrated data need not persist after success; contract records original hash.
    return {str(p.relative_to(root)):sha(p) for p in sorted(paths)}

def one(root,did,control=False):
    base,manual=standards(); p=cal.plan_table();r=next(p[p.DataID.eq(did)].itertuples(index=False));d=root/'panels'/did
    if control:
        stage(root,did,'control_panel');t=panel(r,base,root);z,q=cal.transfer(t,base,manual);q.to_csv(d/'control_qc.csv',index=False);stage(root,did,'control_done');return
    out=root/'scans'/did;out.mkdir(parents=True,exist_ok=True);rec=dict(DataID=did,section=r.Tube_Section,depth_top=r.d0,depth_bottom=r.d1,bubble_status='HOLD',layer_status='HOLD',radiometric_status='HOLD');complete=out/'complete.json'
    if complete.exists():
        old=read(complete)
        if old['files']!=fingerprint(root,did):raise ValueError('Completed segment product hashes differ; refuse reuse')
        stage(root,did,'resumed_verified');return
    try:
        stage(root,did,'panel_calibration')
        # Control scans have just been measured and gated by the parent; reuse their exact panel results.
        t=pd.read_csv(d/'spectra.csv') if r.manual_control and (d/'control_qc.csv').exists() else panel(r,base,root)
        z,q=cal.transfer(t,base,manual);coef=cal.coefficients(did,z,base);coef.to_csv(d/'coefficients.csv',index=False);write(d/'status.json',dict(DataID=did,calibration_status='PROVISIONAL_PASS',strict_bands=int(coef.strict_band.sum()),median_transfer=float(coef.strict_transfer.median())))
        stage(root,did,'linear_cube');prepare_cube(r,base,coef,root)
        stage(root,did,'bubble_detection_and_physics');ctx=read(root/'context.json');args=SimpleNamespace(**{k:Path(v) if k!='retry_failed' else v for k,v in ctx['native_args'].items()});row=pd.read_csv(root/'chosen.csv').set_index('DataID',drop=False).loc[did]
        if not native.run_one(args,row,read(root/'_batch/rc4/reprocessing_manifest.json'),Path(ctx['config'])):raise RuntimeError('Native bubble workflow failed')
        science.copy_bubbles(r,root,out);rec['bubble_status']='PASS'
        stage(root,did,'tilted_layers_linear');layers(r,root,out);rec['layer_status']='PASS'
        stage(root,did,'spectral_statistics_and_preview');result=science.run_scan(r,base,coef,root,out);rec.update(radiometric_status='PROVISIONAL_PASS',**{k:result[k] for k in ['strict_bands','native_saturated_pixels','preview_estimated_bands']});write(out/'status.json',rec);stage(root,did,'segment_html');import report;report.segment_preview(root,r);write(complete,dict(files=fingerprint(root,did),status=rec));stage(root,did,'complete')
        # Store masks, provenance and science, not gigabyte intermediate cubes. Retain on failure for diagnosis.
        for f in ['calibrated.npy','preview_rgb.npy']:(root/'shared'/did/f).unlink(missing_ok=True)
    except Exception as e:
        rec['error']=repr(e);rec['radiometric_status']='HOLD';write(out/'status.json',rec);stage(root,did,'HOLD');raise

def launch_jobs(root,ids,workers,control=False):
    """Bounded subprocess workers; heartbeat with live per-section stage and ETA."""
    if not ids:return {}
    logdir=root/'logs';logdir.mkdir(exist_ok=True);t0=time.monotonic();active={};result={};queue=iter(ids);dur=[]
    def start(did):
        f=(logdir/(('control-' if control else '')+did+'.log')).open('a');cmd=[sys.executable,'-u',str(Path(__file__).resolve()),'--root',str(root),'--job',did]+(['--control'] if control else []);p=subprocess.Popen(cmd,stdout=f,stderr=subprocess.STDOUT,start_new_session=True);active[did]=(p,f,time.monotonic());print('[QUEUE START]',did,'PID',p.pid,flush=True)
    for did in list(ids)[:workers]: start(next(queue))
    last=0
    try:
        while active:
            for did,(p,f,begin) in list(active.items()):
                rc=p.poll()
                if rc is None:continue
                f.close();active.pop(did);result[did]=rc;dur.append(time.monotonic()-begin);print('[QUEUE DONE]',did,rc,f'{len(result)}/{len(ids)}',flush=True)
                if rc:print((logdir/(('control-' if control else '')+did+'.log')).read_text()[-2000:],flush=True)
                nxt=next(queue,None)
                if nxt is not None:start(nxt)
            now=time.monotonic()
            if now-last>=10:
                labels=[]
                for did,(p,f,begin) in active.items():
                    pr=root/'progress'/f'{did}.json';st=read(pr)['stage'] if pr.exists() else 'starting'
                    rss='?'
                    try:
                        import psutil
                        parent=psutil.Process(p.pid);rss=f'{sum(x.memory_info().rss for x in [parent]+parent.children(recursive=True))/2**30:.2f}GiB'
                    except Exception:pass
                    logfile=logdir/(('control-' if control else '')+did+'.log');detail=''
                    with logfile.open('rb') as g:
                        g.seek(max(0,logfile.stat().st_size-4096));tail=g.read().decode(errors='replace').splitlines()
                    for line in reversed(tail):
                        if any(x in line for x in ('[STEP]','[LINEAR CUBE]','[CALIBRATED SPECTRA]','[detector ','[shape ','[PANEL]')) and '[CMD]' not in line:detail=line[-150:];break
                    labels.append(f'{did}:{st}:{now-begin:.0f}s RSS={rss} {detail}')
                eta=f'{np.mean(dur)*(len(ids)-len(result))/min(workers,len(ids)):.0f}s' if dur else 'pending first completion';print(f'[HEARTBEAT] {len(result)}/{len(ids)} errors={sum(x!=0 for x in result.values())} elapsed={now-t0:.0f}s ETA={eta} active={" | ".join(labels)}',flush=True);last=now
            if active:time.sleep(.5)
    except BaseException:
        import signal
        for p,f,_ in active.values():
            try:os.killpg(p.pid,signal.SIGTERM)
            except ProcessLookupError:pass
            f.close()
        raise
    return result

def aggregate(root,ids):
    rows=[];cs=[];coeff=[];qc=[];pan=[]
    for did in ids:
        p=root/'scans'/did/'status.json';rows.append(read(p) if p.exists() else dict(DataID=did,bubble_status='HOLD',layer_status='HOLD',radiometric_status='HOLD',error='worker terminated before status'))
        d=root/'panels'/did
        if (d/'status.json').exists():cs.append(read(d/'status.json'))
        else:cs.append(dict(DataID=did,calibration_status='HOLD'))
        if (d/'coefficients.csv').exists():coeff.append(pd.read_csv(d/'coefficients.csv'))
    for d in (root/'panels').glob('*'):
        if (d/'control_qc.csv').exists():qc.append(pd.read_csv(d/'control_qc.csv'))
        pan.append(dict(DataID=d.name,panel_status='MEASURED' if (d/'spectra.csv').exists() else 'FAILED'))
    for name,df in [('science_status',pd.DataFrame(rows)),('calibration_status',pd.DataFrame(cs)),('panel_status',pd.DataFrame(pan)),('coefficients',pd.concat(coeff,ignore_index=True) if coeff else pd.DataFrame(columns=['DataID'])),('auto_manual_qc',pd.concat(qc,ignore_index=True) if qc else pd.DataFrame())]:
        if len(df.columns):df.to_csv(root/(name+'.csv'),index=False)
    import report;report.report(root)
    from synced_viewer import build as build_synced
    build_synced(root,ids)
    from compare_bubble_qc import build as build_bubble_comparison
    build_bubble_comparison(root)
    # Separate measured trace inspection report. Guided matches never enter the main layer table.
    from coherent_review import build
    p=cal.plan_table();items=[]
    for r in p[p.DataID.isin(ids)].itertuples(index=False):
        d=root/'scans'/r.DataID;f=d/'tilted_layer_candidates_topbottom.csv';im=d/'HDR_flags.png'
        if not (d/'complete.json').exists() or not f.is_file() or not im.is_file():
            items.append(dict(id=r.DataID,section=r.Tube_Section,status='HOLD'));continue
        rows=pd.read_csv(f).to_dict('records');g=d/'layer_guided_benchmark.csv';b=d/'layer_benchmark.json'
        items.append(dict(id=r.DataID,section=r.Tube_Section,status='OK',image=str(im),rows=rows,top=r.d0,step=(r.d1-r.d0)/(r.r1-r.r0),guided=pd.read_csv(g).to_dict('records') if g.exists() else [],benchmark=read(b) if b.exists() else None))
    build(root,items,'Native v11.2 strict linear calibrated optical arrays. Actual HDR used only for inspection.')

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True);ap.add_argument('--job');ap.add_argument('--control',action='store_true');ap.add_argument('--workers',type=int,default=4);ap.add_argument('--sections',type=int,nargs='+');ap.add_argument('--old-output-root',type=Path);ap.add_argument('--old-config',type=Path);ap.add_argument('--hsi-root',type=Path);ap.add_argument('--noise-params',type=Path);a=ap.parse_args();root=a.root.resolve()
    if a.job:one(root,a.job,a.control);return
    if a.workers<1:ap.error('workers must be positive')
    # Explicit new run only. Completed segments are independently checkpointed; restart support below.
    root.mkdir(parents=True,exist_ok=True);(root/'progress').mkdir(exist_ok=True);(root/'panels').mkdir(exist_ok=True)
    p=cal.plan_table();sc=p[p.deepest20];sc=sc[sc.Tube_Section.str.rsplit('-',n=1).str[-1].astype(int).isin(a.sections)] if a.sections else sc
    if sc.empty:raise ValueError('No requested deepest-20-m sections')
    ids=sc.DataID.tolist();scratch=int(((sc.r1-sc.r0)*(sc.c1-sc.c0)*224*4).max())*min(a.workers,len(sc));free=shutil.disk_usage(root).free
    print(f'[RESOURCE PLAN] workers={a.workers} maximum concurrent cube scratch={scratch/2**30:.2f} GiB, free={free/2**30:.2f} GiB',flush=True)
    if free<scratch*1.25:raise RuntimeError('Insufficient free space for calibrated cube scratch; reduce workers or free disk')
    ns=SimpleNamespace(old_output_root=a.old_output_root,new_output_root=root,old_config=a.old_config,operational_metadata=a.old_output_root/'_batch/metadata/operational_metadata.csv',rc3_code=HERE/'engine',rc3_python=Path(sys.executable),noise_params=a.noise_params,hsi_root=a.hsi_root,roi_audit=HERE/'data/Maine_ROI_depth_audit_snapshot.csv',selection=HERE/'data/RC3_prior_topbottom_selection.csv',sections=sc.Tube_Section.str.rsplit('-',n=1).str[-1].astype(int).tolist(),retry_failed=False)
    # Native prep rewrites only this isolated root, and validates pinned source provenance.
    sel,chosen,meta,config,manifest=native.prep(ns);cal.verify_metadata(p,pd.read_csv(meta));assert set(chosen.DataID)==set(ids)
    source={str(f.relative_to(HERE)):sha(f) for f in HERE.rglob('*') if f.is_file() and f.suffix in ('.py','.csv','.sh','.html') and '__pycache__' not in f.parts};context=dict(native_args={k:str(v) if isinstance(v,Path) else v for k,v in vars(ns).items() if k in ('new_output_root','rc3_code','rc3_python','noise_params','retry_failed')},config=str(config),ids=ids,source=source)
    cp=root/'context.json'
    if cp.exists() and read(cp)!=context:raise ValueError('Changed v11 run identity; use fresh root')
    write(cp,context);chosen.to_csv(root/'chosen.csv',index=False);request=root/'_batch/rc4/preflight_request.json';write(request,{'dataids':ids});subprocess.run([sys.executable,str(HERE/'engine/rc4_preflight.py'),'--config',str(config),'--request',str(request)],check=True)
    # One global gate for existing manual standards. All science workers run from calibration to preview independently after it.
    gatefile=root/'calibration_gate.json'
    if gatefile.exists() and read(gatefile).get('control_gate'):
        gate=read(gatefile)
        for rel,digest in gate['control_files'].items():
            if sha(root/rel)!=digest:raise ValueError('Control calibration changed')
    else:
        controls=p[p.manual_control & p.TopLight.eq(50)].DataID.tolist();cr=launch_jobs(root,controls,a.workers,True);qc=pd.concat([pd.read_csv(root/'panels'/did/'control_qc.csv') for did in controls if cr[did]==0],ignore_index=True) if any(v==0 for v in cr.values()) else pd.DataFrame(columns=['DataID','status']);good=qc[qc.status.eq('PASS')].groupby('DataID').size();bad=qc[qc.status.eq('FAIL')];ok=bool(not any(cr.values()) and bad.empty and good.get('HSIUM-2195',0)>=2 and (good>=1).sum()>=8);files={str(f.relative_to(root)):sha(f) for did in controls for f in (root/'panels'/did).glob('*') if f.is_file()};gate=dict(control_gate=ok,control_files=files,control_failures=bad.to_dict('records'),controls=cr);write(gatefile,gate)
        if not ok:aggregate(root,ids);raise RuntimeError('Calibration control gate HOLD; measured report retained, no science detection launched')
    # Explicitly archive failed prior attempts before retry, never reuse partially verified masks.
    for did in ids:
        out=root/'scans'/did
        if (out/'complete.json').exists():continue
        archive=root/'failed_attempts'/did/str(time.time_ns());moves=[out,root/'ALHIC-2501'/did,root/'shared'/did,root/'_batch/rc4/scan_states'/f'{did}.json']
        for f in moves:
            if f.exists():archive.mkdir(parents=True,exist_ok=True);dest=archive/('science' if f==out else 'native' if f.parent.name=='ALHIC-2501' else 'shared' if f.parent.name=='shared' else 'state.json');shutil.move(str(f),str(dest))
    ret=launch_jobs(root,ids,a.workers);aggregate(root,ids);write(root/'batch_completion.json',ret)
    if any(ret.values()):raise SystemExit(2)
if __name__=='__main__':main()
