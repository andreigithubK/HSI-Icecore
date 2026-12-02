#!/usr/bin/env python3
"""Re-run the existing, validated RC3 native detector/shape/physics engine
from scratch on a corrected-depth/ROI metadata snapshot, top+bottom only.

A private pinned engine is supplied in this RC4 release. The installed RC3 virtual environment is reused. This orchestrator deliberately
DOES NOT copy any RC3 bubble masks, shapes, physics, or profiles. Output isolation
is mandatory, and previous successful RC4 runs are resumed by fingerprint only.
"""
from __future__ import annotations
import argparse, csv, hashlib, json, os, re, shutil, subprocess, sys, threading, time, traceback
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import pandas as pd
from rc4_full_run import select, prepare_metadata
from rc4_geometry import Geometry

BASE=Path(__file__).resolve().parent.parent

def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for chunk in iter(lambda:f.read(1048576),b''):h.update(chunk)
    return h.hexdigest()

def writejson(p,obj):
    p.parent.mkdir(parents=True,exist_ok=True)
    q=p.with_suffix(p.suffix+'.tmp');q.write_text(json.dumps(obj,indent=2,default=str));q.replace(p)

def rebase_config(obj,old_root,new_root,counts=None):
    """Replace *only* references under an explicitly declared old output root."""
    if counts is None:counts=[0]
    if isinstance(obj,str):
        o=str(Path(old_root).resolve()).rstrip('/');n=str(Path(new_root).resolve()).rstrip('/')
        # embedded paths e.g. absolute paths in command fields supported, anchored.
        pattern=r'(?<![A-Za-z0-9_])'+re.escape(o)+r'(?=/|$|[\s,;\"\'])'
        value,changed=re.subn(pattern,lambda _:n,obj)
        counts[0]+=changed
        return value
    if isinstance(obj,list):return [rebase_config(x,old_root,new_root,counts) for x in obj]
    if isinstance(obj,dict):return {k:rebase_config(v,old_root,new_root,counts) for k,v in obj.items()}
    return obj

def safe_new_output(old_root,new_root):
    old_root=old_root.resolve();new_root=new_root.resolve()
    if new_root==old_root:raise ValueError('Refusing to overwrite the old RC3 output root')
    if old_root in new_root.parents and new_root.parts[len(old_root.parts)]!='_rc4_runs':
        raise ValueError('New output beneath existing RC3 root is allowed ONLY in _rc4_runs')
    if new_root in old_root.parents:raise ValueError('New root cannot contain old root')

def make_plan(oper,audit,prior):
    sel=select(audit,prior,oper)
    sel['rc4_geometry_status']=sel['Geometry snapshot'].astype(str)
    sel['rc4_selected']=True
    sel['rc4_illumination']='top_plus_bottom'
    return sel

def prep(args):
    old_root=args.old_output_root.resolve();new_root=args.new_output_root.resolve()
    safe_new_output(old_root,new_root)
    if not args.old_config.is_file():raise FileNotFoundError(args.old_config)
    if not args.operational_metadata.is_file():raise FileNotFoundError(args.operational_metadata)
    if not args.rc3_code.joinpath('run_new_core_workflow_rc3.py').is_file():
        raise FileNotFoundError('Existing validated RC3 engine not found in '+str(args.rc3_code))
    audit=pd.read_csv(args.roi_audit);prior=pd.read_csv(args.selection)
    oper=pd.read_csv(args.operational_metadata,low_memory=False)
    sel=make_plan(oper,audit,prior)
    chosen=sel[sel['Geometry snapshot'].eq('GEOMETRY_PASS')].copy()
    if args.sections:
        section_nums=chosen.Tube_Section.astype(str).str.extract(r'-(\d+)(?:\D.*)?$')[0]
        chosen=chosen[section_nums.astype(float).isin(args.sections)].copy()
    # Rebase the existing RC3 configuration, not manually reimplement its algorithm.
    try:raw=json.loads(args.old_config.read_text())
    except Exception as e:raise ValueError('Original RC3 workflow_config.json could not be read') from e
    counts=[0];fresh=rebase_config(raw,old_root,new_root,counts)
    if counts[0]==0:raise ValueError('No RC3 OUTPUT_ROOT references changed in config. Inspect config paths; refusing unsafe run.')
    if str(old_root) in json.dumps(fresh).replace(str(new_root),'<RC4_ROOT>'):
        raise ValueError('Unreplaced old output path remains in config')
    # Require fresh root. Never create links to existing products.
    meta_dest=new_root/'_batch/metadata/operational_metadata.csv'
    meta_dest.parent.mkdir(parents=True,exist_ok=True)
    prepare_metadata(oper,sel,meta_dest)
    config_dest=new_root/'_batch/by_core/ALHIC-2501/workflow_config.json'
    fresh['metadata_csv']=str(meta_dest)
    fresh['output_root']=str(new_root/'ALHIC-2501')
    fresh['hsi_root']=str(args.hsi_root)
    fresh['python']=str(args.rc3_python)
    det=fresh.setdefault('detector',{})
    for key in ('roi_rows','roi_cols','reference_data_id'):
        det.pop(key,None)
    det.update(core_aoi_mode='metadata',verbose=True,no_qa=False,no_core_aoi_qa=False,
               allow_core_aoi_full_frame_fallback=False,reference_select='current')
    det.update(ignore_left_px=40,ignore_right_px=40,no_core_mask_auto=True)
    fresh.setdefault('profile',{}).update(window_m=0.01,step_m=0.005)
    fresh.setdefault('shape',{})['coord_mode']='image'
    fresh['allow_bottom_aligned_fallback']=False
    writejson(config_dest,fresh)
    plan_dest=new_root/'_batch/rc4/topbottom_selection.csv';plan_dest.parent.mkdir(parents=True,exist_ok=True)
    sel.to_csv(plan_dest,index=False)
    prior_hash={'original_operational_csv':sha(args.operational_metadata),'maine_audit':sha(args.roi_audit),
                'previous_selection':sha(args.selection),'original_config':sha(args.old_config),'noise_params':sha(args.noise_params),
                'rc4_runner':sha(Path(__file__)),'rc4_full_runner':sha(Path(__file__).with_name('rc4_full_run.py')),
                'new_operational_csv':sha(meta_dest),'new_config':sha(config_dest),
                'engine_tree':{str(p.relative_to(args.rc3_code)):sha(p) for p in sorted(args.rc3_code.rglob('*.py'))}}
    manifest={'release':'RC4_FULLWELL_V13_MASK_OFF','old_output_root_read_only':str(old_root),
              'new_output_root':str(new_root),'source_code_dir':str(args.rc3_code),'config_replacements':counts[0],
              'input_hashes':prior_hash,'selected_scans':len(sel),'geometry_pass_selected':len(sel[sel['Geometry snapshot']=='GEOMETRY_PASS']),
              'geometry_block_selected':len(sel[sel['Geometry snapshot']!='GEOMETRY_PASS']),
              'included_in_request':len(chosen),'lighting':'top_plus_bottom ONLY','reuse_old_rc3_masks':False,
              'regenerate_detector':True,'regenerate_shape_and_physics':True,'metadata_source':'Maine corrected ROI/depth audit snapshot',
              'pixel_convention':'zero-based half-open working assumption; must verify against native boundaries',
              'native_crop_policy':'comma-separated PxDimensions, config detector.core_aoi_mode=metadata, physical marker depth',
              'acceptance':'detector summary ROI source, numeric bounds, crop origin and two native mask sizes must match audited geometry'}
    path=new_root/'_batch/rc4/reprocessing_manifest.json'
    if path.is_file():
        previous=json.loads(path.read_text())
        if previous.get('input_hashes')!=prior_hash or previous.get('new_output_root')!=str(new_root):
            raise ValueError('Existing RC4 run has different input/code hash; choose a NEW --new-output-root')
    else:writejson(path,manifest)
    print('[RC4 PLAN]',json.dumps({k:manifest[k] for k in ['selected_scans','geometry_pass_selected','geometry_block_selected','included_in_request','lighting','config_replacements']},indent=2),flush=True)
    return sel,chosen,meta_dest,config_dest,manifest

def native_roi_environment(base_env, geometry):
    """Remove conflicting environment overrides; limit numerical-library threads.

    The pinned engine receives ROI exclusively through JSON and metadata, not environment variables.
    """
    env=dict(base_env)
    for key in ('CORE_AOI_MODE','RC3_ROI_ROWS','RC3_ROI_COLS'):
        env.pop(key,None)
    env.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
               MKL_NUM_THREADS='1', NUMEXPR_NUM_THREADS='1')
    return env


def inspect_outputs(root,did,geometry,require_marker=True):
    sample=root/'ALHIC-2501'/did
    required=[sample/'physics/strict_depth_map_rc3.csv',
              sample/'physics/bubble_object_table_rc3.csv',sample/'physics/bubble_physics_profiles_rc3.csv']
    marker=sample/'logs/.rc3_done'
    absent=[str(x) for x in required if not x.is_file()]
    if require_marker and not marker.is_file():absent.insert(0,str(marker))
    bubbles=list((sample/'shape').glob('*_bubble_mask_dilated.png'))
    valid=list((sample/'bubbles').glob('*_valid_mask.png'))
    centers=list((sample/'bubbles').glob('*_center_support.png'))
    undilated=list((sample/'shape').glob('*_bubble_mask.png'))
    if len(centers)!=1 or len(undilated)!=1: absent.append('Missing exact center support or undilated shape mask')
    if len(bubbles)!=1 or len(valid)!=1:
        absent.append(f'expected one shape and valid mask, got {len(bubbles)}, {len(valid)}')
    if absent:raise RuntimeError('Missing fresh RC3 native products: '+' | '.join(absent))
    from PIL import Image
    expected=(geometry.roi_height,geometry.roi_width)
    for f in bubbles+valid+centers+undilated:
        with Image.open(f) as im:
            if im.size!=(expected[1],expected[0]):
                raise RuntimeError(f'Stale/unregistered native mask: {f} got {im.size} wanted {(expected[1],expected[0])}')
    # The detector's own native ROI metadata is authoritative evidence of
    # which ROI path it executed, beyond just matching the PNG dimensions.
    summary=list((sample/'bubbles').glob('*_summary.json'))
    if len(summary)!=1:
        raise RuntimeError(f'Expected exactly one fresh detector summary, got {len(summary)} in {sample / "bubbles"}')
    info=json.loads(summary[0].read_text()).get('roi_info',{})
    mode=info.get('roi_source')
    if mode not in {'manual','metadata_pxdimensions'}:
        raise RuntimeError(f'Native ROI source invalid for RC4: {mode!r} (must be manual or metadata_pxdimensions)')
    want_rows=f'{geometry.rt}:{geometry.rb}';want_cols=f'{geometry.xl}:{geometry.xr}'
    if str(info.get('roi_rows'))!=want_rows or str(info.get('roi_cols'))!=want_cols:
        raise RuntimeError(f'Native ROI coordinates mismatch for {did}: '
                           f'got rows={info.get("roi_rows")} cols={info.get("roi_cols")}, '
                           f'expected {want_rows} / {want_cols}')
    depth=pd.read_csv(required[0])
    if len(depth)!=1 or str(depth.iloc[0]['DataID'])!=did or depth.iloc[0]['mapping_status']!='ok':
        raise RuntimeError('RC4 invalid strict depth row')
    a,b=geometry.roi_depth_bounds()
    for key,val in [('image_depth_top_m',a),('image_depth_bottom_m',b),('source_row0',geometry.rt),('source_row1',geometry.rb),('source_col0',geometry.xl),('source_col1',geometry.xr),('image_height_px',geometry.roi_height),('image_width_px',geometry.roi_width)]:
        if not __import__('math').isclose(float(depth.iloc[0][key]),val,rel_tol=0,abs_tol=1e-8):raise RuntimeError(f'RC4 depth-map mismatch {did} {key}')
    if int(info.get('crop_row0',-1))!=geometry.rt or int(info.get('crop_col0',-1))!=geometry.xl:
        raise RuntimeError(f'Native ROI crop origin mismatch for {did}: '
                           f'got {info.get("crop_row0")},{info.get("crop_col0")}; expected {geometry.rt},{geometry.xl}')
    return {p.name:sha(p) for p in ([marker] if require_marker else [])+required+[bubbles[0],valid[0],summary[0],centers[0],undilated[0]]}

def run_one(args,row,manifest,config):
    did=str(row.DataID);geom=Geometry.from_audit(row)
    root=args.new_output_root;sample=root/'ALHIC-2501'/did
    state=root/'_batch/rc4/scan_states'/f'{did}.json'
    current={'input_hashes':manifest['input_hashes'],'dataid':did,'geometry':list(geom.roi_tuple()),
             'roi_mode':'metadata_PxDimensions','calibrated_contract_sha256':sha(root/'shared'/did/'contract.json'),
             'depths':[geom.d0,geom.d1],'scale_m_px':geom.scale_m_px}
    if state.is_file():
        cached=json.loads(state.read_text())
        if cached.get('fingerprint')!=current:
            raise RuntimeError('Changed RC4 fingerprint for '+did+'; must start new output tree')
        if cached.get('status')=='completed':
            hashes=inspect_outputs(root,did,geom)
            if hashes!=cached.get('products_sha256'):raise RuntimeError('RC4 product hash mismatch '+did)
            print('[RC4 RESUME]'+did+' fresh native products verified',flush=True)
            return True
        # never silently force an incomplete output, because earlier phases can be stale
        if sample.exists():
            if not args.retry_failed:
                raise RuntimeError('Incomplete native RC4 output: '+str(sample)+'; rerun with --retry-failed to archive and retry')
            archive=root/'_batch/rc4/failed_attempts'/did/(time.strftime('%Y%m%dT%H%M%S')+'_'+str(os.getpid()))
            archive.parent.mkdir(parents=True,exist_ok=True);shutil.move(str(sample),str(archive))
    elif sample.exists():
        raise RuntimeError('Untracked output exists, refusing reuse: '+str(sample))
    state.parent.mkdir(parents=True,exist_ok=True)
    cmd=[str(args.rc3_python),str(args.rc3_code/'run_new_core_workflow_rc3.py'),
         '--config',str(config),'--dataid',did,'--noise-params-json',str(args.noise_params),
         '--allow-manual-detector-window']
    native_env=native_roi_environment(os.environ,geom)
    run={'DataID':did,'fingerprint':current,'status':'running','command':cmd,
         'expected_roi_rows':f'{geom.rt}:{geom.rb}','expected_roi_cols':f'{geom.xl}:{geom.xr}',
         'core_aoi_mode':'metadata',
         'started_utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())}
    writejson(state,run);logs=root/'_batch/rc4/scan_logs';logs.mkdir(parents=True,exist_ok=True)
    t0=time.monotonic()
    try:
        # Redirect child stdout to disk: no deadlock from subprocess.PIPE; heartbeat is main thread.
        native_env['PYTHONUNBUFFERED']='1'
        native_env['RC4_V11_SHARED']=str(root/'shared'/did)
        with (logs/f'{did}.log').open('w') as f:
            with subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,bufsize=1,env=native_env) as proc:
                for line in proc.stdout:
                    f.write(line);f.flush()
                    if any(t in line for t in ('[STEP]','[CMD]','[main ','[detector ','[shape ','[RC4 ','[TIMER]','spots','Traceback','Error:','WARNING:')):
                        print(f'[{did}] {line.rstrip()}',flush=True)
                rc=proc.wait()
        if rc:raise RuntimeError('Native engine exit '+str(rc)+'; inspect '+str(logs/f'{did}.log'))
        # Verify all native products BEFORE writing a wrapper completion stamp.
        run['products_sha256']=inspect_outputs(root,did,geom,require_marker=False)
        marker=sample/'logs/.rc3_done'
        if not marker.is_file():
            marker.parent.mkdir(parents=True,exist_ok=True)
            stamp=marker.with_name('.rc3_done.rc4.tmp')
            stamp.write_text('RC4 native wrapper: underlying RC3 engine exit 0; exact ROI/masks/physics validated\n')
            stamp.replace(marker)
        run['products_sha256'][marker.name]=sha(marker)
        run['status']='completed';return True
    except Exception as exc:
        run.update(status='failed',error=repr(exc),traceback=traceback.format_exc()[-3000:]);print('[RC4 FAIL]',did,exc,flush=True)
        return False
    finally:
        run['elapsed_seconds']=round(time.monotonic()-t0,1);writejson(state,run)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--rc3-code',type=Path,required=True)
    p.add_argument('--rc3-python',type=Path,required=True)
    p.add_argument('--old-config',type=Path,required=True)
    p.add_argument('--old-output-root',type=Path,required=True)
    p.add_argument('--new-output-root',type=Path,required=True)
    p.add_argument('--operational-metadata',type=Path,required=True)
    p.add_argument('--hsi-root',type=Path,required=True)
    p.add_argument('--noise-params',type=Path,required=True)
    p.add_argument('--roi-audit',type=Path,default=BASE/'data/Maine_ROI_depth_audit_snapshot.csv')
    p.add_argument('--selection',type=Path,default=BASE/'data/RC3_prior_topbottom_selection.csv')
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--sections',nargs='*',type=int)
    p.add_argument('--plan-only',action='store_true')
    p.add_argument('--preflight-only',action='store_true')
    p.add_argument('--retry-failed',action='store_true')
    args=p.parse_args()
    if args.workers<1: p.error('workers must be >= 1')
    if not args.noise_params.is_file():p.error('missing existing RC3 noise parameters '+str(args.noise_params))
    if not args.rc3_python.is_file():p.error('missing existing RC3 Python '+str(args.rc3_python))
    sel,chosen,meta,config,manifest=prep(args)
    if args.plan_only:
        print('[RC4 PREPARED] metadata:',meta,'config:',config,flush=True);return
    # Preflight is a separate child using the pinned RC3 interpreter and source.
    if chosen.empty:raise RuntimeError('No selected geometry-passing scans')
    manifest_path=args.new_output_root/'_batch/rc4/preflight_request.json'
    writejson(manifest_path,{'dataids':chosen.DataID.astype(str).tolist()})
    subprocess.run([str(args.rc3_python),str(args.rc3_code/'rc4_preflight.py'),'--config',str(config),'--request',str(manifest_path)],check=True)
    if args.preflight_only:return
    t0=time.monotonic();done=fail=0;durations=[];stop=threading.Event();lock=threading.Lock()
    def heartbeat():
        while not stop.wait(10):
            with lock:
                eta=f'{sum(durations)/len(durations)*max(0,len(chosen)-done)/max(1,args.workers)/60:.1f} min' if durations else 'pending first completion'
                print(f'[RC4 NATIVE HEARTBEAT] finished={done}/{len(chosen)} failed={fail} elapsed={(time.monotonic()-t0)/60:.1f}min ETA={eta}',flush=True)
    thr=threading.Thread(target=heartbeat,daemon=True);thr.start()
    try:
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            jobs={pool.submit(run_one,args,r,manifest,config):str(r.DataID) for _,r in chosen.iterrows()}
            for future in as_completed(jobs):
                elapsed=time.monotonic()-t0
                try:ok=future.result()
                except Exception as e:ok=False;print('[RC4 BLOCKED]',jobs[future],e,flush=True)
                with lock:
                    done+=1;fail+=int(not ok);durations.append(elapsed/max(done,1))
                    print(f'[RC4 NATIVE] {done}/{len(chosen)} {jobs[future]} {"OK" if ok else "FAILED"}',flush=True)
    finally:
        stop.set();thr.join()
    writejson(args.new_output_root/'_batch/rc4/native_completion.json',{'completed_this_request':done-fail,
      'failed':fail,'requested':len(chosen),'completed_utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),
      'no_old_rc3_masks_reused':True})
    if fail:raise SystemExit(2)

if __name__=='__main__':main()
