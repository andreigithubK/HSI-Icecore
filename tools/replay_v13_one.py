#!/usr/bin/env python3
"""Re-read ONE measured ENVI top+bottom scan with frozen v13 native engine.

Requires original v13 checkout + archived run + its RC3 environment. Does not
modify archived material. New run is isolated; it is NOT a full-well run.
"""
import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace
from preflight import check, sha

HERE=Path(__file__).resolve().parents[1]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('v13_code','v13_run','rc3_code','hsi_root','metadata','output'):
        p.add_argument('--'+name.replace('_','-'),type=Path,required=True)
    p.add_argument('--scan',default='HSIUM-2010')
    p.add_argument('--section',type=int,default=269)
    p.add_argument('--python',type=Path,default=Path(sys.executable),help='Python executable in RC3 venv, NOT conda')
    p.add_argument('--execute',action='store_true',help='Actually re-read ENVI and execute native RC3/v13 detector')
    a=p.parse_args()
    for k in ('v13_code','v13_run','rc3_code','hsi_root','metadata','output','python'):
        setattr(a,k,getattr(a,k).expanduser().absolute() if k == 'python' else getattr(a,k).expanduser().resolve())
    a.report=a.output.parent / (a.output.name+'_preflight.json')
    pre=check(a)
    a.report.parent.mkdir(parents=True,exist_ok=True)
    a.report.write_text(json.dumps(pre,indent=2)+'\n')
    if pre['status']!='PASS':
        print(json.dumps(pre,indent=2));return 2
    if not a.execute:
        print('PASS preflight; no measured processing executed. Use --execute to run exactly one scan.');return 0
    if not a.python.is_file():raise RuntimeError(f'No Python executable: {a.python}')
    os.environ.update({'HSI_ROOT':str(a.hsi_root),'METADATA_FILE':str(a.metadata),'OMP_NUM_THREADS':'1',
                       'OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1','NUMEXPR_NUM_THREADS':'1','MPLBACKEND':'Agg'})
    sys.path.insert(0,str(HERE/'upstream/v15_blue_nir'))
    import saturation_pilot as pilot
    import pandas as pd
    import numpy as np
    ctx=pilot.read(a.v13_run/'context.json')
    # The original loader requires the original absolute engine location.
    # Permit a relocated copy only after verifying every recorded source hash.
    source=ctx['source']
    required=('parallel.py','calibrate.py','render_gamma_pilot.py',
              'engine/hsi_bubble_detector_rc3/hsi_bubble_detector_core_rc3.py','bubble_area.py')
    if not all(name in source for name in required):
        raise RuntimeError('Incomplete frozen source inventory')
    for name, expected in source.items():
        path=a.v13_code/name
        if not path.is_file() or sha(path)!=expected:
            raise RuntimeError('Frozen v13 source changed: '+name)
    sys.path.insert(0,str(a.v13_code))
    sys.path.insert(0,str(a.v13_code/'engine/hsi_bubble_detector_rc3'))
    import parallel as engine
    if Path(engine.__file__).resolve()!=a.v13_code/'parallel.py':
        raise RuntimeError('Unexpected v13 engine module')
    archived_noise=Path(ctx['native_args']['noise_params'])
    bundled_noise=a.v13_code/'engine/defaults/session_noise_params_rc3_REFERENCE_ONLY_DEFAULT.json'
    if not archived_noise.is_file():
        raise RuntimeError('Original noise parameter file unavailable: verify and restore it before replay')
    noise=archived_noise
    if bundled_noise.is_file() and sha(bundled_noise)==sha(archived_noise):
        noise=bundled_noise
    elif a.rc3_code==a.v13_code/'engine':
        raise RuntimeError('Bundled noise parameters differ from original; refusing independent replay')
    original=pilot.read(Path(ctx['config']))
    saved_meta=Path(original['metadata_csv'])
    if saved_meta.is_file() and saved_meta.resolve()!=a.metadata:
        raise RuntimeError('The frozen v13 metadata path differs: use the archived file path or validate relocation explicitly')
    # The plan and chosen geometry come from frozen v13, never inferred from image content.
    plan=engine.cal.plan_table()
    selected=plan.loc[plan.DataID.eq(a.scan)]
    if len(selected)!=1:raise RuntimeError('Expected exactly one measured top+bottom scan in v13 plan: '+a.scan)
    row=next(selected.itertuples(index=False))
    chosen=pd.read_csv(a.v13_run/'chosen.csv').set_index('DataID',drop=False)
    if a.scan not in chosen.index:raise RuntimeError('Not in frozen v13 chosen.csv')
    geometry=engine.Geometry.from_audit(chosen.loc[a.scan]); roi=engine.cal.roi(row)
    if (roi[1]-roi[0],roi[3]-roi[2])!=(geometry.roi_height,geometry.roi_width):
        raise RuntimeError('Frozen geometry and native ROI disagree')
    src_dir=Path(row.hsi_scan_dir).resolve()
    if a.hsi_root not in src_dir.parents and src_dir!=a.hsi_root:
        raise RuntimeError(f'Measured scan path outside --hsi-root: {src_dir}')
    if not src_dir.is_dir():raise FileNotFoundError(src_dir)
    coef=pd.read_csv(a.v13_run/'panels'/a.scan/'coefficients.csv')
    base,_=engine.standards()
    # Output path is new and checked to be disjoint from all inputs.
    a.output.mkdir(parents=False,exist_ok=False)
    panel=a.output/'panels'/a.scan;panel.mkdir(parents=True)
    shutil.copy2(a.v13_run/'panels'/a.scan/'coefficients.csv',panel/'coefficients.csv')
    engine.prepare_cube(row,base,coef,a.output) # reads actual ENVI pixels; writes isolated calibrated cube
    native_cfg=engine.native.rebase_config(original,a.v13_run,a.output)
    native_cfg['metadata_csv']=str(a.metadata)
    native_cfg['hsi_root']=str(a.hsi_root)
    native_cfg['python']=str(a.python)
    if Path(native_cfg['output_root']).resolve()!=a.output/'ALHIC-2501':
        raise RuntimeError('Native config output escapes isolated directory')
    cfg=a.output/'geometry_config.json';engine.write(cfg,native_cfg)
    env=engine.native.native_roi_environment(os.environ.copy(),geometry)
    env['RC4_V11_SHARED']=str(a.output/'shared'/a.scan)
    # Original v13 native engine and frozen detector/shape/profile settings.
    cmd=[str(a.python),str(a.v13_code/'engine/run_new_core_workflow_rc3.py'),
         '--config',str(cfg),'--dataid',a.scan,'--noise-params-json',str(noise),
         '--allow-manual-detector-window','--skip-overview','--skip-preview']
    audit={'scan':a.scan,'section':a.section,'depth_top_m':float(geometry.d0),'depth_bottom_m':float(geometry.d1),
           'roi_shape':[geometry.roi_height,geometry.roi_width], 'native_command':cmd,
           'measured_hsi_scan_dir':str(src_dir),'archived_v13_run':str(a.v13_run),
           'noise_sha256':sha(noise),'verified_v13_source_files':len(source)}
    (a.output/'reproduction_inputs.json').write_text(json.dumps(audit,indent=2)+'\n')
    log=a.output/'native_one_scan.log'
    with log.open('w') as f:
        proc=subprocess.run(cmd,env=env,cwd=a.v13_code,stdout=f,stderr=subprocess.STDOUT)
    if proc.returncode:raise RuntimeError('Native pipeline failed: '+str(log))
    engine.native.inspect_outputs(a.output,a.scan,geometry,require_marker=False)
    physics=a.output/'ALHIC-2501'/a.scan/'physics'/'bubble_physics_profiles_rc3.csv'
    orig=a.v13_run/'ALHIC-2501'/a.scan/'physics'/'bubble_physics_profiles_rc3.csv'
    if not orig.is_file():raise RuntimeError('Archived native physics table missing: '+str(orig))
    compare_cmd=[sys.executable,str(HERE/'tools/compare_csv.py'),'--archived',str(orig),'--replayed',str(physics),
                 '--scan',a.scan,'--key','depth_center_m','--report',str(a.output/'native_regression.json')]
    check_compare=subprocess.run(compare_cmd,capture_output=True,text=True)
    print(check_compare.stdout)
    if check_compare.returncode:
        print(check_compare.stderr,file=sys.stderr)
        return 2
    print('PASS measured one-scan replay and archived numeric regression:',a.scan)
    return 0
if __name__=='__main__':raise SystemExit(main())
