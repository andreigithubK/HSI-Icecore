#!/usr/bin/env python3
"""Validate exact native command and actual ENVI crop before starting a detector."""
import argparse,json,sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pandas as pd
from run_new_core_workflow_rc3 import add_detector_options
from hsi_bubble_detector_rc3.detect_bubbles_from_hsi_cube_rc3 import parse_args,rc4_metadata_geometry
from hsi_bubble_detector_rc3.hsi_cube_io_rc3 import resolve_data_dir,find_envi_header,apply_roi

def detector_args(cfg,did):
    argv=[did,'rc4','--metadata',cfg['metadata_csv'],'--output-dir','unused','--flat-output']
    add_detector_options(argv,cfg['detector'])
    old=sys.argv
    try:
        sys.argv=['detector']+argv
        return parse_args(),argv
    finally:sys.argv=old

def main():
    p=argparse.ArgumentParser();p.add_argument('--config',type=Path,required=True);p.add_argument('--request',type=Path,required=True);a=p.parse_args()
    import spectral
    spectral.settings.envi_support_nonlowercase_params=True
    cfg=json.loads(a.config.read_text()); ids=json.loads(a.request.read_text())['dataids'];meta=pd.read_csv(cfg['metadata_csv'],low_memory=False)
    records=[]
    for i,did in enumerate(ids,1):
        print(f'[RC4 PREFLIGHT {i}/{len(ids)}] {did}: resolving metadata and native ENVI header',flush=True)
        hit=meta[meta.DataID.astype(str)==did]
        if len(hit)!=1:raise ValueError('Nonunique metadata '+did)
        row=hit.iloc[0];args,argv=detector_args(cfg,did);rr,cc,info=rc4_metadata_geometry(args,row)
        folder=resolve_data_dir(cfg['metadata_csv'],row,cfg['hsi_root']);hdr=find_envi_header(folder);img=spectral.open_image(str(hdr));mm=img.open_memmap(interleave='bip')
        r0,r1,c0,c1=[info[k] for k in ('source_row0','source_row1','source_col0','source_col1')]
        if r1>mm.shape[0] or c1>mm.shape[1]:raise ValueError(f'{did}: audited ROI outside header shape {mm.shape}')
        crop,ry,cx=apply_roi(mm,rr,cc)
        if (ry,cx,crop.shape[0],crop.shape[1])!=(r0,c0,r1-r0,c1-c0):raise ValueError(f'{did}: actual memmap crop mismatch')
        # Touch actual native corner pixels (all bands), not the full cube.
        corners=np.asarray([crop[0,0,:],crop[-1,-1,:]])
        if not np.isfinite(corners).any(axis=1).all():raise ValueError(f'{did}: unreadable native crop corners')
        records.append(dict(DataID=did,header=str(hdr),native_shape=list(mm.shape),crop_shape=list(crop.shape),roi=info,detector_arguments=argv))
        print(f"[RC4 PREFLIGHT PASS] {did} rows={rr} cols={cc} crop={crop.shape} depth={info['image_depth_top_m']:.9f}:{info['image_depth_bottom_m']:.9f} m",flush=True)
        del crop,mm,img
    out=a.request.with_name('preflight_verified.json');out.write_text(json.dumps(records,indent=2));print(f'[RC4 PREFLIGHT COMPLETE] {len(records)}/{len(ids)}; {out}',flush=True)
if __name__=='__main__':main()
