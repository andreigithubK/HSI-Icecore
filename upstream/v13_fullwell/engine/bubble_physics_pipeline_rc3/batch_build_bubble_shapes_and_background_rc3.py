#!/usr/bin/env python
"""
run_shape_background_rc2_depthmap.py

Depth-map-aware batch wrapper for build_bubble_shapes_and_background_rc3.py.

It discovers detector image/bubble CSV products per DataID, looks up canonical image-depth
mapping, and passes mapping fields to the v10g per-scan script so each background_summary.csv
carries image_depth_top_m/image_depth_bottom_m.
"""
from __future__ import annotations

import argparse
import subprocess
import sys
import re
from pathlib import Path
import numpy as np
import pandas as pd


def norm(x): return re.sub(r"[^a-z0-9]+","",str(x).strip().lower())
def fuzzy_col(cols,cands):
    cols=list(cols); nmap={norm(c):c for c in cols}
    for c in cands:
        if c in cols: return c
        if norm(c) in nmap: return nmap[norm(c)]
    keys=[norm(c) for c in cands]
    for c in cols:
        nc=norm(c)
        if any(k and (k in nc or nc in k) for k in keys): return c
    return None

def list_files(root):
    return [p for p in Path(root).rglob('*') if p.is_file()]

def score_image(p,data_id):
    s=str(p).lower(); did=str(data_id).lower()
    if did not in s or p.suffix.lower() not in {'.png','.jpg','.jpeg','.tif','.tiff','.webp'}: return -1e9
    score=0
    for k in ['source','raw_rgb_cropped','bottom_v0','display','rgb','gray']:
        if k in s: score+=20
    for bad in ['mask','outline','overlay','background','residual','weight','compare','plot','hist','summary']:
        if bad in s: score-=50
    return score-len(p.parts)*0.01

def score_bubbles(p,data_id):
    """Score detector-center CSVs by filename, never by parent-directory names.

    The processed directory itself is named ``bubbles``.  Scoring the full path
    therefore gave every CSV the same positive ``bubble`` match and allowed a
    timing-profile CSV to tie with the real detector table.  Prefer the
    canonical ``*_bubbles.csv`` product and explicitly reject non-center CSVs.
    """
    name=p.name.lower(); did=str(data_id).lower()
    if did not in name or p.suffix.lower()!='.csv': return -1e9
    if name == f'{did}_bubbles.csv': return 1000.0
    if name.endswith('_bubbles.csv'): return 900.0
    for bad in ['timing_profile','depth_summary','shape','status','summary',
                'background','window','family','layer','log']:
        if bad in name: return -1e9
    score=0.0
    for k in ['bubble','spot','detect','candidate','centers','detections']:
        if k in name: score+=20.0
    return score-len(p.parts)*0.01

def choose(files,data_id,kind):
    func=score_image if kind=='image' else score_bubbles
    scored=[(func(p,data_id),p) for p in files]
    scored=[x for x in scored if x[0]>-1e8]
    return max(scored,key=lambda x:x[0])[1] if scored else None

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--scan-list',required=True)
    ap.add_argument('--processed-root',required=True)
    ap.add_argument('--out-root',required=True)
    ap.add_argument('--metadata',default='')
    ap.add_argument('--depth-map-csv',required=True)
    ap.add_argument('--script',default='build_bubble_shapes_and_background_rc3.py')
    ap.add_argument('--coord-mode',default='auto',choices=['auto','image','full'])
    ap.add_argument('--limit',type=int,default=0)
    ap.add_argument('--dry-run',action='store_true')
    ap.add_argument('--python',default=sys.executable)
    ap.add_argument('--default-background-method',default='telea',choices=['telea'],
                    help='RC3 fast/default path: only Telea hole inpaint plus smooth background are built.')
    ap.add_argument('--shape-progress-every',type=int,default=5000,
                    help='Forwarded to build_bubble_shapes_and_background_rc3.py; prints per-bubble progress every N bubbles. Use 0 to disable.')
    ap.add_argument('--flat-output', action='store_true',
                    help='Write this DataID directly into --out-root instead of creating another DataID subdirectory.')
    ap.add_argument('--prefix', default='', help='Output filename prefix in flat mode; default DataID.')
    ap.add_argument('--log-csv', default='', help='Optional explicit path for the batch status CSV.')
    args=ap.parse_args()
    scan=pd.read_csv(args.scan_list)
    dc=fuzzy_col(scan.columns,['DataID','data_id','id'])
    if dc is None: raise SystemExit(f'Could not find DataID in scan-list columns {list(scan.columns)}')
    ids=list(scan[dc].astype(str).unique())
    if args.limit: ids=ids[:args.limit]
    depth=pd.read_csv(args.depth_map_csv)
    ddc=fuzzy_col(depth.columns,['DataID','data_id','id'])
    if ddc and ddc!='DataID': depth=depth.rename(columns={ddc:'DataID'})
    depth['DataID']=depth['DataID'].astype(str)
    files=list_files(args.processed_root)
    script=Path(args.script)
    if not script.exists():
        # try relative to cwd
        script=Path.cwd()/args.script
    out_rows=[]
    for data_id in ids:
        img=choose(files,data_id,'image')
        bub=choose(files,data_id,'bubbles')
        status='ok'
        if img is None or bub is None:
            status='missing_image_or_bubbles'
            print(f'[WARN] {data_id}: image={img} bubbles={bub}')
            out_rows.append(dict(DataID=data_id,status=status,image=img,bubbles=bub))
            continue
        outdir=Path(args.out_root) if args.flat_output else Path(args.out_root)/str(data_id)
        prefix=(str(args.prefix).strip() or str(data_id)) if args.flat_output else f'{data_id}_bottom_v0'
        cmd=[args.python,str(script),'--image',str(img),'--bubbles',str(bub),'--outdir',str(outdir),'--prefix',prefix,'--coord-mode',args.coord_mode,
             '--default-background-method',args.default_background_method,
             '--shape-progress-every',str(int(args.shape_progress_every))]
        if args.metadata:
            cmd += ['--metadata', args.metadata, '--data-id', data_id]
        hit=depth[depth['DataID']==data_id]
        if len(hit):
            r=hit.iloc[0]
            def add_opt(flag,col):
                v=pd.to_numeric(r.get(col,np.nan),errors='coerce')
                if np.isfinite(v): cmd.extend([flag,str(float(v))])
            add_opt('--image-depth-top-m','image_depth_top_m')
            add_opt('--image-depth-bottom-m','image_depth_bottom_m')
            add_opt('--source-row0','source_row0')
            add_opt('--source-row1','source_row1')
            add_opt('--source-col0','source_col0')
            add_opt('--source-col1','source_col1')
            mapping_source = str(r.get('mapping_source', 'depth_map'))
            # Do not pass --roi-from-metadata for detector outputs from this RC3
            # workflow: row_px/col_px are already in processed-image coordinates.
            # PxDimensions are still used upstream by the detector/depth map when
            # present, but the shape image itself should use image coordinates.
            cmd += ['--depth-mapping-source', mapping_source]
        print(' '.join(cmd))
        if not args.dry_run:
            subprocess.run(cmd,check=True)
        out_rows.append(dict(DataID=data_id,status=status,image=str(img),bubbles=str(bub),outdir=str(outdir)))
    log=pd.DataFrame(out_rows)
    Path(args.out_root).mkdir(parents=True,exist_ok=True)
    log_path = Path(args.log_csv) if str(args.log_csv).strip() else Path(args.out_root)/'run_shape_background_rc2_depthmap_log.csv'
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log.to_csv(log_path,index=False)
    print(f'wrote {log_path}')
if __name__=='__main__': main()
