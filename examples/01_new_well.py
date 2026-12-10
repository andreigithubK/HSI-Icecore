#!/usr/bin/env python3
"""Review new well metadata and, optionally, measured ENVI header/ROI."""
import argparse,json,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--well-id',required=True);p.add_argument('--metadata',type=Path,required=True);p.add_argument('--hsi-root',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--scan');p.add_argument('--roi-mode',choices=['metadata','auto','auto_fallback'],default='auto_fallback');p.add_argument('--measured',action='store_true');p.add_argument('--pixel-size-um',type=float,default=100)
    a=p.parse_args();out=a.output.resolve();meta=a.metadata.resolve();hsi=a.hsi_root.resolve();conf=out.with_name(out.name+'_well.json')
    if not meta.is_file() or (a.measured and not hsi.is_dir()):p.error('Missing input')
    if out.exists() or conf.exists() or any(out==x or out in x.parents or x in out.parents or conf==x or x in conf.parents for x in (meta,hsi)):p.error('Choose fresh output/config disjoint from inputs')
    cfg=json.loads((ROOT/'configs/well.example.json').read_text());cfg.update(well_id=a.well_id,metadata=str(meta),hsi_root=str(hsi),output_root=str(out),roi_mode=a.roi_mode,pixel_size_um=a.pixel_size_um)
    conf.parent.mkdir(parents=True,exist_ok=True)
    with conf.open('x') as fh:json.dump(cfg,fh,indent=2)
    cmd=[sys.executable,str(ROOT/'tools/plan_well.py'),'--config',str(conf)]
    if not a.measured:cmd.append('--metadata-only')
    if a.scan:cmd.extend(['--scan',a.scan])
    subprocess.run(cmd,check=True);print('Configuration:',conf)
if __name__=='__main__':main()
