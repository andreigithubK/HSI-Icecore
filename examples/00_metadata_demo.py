#!/usr/bin/env python3
"""Synthetic metadata geometry example; not a measured HSI experiment."""
import argparse,csv,json,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    out=a.output.resolve();out.mkdir(parents=True,exist_ok=False)
    inputs=out/'inputs';inputs.mkdir();meta=inputs/'metadata.csv'
    row=dict(DataID='DEMO-01',CoreID='DEMO',CoreDir='DEMO',Tube_Section='DEMO-1',DirName='scan1',TopLight=50,BottomLight=100,Exposure=2,FrameRate=30,PxDimensions='20,80,10,30',TopDepth=10,BottomDepth=11,Ytop_X='0,12',Ybottom_X='100,12')
    with meta.open('w',newline='') as fh:
        w=csv.DictWriter(fh,fieldnames=list(row));w.writeheader();w.writerow(row)
    cfg=dict(well_id='DEMO',metadata=str(meta),hsi_root=str(inputs/'scans'),output_root=str(out/'plan'),roi_mode='metadata')
    conf=out/'well.json';conf.write_text(json.dumps(cfg,indent=2))
    subprocess.run([sys.executable,str(ROOT/'tools/plan_well.py'),'--config',str(conf),'--metadata-only'],check=True)
    with (out/'plan/acquisition_plan.csv').open() as fh:rows=list(csv.DictReader(fh))
    assert len(rows)==1 and rows[0]['status']=='METADATA_PASS'
    assert abs(float(rows[0]['d0'])-10.2)<1e-8 and abs(float(rows[0]['d1'])-10.8)<1e-8
    print('PASS synthetic metadata geometry only; no HSI or bubble measurements')
if __name__=='__main__':main()
