#!/usr/bin/env python3
"""Parallel, read-only reanalysis of verified v11 linear optical inputs, with independent artifacts."""
import argparse,concurrent.futures as cf,hashlib,json,time,traceback,os
from pathlib import Path
import numpy as np,pandas as pd
from PIL import Image
from joint_layers import search_layers as search_coherent,benchmark,FIELDS
from coherent_review import build

def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()

def job(root,out,did):
    start=time.monotonic();d=root/'scans'/did;o=out/'scans'/did;o.mkdir(parents=True,exist_ok=True);print(f'[{did}] [START] verified linear layer source',flush=True)
    try:
        complete=json.loads((d/'complete.json').read_text());files=complete['files']
        paths=[d/f for f in ['layer_linear_source.npz','strict_depth_map_rc3.csv','HDR_flags.png','native_flags.png']]
        for f in paths:
            if sha(f)!=files.get(str(f.relative_to(root))):raise ValueError('Missing or changed verified product '+str(f))
        dp=pd.read_csv(paths[1]);assert len(dp)==1 and str(dp.iloc[0].DataID)==did;r=dp.iloc[0];top=float(r.image_depth_top_m);step=float(r.depth_m_per_pixel);h=int(r.image_height_px);w=int(r.image_width_px)
        with np.load(paths[0],allow_pickle=False) as z:s=z['signal'];v=z['valid'].astype(bool)
        flags=np.asarray(Image.open(paths[3]));assert s.shape==v.shape==flags.shape==(h,w)
        assert not np.any(v&((flags&1)>0)), 'Saturation entered validity mask'
        rows,c=search_coherent(s,v,step);b,g=benchmark(s,v,top,step,rows,did)
        df=pd.DataFrame(rows,columns=FIELDS);df['DataID']=did;df['section']=str(complete.get('status',{}).get('section',r.get('RC4_section_id',did)));df['depth_center_m']=top+df.intercept_y_px*step;df['depth_left_m']=top+df.y0_px*step;df['depth_right_m']=top+df.y1_px*step;df.to_csv(o/'coherent_layers.csv',index=False)
        if b is not None:
            (o/'benchmark.json').write_text(json.dumps(b,indent=2));pd.DataFrame(g,columns=FIELDS).to_csv(o/'guided_candidates.csv',index=False)
        (o/'provenance.json').write_text(json.dumps(dict(source=str(paths[0]),source_sha256=sha(paths[0]),geometry_sha256=sha(paths[1]),config=c),indent=2));print(f'[{did}] [DONE] automatic={len(rows)} elapsed={time.monotonic()-start:.1f}s',flush=True)
        return dict(id=did,section=str(complete.get('status',{}).get('section',did)),status='OK',image=str(paths[2]),top=top,step=step,rows=rows,guided=g,benchmark=b)
    except Exception as e:
        (o/'error.txt').write_text(traceback.format_exc());print(f'[{did}] [FAILED] {e}',flush=True);return dict(id=did,section=did,status='HOLD: '+str(e))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);ap.add_argument('--workers',type=int,default=4);ap.add_argument('--sections',type=int,nargs='+');a=ap.parse_args();root=a.root.resolve();out=a.out.resolve();assert root!=out and root not in out.parents,'Output must be separate from original v11 root'
    if not 1<=a.workers:ap.error('workers must be positive')
    plan=pd.read_csv(Path(__file__).with_name('plan.csv'));sel=plan[plan.deepest20.astype(str).str.lower().isin(['true','1'])];sel=sel[sel.Tube_Section.str.rsplit('-',n=1).str[-1].astype(int).isin(a.sections)] if a.sections else sel
    if sel.empty:raise ValueError('no selected segments')
    out.mkdir(parents=True,exist_ok=False);start=time.monotonic();res={};pending={}
    with cf.ProcessPoolExecutor(max_workers=a.workers) as ex:
        pending={ex.submit(job,root,out,did):did for did in sel.DataID}
        while pending:
            done,_=cf.wait(pending,timeout=10,return_when=cf.FIRST_COMPLETED)
            for f in done:
                did=pending.pop(f)
                try:res[did]=f.result()
                except Exception as e:res[did]=dict(id=did,section=did,status='HOLD: '+str(e))
            elapsed=time.monotonic()-start;print(f'[LAYER BATCH] completed={len(res)}/{len(sel)} holds={sum(x["status"]!="OK" for x in res.values())} elapsed={elapsed:.1f}s ETA={elapsed*len(pending)/len(res):.1f}s' if res else f'[LAYER BATCH] completed=0/{len(sel)} elapsed={elapsed:.1f}s ETA=pending',flush=True)
    items=[res[did] for did in sel.DataID];parts=[pd.read_csv(out/'scans'/i['id']/'coherent_layers.csv') for i in items if i['status']=='OK'];pd.concat(parts,ignore_index=True).to_csv(out/'all_coherent_layers.csv',index=False) if parts else pd.DataFrame(columns=FIELDS).to_csv(out/'all_coherent_layers.csv',index=False)
    pd.DataFrame([{k:i.get(k) for k in ['id','section','status']}|{'automatic':len(i.get('rows',[]))} for i in items]).to_csv(out/'status.csv',index=False)
    p=build(out,items,'Native v11 strict linear calibrated optical arrays; detection independent of gamma. Actual HDR used only for inspection.');print('[REPORT]',p,flush=True)
    if any(i['status']!='OK' for i in items):raise SystemExit(2)
if __name__=='__main__':main()
