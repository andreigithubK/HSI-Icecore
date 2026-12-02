"""Optional reproducible proxy trial from the actual v10.1 synchronized HTML (8-bit JPEG)."""
import argparse,json,base64,io,concurrent.futures as cf
from pathlib import Path
import numpy as np,pandas as pd
from PIL import Image
from coherent_layers import search_coherent,benchmark,FIELDS
from coherent_review import build

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--html',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);ap.add_argument('--workers',type=int,default=4);a=ap.parse_args();a.out.mkdir(parents=True,exist_ok=False);images=a.out/'images';images.mkdir();items=json.JSONDecoder().raw_decode(a.html.read_text().split('const ITEMS=',1)[1])[0]
 def one(r):
  im=Image.open(io.BytesIO(base64.b64decode(r['plain'].split(',')[1]))).convert('RGB');fl=Image.open(io.BytesIO(base64.b64decode(r['flag'].split(',')[1]))).convert('RGB');v=np.asarray(fl);s=np.asarray(im)@np.array([.2126,.7152,.0722]);ok=~((v[...,0]>180)&(v[...,1]<80)&(v[...,2]<80))&(s>0);rows,c=search_coherent(s,ok,r['step'],progress=False);b,g=benchmark(s,ok,r['top'],r['step'],rows,r['id']);path=images/(r['id']+'.jpg');fl.save(path,quality=94,subsampling=0);print(r['id'],len(rows),flush=True);return dict(id=r['id'],section=r['section'],top=r['top'],step=r['step'],image=str(path),rows=rows,benchmark=b,guided=g,status='OK')
 with cf.ThreadPoolExecutor(max_workers=a.workers) as ex:res=list(ex.map(one,items))
 frames=[]
 for i in res:
  d=pd.DataFrame(i['rows'],columns=FIELDS);d=d.rename(columns={'response_calibrated_units':'response_preview_DN'});d['DataID']=i['id'];d['section']=i['section'];d['depth_center_m']=i['top']+d.intercept_y_px*i['step'];d['depth_left_m']=i['top']+d.y0_px*i['step'];d['depth_right_m']=i['top']+d.y1_px*i['step'];frames.append(d)
 pd.concat(frames,ignore_index=True).to_csv(a.out/'measured_preview_candidates.csv',index=False);pd.DataFrame([dict(DataID=i['id'],section=i['section'],n=len(i['rows'])) for i in res]).to_csv(a.out/'measured_preview_counts.csv',index=False)
 b=next(i for i in res if i['benchmark']);(a.out/'benchmark.json').write_text(json.dumps(b['benchmark'],indent=2));pd.DataFrame(b['guided'],columns=FIELDS).rename(columns={'response_calibrated_units':'response_preview_DN'}).to_csv(a.out/'guided_benchmark.csv',index=False)
 print(build(a.out,res,'Development test on actual archived v10.1 gamma-2.1 JPEG previews, NOT linear radiometric source. Red saturation mask approximated from JPEG overlay; cannot establish native sensitivity or false-alarm rate. The benchmark was used during development and is not independent validation.'))
 print('TOTAL',sum(len(i['rows']) for i in res))
if __name__=='__main__':main()
