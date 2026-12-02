"""Replay regression tests against the provided measured arrays; no external native cube required."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np,pandas as pd
from PIL import Image
from scipy.ndimage import gaussian_filter
from joint_layers import search_layers,texture_cues
from coherent_layers import search_coherent,guide_for,matches_guide

def main():
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--review',type=Path,required=True);a=p.parse_args()
 out=pd.read_csv(a.review/'all_coherent_layers.csv');test_count=0
 for d in sorted((a.root/'scans').iterdir()):
  complete=json.loads((d/'complete.json').read_text());
  for name in ['layer_linear_source.npz','strict_depth_map_rc3.csv','HDR_flags.png','native_flags.png']:
   f=d/name;assert hashlib.sha256(f.read_bytes()).hexdigest()==complete['files'][str(f.relative_to(a.root))];test_count+=1
  with np.load(d/'layer_linear_source.npz') as z:s=z['signal'];v=z['valid']
  flags=np.asarray(Image.open(d/'native_flags.png'));assert s.shape==flags.shape and not np.any(v&((flags&1)!=0));dp=pd.read_csv(d/'strict_depth_map_rc3.csv').iloc[0];step=dp.depth_m_per_pixel;top=dp.image_depth_top_m
  old,_=search_coherent(s,v,step,threshold=3.5,progress=False);new=out[out.DataID.eq(d.name)];strong=new[new.detection_route.eq('strong_linear')];cols=['intercept_y_px','angle_image_deg','sigma_rows_native_px','score'];assert len(old)==len(strong);np.testing.assert_allclose(pd.DataFrame(old)[cols].to_numpy(),strong[cols].to_numpy(),rtol=1e-10,atol=1e-10)
  if d.name=='HSIUM-2162':assert not any(matches_guide(q,guide_for(d.name,top,step),s.shape[1]) for q in old);assert sum(matches_guide(q,guide_for(d.name,top,step),s.shape[1]) for q in new.to_dict('records'))==1
  if d.name=='HSIUM-2216':assert ((new.polarity=='bright_seam_or_band')&(abs(new.depth_center_m-326.354)<.01)).any()
  print(f'{d.name}: validity and {len(old)} strong candidates preserved; total {len(new)}')
 print(f'{test_count} native source checksum checks passed')
 h,w=1800,160;y,x=np.indices((h,w));rng=np.random.default_rng(9);v=np.ones((h,w),bool);v[870:920,75:79]=False;s=1+gaussian_filter(rng.normal(0,.08,(h,w)),(2,1))-.08*np.exp(-.5*((y-900-2*(x-79.5))/15)**2)
 rows,_=search_layers(s,v,.000155,progress=False);assert any(q['polarity']=='dark_band' and abs(q['intercept_y_px']-900)<15 and abs(q['angle_image_deg']-np.degrees(np.arctan(2)))<3 for q in rows);assert not search_layers(np.ones((h,w),np.float32),v,.000155,progress=False)[0]
 _,_,tex,tv=texture_cues(np.where(v,1,1e12),v);assert np.max(abs(tex[tv]))<1e-6
 print('Synthetic inclined dark band, constant background with invalid pixels, mask-aware texture: PASS')
 print('PASS: native automatic marked-band recovery; bright seam retained; all legacy strong candidates preserved.')
if __name__=='__main__':main()
