"""Reproduces width staircase on equal-density synthetic patterns; native sizes from plan."""
import sys,unittest
from pathlib import Path
import numpy as np,pandas as pd
from bubble_area import quantify
from calibrate import plan_table
sys.path.insert(0,str(Path(__file__).parent/'engine/hsi_bubble_detector_rc3'))
from hsi_bubble_detector_core_rc3 import BottomDetectorConfig,run_bottom_detector
class Tests(unittest.TestCase):
 def test_area_invariant_and_edge_exclusion(self):
  # Exact census of one synthetic object per 20 eligible pixels, constant area density;
  # verify count/area, zero with support, missing without support, projected union fraction.
  for w in [100,140,194,370]:
   h=1000;inset=max(12,int(.1*w));m=np.zeros((h,w),bool);m[:,inset:w-inset]=True
   m[600:700]=False
   yy,xx=np.where(m);k=(yy%5==0)&((xx-inset)%4==0)&(yy<800);yy=yy[k];xx=xx[k];o=pd.DataFrame(dict(row_px=yy,col_px=xx,rc3_area_px=1,rc3_valid_bubble_object=True))
   bm=np.zeros_like(m);bm[yy,xx]=True;p=pd.DataFrame(dict(depth_left_m=[0,.04,.06,.09],depth_right_m=[.01,.05,.07,.095],window_is_core_interior=[False,True,True,True]));p,o=quantify(p,o,m,bm,0,.1,100,[inset,inset]);self.assertTrue(np.isnan(p.rc4_density_bubbles_cm2.iloc[0]));self.assertEqual(p.rc4_density_status.iloc[2],'LOW_SUPPORT');self.assertAlmostEqual(p.rc4_density_bubbles_cm2.iloc[1],p.rc4_valid_bubble_count.iloc[1]/p.rc4_usable_projected_area_cm2.iloc[1]);self.assertTrue(490<=p.rc4_density_bubbles_cm2.iloc[1]<=520);self.assertAlmostEqual(p.rc4_projected_bubble_fraction.iloc[1],p.rc4_density_bubbles_cm2.iloc[1]*.0001);# last window is also near edge, should be missing
   self.assertTrue(np.isnan(p.rc4_density_bubbles_cm2.iloc[3]))
   print('Synthetic known census',w,'margin',inset,'density',p.rc4_density_bubbles_cm2.iloc[1],flush=True)
 def test_actual_detector_candidate_support(self):
  # Real detector function on controlled synthetic arrays, using actual ROI widths.
  for w in [100,140,194,370]:
   h=200;rng=np.random.default_rng(5);im=rng.normal(.5,.003,(h,w)).astype('float32');
   for y in range(20,h-20,12):
    for x in range(15,w-12,12):im[y-1:y+2,x-1:x+2]+=1
   c=np.repeat(im[...,None],24,axis=2);wv=np.linspace(550,900,24);sat=np.zeros((h,w),bool);sat[100,w//2]=True;cfg=BottomDetectorConfig(max_bands=24,median_size=7,threshold_mad=3,ignore_left_px=40,ignore_right_px=40,edge_margin_px=25,core_mask_auto=False)
   df,_,s,src,resid,valid,support=run_bottom_detector(c,wv,cfg,detector_band_indices=np.arange(24),external_invalid=sat,depth_origin_m=0,depth_scale_m_px=.00015)
   m=max(12,int(.1*w));self.assertEqual(s['rc4_side_margin_effective_px'],[m,m]);self.assertEqual(s['rc4_center_support_pixels'],int(support.sum()));self.assertFalse(support[100,w//2]);self.assertTrue(support[df.row_px,df.col_px].all());self.assertGreater(len(df),0);self.assertTrue(np.isclose(s['valid_area_cm2'],support.sum()*.00015));print('actual detector synthetic',w,'usable columns',w-2*m,'seeds',len(df),'area',s['valid_area_cm2'],flush=True)
 def test_plan(self):
  p=plan_table().query('deepest20');assert len(p)==22;w=p.c1-p.c0;self.assertEqual(int(w.min()),100);self.assertEqual(int((w-2*np.maximum(12,np.floor(.1*w))).min()),76)
if __name__=='__main__':unittest.main(verbosity=2)
