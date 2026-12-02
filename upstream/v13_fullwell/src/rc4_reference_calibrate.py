#!/usr/bin/env python3
"""Re-measure HSIUM-2195 top+bottom manually guided reference targets.

This is a science QA gate and reproducible, native-pixel SNR proxy, not an
accepted radiometric calibration. No top-only/bottom-only acquisitions read.
"""
from __future__ import annotations
import argparse,base64,hashlib,json,os,sys
from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image,ImageDraw
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# ROI coordinates from the Nov-17 manual-guided RC4 v1.3g registration.
ROIS={'grey50':(144,808,192,424),'grey25':(144,808,521,749),'white':(144,808,837,1068)}

def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--metadata',type=Path,required=True)
 p.add_argument('--hsi-root',type=Path,required=True)
 p.add_argument('--out',type=Path,required=True)
 p.add_argument('--dataid',default='HSIUM-2195')
 a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
 from hsi_bubble_detector_rc3.hsi_cube_io_rc3 import load_envi_cube,resolve_data_dir
 meta=pd.read_csv(a.metadata);r=meta[meta.DataID.astype(str)==a.dataid]
 if len(r)!=1:raise RuntimeError('Exactly one HSIUM-2195 record required')
 row=r.iloc[0]
 if not (float(row.TopLight)>0 and float(row.BottomLight)>0):raise RuntimeError('Reference is not top+bottom')
 data_dir=resolve_data_dir(a.metadata,row,hsi_root=a.hsi_root)
 cube,wavelengths,*_=load_envi_cube(data_dir)
 wavelengths=np.asarray(wavelengths,dtype=float);height,width,bands=cube.shape
 for name,(rt,rb,xl,xr) in ROIS.items():
  if rt<0 or rb>height or xl<0 or xr>width or rt>=rb or xl>=xr:
   raise RuntimeError(f'Approved reference ROI {name} is outside native cube shape {cube.shape}; registration NOT VALID')
 # Preserve single-frame real HSI preview with manual target overlays; no synthetic pixels.
 idx=int(np.nanargmin(np.abs(wavelengths-600)))
 native=np.asarray(cube[100:min(height,870),max(0,120):min(width,1120),idx],float)
 lo,hi=np.nanpercentile(native,[2,98.5]);im=Image.fromarray(np.uint8(np.clip((native-lo)/(hi-lo+1e-6),0,1)*255),'L').convert('RGB')
 draw=ImageDraw.Draw(im);palette=['#00ecba','#ffb95a','#e8e7ff']
 for j,(name,(rt,rb,xl,xr)) in enumerate(ROIS.items()):
  draw.rectangle((xl-120,rt-100,xr-120,rb-100),outline=palette[j],width=3)
  draw.text((xl-118,rt-96),name,fill=palette[j])
 im.save(a.out/'HSIUM-2195_measured_reference_ROIs.png')
 records={};indices=np.arange(bands)
 for name,(rt,rb,xl,xr) in ROIS.items():
  # Deterministic native-pixel subsample every 4x4, no image interpolation.
  arr=np.asarray(cube[rt:rb:4,xl:xr:4,:],np.float32)
  good=np.isfinite(arr)&(arr<4095)&(arr>=0)
  corrected=np.where(good,arr,np.nan)
  with np.errstate(all='ignore'):
   mean=np.nanmean(corrected,axis=(0,1));std=np.nanstd(corrected,axis=(0,1),ddof=1)
   med=np.nanmedian(corrected,axis=(0,1));p25=np.nanpercentile(corrected,25,axis=(0,1));p75=np.nanpercentile(corrected,75,axis=(0,1))
  valid=good.sum(axis=(0,1))
  records[name]={'mean':mean,'std':std,'median':med,'p25':p25,'p75':p75,
                 'valid_count':valid,'saturated_fraction':(arr>=4095).sum(axis=(0,1))/max(1,arr.shape[0]*arr.shape[1])}
 columns={'wavelength_nm':wavelengths}
 for name,record in records.items():
  for c,v in record.items():columns[f'{name}_{c}']=v
  columns[f'{name}_snr_proxy']=record['mean']/np.where(record['std']>0,record['std'],np.nan)
 columns['grey25_grey50_median_ratio']=records['grey25']['median']/np.where(records['grey50']['median']!=0,records['grey50']['median'],np.nan)
 result=pd.DataFrame(columns);result.to_csv(a.out/'HSIUM-2195_reference_spectra_topbottom_v1_3g.csv',index=False)
 fig,axes=plt.subplots(2,1,figsize=(10,7),sharex=True)
 for name,rec in records.items():
  axes[0].plot(wavelengths,rec['median'],label=name,lw=1.3)
  axes[1].plot(wavelengths,rec['mean']/np.where(rec['std']>0,rec['std'],np.nan),label=name,lw=1.1)
 axes[0].set_ylabel('Native reference target DN (median)');axes[0].legend()
 axes[1].set_ylabel('Mean / SD (SNR proxy)');axes[1].set_xlabel('Wavelength (nm)')
 for ax in axes:ax.grid(alpha=.2);ax.set_xlim(400,min(1000,float(np.nanmax(wavelengths))))
 fig.tight_layout();fig.savefig(a.out/'HSIUM-2195_measured_reference_spectra.png',dpi=160);plt.close(fig)
 report={'dataid':a.dataid,'illumination':'top_plus_bottom','rois_0_based_half_open':ROIS,'native_cube_shape':cube.shape,
         'native_cube_source':str(data_dir),'measurement_type':'raw DN descriptive reference SNR proxy, not final radiometric correction',
         'spatial_registration':'MANUAL_GUIDED_PROVISIONAL; unvalidated pixel-origin and spectrum/target response',
         'grey50_reflectance':'nominal, not spectrally certified','grey25_reflectance':'nominal, not spectrally certified',
         'white_saturation':'mask saturated pixels per wavelength; white not used at saturated bands',
         'scanned_bands':bands,'valid_white_bands_below_1pct_saturation':int(np.sum(records['white']['saturated_fraction']<.01))}
 (a.out/'registration_and_measurements.json').write_text(json.dumps(report,indent=2,default=str))
 print('[RC4 REF] Measured HSIUM-2195 reference:',a.out,'white bands <1% saturated:',report['valid_white_bands_below_1pct_saturation'],flush=True)
if __name__=='__main__':main()
