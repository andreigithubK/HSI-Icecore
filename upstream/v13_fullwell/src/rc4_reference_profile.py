"""Native-pixel reference-normalized spectral and bubble-exclusion profiles.

This is a *relative reference-normalized signal*, NOT absolute ice transmissivity.
The HSIUM-2195 v1.3g target registration requires final spatial QA.
"""
from __future__ import annotations
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image
from rc4_geometry import Geometry

BANDS={'visible_430_700':(430,700),'red_600_750':(600,750),'nir_850_960':(850,960)}

def exact_masks(sample:Path, geometry:Geometry):
    """RC3 mask uses actual bubbles dilated; never label that mask as bubble objects."""
    b=list((sample/'shape').glob('*_bubble_mask_dilated.png'))
    v=list((sample/'bubbles').glob('*_valid_mask.png'))
    if len(b)!=1 or len(v)!=1:raise ValueError('Missing/ambiguous exact registered masks')
    bubble=np.asarray(Image.open(b[0]).convert('L'))>0
    valid=np.asarray(Image.open(v[0]).convert('L'))>0
    if bubble.shape != (geometry.roi_height,geometry.roi_width) or valid.shape != bubble.shape:
        raise ValueError(f'Stale/unregistered mask (no resizing): bubble={bubble.shape} expected={(geometry.roi_height,geometry.roi_width)}')
    # The pre-existing shape mask is already dilated; do not reinterpret it as object geometry.
    interior=valid&~bubble
    w=geometry.roi_width
    interior[:,:round(.15*w)]=False;interior[:,round(.85*w):]=False
    return interior,bubble,valid,{'bubble_mask':str(b[0]),'valid_mask':str(v[0])}

def correct_band(raw,white,dark,ids,saturation=4095.0):
    x=np.asarray(raw[...,ids],np.float32); w=np.asarray(white[:,ids],np.float32); d=np.asarray(dark[:,ids],np.float32)
    den=w-d; pos=den[np.isfinite(den)&(den>0)]
    if pos.size==0:raise ValueError('No positive WHITEREF-DARKREF response')
    floor=max(1e-6,float(np.median(pos))*.03)
    valid=np.isfinite(x)&(x<saturation)&np.isfinite(den[None,:,:])&(den[None,:,:]>floor)
    corr=np.full(x.shape,np.nan,dtype=np.float32)
    np.divide(x-d[None,:,:],den[None,:,:],out=corr,where=valid)
    n=np.isfinite(corr).sum(axis=-1)
    val=np.divide(np.nansum(corr,axis=-1),n,out=np.full(n.shape,np.nan),where=n>0)
    return val, n/len(ids), floor

def read_and_profile(metadata_csv:Path,row,geom:Geometry,hsi_root:Path,sample_root:Path,outdir:Path,bin_m=.005):
    from hsi_bubble_detector_rc3.hsi_cube_io_rc3 import load_envi_cube,load_envi_references,resolve_data_dir
    from hsi_bubble_detector_rc3.hsi_preview_v12_2_js10_rc3 import crop_reference_columns
    outdir.mkdir(parents=True,exist_ok=True)
    good,bubble,valid,mask_sources=exact_masks(sample_root,geom)
    data_dir=resolve_data_dir(metadata_csv,row,hsi_root=hsi_root)
    cube,wave,_,_,hdr=load_envi_cube(data_dir)
    wave=np.asarray(wave,dtype=float)
    if cube.shape[0]<geom.rb or cube.shape[1]<geom.xr:raise ValueError('ROI beyond actual native cube dimensions')
    white,dark,_,_=load_envi_references(data_dir)
    if white is None or dark is None:raise ValueError('Missing WHITEREF/DARKREF')
    wc,dc,mode=crop_reference_columns(white,dark,cube.shape[-1],geom.xl,geom.roi_width)
    if 'fallback' in str(mode).lower():raise ValueError('No columnwise reference match; fallback prohibited')
    ids={k:np.flatnonzero(np.isfinite(wave)&(wave>=lo)&(wave<=hi)) for k,(lo,hi) in BANDS.items()}
    if any(len(v)<3 for v in ids.values()):raise ValueError('Insufficient wavelengths for specified optical bands')
    rows=[]; floors={}
    for start in range(0,geom.roi_height,64):
        stop=min(start+64,geom.roi_height)
        raw=np.asarray(cube[geom.rt+start:geom.rt+stop,geom.xl:geom.xr,:],np.float32)
        band_results={}
        for name,ix in ids.items():
            signal,coverage,floor=correct_band(raw,wc,dc,ix);floors[name]=floor
            mask=good[start:stop] & np.isfinite(signal)&(coverage>=.9)
            support=np.sum(mask,axis=1)
            with warnings.catch_warnings():
                warnings.simplefilter('ignore',RuntimeWarning)
                row_median=np.nanmedian(np.where(mask,signal,np.nan),axis=1)
            row_median[support<20]=np.nan
            band_results[name]=(row_median,support)
        for k in range(stop-start):
            dy=start+k; dep=geom.depth_from_crop_row(dy)
            d={'DataID':geom.dataid,'native_crop_row':dy,'depth_m':dep,'bubble_dilated_pixel_fraction':float(np.mean(bubble[dy])),'valid_pixel_fraction':float(np.mean(valid[dy]))}
            for name,(med,support) in band_results.items():
                d[name+'_signal']=float(med[k]);d[name+'_support_pixels']=int(support[k])
            rows.append(d)
        print(f'[NATIVE] {geom.dataid} corrected rows {stop}/{geom.roi_height}',flush=True)
    df=pd.DataFrame(rows)
    df.to_csv(outdir/'native_rows_topbottom.csv',index=False)
    first_depth=geom.depth_from_original_row(geom.rt)
    df['bin_number']=np.floor((df.depth_m-first_depth)/bin_m+1e-9).astype(int)
    bins=[]
    for _,g in df.groupby('bin_number',sort=True):
        d={'DataID':geom.dataid,'depth_center_m':float(g.depth_m.median()),'native_rows':len(g),
           'bubble_dilated_pixel_fraction':float(g.bubble_dilated_pixel_fraction.median()),'valid_pixel_fraction':float(g.valid_pixel_fraction.median())}
        for name in BANDS:
            s=g[name+'_signal'];d[name+'_corrected_signal_median']=float(s.median()) if s.notna().sum()>=3 else np.nan
            d[name+'_valid_rows']=int(s.notna().sum())
        bins.append(d)
    profile=pd.DataFrame(bins)
    for name in BANDS:
        c=name+'_corrected_signal_median';base=profile[c].median()
        profile[name+'_relative_to_scan_median']=profile[c]/base if np.isfinite(base) and base>0 else np.nan
    profile.to_csv(outdir/'profile_5mm_topbottom.csv',index=False)
    # Scan-median spectral curve from genuine top+bottom ROI pixels. Subsample deterministically.
    spectral_ix=np.flatnonzero(np.isfinite(wave)&(wave>=430)&(wave<=960))[::3]
    sub=np.asarray(cube[geom.rt:geom.rb:10,geom.xl:geom.xr:8,:],np.float32)
    keep=good[::10,::8]
    x=sub[...,spectral_ix];den=wc[::8][:,spectral_ix]-dc[::8][:,spectral_ix]
    pos=den[np.isfinite(den)&(den>0)];floor=max(1e-6,float(np.nanmedian(pos))*.03)
    val=np.full_like(x,np.nan)
    ok=keep[:,:,None] & np.isfinite(x) & (x<4095) & (den[None,:,:]>floor)
    np.divide(x-dc[::8][:,spectral_ix][None,:,:],den[None,:,:],out=val,where=ok)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        median=np.nanmedian(val,axis=(0,1))
        p25=np.nanpercentile(val,25,axis=(0,1));p75=np.nanpercentile(val,75,axis=(0,1))
    spectrum=pd.DataFrame({'DataID':geom.dataid,'wavelength_nm':wave[spectral_ix],
                           'relative_reference_signal_median':median,'p25':p25,'p75':p75,
                           'support_pixels':np.sum(np.isfinite(val),axis=(0,1))})
    spectrum.to_csv(outdir/'spectrum_topbottom.csv',index=False)
    return {'native_cube':str(data_dir),'mode':'top_plus_bottom','reference_mode':str(mode),
            'masks':mask_sources,'background_label':'bubble-excluded top+bottom relative reference-normalized signal; not absolute transmissivity',
            'profile_bins':len(profile),'spectral_bins':len(spectrum),'denominator_floor_dn':floors}
