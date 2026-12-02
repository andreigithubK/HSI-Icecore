#!/usr/bin/env python3
"""Two measured top+bottom acquisitions: fixed common white-target gain,
columnwise DARKREF, nominal exposure compensation and a shared display curve.
Standalone experiment. Does not read individual WHITEREF or modify RC4 results.
"""
import argparse, json, time, re, hashlib
from pathlib import Path
from threading import Event, Thread
import numpy as np
import pandas as pd
from PIL import Image
from gamma_curve import gamma_tone, overlay_flags

SPECS={
 'HSIUM-2010':{'stem':'ICF_ALHIC2501-269_0002','roi':(1253,7748,447,741),'exposure':1.},
 'HSIUM-2216':{'stem':'ICF_ALHIC2501-340_0002','roi':(1151,7267,458,836),'exposure':4.},
}
LUMA=np.array([.2126,.7152,.0722],dtype=np.float32)

def wavelengths_nm(im):
    d={str(k).strip().casefold():v for k,v in im.metadata.items()}
    raw=d.get('wavelength',d.get('wavelengths',None))
    if raw is None: raw=getattr(im.bands,'centers',None)
    w=np.asarray(raw,dtype=float)
    if w.shape==(224,) and np.median(w)<20:w*=1000
    if w.shape!=(224,) or not np.isfinite(w).all() or not np.all(np.diff(w)>0):
        raise ValueError('Invalid native wavelength coordinates')
    return w

def check_image(im,w):
    if im.shape[-1]!=224 or not np.allclose(wavelengths_nm(im),w,rtol=0,atol=.01):
        raise ValueError('Native bands do not match calibration')
    if not np.isclose(float(getattr(im,'scale_factor',1)),1):
        raise ValueError('Nonunit ENVI scale; expected unscaled DN')

def load_dark(im, c0,c1):
    a=np.asarray(im.load()[:,c0:c1,:],np.float32)
    a=np.where(np.isfinite(a)&(a>=0)&(a<4095),a,np.nan)
    return np.nanmedian(a,axis=0)

def weights(w,usable):
    # Deliberately simple broad-band RGB, not the existing v12.2 color pipeline.
    # Each channel uses the same fixed coefficients in both sections.
    v=(w>=430)&(w<=700)&usable
    centers=np.array([610.,545.,465.]);sigmas=np.array([35.,30.,25.])
    k=np.exp(-.5*((w[:,None]-centers)/sigmas)**2)*v[:,None]
    if np.any(k.sum(0)<=0):raise ValueError('Missing usable RGB band coverage')
    return (k/k.sum(0)).astype(np.float32)

def calibrate_block(raw,dark,gain,usable,exposure,k):
    valid=np.isfinite(raw)&(raw>=0)&(raw<4095)&np.isfinite(dark)[None,:,:]&usable[None,None,:]
    signed=(raw-dark[None,:,:])/np.where(usable,gain*exposure,1)[None,None,:]
    signed=np.where(valid,signed,np.nan)
    # No clipping for the spectral diagnostic. Clip negatives for display only.
    good=valid.astype(np.float32)@k
    rgb=(np.nan_to_num(signed,nan=0.)@k)/np.maximum(good,1e-8)
    pixel_good=np.all(good>=.8,axis=-1)
    rgb=np.where(pixel_good[:,:,None],np.maximum(rgb,0),np.nan)
    return rgb,signed,pixel_good

def decode(v):
    return v/12.92 if v<=.04045 else ((v+.055)/1.055)**2.4

def encode(v):
    x=np.clip(v,0,1)
    return np.where(x<=.0031308,12.92*x,1.055*x**(1/2.4)-.055)

def tone(rgb,knee):
    y=rgb@LUMA
    # A single monotonic luminance curve y/(y+knee), fixed for both scans.
    lin=rgb/np.maximum(y[:,:,None]+knee,1e-12)
    # Gamut handling by common channel scale; preserve linear chromaticity.
    lin/=np.maximum(1,np.max(lin,axis=-1,keepdims=True))
    out=encode(lin)
    return np.rint(np.nan_to_num(out,nan=0.)*255).astype(np.uint8)

def quantiles(x):
    a=np.asarray(x);a=a[np.isfinite(a)]
    if not len(a):raise ValueError('No finite pixels')
    return {k:float(v) for k,v in zip(('p05','median','p95','p99','max'),np.percentile(a,[5,50,95,99,100]))}

def display_stats(im,valid):
    x=im.astype(np.float32)/255
    lin=np.where(x<=.04045,x/12.92,((x+.055)/1.055)**2.4)
    return quantiles(encode(lin@LUMA)[valid]*255)

def setup(im,darkim,roi,w):
    check_image(im,w);check_image(darkim,w)
    r0,r1,c0,c1=roi
    if not (0<=r0<r1<=im.shape[0] and 0<=c0<c1<=im.shape[1] and darkim.shape[1]==im.shape[1]):
        raise ValueError(f'Invalid audited crop {roi} for native shapes {im.shape}, {darkim.shape}')
    d=load_dark(darkim,c0,c1)
    if d.shape!=(c1-c0,224):raise ValueError('Unexpected dark reference shape')
    return d

def process(im,darkim,roi,w,g,usable,exposure,chunk=128,label='scan'):
    d=setup(im,darkim,roi,w)
    mm=im.open_memmap(interleave='bip',writable=False)
    r0,r1,c0,c1=roi; n=r1-r0
    rgb=np.empty((n,c1-c0,3),np.float32);valid=np.empty((n,c1-c0),bool)
    k=weights(w,usable);sample=[];raw_sample=[]
    sat=np.zeros((n,c1-c0),bool); sat_rgb=sat.copy()
    sat_count=np.zeros(224,np.int64); above_count=sat_count.copy()
    rgb_support=(k>0).any(axis=1)
    start=time.monotonic();last=start
    for i in range(0,n,chunk):
        j=min(n,i+chunk)
        raw=np.asarray(mm[r0+i:r0+j,c0:c1,:],dtype=np.float32)
        a,s,v=calibrate_block(raw,d,g,usable,exposure,k)
        rgb[i:j]=a;valid[i:j]=v
        clipped=(raw==4095)
        sat[i:j]=clipped.any(axis=-1)
        sat_rgb[i:j]=clipped[...,rgb_support].any(axis=-1)
        sat_count+=clipped.sum(axis=(0,1))
        above_count+=(np.isfinite(raw)&(raw>4095)).sum(axis=(0,1))
        # Deterministic 8x8 native sample; no spatial resampling.
        ix=(-i)%8
        sample.append(s[ix::8,::8,:].reshape(-1,224))
        raw_sample.append(np.where(np.isfinite(raw[ix::8,::8,:])&(raw[ix::8,::8,:]>=0)&(raw[ix::8,::8,:]<4095),raw[ix::8,::8,:],np.nan).reshape(-1,224))
        now=time.monotonic()
        if i==0 or now-last>=10 or j==n:
            elapsed=now-start
            print(f'[SCIENCE RGB] {label} {j}/{n} rows elapsed={elapsed:.1f}s ETA={elapsed*(n-j)/j:.1f}s',flush=True);last=now
    a=np.concatenate(sample);raw=np.concatenate(raw_sample)
    # Avoid nanmedian warnings for bands explicitly rejected by calibration.
    med=np.full(224,np.nan)
    for b in np.flatnonzero(usable):
        col=a[:,b];col=col[np.isfinite(col)]
        if col.size:med[b]=np.median(col)
    rawmed=np.array([np.median(col[np.isfinite(col)]) if np.isfinite(col).any() else np.nan for col in raw.T])
    spec=pd.DataFrame({'wavelength_nm':w,'usable_common_gain':usable.astype(int),'sample_raw_DN_median':rawmed,
                       'sample_calibrated_signed_median':med,'sample_valid_count':np.isfinite(a).sum(0),
                       'column_dark_DN_median':np.nanmedian(d,axis=0)})
    spec['native_saturated_DN4095_count']=sat_count
    spec['native_above_4095_count']=above_count
    return rgb,valid,spec,sat,sat_rgb

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--metadata',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--coefficients',type=Path,default=Path(__file__).with_name('common_gain_and_reference_diagnostics.csv'))
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    import spectral
    spectral.settings.envi_support_nonlowercase_params=True
    t=pd.read_csv(a.coefficients).sort_values('band');w=t.wavelength_nm.to_numpy();g=t.common_gain_DN_per_unit_white_at_exposure1.to_numpy(np.float32);usable=t.usable_common_gain.to_numpy()==1
    if len(w)!=224 or not np.array_equal(t.band.to_numpy(),np.arange(224)) or not np.isfinite(g[usable]).all() or np.any(g[usable]<=0):raise ValueError('Invalid common gain table')
    meta=pd.read_csv(a.metadata); all_scans=[]; reports=[]
    for n,(did,spec) in enumerate(SPECS.items(),1):
        r=meta[meta.DataID.astype(str)==did]
        if len(r)!=1:raise ValueError(f'{did}: expected exactly one metadata row')
        r=r.iloc[0];stem=spec['stem'];roi=spec['roi'];exposure=spec['exposure']
        # Check exactly the verified selected acquisitions, ROI and settings.
        if str(r.DirName)!=stem or float(r.Exposure)!=exposure or float(r.TopLight)!=50 or float(r.BottomLight)!=100:
            raise ValueError(f'{did}: unexpected acquisition settings or directory')
        actual=tuple(int(x) for x in re.findall(r'\d+',str(r.PxDimensions)))
        if actual!=roi:raise ValueError(f'{did}: metadata ROI {actual} differs from audited {roi}')
        capture=Path(r.hsi_scan_dir)/'capture'; main=capture/(stem+'.hdr');dark=capture/('DARKREF_'+stem+'.hdr')
        print(f'[{n}/2] {did} E={exposure:g} ROI={roi} reading exact native files',flush=True)
        start=time.monotonic(); stop=Event()
        def heartbeat():
            while not stop.wait(10):
                print(f'[HEARTBEAT] {did} active elapsed={time.monotonic()-start:.1f}s',flush=True)
        th=Thread(target=heartbeat,daemon=True);th.start()
        try:rgb,valid,spectrum,sat,sat_rgb=process(spectral.open_image(str(main)),spectral.open_image(str(dark)),roi,w,g,usable,exposure,label=did)
        finally:stop.set();th.join()
        if valid.mean()<.5:raise ValueError(f'{did}: insufficient valid preview pixels {valid.mean():.3f}')
        spectrum.to_csv(a.out/f'{did}_sampled_calibrated_spectrum.csv',index=False)
        linear=quantiles((rgb@LUMA)[valid]);
        if linear['median']<=0:raise ValueError(f'{did}: nonpositive median luminance')
        all_scans.append((did,rgb,valid,sat,sat_rgb))
        flags=sat.astype(np.uint8)+2*(~valid).astype(np.uint8)+4*sat_rgb.astype(np.uint8)
        Image.fromarray(flags).save(a.out/f'{did}_native_flags.png')
        print(f'[SATURATION] {did}: native DN4095={sat.sum()} RGB-support DN4095={sat_rgb.sum()} rejected={np.sum(~valid)} rejected+DN4095={np.sum(~valid & sat)} rejected without DN4095={np.sum(~valid & ~sat)}',flush=True)
        reports.append({'DataID':did,'header':str(main),'dark_header':str(dark),'roi_rows_cols':roi,'exposure_divisor':exposure,'valid_rgb_fraction':float(valid.mean()),'linear_luminance':linear,'elapsed_s':time.monotonic()-start,'pixels':int(valid.size),'native_saturated_pixels':int(sat.sum()),'rgb_support_saturated_pixels':int(sat_rgb.sum()),'rejected_pixels':int((~valid).sum()),'rejected_and_saturated_pixels':int((~valid & sat).sum()),'rejected_without_saturation_pixels':int((~valid & ~sat).sum())})
    # Frozen physical anchor from measured v4; not recomputed per scan or batch.
    anchor=1.0274677276611328
    curves=[('baseline',1.,80.),('joint_fit',1.6,64.),('high_contrast',2.1,60.)]
    for (did,rgb,v,sat,sat_rgb),rec in zip(all_scans,reports):
        outputs=[]
        for label,gamma,target in curves:
            print(f"[RENDER START] {did} {label}",flush=True)
            f=gamma_tone(rgb,gamma,anchor,target)
            plain=np.rint(np.nan_to_num(f,nan=0.)*255).astype(np.uint8)
            flagged=overlay_flags(f,sat,~v)
            name=f'{did}_{label}_HDR.png'; flagname=f'{did}_{label}_flags_HDR.png'
            Image.fromarray(plain).save(a.out/name);Image.fromarray(flagged).save(a.out/flagname)
            # Display stats exclude rejected pixels and are evaluated before overlay.
            ds=display_stats(plain,v)
            outputs.append({'label':label,'gamma':gamma,'target_dn':target,'png':name,'flagged_png':flagname,'display_luminance':ds})
            print(f'[RENDER] {did} {label} gamma={gamma} target={target} median={ds["median"]:.1f} DN',flush=True)
        rec['renders']=outputs
    result={'purpose':'experimental common gain calibration, not absolute transmissivity','gain_table_sha256':hashlib.sha256(a.coefficients.read_bytes()).hexdigest(),'common_gain_usable_bands':int(usable.sum()),'fixed_physical_anchor':anchor,'curves':curves,'flag_bits':{'1':'any native band exactly 4095','2':'RGB support rejected','4':'any usable RGB-support band exactly 4095'},'overlay':'red any band DN4095; magenta rejected without DN4095','results':reports}
    (a.out/'pilot_summary.json').write_text(json.dumps(result,indent=2)+'\n')
    from build_native_review import build
    build(a.out)
    print('[DONE] '+str(a.out),flush=True)
if __name__=='__main__':main()
