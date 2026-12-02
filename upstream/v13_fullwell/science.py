#!/usr/bin/env python3
"""Calibrated native ROI measurement using verified v11 calibrated-detector bubble masks; display independent."""
import argparse, json, time, traceback, threading, warnings, shutil, hashlib
from pathlib import Path
import numpy as np,pandas as pd
from PIL import Image
from calibrate import plan_table,roi,open_scan,verify_metadata,HERE
from render_gamma_pilot import setup,weights,calibrate_block,display_stats,quantiles,LUMA
from gamma_curve import gamma_tone,overlay_flags
GAMMA=2.1;ANCHOR=1.0274677276611328;TARGET=60.
BANDS={'visible':(430,700),'red':(600,750),'nir':(850,960)}

def mask_one(path,pattern,shape):
    f=list(path.glob(pattern));assert len(f)==1, f'Expected one mask {path}/{pattern}, got {f}'
    a=np.asarray(Image.open(f[0]).convert('L'))>0
    if a.shape!=shape:raise ValueError(f'Mask shape {a.shape} != {shape}')
    return a

def native_masks(root,r):
    did=r.DataID;sample=root/'ALHIC-2501'/did; shape=(int(r.r1-r.r0),int(r.c1-r.c0))
    state=json.loads((root/'_batch/rc4/scan_states'/f'{did}.json').read_text())
    if state.get('status')!='completed' or not (sample/'logs/.rc3_done').is_file():raise ValueError('Native completion not verified')
    if tuple(state['fingerprint']['geometry'])!=roi(r):raise ValueError('Native run fingerprint geometry mismatch')
    dep=pd.read_csv(sample/'physics/strict_depth_map_rc3.csv'); assert len(dep)==1
    for c,v in [('image_depth_top_m',r.d0),('image_depth_bottom_m',r.d1),('source_row0',r.r0),('source_row1',r.r1),('source_col0',r.c0),('source_col1',r.c1)]:
        if not np.isclose(float(dep.iloc[0][c]),v,rtol=0,atol=1e-8):raise ValueError('Native depth map mismatch '+c)
    # Existing completion fingerprint includes dilated and valid-mask files. Verify those hashes.
    for fn in [sample/'logs/.rc3_done']+list((sample/'shape').glob('*_bubble_mask_dilated.png'))+list((sample/'bubbles').glob('*_valid_mask.png'))+list((sample/'bubbles').glob('*_center_support.png'))+list((sample/'shape').glob('*_bubble_mask.png'))+[sample/'physics'/f for f in ['bubble_object_table_rc3.csv','bubble_physics_profiles_rc3.csv','strict_depth_map_rc3.csv']]:
        expected=state.get('products_sha256',{}).get(fn.name)
        if not expected or hashlib.sha256(fn.read_bytes()).hexdigest()!=expected:raise ValueError('Native mask fingerprint mismatch '+str(fn))
    valid=mask_one(sample/'bubbles','*_valid_mask.png',shape);dilated=mask_one(sample/'shape','*_bubble_mask_dilated.png',shape);bubble=mask_one(sample/'shape','*_bubble_mask.png',shape)
    if np.any(bubble&~dilated):raise ValueError('Undilated mask is not subset of dilated mask')
    support=mask_one(sample/'bubbles','*_center_support.png',shape)
    if np.any(support&~valid):raise ValueError('Center support outside core validity')
    bg=support&~dilated;bp=support&bubble
    return bg,bp,support,dilated,sample

def per_band(s,mask,min_count):
    a=s[mask];n=np.isfinite(a).sum(0);med=np.full(s.shape[-1],np.nan)
    ok=n>=min_count
    if ok.any():
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning); med[ok]=np.nanmedian(a[:,ok],axis=0)
    return med,n

def run_scan(r,base,coef,root,out):
    did=r.DataID;w=base.wavelength_nm.to_numpy();bg,bp,validmask,dil,sample=native_masks(root,r)
    u=base.usable_common_gain.to_numpy()==1;k=coef.sort_values('band');assert np.array_equal(k.band.to_numpy(),base.band.to_numpy());assert np.allclose(k.wavelength_nm,w,rtol=0,atol=1e-8)
    strict=k.strict_band.to_numpy()==1; gp=base.common_gain_DN_per_unit_white_at_exposure1.to_numpy()*k.preview_transfer.to_numpy(); gs=base.common_gain_DN_per_unit_white_at_exposure1.to_numpy()*k.strict_transfer.to_numpy();assert np.allclose(gp[strict],gs[strict]);assert np.all(np.isfinite(gp[u])&(gp[u]>0))
    r0,r1,c0,c1=roi(r); h,bw=bg.shape
    shared=root/'shared'/did; cube=np.load(shared/'calibrated.npy',mmap_mode='r'); q=np.load(shared/'quality.npz'); rgb=np.load(shared/'preview_rgb.npy',mmap_mode='r'); good_rgb=q['good_rgb'];sat=q['sat'];sat_rgb=q['sat_rgb'];above=q['above'];sat_counts=q['sat_counts']
    # Detector valid mask excludes saturated centers; spectral statistics exclude clipped bands.
    # Identical native-coordinate half-open mapping as verified v1.5. 5 mm bins aligned to section ROI top.
    depth=r.d0+np.arange(h)*(r.d1-r.d0)/h;bins=np.floor((depth-r.d0)/.005+1e-8).astype(int);edges=np.r_[0,np.flatnonzero(np.diff(bins))+1,h]
    k_rgb=weights(w,u);rgb_support=(k_rgb>0).any(1);records=[];profiles=[];t0=time.monotonic();last=0
    if not np.array_equal(edges,q['edges']): raise ValueError('Shared bin boundary mismatch')
    for bin_no,(i,j) in enumerate(zip(edges[:-1],edges[1:])):
        s=np.asarray(cube[i:j]);cnt=q['bin_sat_counts'][bin_no]
        bmed,bn=per_band(s,bg[i:j],20);pmed,pn=per_band(s,bp[i:j],5);brows=((np.isfinite(s)&bg[i:j,...,None]).sum(axis=1)>=20).sum(axis=0);prows=((np.isfinite(s)&bp[i:j,...,None]).sum(axis=1)>=5).sum(axis=0);center=float(np.median(depth[i:j]));common=dict(DataID=did,section=r.Tube_Section,bin_index=int(bins[i]),depth_center_m=center,depth_first_m=float(depth[i]),depth_last_m=float(depth[j-1]),crop_row0=int(i),crop_row1_exclusive=int(j),native_row0=int(r0+i),native_row1_exclusive=int(r0+j))
        edge_safe=bool(depth[i]>=r.d0+.025-1e-9 and r.d0+j*(r.d1-r.d0)/h<=r.d1-.025+1e-9)
        if not edge_safe:bmed[:]=np.nan;pmed[:]=np.nan
        common['rc4_optical_edge_safe']=edge_safe
        records.append(pd.DataFrame(dict(**common,band=np.arange(len(w)),wavelength_nm=w,strict_band=strict.astype(int),background_median=bmed,background_valid_pixels=bn,background_rows_ge20=brows,bubble_pixel_median=pmed,bubble_valid_pixels=pn,bubble_rows_ge5=prows,saturated_pixels=cnt,area_pixels=(j-i)*bw)))
        pr=dict(**common,background_mask_pixels=int(bg[i:j].sum()),background_rows_ge20_mask_pixels=int((bg[i:j].sum(axis=1)>=20).sum()),bubble_mask_pixels=int(bp[i:j].sum()),native_saturated_pixels=int(sat[i:j].sum()),bubble_dilated_pixel_fraction=float(dil[i:j].mean()))
        for name,(lo,hi) in BANDS.items():
            band=(w>=lo)&(w<=hi)&u;valid_band=band&strict
            # Require at least 90% of the fixed base wavelength grid: no change of spectral support concealed.
            for prefix,med in [('background',bmed),('bubble',pmed)]:
                ok=valid_band&np.isfinite(med);pr[f'{prefix}_{name}_bands']=int(ok.sum());pr[f'{prefix}_{name}']=float(np.mean(med[ok])) if ok.sum()>=.9*band.sum() else np.nan
        profiles.append(pr)
        now=time.monotonic();duration=now-t0
        if i==0 or now-last>=10 or j==h:print(f'[CALIBRATED SPECTRA] {did} rows={j}/{h} elapsed={duration:.1f}s ETA={duration*(h-j)/j:.1f}s',flush=True);last=now
    a=pd.concat(records,ignore_index=True);p=pd.DataFrame(profiles);a.to_csv(out/'spectra_5mm.csv.gz',index=False,compression='gzip');p.to_csv(out/'optical_profiles_5mm.csv',index=False)
    s=a.groupby(['band','wavelength_nm','strict_band'],as_index=False).agg(background_median_of_bins=('background_median','median'),bubble_median_of_bins=('bubble_pixel_median','median'),background_valid_bins=('background_median','count'),bubble_valid_bins=('bubble_pixel_median','count'),background_valid_pixels=('background_valid_pixels','sum'),bubble_valid_pixels=('bubble_valid_pixels','sum'),saturated_pixels=('saturated_pixels','sum'))
    s['above_4095_pixels']=above;s.to_csv(out/'section_spectrum.csv',index=False)
    f=gamma_tone(rgb,GAMMA,ANCHOR,TARGET);plain=np.rint(np.nan_to_num(f,nan=0.)*255).astype(np.uint8);flagged=overlay_flags(f,sat,~good_rgb);flags=sat.astype(np.uint8)+2*(~good_rgb).astype(np.uint8)+4*sat_rgb.astype(np.uint8)
    for name,x in [('HDR.png',plain),('HDR_flags.png',flagged),('native_flags.png',flags)]:Image.fromarray(x).save(out/name)
    if not np.array_equal(np.all(flagged==[255,0,0],axis=-1)&sat,sat):raise ValueError('Saturation overlay mismatch')
    if did=='HSIUM-2216' and sat.sum()!=12488:raise ValueError('Known native saturation count mismatch')
    result=dict(DataID=did,section=r.Tube_Section,roi=roi(r),depth_top=r.d0,depth_bottom=r.d1,strict_bands=int(strict.sum()),preview_estimated_bands=int(k.preview_estimated.sum()),native_saturated_pixels=int(sat.sum()),rejected_without_saturation=int((~good_rgb&~sat).sum()),display_luminance=display_stats(plain,good_rgb),native_rows=h,bins=len(p))
    (out/'radiometric_status.json').write_text(json.dumps(result,indent=2));return result

def copy_bubbles(r,root,out):
    bg,bp,valid,dil,sample=native_masks(root,r)
    for f in ['bubble_object_table_rc3.csv','bubble_physics_profiles_rc3.csv','strict_depth_map_rc3.csv']:
        shutil.copy2(sample/'physics'/f,out/f)
    from bubble_area import augment
    summary=json.loads(next((sample/'bubbles').glob('*_summary.json')).read_text())
    support=valid
    bubble=mask_one(sample/'shape','*_bubble_mask.png',support.shape)
    shutil.copy2(next((sample/'bubbles').glob('*_center_support.png')),out/'bubble_center_support.png')
    shutil.copy2(next((sample/'shape').glob('*_bubble_mask.png')),out/'bubble_mask.png')
    augment(out,r,support,bubble,summary)
