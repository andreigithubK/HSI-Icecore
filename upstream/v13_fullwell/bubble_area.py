"""Area-aware, seed-centred census on exact native detector search support.
Legacy RC3 physics columns are preserved for controlled comparison. This is
projected count density, not volumetric concentration or measured porosity.
"""
import json
import numpy as np
import pandas as pd

EDGE_M=.025
MIN_SUPPORT=.50

def truth(x):
    return x.astype(str).str.lower().isin(['true','1','1.0','yes']).to_numpy()

def quantify(prof,obj,support,bubble,d0,d1,pitch_um,margins):
    h,w=support.shape; step=(d1-d0)/h
    if not (step>0 and pitch_um>0 and np.isfinite(pitch_um)):raise ValueError('Invalid physical pixel pitch')
    if bubble.shape!=support.shape:raise ValueError('Unregistered bubble mask')
    left,right=map(int,margins); nominal=w-left-right
    if nominal<=0 or support[:,:left].any() or (right and support[:,-right:].any()):raise ValueError('Support outside declared search bounds')
    pxarea=(pitch_um/1000.)*(step*1000.) # mm2: nominal across-track pitch, audited along-track pitch
    depth=d0+np.arange(h)*step
    # Seed coordinate is the sampled population location; centroid can shift after reconstruction.
    rows=pd.to_numeric(obj['row_px'],errors='coerce').to_numpy(float);cols=pd.to_numeric(obj['col_px'],errors='coerce').to_numpy(float)
    integer=np.isfinite(rows)&np.isfinite(cols)&(rows==np.floor(rows))&(cols==np.floor(cols))&(rows>=0)&(rows<h)&(cols>=0)&(cols<w)
    if not integer.all():raise ValueError('Invalid detector seed coordinates in object table')
    iy=rows.astype(int);ix=cols.astype(int)
    inside=support[iy,ix]
    if not inside.all():raise ValueError('Detector seed outside saved search support')
    if len(set(zip(iy,ix)))!=len(iy):raise ValueError('Duplicate detector seed')
    obj=obj.copy();obj['rc4_seed_depth_m']=depth[iy];obj['rc4_seed_in_center_support']=inside
    areas=pd.to_numeric(obj['rc3_area_px'],errors='coerce').to_numpy(float)
    eligible=inside&truth(obj['rc3_valid_bubble_object'])&np.isfinite(areas)&(areas>0)
    obj['rc4_valid_census_object']=eligible
    obj['rc4_projected_area_mm2']=np.where(eligible,areas*pxarea,np.nan)
    obj['rc4_sphere_equivalent_volume_proxy_mm3']=np.where(eligible,(4./3.)*np.pi*(np.sqrt(areas.clip(0)*pxarea/np.pi))**3,np.nan)
    # Numerical profiles: count seeds in half-open depth windows; denominator is same row set.
    # Area fraction is union mask restricted to support (not a potentially overlapping component sum).
    row_support=support.sum(1);row_bubble=(support&bubble).sum(1)
    count_row=np.bincount(iy,minlength=h);good_row=np.bincount(iy[eligible],minlength=h)
    volumes=obj['rc4_sphere_equivalent_volume_proxy_mm3'].to_numpy();vol_row=np.bincount(iy[eligible],weights=volumes[eligible],minlength=h)
    result=[]
    for q in prof.itertuples(index=False):
        a,b=float(q.depth_left_m),float(q.depth_right_m)
        # tiny tolerance only for floating rounding of an exact boundary
        i,j=np.searchsorted(depth,[a-1e-10,b-1e-10],side='left');n=int(row_support[i:j].sum());npossible=int((j-i)*nominal)
        frac=n/npossible if npossible else 0.;area=n*pxarea/100.
        edge=bool(a>=d0+EDGE_M-1e-9 and b<=d1-EDGE_M+1e-9 and q.window_is_core_interior)
        status='PASS' if edge and frac>=MIN_SUPPORT and n>0 else 'EDGE_EXCLUDED' if not edge else 'LOW_SUPPORT'
        nc=int(good_row[i:j].sum());nd=int(count_row[i:j].sum());vol=float(vol_row[i:j].sum());valid=status=='PASS'
        result.append(dict(rc4_center_support_pixels=n,rc4_possible_center_pixels=npossible,rc4_center_support_fraction=frac,rc4_usable_projected_area_cm2=area,rc4_density_status=status,rc4_window_valid=valid,rc4_density_candidate_seeds_cm2=nd/area if valid else np.nan,rc4_density_bubbles_cm2=nc/area if valid else np.nan,rc4_valid_bubble_count=nc,rc4_projected_bubble_fraction=int(row_bubble[i:j].sum())/n if valid else np.nan,rc4_volume_proxy_mm3_per_cm2=vol/area if valid and (nc==0 or nc>=5) else np.nan,rc4_volume_support_count=nc,rc4_pixel_area_mm2=pxarea))
    p=pd.concat([prof.reset_index(drop=True),pd.DataFrame(result)],axis=1)
    # Preserve original physics series as legacy; add explicitly edge-safe presentation tracks.
    for name in ['O_orientation_strength','bubble_elongation_median','bubble_area_mm2_median','bubble_eq_diameter_mm_median']:
        if name in p:p['rc4_display_'+name]=p[name].where(p.rc4_window_valid)
    return p,obj

def augment(out,r,support,bubble,summary):
    s=summary['summary'];cfg=summary['config']
    if int(s['rc4_center_support_pixels'])!=int(support.sum()):raise ValueError('Support count differs from detector summary')
    pitch=float(cfg['pixel_size_um']);expected=(pitch/10000.)*((r.d1-r.d0)/support.shape[0]*100.)
    if not np.isclose(expected,s['rc4_pixel_area_cm2'],rtol=1e-8):raise ValueError('Area scale inconsistent with detector')
    pp=out/'bubble_physics_profiles_rc3.csv';op=out/'bubble_object_table_rc3.csv'
    p,o=quantify(pd.read_csv(pp),pd.read_csv(op),support,bubble,r.d0,r.d1,pitch,s['rc4_side_margin_effective_px'])
    p.to_csv(pp,index=False);o.to_csv(op,index=False)
    qc=dict(DataID=r.DataID,nominal_x_pitch_um=pitch,audited_y_pitch_um=(r.d1-r.d0)/support.shape[0]*1e6,side_margins_px=s['rc4_side_margin_effective_px'],legacy_side_margins_px=s['rc4_side_margin_original_px'],center_support_pixels=int(support.sum()),valid_windows=int(p.rc4_window_valid.sum()),invalid_windows=int((~p.rc4_window_valid).sum()),density_status_counts=p.rc4_density_status.value_counts().to_dict(),median_density_cm2=float(p.rc4_density_bubbles_cm2.median()),geometry_assumption='horizontal pixel pitch nominal; vertical pixel pitch from audited depth mapping')
    (out/'bubble_area_qc.json').write_text(json.dumps(qc,indent=2))
    print('[AREA CENSUS]',qc,flush=True)
