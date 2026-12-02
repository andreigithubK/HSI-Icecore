#!/usr/bin/env python3
"""Frozen v13 provenance and low-support inventory checks, inherited from v14."""
import hashlib
import geometry_pilot as g
from geometry_pilot import s, np, pd, Path, require
HERE=Path(__file__).resolve().parent
STATUS='rc4_density_status'
EXTRA=['rc4_display_bubble_eq_diameter_mm_median','rc4_display_bubble_area_mm2_median','O_orientation_bubble_count']
HOLD_GEOM={'HSIUM-1548','HSIUM-1883','HSIUM-1931'}
BASE_COUNTS={'PASS':35951,'LOW_SUPPORT':15287,'EDGE_EXCLUDED':4040}
REF=s.read(HERE/'reference.json')

def readcsv(p):return pd.read_csv(p,low_memory=False,float_precision='round_trip')
def digest(a):return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
def coord_digest(o):
    z=o[['row_px','col_px']].to_numpy(dtype=np.int64);o2=np.column_stack([z,g.truth(o.rc4_valid_census_object).astype(np.int64)]);return digest(o2[np.lexsort((o2[:,1],o2[:,0]))].astype('<i8'))
def compare_columns(a,b,cols):
    require(len(a)==len(b),'Profile length mismatch')
    for c in cols:
        require(c in a and c in b,'Missing column '+c)
        if pd.api.types.is_numeric_dtype(a[c]) and pd.api.types.is_numeric_dtype(b[c]):
            require(np.allclose(a[c].to_numpy(float),b[c].to_numpy(float),rtol=1e-10,atol=1e-10,equal_nan=True),'Profile mismatch '+c)
        else:require(a[c].fillna('').astype(str).equals(b[c].fillna('').astype(str)), 'Profile mismatch '+c)

def verify_inputs(code,root):
    p,_=s.load_engine(code,root);ctx=s.read(root/'context.json');m=s.read(root/'_batch/rc4/reprocessing_manifest.json')['input_hashes'];config=Path(ctx['config']);require(p.sha(config)==m['new_config'],'Frozen config changed');cfg=s.read(config)
    require(p.sha(Path(cfg['metadata_csv']))==m['new_operational_csv'],'Frozen operational metadata changed');require(p.sha(Path(ctx['native_args']['noise_params']))==m['noise_params'],'Frozen noise params changed');require(float(cfg['detector']['threshold_mad'])==.7 and cfg['detector']['no_core_mask_auto'],'Unexpected baseline detector')
    for name,sha in m['engine_tree'].items():require(p.sha(code/'engine'/name)==sha,'Engine changed: '+name)
    for name,sha in REF['v13_review_sha256'].items():require(p.sha(root/'review'/name)==sha,'Archived v13 review changed: '+name)
    return p,cfg

def selection(b,st):
    require(len(b)==55278 and b[STATUS].value_counts().to_dict()==BASE_COUNTS,'v13 measured window inventory changed');require(not b.duplicated(['RC4_scan_id','depth_center_m']).any(),'Duplicate depth key')
    require(st.DataID.is_unique and st.science_state.value_counts().to_dict()=={'PROVISIONAL_PASS':277,'FROZEN_REUSED':22,'HOLD':10},'v13 status inventory changed')
    low=b[b[STATUS].eq('LOW_SUPPORT')].groupby('RC4_scan_id').size().rename('original_low_windows');q=st.merge(low,left_on='DataID',right_index=True,how='inner',validate='one_to_one')
    q['action']=np.where(q.science_state.eq('FROZEN_REUSED'),'KEEP_FROZEN_V12_1',np.where(q.DataID.isin(HOLD_GEOM),'HOLD_DEPTH_SCALE','RUN_NIR_D'))
    require(q.action.value_counts().to_dict()=={'RUN_NIR_D':145,'KEEP_FROZEN_V12_1':4,'HOLD_DEPTH_SCALE':1},'Fallback scan inventory changed');require(q.groupby('action').original_low_windows.sum().to_dict()=={'RUN_NIR_D':15274,'KEEP_FROZEN_V12_1':9,'HOLD_DEPTH_SCALE':4},'Fallback window inventory changed')
    return q

