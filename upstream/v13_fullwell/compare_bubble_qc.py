"""Measured v10.1 reference versus v12 output; use different units explicitly."""
from pathlib import Path
import json
import pandas as pd
HERE=Path(__file__).resolve().parent

def build(root):
    base=pd.read_csv(HERE/'baseline_width_qc.csv');rows=[]
    for r in base.itertuples(index=False):
        d=root/'scans'/r.DataID;rec={'DataID':r.DataID,'v12_status':'NOT_COMPLETE'}
        if (d/'complete.json').exists():
            q=json.loads((d/'bubble_area_qc.json').read_text());p=pd.read_csv(d/'bubble_physics_profiles_rc3.csv');o=pd.read_csv(d/'optical_profiles_5mm.csv');valid=p[p.rc4_window_valid];interior=o[o.rc4_optical_edge_safe];nrows=(interior.crop_row1_exclusive-interior.crop_row0).sum();rec.update(v12_status='COMPLETE',v12_median_density_bubbles_cm2=valid.rc4_density_bubbles_cm2.median(),v12_median_legacy_count_per_cm_depth=valid.bubble_count_per_cm_depth_edge_safe.median(),v12_median_projected_fraction=valid.rc4_projected_bubble_fraction.median(),v12_median_support_fraction=valid.rc4_center_support_fraction.median(),v12_valid_density_windows=len(valid),v12_excluded_density_windows=len(p)-len(valid),v12_interior_background_rows_ge20_pct=100*interior.background_rows_ge20_mask_pixels.sum()/nrows if nrows else float('nan'),v12_side_left_px=q['side_margins_px'][0],v12_side_right_px=q['side_margins_px'][1])
        rows.append(rec)
    base.merge(pd.DataFrame(rows),on='DataID',validate='one_to_one').to_csv(root/'bubble_reference_comparison.csv',index=False)
