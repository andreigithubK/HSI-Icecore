"""Standalone depth-synchronized canvas viewer, with native-coordinate trace endpoints."""
from pathlib import Path
import base64,json
import numpy as np
import pandas as pd
from PIL import Image
from calibrate import plan_table
HERE=Path(__file__).resolve().parent

def uri(p): return 'data:image/png;base64,'+base64.b64encode(p.read_bytes()).decode()
def table_rows(df,cols):
    a=df.reindex(columns=cols);return json.loads(a.to_json(orient='values',double_precision=12))
OPT=['depth_center_m','background_visible','bubble_visible','background_nir']
BUB=['depth_center_m','rc4_density_bubbles_cm2','rc4_projected_bubble_fraction','rc4_volume_proxy_mm3_per_cm2','rc4_center_support_fraction','rc4_display_O_orientation_strength','bubble_count_per_cm_depth_edge_safe']
LAYS=['depth_center_m','angle_image_deg','polarity','review_status','x0_px','x1_px','y0_px','y1_px','detection_route','candidate_id']

def write_view(path,items,title,note,density_label='Bubbles/cm² usable area'):
    # JSON embedded as JS literal, with no remote resources.
    if not items:
        path.write_text('<!doctype html><meta charset="utf-8"><h1>No complete segment available</h1><p>Inspect science_status.csv and worker logs.</p>');return path
    txt=(HERE/'synced_template.html').read_text()
    data=json.dumps(items,allow_nan=False,separators=(',',':')).replace('</','<\\/')
    import html
    txt=txt.replace('__TITLE__',html.escape(title)).replace('__NOTE__',html.escape(note)).replace('__DATA__',data).replace('__DENSITY__',json.dumps(density_label))
    path.write_text(txt);return path

def build(root,ids):
    items=[];p=plan_table().query('deepest20').sort_values('d0')
    for r in p[p.DataID.isin(ids)].itertuples(index=False):
        d=root/'scans'/r.DataID
        if not (d/'complete.json').exists():continue
        a=pd.read_csv(d/'optical_profiles_5mm.csv');b=pd.read_csv(d/'bubble_physics_profiles_rc3.csv');l=pd.read_csv(d/'tilted_layer_candidates_topbottom.csv');flag=d/'HDR_flags.png';plain=d/'HDR.png'
        w,h=Image.open(flag).size
        if (w,h)!=(r.c1-r.c0,r.r1-r.r0) or Image.open(plain).size!=(w,h):raise ValueError('Viewer image geometry mismatch')
        items.append(dict(id=r.DataID,section=r.Tube_Section,top=r.d0,bottom=r.d1,w=w,h=h,step=(r.d1-r.d0)/h,flag=uri(flag),plain=uri(plain),opt=table_rows(a,OPT),bubble=table_rows(b,BUB),layers=table_rows(l,LAYS)))
    return write_view(root/'RC4_last20_depth_synced.html',items,'ALHIC-2501 · RC4 v12 · synchronized measured viewer','Measured v12 products. Physical gaps and excluded windows remain blank. Gamma 2.1 and red saturation markers are display only. Density uses exact detector centre support and nominal horizontal pitch; layers are candidates, not confirmed geology. Section images horizontally enlarged; all vertical coordinates are physical depth.')
