#!/usr/bin/env python3
"""Brief read-only historical benchmark: published v6.1 vs independent RMCA viewer.
Viewer-level comparison only, not object-level sensitivity or absolute calibration validation.
"""
import argparse, base64, csv, hashlib, html, io, json, re
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OLD_BUBBLE=['rc4_center_support_fraction','rc4_density_bubbles_cm2','rc4_projected_bubble_fraction','rc4_valid_bubble_count','rc4_usable_projected_area_cm2','rc4_display_bubble_eq_diameter_mm_median','rc4_display_bubble_area_mm2_median','rc4_display_bubble_elongation_median','O_orientation_angle_deg_from_vertical','rc4_display_O_orientation_strength','rc4_volume_proxy_mm3_per_cm2']
OLD_OPTICAL=['relative_optical_index_550_700','bubble_background_visible_ratio','background_visible','bubble_visible','background_nir','bubble_nir','background_red','bubble_red','background_nir_visible_ratio']
PRIMARY=['rc4_density_bubbles_cm2','rc4_projected_bubble_fraction','rc4_display_bubble_eq_diameter_mm_median','rc4_display_O_orientation_strength','background_visible','relative_optical_index_550_700']
ANGLE='O_orientation_angle_deg_from_vertical'
def block(text,name):
 m=re.search(r'<script\b[^>]*\bid="'+re.escape(name)+r'"[^>]*>(.*?)</script>',text,re.S)
 if not m:raise ValueError('Missing JSON block '+name)
 return json.loads(m.group(1))
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read_old(p):
 t=p.read_text(encoding='utf8');b=block(t,'profile-data');o=block(t,'optical-data');g=block(t,'linked-data');out={}
 for did,section,lamps,rows in b:
  if did in out:raise ValueError('Duplicate historical DataID '+did)
  geom=g['geometry'].get(did)
  out[did]=dict(id=did,section=section,lamps=lamps,bubble=rows,optical=o.get(did,[]),geometry=geom,layers=g.get('layers',{}).get(did,[]))
 return out

def read_new(p):
 d=block(p.read_text(encoding='utf8'),'data')
 if d.get('preview'):raise ValueError('Use verified live viewer, not preview')
 out={s['id']:s for s in d['sections']}
 if len(out)!=len(d['sections']):raise ValueError('Duplicate new DataID')
 return out,list(d['bubbleFields']),list(d['opticalFields']),d['depth']

def nearest(a,b):
 k=np.searchsorted(b,a);lo=np.clip(k-1,0,len(b)-1);hi=np.clip(k,0,len(b)-1)
 return np.where(abs(a-b[lo])<=abs(a-b[hi]),lo,hi)

def match_depth(a,b,tol):
 # Mutually nearest native measurement windows; never interpolate/reuse.
 a=np.asarray(a,float);b=np.asarray(b,float)
 if not len(a) or not len(b):return np.array([],int),np.array([],int)
 if not (np.isfinite(a).all() and np.isfinite(b).all() and np.all(np.diff(a)>0) and np.all(np.diff(b)>0)):raise ValueError('Nonfinite or nonmonotonic depth grid')
 j=nearest(a,b);i=np.arange(len(a));ok=(nearest(b,a)[j]==i)&(abs(a-b[j])<=tol+1e-12)
 return i[ok],j[ok]

def number(x):
 return float(x) if x is not None else np.nan

def compare_rows(old,new,old_fields,new_fields,typ,did,regime,lo,tol):
 if not old or not new:return []
 a=[r for r in old if r[0]>=lo];b=[r for r in new if r[0]>=lo]
 if not a or not b:return []
 i,j=match_depth([r[0] for r in a],[r[0] for r in b],tol)
 fields=[f for f in old_fields if f in new_fields]
 out=[]
 for x,y in zip(i,j):
  u,v=a[x],b[y]
  for f in fields:
   # support is a diagnostic even in invalid density windows; science values require both valid.
   if typ=='bubble':
    if f!='rc4_center_support_fraction' and not (u[1] in (0,1) and v[1]=='PASS'):continue
   elif not (u[1] in (5,7) and (v[1] is True or str(v[1]).lower() in ('true','1','1.0'))):continue
   p,q=number(u[2+old_fields.index(f)]),number(v[2+new_fields.index(f)])
   if not (np.isfinite(p) and np.isfinite(q)):continue
   delta=q-p
   if f==ANGLE:delta=(delta+90)%180-90
   out.append(dict(DataID=did,regime=regime,track=typ,field=f,old_depth_m=u[0],new_depth_m=v[0],old=p,new=q,delta=delta,old_status=u[1]))
 return out

def summarize(pairs):
 rows=[]
 if pairs.empty:return pd.DataFrame()
 for (scope,regime,track,f),g in pairs.groupby(['scope','regime','track','field'],sort=True):
  a=g.old.to_numpy();b=g.new.to_numpy();d=g.delta.to_numpy();positive=(a>0)&(b>0)
  rows.append(dict(scope=scope,regime=regime,track=track,field=f,sections=g.DataID.nunique(),pairs=len(g),old_median=np.median(a),new_median=np.median(b),median_delta=np.median(d),MAE=np.mean(abs(d)),RMSE=np.sqrt(np.mean(d*d)),median_ratio=np.median(b[positive]/a[positive]) if positive.any() and f!=ANGLE else np.nan,pearson=np.corrcoef(a,b)[0,1] if len(g)>1 and np.std(a)>0 and np.std(b)>0 and f!=ANGLE else np.nan,max_depth_offset_mm=1000*np.max(abs(g.old_depth_m-g.new_depth_m))))
 return pd.DataFrame(rows)

def plot(pairs,out):
 p=pairs[pairs.scope.eq('last20')];fields=[f for f in PRIMARY if f in set(p.field)]
 if not fields:return None
 fig,axes=plt.subplots(len(fields),1,figsize=(11,2.15*len(fields)),sharex=True,squeeze=False,layout='constrained')
 for ax,f in zip(axes[:,0],fields):
  a=p[p.field.eq(f)];
  for k,(_,g) in enumerate(a.groupby('DataID')):
   g=g.sort_values('new_depth_m');ax.plot(g.old_depth_m,g.old,'.',ms=1.8,alpha=.65,color='#0072b2',label='Historical v6.1' if k==0 else None);ax.plot(g.new_depth_m,g.new,'.',ms=1.8,alpha=.65,color='#d55e00',label='Independent RMCA' if k==0 else None)
  ax.set_ylabel(f.replace('rc4_display_','').replace('rc4_','').replace('_',' '),fontsize=9);ax.grid(alpha=.2);ax.legend(loc='upper right',fontsize=8)
 axes[-1,0].set_xlabel('Depth (m)');fig.suptitle('Last 20 m — matched measured windows; no gap interpolation');p=out/'last20_comparison.png';fig.savefig(p,dpi=150);plt.close(fig);return p

def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--old',type=Path,required=True);ap.add_argument('--new',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);ap.add_argument('--depth-tolerance-mm',type=float,default=2.5);a=ap.parse_args()
 if a.output.exists() or not 0<a.depth_tolerance_mm<=2.5:ap.error('Fresh output and tolerance in (0,2.5] mm required')
 old=read_old(a.old);new,bf,of,depth=read_new(a.new);cut=depth[1]-20;common=sorted(set(old)&set(new));tol=a.depth_tolerance_mm/1000
 if not common:raise ValueError('No common acquisition IDs')
 geom=[];pairs=[]
 for did in common:
  u,v=old[did],new[did];meta=v['meta'];lamps=f"{float(meta['TopLight']):g}/{float(meta['BottomLight']):g}"
  if u['section']!=meta['Tube_Section'] or u['lamps']!=lamps:raise ValueError('Different acquisition identity/settings: '+did)
  g=u['geometry'];geom.append(dict(DataID=did,regime=v['regime'],section=u['section'],new_top=v['d0'],new_bottom=v['d1'],old_top=g[1] if g else np.nan,old_bottom=g[2] if g else np.nan,top_delta_mm=1000*(v['d0']-g[1]) if g else np.nan,bottom_delta_mm=1000*(v['d1']-g[2]) if g else np.nan,old_layers=len(u['layers']),new_layers=len(v['layers']),last20=v['d1']>=cut))
  for scope,lo in [('full',-np.inf),('last20',cut)]:
   for typ,fo,fn in [('bubble',OLD_BUBBLE,bf),('optical',OLD_OPTICAL,of)]:
    rows=compare_rows(u[typ],v[typ],fo,fn,typ,did,v['regime'],lo,tol)
    for r in rows:r['scope']=scope
    pairs.extend(rows)
 df=pd.DataFrame(pairs)
 if df.empty:raise ValueError('No valid matched profile values')
 a.output.mkdir();g=pd.DataFrame(geom);s=summarize(df);g.to_csv(a.output/'section_geometry.csv',index=False);s.to_csv(a.output/'benchmark_metrics.csv',index=False);df.to_csv(a.output/'matched_values.csv.gz',index=False,compression='gzip')
 result=dict(status='COMPARISON_ONLY',old_sha256=sha(a.old),new_sha256=sha(a.new),old_sections=len(old),new_sections=len(new),common_sections=len(common),old_only=len(set(old)-set(new)),new_only=len(set(new)-set(old)),common_last20=int(g.last20.sum()),last20_start_m=cut,depth_tolerance_mm=a.depth_tolerance_mm,matched_field_values_full=int(df.scope.eq('full').sum()),matched_field_values_last20=int(df.scope.eq('last20').sum()),max_abs_top_delta_mm=float(g.top_delta_mm.abs().max()) if g.top_delta_mm.notna().any() else None,max_abs_bottom_delta_mm=float(g.bottom_delta_mm.abs().max()) if g.bottom_delta_mm.notna().any() else None,old_layer_candidates_common=int(g.old_layers.sum()),new_layer_candidates_common=int(g.new_layers.sum()))
 (a.output/'benchmark_summary.json').write_text(json.dumps(result,indent=2,allow_nan=False));p=plot(df,a.output)
 primary=s[s.field.isin(PRIMARY)&s.scope.eq('last20')];img='' if p is None else '<img style="max-width:100%" src="data:image/png;base64,'+base64.b64encode(p.read_bytes()).decode()+'">'
 (a.output/'benchmark_review.html').write_text('<!doctype html><meta charset="utf-8"><title>RC4 historical comparison</title><style>body{font:15px system-ui;max-width:1250px;margin:30px auto}table{border-collapse:collapse}td,th{border:1px solid #ddd;padding:5px}img{display:block}</style><h1>RC4 historical numerical benchmark</h1><p>Comparison only; historical results are not ground truth. Paired valid profile windows, same DataID, mutually nearest depths; optical results stratified by new calibration regime. Layer counts are not candidate matches. No raw object matching, no interpolation or absolute radiometry claims.</p><pre>'+html.escape(json.dumps(result,indent=2))+'</pre>'+img+'<h2>Last 20 m — primary measurements</h2>'+primary.to_html(index=False,float_format=lambda v:f'{v:.5g}')+'<h2>All metrics by scope and regime</h2>'+s.to_html(index=False,float_format=lambda v:f'{v:.5g}'),encoding='utf8')
 print(json.dumps(result,indent=2));print('Last 20 m:',primary.to_string(index=False))
if __name__=='__main__':main()
