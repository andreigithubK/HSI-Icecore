#!/usr/bin/env python3
"""Create a new, self-contained RC4 HTML report from ACTUAL fresh Jetstream HSI outputs.
No synthetic science images/curves. Nothing is shown as a measurement unless a
fresh native file exists. The result is suitable for offline scientific review.
"""
from __future__ import annotations
import argparse,base64,html,io,json
from pathlib import Path
import numpy as np,pandas as pd
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def chart_image(df,xkey,series,xlabel,ylabel):
 fig,ax=plt.subplots(figsize=(9,2.4),dpi=130)
 for key,label in series:
  if key in df.columns:ax.plot(df[xkey],df[key],lw=1,label=label)
 ax.set_xlabel(xlabel);ax.set_ylabel(ylabel);ax.grid(alpha=.2)
 if ax.lines:ax.legend(fontsize=7,loc='best')
 fig.tight_layout();s=io.BytesIO();fig.savefig(s,format='png');plt.close(fig)
 return 'data:image/png;base64,'+base64.b64encode(s.getvalue()).decode('ascii')

def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--analysis',type=Path,required=True)
 p.add_argument('--roi-audit',type=Path,required=True)
 p.add_argument('--selection',type=Path,required=True)
 p.add_argument('--out',type=Path,required=True)
 p.add_argument('--max-images',type=int,default=8)
 a=p.parse_args()
 audit=pd.read_csv(a.roi_audit);sel=pd.read_csv(a.selection)
 selected=sel[(sel.light_mode=='top_plus_bottom')&(sel.status=='selected')].merge(audit,on='DataID')
 statuses=a.analysis/'full_core_status.csv'
 if not statuses.is_file():raise FileNotFoundError('Run the fresh scientific analysis first: '+str(statuses))
 st=pd.read_csv(statuses);ncompleted=sum(st.status.eq('completed'))
 combined=selected.merge(st[['DataID','status']],on='DataID',how='left')
 # Choose actual native scans in deepest 20m; do not substitute images from old RC3.
 deep=combined[combined['BottomDepth (m)']>306.8].sort_values('TopDepth (m)')
 candidates=[]
 for _,r in deep.iterrows():
  did=str(r.DataID);folder=a.analysis/'scans'/did
  if r.status=='completed' and (folder/'spectrum_topbottom.csv').is_file():candidates.append((r,folder))
 if len(candidates)>a.max_images:
  ix=np.unique(np.linspace(0,len(candidates)-1,a.max_images).round().astype(int));candidates=[candidates[i] for i in ix]
 cards=[]
 for r,folder in candidates:
  did=str(r.DataID)
  pngs=list((folder/'preview').glob(f'{did}*_preview_natural_hdr.png'))
  if len(pngs)!=1:continue
  with Image.open(pngs[0]) as im:
   orig=im.size
   rgb=im.convert('RGB');max_width=460
   if rgb.width>max_width:rgb=rgb.resize((max_width,round(max_width*rgb.height/rgb.width)))
   f=io.BytesIO();rgb.save(f,format='PNG',optimize=True)
   img='data:image/png;base64,'+base64.b64encode(f.getvalue()).decode('ascii')
  spectral=pd.read_csv(folder/'spectrum_topbottom.csv')
  sc=chart_image(spectral,'wavelength_nm',[('relative_reference_signal_median','Median'),('p25','P25'),('p75','P75')],
                 'Wavelength (nm)','Reference-normalized signal (relative)')
  profile=pd.read_csv(folder/'profile_5mm_topbottom.csv')
  series=[(c,c.split('_relative')[0].replace('_',' ')) for c in profile.columns if c.endswith('_relative_to_scan_median')]
  pr=chart_image(profile,'depth_center_m',series,'Depth (m)','Within-scan relative signal')
  layers=folder/'tilted_layer_candidates_topbottom.csv'
  nlayer=len(pd.read_csv(layers)) if layers.is_file() else 0
  cards.append(f'''<section><h3>{html.escape(did)} · {html.escape(str(r.Tube_Section))}</h3>
   <p>Corrected usable depth {float(r['ROI top depth (m)']):.5f}–{float(r['ROI bottom depth (m)']):.5f} m;
   native image {orig[0]}×{orig[1]} px; {nlayer} unvalidated tilted candidates</p>
   <div class="cols"><div class="image-frame"><img src="{img}" alt="Actual recomputed top+bottom HSI image {did}"></div>
   <div><img src="{sc}" alt="Actual measured HSI spectrum"><img src="{pr}" alt="Actual measured 5mm profile"></div></div></section>''')
 def fig_inventory():
  fig,ax=plt.subplots(figsize=(11,2.2),dpi=130)
  for status,marker in [('completed','o'),('partial','x'),('not_processed','+')]:
   rows=combined[combined.status.eq(status)]
   if len(rows):ax.scatter(rows['ROI top depth (m)'],np.zeros(len(rows)),s=15,marker=marker,label=f'{status} {len(rows)}')
  blocked=combined[combined['Geometry snapshot']!='GEOMETRY_PASS']
  if len(blocked):ax.scatter(blocked['TopDepth (m)'],np.ones(len(blocked)),marker='x',label=f'Geometry blocked {len(blocked)}')
  ax.axvspan(306.8,326.8,alpha=.1)
  ax.set_xlim(0,327);ax.set_ylim(-.5,1.5);ax.set_xlabel('ALHIC-2501 depth (m)');ax.set_ylabel('0: data / 1: blocked')
  ax.legend(fontsize=8,loc='upper left');ax.grid(alpha=.2);fig.tight_layout();out=io.BytesIO();fig.savefig(out,format='png');plt.close(fig)
  return 'data:image/png;base64,'+base64.b64encode(out.getvalue()).decode('ascii')
 statuscsv=st.to_csv(index=False)
 payload=json.dumps({'status':statuscsv}).replace('<','\\u003c')
 doc=f'''<!doctype html><html><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>ALHIC-2501 RC4 new native measurements</title>
 <style>body{{font:15px/1.5 system-ui;color:#193446;background:#f5f7fa;margin:0}}header{{background:#18465c;color:#fff;padding:21px max(25px,calc((100% - 1130px)/2))}}main{{max-width:1130px;margin:auto;padding:20px}}section{{background:white;border:1px solid #dce5e9;border-radius:6px;padding:14px;margin:18px 0}}h1{{font-size:23px}}h2{{font-size:18px}}h3{{font-size:16px}}.cols{{display:grid;grid-template-columns:minmax(230px,1fr) 2fr;gap:15px}}.cols img{{max-width:100%;height:auto}}.image-frame{{max-height:650px;overflow:auto;background:#17252e}}@media(max-width:700px){{.cols{{grid-template-columns:1fr}}}}</style></head>
 <body><header><h1>ALHIC-2501 · RC4 fresh native top+bottom results</h1><div>Recalculated from corrected PxDimensions + absolute depth endpoints</div></header><main>
 <p><strong>Processing status:</strong> {ncompleted}/{len(selected)} selected acquisition(s) fully completed. {sum(combined['Geometry snapshot']!='GEOMETRY_PASS')} selected scans blocked by geometry. No bottom-only comparisons.</p>
 <img style="width:100%" src="{fig_inventory()}" alt="Depth coverage of actual RC4 status">
 <p>All displayed strips, spectra, and 5 mm profiles below are derived from newly generated native HSI data. Spectra are relative reference-normalized signal, not absolute transmissivity. Tilted candidate image angles are not geological inclinations. HSIUM-2195 v1.3g target registration remains provisional.</p>
 <h2>Deepest 20 m — real recomputed scan evidence</h2>{''.join(cards) if cards else '<p>No completed deep-core native samples available. The scientific run has not supplied a measured image for this report.</p>'}
 <button onclick="exportCSV()">Export full-well status CSV</button>
 <p>Native per-section pixel/spectrum/object tables and high-resolution image viewers are in the same RC4 run output directory; this single HTML is a portable, image-embedded review excerpt.</p>
 <script>const D={payload};function exportCSV(){{let u=URL.createObjectURL(new Blob([D.status],{{type:'text/csv'}}));let a=document.createElement('a');a.href=u;a.download='RC4_full_core_status.csv';a.click();URL.revokeObjectURL(u)}}</script></main></body></html>'''
 a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(doc)
 print('[RC4 REPORT] self-contained real-image HTML:',a.out,'scans_embedded=',len(cards),flush=True)
if __name__=='__main__':main()
