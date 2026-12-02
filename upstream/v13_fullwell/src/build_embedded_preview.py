#!/usr/bin/env python3
"""Build verified measured-data preview. Never fabricates HSI imagery or spectra."""
from pathlib import Path
from io import BytesIO
import base64,html,json
import numpy as np,pandas as pd
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from rc4_geometry import Geometry

ROOT=Path(__file__).resolve().parent.parent
OUT=ROOT/'RC4_FULL_TOPBOTTOM_measured_preview.html'

def chart(func):
 fig,ax=plt.subplots(figsize=(8,3.1),dpi=145);func(ax)
 fig.tight_layout();mem=BytesIO();fig.savefig(mem,format='png');plt.close(fig)
 return 'data:image/png;base64,'+base64.b64encode(mem.getvalue()).decode()

def main():
 audit=pd.read_csv(ROOT/'data/Maine_ROI_depth_audit_snapshot.csv')
 selection=pd.read_csv(ROOT/'data/RC3_prior_topbottom_selection.csv')
 selection=selection.query('light_mode == "top_plus_bottom"').copy()
 chosen=selection[selection.status=='selected'].merge(audit,on='DataID')
 layer=pd.read_csv(ROOT/'example_real/HSIUM-2216_legacy_layer_candidates.csv')
 obj=pd.read_csv(ROOT/'example_real/HSIUM-2216_object_comparison.csv')
 profile=pd.read_csv(ROOT/'example_real/HSIUM-2216_profile_comparison.csv')
 src=ROOT/'example_real/HSIUM-2216_section340_real_HSI_stretch.png'
 img=Image.open(src)
 img_data='data:image/png;base64,'+base64.b64encode(src.read_bytes()).decode()
 target=audit.loc[audit.DataID=='HSIUM-2216'].iloc[0];geom=Geometry.from_audit(target)

 def inventory(ax):
  good=chosen[chosen['Geometry snapshot']=='GEOMETRY_PASS']
  blocked=chosen[chosen['Geometry snapshot']!='GEOMETRY_PASS']
  ax.scatter(good['TopDepth (m)'],np.zeros(len(good)),s=14,label=f'Geometry pass ({len(good)})')
  ax.scatter(blocked['TopDepth (m)'],np.ones(len(blocked)),s=25,marker='x',label=f'Blocked ({len(blocked)})')
  ax.axvspan(306.8,326.8,alpha=.11,label='Deepest 20 m')
  ax.set_xlabel('ALHIC-2501 depth (m)');ax.set_ylabel('Geometry status (0=pass, 1=blocked)')
  ax.set_yticks([0,1]);ax.grid(alpha=.18);ax.legend(loc='upper left',fontsize=8)

 def angle(ax):
  obj.plot.scatter(x='depth_m_existing',y='normalized_angle_deg',s=.12,alpha=.12,ax=ax)
  ax.set_xlabel('Depth in prior RC3 object export (m)')
  ax.set_ylabel('Normalized object angle (degrees)')
  ax.grid(alpha=.15)

 def elong(ax):
  good=obj[np.isfinite(obj.normalized_elongation)&(obj.normalized_elongation<8)]
  ax.hist(good.normalized_elongation,bins=np.linspace(1,8,65))
  ax.set_xlabel('Normalized bubble-object elongation (dimensionless)')
  ax.set_ylabel('Measured object count');ax.grid(alpha=.15)

 def layers(ax):
  t=layer.sort_values('response_display_units',ascending=False).head(25)
  colors=np.where(t.polarity.eq('dark_band'),'#386a85','#a97834')
  ax.scatter(t.intercept_y_px,t.angle_image_deg,s=np.maximum(10,2*t.response_display_units),c=colors,alpha=.7)
  ax.set_xlabel('Prior preview row (pixels, not RC4 ROI depth)')
  ax.set_ylabel('Image angle (degrees)');ax.grid(alpha=.18)

 panels=[('Top+bottom selection vs depth',inventory),('Measured bubble-object orientation · section 340',angle),('Measured object elongation · section 340',elong),('Measured tilted candidates · prior preview',layers)]
 figures=''.join('<section><h3>'+html.escape(name)+'</h3><img src="'+chart(fn)+'" alt="Measured diagnostic chart"></section>' for name,fn in panels)
 columns=['candidate_id','polarity','intercept_y_px','angle_image_deg','response_display_units','positive_column_fraction']
 tab=layer[columns].sort_values('response_display_units',ascending=False).head(20).round(3).to_html(index=False,classes='metric')
 data_json={
  'candidate_csv':layer.to_csv(index=False),
  'object_csv':obj.to_csv(index=False),
  'selection_csv':selection.to_csv(index=False),
 }
 # Embed literal CSV using JSON for no-network browser downloads.
 js=json.dumps(data_json).replace('<','\\u003c')
 document=f'''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>ALHIC-2501 RC4 · full-well top+bottom evidence preview</title>
<style>body{{font:15px/1.52 system-ui,-apple-system,Arial;background:#f5f7fa;color:#1c3040;margin:0}}header{{background:#153c53;color:#fff;padding:23px max(22px,calc((100% - 1160px)/2))}}main{{max-width:1160px;padding:20px;margin:auto}}h1{{font-size:25px;margin:0 0 5px}}h2{{font-size:18px;margin:24px 0 8px}}h3{{font-size:15px}}.sub{{opacity:.85}}.cols{{display:grid;grid-template-columns:1fr 1fr;gap:14px}}section{{background:white;border:1px solid #dfe6ee;padding:12px;border-radius:7px;min-width:0}}section img{{width:100%;height:auto}}.frame{{max-height:75vh;overflow:auto;background:#121e28;display:inline-block;border:2px solid #c2d3dc}}.frame img{{width:370px;max-width:100%;height:auto}}.inline{{display:inline-flex;gap:9px;flex-wrap:wrap}}button{{background:#186b8f;color:white;border:0;border-radius:5px;padding:9px 13px;cursor:pointer}}table{{border-collapse:collapse;font-size:12px;max-width:100%}}td,th{{padding:5px 8px;border-bottom:1px solid #e4e7eb;text-align:right}}.table-scroll{{overflow:auto}}.note{{padding:10px 0;border-top:1px solid #d8e1e6;margin-top:17px}}.head-metrics{{display:flex;gap:10px;flex-wrap:wrap;margin-top:12px}}.metric{{background:#fff;border:1px solid #dfe7eb;padding:10px 15px;border-radius:6px}}.head-metrics strong{{display:block;font-size:22px}}@media(max-width:730px){{.cols{{grid-template-columns:1fr}}}}</style></head>
<body><header><h1>ALHIC-2501 · RC4 full-well scientific package</h1><div class="sub">Top+bottom acquisition only · 17 November 2026 · measured-data evidence preview</div></header><main>
<div class="head-metrics"><div class="metric"><strong>{len(selection)}</strong>planned top+bottom sections</div><div class="metric"><strong>{len(chosen)}</strong>selected acquisitions</div><div class="metric"><strong>{int((chosen['Geometry snapshot']=='GEOMETRY_PASS').sum())}</strong>geometry-pass acquisitions</div><div class="metric"><strong>{int((chosen['Geometry snapshot']!='GEOMETRY_PASS').sum())}</strong>blocked selected acquisitions</div></div>
<h2>Interpretation and release boundary</h2><p>This file contains <b>actual measured HSI imagery, RC3 object measurements, and image-layer candidate data</b> for top+bottom HSIUM-2216, plus the audited full-well metadata selection. It is not a claim that a new full-well RC4 run has completed. Native spectra and recomputed bubble-excluded top+bottom profiles will appear after the bundled runner executes on Jetstream.</p>
<p>All processing is top+bottom only, including tilted layers. The reference target is HSIUM-2195 top+bottom (RC4 v1.3g) and remains <b>provisional</b> pending spatial uniformity QA. Relative reference-normalized signal is not certified absolute ice transmissivity.</p>
<h2>Full-well coverage and measured sample diagnostics</h2><div class="cols">{figures}</div>
<h2>Actual top+bottom HSI image · ALHIC2501-340, HSIUM-2216</h2>
<div class="frame"><img src="{img_data}" alt="Real acquired ice-core HSI RGB proxy at section340"></div>
<p><b>Native measurement provenance:</b> this is an earlier RC3 HSI preview of size {img.width}×{img.height} px, not a synthetic image. Its source coordinates were built before the revised ROI audit. The corrected ROI is {geom.roi_tuple()} with expected size {geom.roi_width}×{geom.roi_height} px and audited usable depth {geom.roi_depth_bounds()[0]:.5f}–{geom.roi_depth_bounds()[1]:.5f} m. Because those dimensions disagree, old candidate pixel positions are <b>not mapped to RC4 corrected depths</b>. The production script re-renders from native data and refuses to map incompatible images.</p>
<h2>Measured layer-candidate table · prior preview (unvalidated)</h2><p>Image angles are uncalibrated 2D angles; candidate contrast does not establish geological layers. Bubble object normalization in the figures is a prior RC3 derived measurement and has not been re-registered under RC4 coordinates.</p>
<div class="table-scroll">{tab}</div>
<h2>Export the displayed evidence</h2><div class="inline"><button onclick="download('candidate_csv','HSIUM-2216_legacy_candidates.csv')">Layer candidates CSV</button><button onclick="download('object_csv','HSIUM-2216_prior_measured_objects.csv')">Measured objects CSV</button><button onclick="download('selection_csv','ALHIC2501_topbottom_selection.csv')">Full-well top+bottom selection CSV</button></div>
<div class="note"><b>QC remaining:</b> confirm zero-based/one-based pixel origin and inclusive/exclusive ROI endpoint convention; validate HSIUM-2195 v1.3g reference registration; regenerate native images/masks on corrected ROI; review geometric exclusions; validate bubble/tilt features against their actual images. No bottom-only images or measurements appear in this RC4 preview.</div>
</main><script>const DATA={js};function download(k,n){{const b=new Blob([DATA[k]],{{type:'text/csv;charset=utf-8'}});const u=URL.createObjectURL(b);const a=document.createElement('a');a.href=u;a.download=n;a.click();URL.revokeObjectURL(u)}}</script></body></html>'''
 OUT.write_text(document,encoding='utf-8')
 print(OUT,OUT.stat().st_size)

if __name__=='__main__':main()
