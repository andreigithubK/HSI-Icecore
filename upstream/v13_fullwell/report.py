#!/usr/bin/env python3
"""Self-contained measured review and concatenated scientific tables, with explicit missing-scan coverage."""
from pathlib import Path
import argparse,base64,html,io,json,gzip
import numpy as np,pandas as pd
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from calibrate import plan_table
TARGET=(306.8,326.8)

def imguri(p):return 'data:image/png;base64,'+base64.b64encode(p.read_bytes()).decode()
def ploturi(fig):
    f=io.BytesIO();fig.savefig(f,format='png',dpi=120,bbox_inches='tight');plt.close(fig);return 'data:image/png;base64,'+base64.b64encode(f.getvalue()).decode()
def dl(p):
    if not p.is_file():return ''
    mime='application/gzip' if p.suffix=='.gz' else 'text/csv';return f'<a download="{html.escape(p.name)}" href="data:{mime};base64,{base64.b64encode(p.read_bytes()).decode()}">{html.escape(p.name)}</a>'
def safe(p):return pd.read_csv(p) if p.is_file() else pd.DataFrame()
def plot_scan(d,r):
    opt=safe(d/'optical_profiles_5mm.csv');bp=safe(d/'bubble_physics_profiles_rc3.csv');lay=safe(d/'tilted_layer_candidates_topbottom.csv');spec=safe(d/'section_spectrum.csv')
    f,ax=plt.subplots(1,6,figsize=(15,7),sharey=True)
    for axis,df,cols,title,xlabel in [(ax[0],opt,[('background_visible','Visible'),('background_nir','NIR'),('bubble_visible','Bubble visible')],'Calibrated optical response','Relative response'),(ax[1],bp,[('rc4_density_bubbles_cm2','Edge-safe')],'Bubble density','Bubbles/cm² usable area'),(ax[2],bp,[('rc4_projected_bubble_fraction','Edge-safe')],'Projected bubble area','Area fraction'),(ax[3],bp,[('rc4_volume_proxy_mm3_per_cm2','Edge-safe')],'Bubble volume proxy','mm³/cm² usable area'),(ax[4],bp,[('rc4_display_O_orientation_strength','Strength')],'Orientation strength','Unitless')]:
        for c,label in cols:
            if c in df and 'depth_center_m' in df:axis.plot(df[c],df.depth_center_m,lw=.8,label=label)
        axis.set(title=title,xlabel=xlabel);axis.grid(alpha=.2);axis.tick_params(labelsize=8)
        if axis.lines:axis.legend(fontsize=7,loc='best')
    if not lay.empty:
        for polarity,g in lay.groupby('polarity'):ax[5].scatter(g.angle_image_deg,g.depth_center_m,s=5,alpha=.6,label=polarity)
        ax[5].legend(fontsize=7)
    ax[5].set(title='Tilted candidates',xlabel='Image angle (°)');ax[5].grid(alpha=.2);ax[0].set_ylabel('Physical depth (m)');ax[0].set_ylim(r.d1,r.d0);f.suptitle(f'{r.DataID} · {r.Tube_Section} · depth-aligned science tracks');f.tight_layout();tracks=ploturi(f)
    f,ax=plt.subplots(figsize=(8,3));
    for col,lab in [('background_median_of_bins','Bubble-excluded background'),('bubble_median_of_bins','Bubble pixels')]:
        if col in spec:ax.plot(spec.wavelength_nm,spec[col],lw=1,label=lab)
    ax.set(xlabel='Wavelength (nm)',ylabel='Relative calibrated optical response',title='Section spectrum: median of valid 5 mm bins');ax.grid(alpha=.2)
    if ax.lines:ax.legend(fontsize=8)
    f.tight_layout();return tracks,ploturi(f)

def segment_preview(out,r):
    d=out/'scans'/r.DataID;tr,sp=plot_scan(d,r);flag=d/'HDR_flags.png';plain=d/'HDR.png';reg=out/'panels'/r.DataID/'registration.png'
    h=f"""<!doctype html><meta charset="utf-8"><title>RC4 v12 {r.DataID}</title><style>body{{font:15px system-ui;max-width:1400px;margin:auto;padding:18px}}img{{max-width:100%}}.cols{{display:grid;grid-template-columns:250px 1fr;gap:16px}}.ice{{max-height:85vh;overflow:auto}}[hidden]{{display:none!important}}</style><h1>{r.DataID} · {r.Tube_Section}</h1><p>Linear panel-calibrated detector and layer search. Relative optical response, not absolute transmissivity. Gamma 2.1 for display only.</p><div class="cols"><div><label><input type="checkbox" checked onchange="document.getElementById('flag').hidden=!this.checked;document.getElementById('plain').hidden=this.checked"> Red saturation overlay</label><div class="ice"><img id="flag" src="{imguri(flag)}"><img id="plain" hidden src="{imguri(plain)}"></div></div><div><img src="{tr}"><img src="{sp}">"""
    if reg.exists():h+=f'<details><summary>Measured reference panel registration</summary><img src="{imguri(reg)}"></details>'
    for name in ('bubble_object_table_rc3.csv','bubble_physics_profiles_rc3.csv','optical_profiles_5mm.csv','tilted_layer_candidates_topbottom.csv','section_spectrum.csv','spectra_5mm.csv.gz'):h+=dl(d/name)
    f=d/'segment_review.html';f.write_text(h+'</div></div>');return f

def overview_plot(out,plan,st):
    f,axes=plt.subplots(1,6,figsize=(15,8),sharey=True)
    tracks=[('optical_profiles_5mm.csv','background_visible','Visible response','Relative response'),('optical_profiles_5mm.csv','background_nir','NIR response','Relative response'),('bubble_physics_profiles_rc3.csv','rc4_density_bubbles_cm2','Bubble density','Bubbles/cm² usable area'),('bubble_physics_profiles_rc3.csv','rc4_projected_bubble_fraction','Bubble area','Area fraction'),('bubble_physics_profiles_rc3.csv','rc4_volume_proxy_mm3_per_cm2','Volume proxy','mm³/cm² usable area')]
    for ax,(fn,col,title,label) in zip(axes,tracks):
        for r in plan.itertuples():
            d=out/'scans'/r.DataID;status='radiometric_status' if fn=='optical_profiles_5mm.csv' else 'bubble_status';want='PROVISIONAL_PASS' if status=='radiometric_status' else 'PASS'
            if st.get(r.DataID,{}).get(status)!=want:continue
            df=safe(d/fn)
            if col in df and 'depth_center_m' in df:
                q=df[df.depth_center_m.between(*TARGET)].sort_values('depth_center_m')
                if q.empty:continue
                y=q.depth_center_m.to_numpy();x=q[col].to_numpy(dtype=float,copy=True);gap=np.r_[False,np.diff(y)>.05];x[gap]=np.nan;ax.plot(x,y,color='#236b86',lw=.7)
        ax.set(title=title,xlabel=label);ax.grid(alpha=.2)
    for r in plan.itertuples():
        if st.get(r.DataID,{}).get('layer_status')!='PASS':continue
        df=safe(out/'scans'/r.DataID/'tilted_layer_candidates_topbottom.csv')
        if not df.empty:
            for pol,g in df[df.depth_center_m.between(*TARGET)].groupby('polarity'):axes[5].scatter(g.angle_image_deg,g.depth_center_m,s=3,alpha=.45,color='#bb672b' if pol.startswith('bright') else '#447f9d')
    axes[5].set(title='Tilted candidates',xlabel='Image angle (°)');axes[5].grid(alpha=.2);axes[0].set_ylabel('Depth (m)');axes[0].set_ylim(TARGET[1],TARGET[0]);f.suptitle('Deepest 20 m – measured segment tracks, gaps preserved');f.tight_layout();return ploturi(f)

def combine(out,plan,st):
    fields=[('bubble_object_table_rc3.csv','bubble_status','PASS','rc3_depth_m'),('bubble_physics_profiles_rc3.csv','bubble_status','PASS','depth_center_m'),('tilted_layer_candidates_topbottom.csv','layer_status','PASS','depth_center_m'),('optical_profiles_5mm.csv','radiometric_status','PROVISIONAL_PASS','depth_center_m'),('spectra_5mm.csv.gz','radiometric_status','PROVISIONAL_PASS','depth_center_m'),('section_spectrum.csv','radiometric_status','PROVISIONAL_PASS',None),('strict_depth_map_rc3.csv','bubble_status','PASS',None)]
    manifest=[]
    for name,k,ok,depth in fields:
        parts=[];ids=[]
        for r in plan.itertuples(index=False):
            fp=out/'scans'/r.DataID/name
            if st.get(r.DataID,{}).get(k)!=ok or not fp.is_file():continue
            df=pd.read_csv(fp);df.insert(0,'RC4_scan_id',r.DataID);df.insert(1,'RC4_section_id',r.Tube_Section)
            if depth in df:df=df[df[depth].between(*TARGET)]
            parts.append(df);ids.append(r.DataID)
        if parts:
            dest=out/('last20_'+name);pd.concat(parts,ignore_index=True).to_csv(dest,index=False);manifest.append(dict(product=dest.name,scans=len(ids),rows=sum(len(x) for x in parts),missing=sorted(set(plan.DataID)-set(ids))))
    (out/'product_manifest.json').write_text(json.dumps(manifest,indent=2));return manifest

def report(out,assemble=True):
    plan=plan_table().query('deepest20').sort_values('d0');ss=safe(out/'science_status.csv');cc=safe(out/'calibration_status.csv');st={r['DataID']:r for r in ss.to_dict('records')} if not ss.empty else {}; cal={r['DataID']:r for r in cc.to_dict('records')} if not cc.empty else {}
    manifest=combine(out,plan,st) if assemble else []
    intervals=sorted((max(TARGET[0],r.d0),min(TARGET[1],r.d1)) for r in plan.itertuples() if st.get(r.DataID,{}).get('bubble_status')=='PASS');union=[]
    for a,b in intervals:
        if not union or a>union[-1][1]:union.append([a,b])
        else:union[-1][1]=max(union[-1][1],b)
    covered=sum(b-a for a,b in union);gate=json.loads((out/'calibration_gate.json').read_text()) if (out/'calibration_gate.json').exists() else {}
    h=['<!doctype html><html lang="en"><meta charset="utf-8"><title>ALHIC-2501 deepest 20 m review</title><style>body{font:15px/1.5 system-ui;color:#193340;max-width:1400px;margin:25px auto;padding:0 18px}h1,h2,h3{line-height:1.2}img{max-width:100%;height:auto}table{border-collapse:collapse;font-size:13px}td,th{padding:6px;border-bottom:1px solid #ccd7dc;text-align:left}section{border-top:1px solid #c6d2da;margin:32px 0;padding-top:20px}.sample{max-height:75vh;overflow:auto;border:1px solid #c6d2da}.sample img[hidden]{display:none}.sample img{display:block;height:auto;max-width:none;width:100%}.cols{display:grid;grid-template-columns:minmax(120px,230px) minmax(0,1fr);gap:16px;align-items:start}a{color:#126a8f;margin-right:12px;overflow-wrap:anywhere}button{padding:6px 10px;cursor:pointer} .note{color:#435966;font-size:13px}</style><h1>ALHIC-2501 · deepest 20 m · RC4 v12</h1><p>Target interval 306.8–326.8 m; 22 intersecting selected sections, full native ROIs retained. Combined tables clip depth-indexed products to the target interval, without filling gaps. Section spectra describe the full ROI. Top+bottom only.</p><p>Radiometric values use fixed HSIUM-2195 gain, acquisition-specific same-panel transfer, dark subtraction and nominal exposure. They are <b>relative optical responses</b>, not absolute reflectance or transmissivity. Gamma 2.1 and common anchor 60 DN affect display only. Red = native DN4095 in at least one band; magenta = other RGB rejection. Preview-only gain estimates are excluded from strict spectra. Bandwise medians preserve signed measurements. Bubble detection, bubble contrast statistics, and coherent multiscale layer search use strict linear calibrated inputs. Preview-only gain estimates never enter feature extraction. Layer candidates are 2D image features, not geological identifications.</p>',f'<p>Native bubble coverage within requested interval: {covered:.3f} m of 20 m (union of processed ROI intervals). Registration control gate: {html.escape(str(gate.get("control_gate","not run")))}. All auto-calibration passes are provisional until overlays reviewed.</p>']
    summary=[]
    for r in plan.itertuples():
        q=st.get(r.DataID,{});c=cal.get(r.DataID,{});summary.append(dict(DataID=r.DataID,section=r.Tube_Section,top=round(r.d0,5),bottom=round(r.d1,5),bubble=q.get('bubble_status','NOT_RUN'),radiometric=q.get('radiometric_status','NOT_RUN'),layer=q.get('layer_status','NOT_RUN'),strict_bands=c.get('strict_bands',''),calibration=c.get('calibration_status','NOT_RUN')))
    h.append(pd.DataFrame(summary).to_html(index=False));h.append('<h2>Calibration review</h2>');q=safe(out/'auto_manual_qc.csv');h.append(q.to_html(index=False) if not q.empty else '<p>No control results.</p>')
    h.append('<p>'+dl(out/'auto_manual_qc.csv')+dl(out/'coefficients.csv')+dl(out/'panel_status.csv')+dl(out/'calibration_status.csv')+'</p>')
    if manifest:
        h.append('<h2>Product coverage</h2>'+pd.DataFrame(manifest).to_html(index=False));h.append('<h2>Depth-aligned overview</h2><img src="'+overview_plot(out,plan,st)+'">')
    for r in plan.itertuples(index=False):
        d=out/'scans'/r.DataID;p=out/'panels'/r.DataID;q=st.get(r.DataID,{});h.append(f'<section><h2>{html.escape(r.Tube_Section)} · {r.DataID} · {r.d0:.5f}–{r.d1:.5f} m</h2>')
        h.append('<p class="note">'+html.escape(str(q))+'</p>')
        if (p/'registration.png').is_file():h.append('<details><summary>Actual reference-panel registration</summary><img loading="lazy" src="'+imguri(p/'registration.png')+'"></details>')
        coef=safe(out/'coefficients.csv');coef=coef[coef.DataID.eq(r.DataID)] if 'DataID' in coef else pd.DataFrame()
        if not coef.empty:
            f,ax=plt.subplots(figsize=(8,2.6));ax.plot(coef.wavelength_nm,coef.strict_transfer,label='Strict measured transfer');ax.plot(coef.wavelength_nm,coef.preview_transfer,label='Preview transfer',ls='--',alpha=.6);ax.set(xlabel='Wavelength (nm)',ylabel='Signal ratio to reference',title='Same-panel transfer');ax.grid(alpha=.2);ax.legend(fontsize=8);h.append('<details><summary>Panel spectral transfer</summary><img loading="lazy" src="'+ploturi(f)+'"></details>')
        h.append('<div class="cols"><div>');flag=d/'HDR_flags.png';plain=d/'HDR.png';legacy=d/'layer_detector_source_HDR.png'
        if flag.is_file() and plain.is_file():
            uid=r.DataID;h.append(f'<label><input type="checkbox" checked onchange="document.getElementById(\'{uid}-flag\').hidden=!this.checked;document.getElementById(\'{uid}-plain\').hidden=this.checked"> Saturation overlay</label><div class="sample"><img id="{uid}-flag" loading="lazy" src="{imguri(flag)}" alt="Measured HSI, flagged"><img id="{uid}-plain" hidden loading="lazy" src="{imguri(plain)}" alt="Measured HSI, unflagged"></div>')
        elif legacy.is_file():h.append('<p>Calibration held; no radiometric preview available.</p><div class="sample"><img loading="lazy" src="'+imguri(legacy)+'"></div>')
        h.append('</div><div>')
        if any((d/f).is_file() for f in ['optical_profiles_5mm.csv','bubble_physics_profiles_rc3.csv','tilted_layer_candidates_topbottom.csv']):
            tr,sp=plot_scan(d,r);h.append(f'<img loading="lazy" src="{tr}"><img loading="lazy" src="{sp}">')
        else:h.append('<p>No scientific product available for this section.</p>')
        for fn in ['optical_profiles_5mm.csv','bubble_physics_profiles_rc3.csv','tilted_layer_candidates_topbottom.csv','section_spectrum.csv','strict_depth_map_rc3.csv','spectra_5mm.csv.gz']:h.append(dl(d/fn))
        h.append('<p class="note">Full object table and full-resolution images are also included in the data archive.</p></div></div></section>')
    p=out/'RC4_last20_measured_review.html';p.write_text(''.join(h)+'</html>');print('[REPORT]',p,flush=True);return p
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path,required=True);args=ap.parse_args();report(args.out)
