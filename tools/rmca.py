#!/usr/bin/env python3
"""Full-well radiometric metadata consistency audit (no native science run)."""
import argparse, base64, csv, hashlib, html, io, json, math, os, sys, time, subprocess
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from types import SimpleNamespace

ROOT=Path(__file__).resolve().parents[1]
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
os.environ['MPLBACKEND']='Agg'
sys.path.insert(0,str(ROOT))
import numpy as np
import pandas as pd

SETTINGS=('TopLight','BottomLight','Exposure','FrameRate')
PANELS=('white','grey50','dark_grey')

def config_key(r):
    v=tuple(float(r[k]) for k in SETTINGS)
    if not all(math.isfinite(x) and x>0 for x in v):raise ValueError('Nonpositive/nonfinite top+bottom settings')
    return v

def clean(o):
    if isinstance(o,dict):return {k:clean(v) for k,v in o.items()}
    if isinstance(o,(list,tuple)):return [clean(v) for v in o]
    if isinstance(o,np.generic):return clean(o.item())
    if isinstance(o,float) and not math.isfinite(o):return None
    return o

def write(p,o):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    q=p.with_suffix(p.suffix+'.tmp');q.write_text(json.dumps(clean(o),indent=2,allow_nan=False,default=str)+'\n');q.replace(p)

def sha(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def read_raw_metadata(p):
    if p.suffix.lower()=='.csv':
        with p.open(newline='',encoding='utf-8-sig') as f:
            reader=csv.DictReader(f)
            if len(set(reader.fieldnames))!=len(reader.fieldnames):raise ValueError('Duplicate literal metadata headers')
            return list(reader)
    if p.suffix.lower() in ('.ods','.xlsx'):
        t=pd.read_excel(p,header=None,dtype=str).fillna('')
        names=t.iloc[0].tolist(); keep=[i for i,n in enumerate(names) if str(n).strip()]
        cols=[names[i] for i in keep]
        if len(set(cols))!=len(cols):raise ValueError('Duplicate literal metadata headers')
        return [dict(zip(cols,r)) for r in t.iloc[1:,keep].itertuples(index=False,name=None)]
    raise ValueError('Expected ODS, XLSX or CSV')

def geometry_audit(rows,well,root,selection):
    from rc4_general.metadata_aliases import normalize_markers
    from rc4_general.planner import prepare
    ids=Counter(str(r.get('DataID','')).strip() for r in rows)
    records=[]
    for i,raw in enumerate(rows):
        if str(raw.get('CoreID','')).strip()!=well:continue
        did=str(raw.get('DataID','')).strip(); rec=dict(raw,source_record=i+1,geometry_status='HOLD',geometry_reason='')
        try:
            if ids[did]!=1:raise ValueError('Duplicate DataID in original metadata')
            r=normalize_markers(raw)
            p=prepare([r],well,root,None,True,'metadata')[0]
            rec.update(p,geometry_status=p['status'],geometry_reason=p['reason'])
        except Exception as e:rec['geometry_reason']=str(e)
        records.append(rec)
    if not records:raise ValueError('No matching well records')
    counts=Counter(r.get('Tube_Section') for r in records if r['geometry_status']=='READY')
    for r in records:
        sec=r.get('Tube_Section');did=r.get('DataID')
        r['selection_status']='NOT_ELIGIBLE'
        if r['geometry_status']=='READY':
            r['selection_status']=('SELECTED' if selection[sec]==did else 'ALTERNATIVE') if sec in selection else ('SELECTED' if counts[sec]==1 else 'HOLD_MULTIPLE_ACQUISITIONS')
    for sec,did in selection.items():
        if not any(r.get('Tube_Section')==sec and r.get('DataID')==did and r['selection_status']=='SELECTED' for r in records):raise ValueError('Explicit selection not eligible: '+str((sec,did)))
    return records

def measure_job(r,d):
    """Measure each native scan once, no full cube load."""
    import spectral
    from PIL import Image
    sys.path.insert(0,str(ROOT/'upstream/v13_fullwell'))
    from register import register,quicklook,overlay
    from measure_panels import measure_scan
    from render_gamma_pilot import wavelengths_nm,check_image
    spectral.settings.envi_support_nonlowercase_params=True
    d=Path(d);d.mkdir(parents=True,exist_ok=False)
    stem=r['DirName'];hdr=Path(r['hsi_scan_dir'])/'capture'/(stem+'.hdr');dark=hdr.with_name('DARKREF_'+hdr.name)
    im=spectral.open_image(str(hdr));di=spectral.open_image(str(dark));w=wavelengths_nm(im)
    check_image(im,w);check_image(di,w)
    if len(w)!=224 or di.shape[1:]!=im.shape[1:]:raise ValueError('Native grid or DARKREF shape unsupported')
    rgb,rs,cs=quicklook(im,int(r['r0']),w);rois=register(rgb,rs,cs)
    for q in rois.itertuples():
        if not (0<=q.row0<q.row1<=r['r0'] and 0<=q.col0<q.col1<=im.shape[1]):raise ValueError('Panel outside reference margin')
    if set(rois.panel)!=set(PANELS) or len(rois)!=3:raise ValueError('Expected three panels')
    rois.to_csv(d/'rois.csv',index=False);overlay(rgb,rois,rs,cs,d/'registration.png')
    t=measure_scan(SimpleNamespace(**dict(r,Exposure=float(r['Exposure']),configuration='top_plus_bottom')),rois,w)
    if len(t)!=672 or t.duplicated(['panel','band']).any():raise ValueError('Incomplete measured panel grid')
    t.to_csv(d/'spectra.csv',index=False)
    write(d/'metadata_evidence.json',{'DataID':r['DataID'],'metadata':{k:r.get(k) for k in ('CoreID','DirName','PxDimensions',*SETTINGS)},'header':str(hdr),'header_sha256':sha(hdr),'dark_header_sha256':sha(dark),'panel_source':'automatic_proposal'})
    return str(d)

def cohort_scores(t):
    """Median per-band log response relative to same-configuration cohort."""
    x=t[t.wavelength_nm.between(430,960)&t.usable.astype(bool)&(t.signal_per_exposure>0)].copy()
    x['log_response']=np.log(x.signal_per_exposure)
    med=x.groupby(['panel','band']).log_response.median().rename('cohort_log')
    x=x.join(med,on=['panel','band']);x['residual']=x.log_response-x.cohort_log
    scores=x.groupby(['DataID','panel']).residual.agg(['median','count']).reset_index()
    scores.loc[scores['count']<20,'median']=np.nan
    scores['ratio']=np.exp(scores['median']);return scores

def classify_cohort(scores,did,n):
    """New audit-only thresholds: robust dispersion with 10% log floor, 2x extreme."""
    v=scores[scores.DataID.eq(did)].set_index('panel'); flags=[];extreme=[];ratios={}
    for panel in PANELS:
        if panel not in v.index or not np.isfinite(v.loc[panel,'median']):continue
        a=scores[scores.panel.eq(panel)]['median'].dropna().to_numpy();value=float(v.loc[panel,'median']);ratios[panel]=float(np.exp(value))
        center=float(np.median(a));mad=1.4826*float(np.median(np.abs(a-center)))
        if len(a)>=3 and abs(value-center)>max(4*mad,math.log(1.1)):flags.append(panel)
        if abs(value)>math.log(2):extreme.append(panel)
    if n<3 or len(ratios)<2:return 'HOLD_INSUFFICIENT_COHORT',ratios
    if len(extreme)>=2 or len(flags)>=2:return 'HOLD_RADIOMETRIC_OUTLIER',ratios
    if flags or extreme:return 'REVIEW_SINGLE_PANEL',ratios
    return 'CONSISTENT',ratios

def choose_anchor(scores,eligible,explicit=None):
    if explicit is not None:
        if explicit not in eligible:raise ValueError('Explicit anchor not measurable in configuration')
        return explicit
    q=scores[scores.DataID.isin(eligible)].dropna(subset=['median']).copy();q['distance']=q['median'].abs()
    z=q.groupby('DataID').distance.agg(['median','count']);z=z[z['count']>=2]
    if z.empty:raise ValueError('No supported group anchor candidate')
    return z.sort_values(['median'],kind='stable').index[0]

def group_calibrate(rows,measured,d,meta_hash,explicit_anchor):
    from calibration_audit import anchor_standard,audit_ratios,inspect_settings
    from run_raw_section import grid
    sys.path.insert(0,str(ROOT/'upstream/v13_fullwell'))
    from calibrate import coefficients
    d.mkdir(parents=True,exist_ok=True)
    ids=[r['DataID'] for r in rows if r['DataID'] in measured]; rowmap={r['DataID']:r for r in rows}
    if not ids:return [],None
    t=pd.concat([pd.read_csv(measured[i]/'spectra.csv') for i in ids],ignore_index=True)
    # Never compare mismatched wavelength grids, even within same settings.
    w=t[t.DataID.eq(ids[0])&t.panel.eq('white')].sort_values('band').wavelength_nm.to_numpy()
    for did in ids:
        for panel in PANELS:
            v=t[t.DataID.eq(did)&t.panel.eq(panel)].sort_values('band');q=v.wavelength_nm.to_numpy()
            if not np.array_equal(v.band.to_numpy(),np.arange(224)) or len(q)!=len(w) or not np.allclose(q,w,rtol=0,atol=1e-8):raise ValueError('Wavelength grid mismatch in configuration; split by instrument before comparing')
    scores=cohort_scores(t);scores.to_csv(d/'cohort_scores.csv',index=False)
    flags={i:classify_cohort(scores,i,len(ids)) for i in ids}
    candidates=[i for i in ids if flags[i][0]=='CONSISTENT']
    anchor=choose_anchor(scores,ids,explicit_anchor) if explicit_anchor else choose_anchor(scores,candidates) if candidates else None
    statuses=[];base=None
    if anchor:base=anchor_standard(t,anchor);base.to_csv(d/'provisional_common_gain.csv',index=False)
    for did in ids:
        r=rowmap[did];s={'DataID':did,'cohort_status':flags[did][0],'cohort_ratios':flags[did][1],'status':'HOLD_METADATA_REVIEW','anchor':anchor,'anchor_basis':'explicit' if explicit_anchor else 'automatic_candidate','selection_status':r['selection_status']}
        if anchor:
            z=audit_ratios(t,anchor,did);s.update(inspect_settings(rowmap,anchor,did,z));z.to_csv(measured[did]/'transfer.csv',index=False)
            try:
                c=coefficients(did,z,base);det,layer=grid(base,c);c.to_csv(measured[did]/'provisional_coefficients.csv',index=False);s.update(strict_bands=int(c.strict_band.sum()),detector_grid_supported=True,layer_grid_supported=True)
            except ValueError as e:s.update(coefficient_error=str(e),detector_grid_supported=False,layer_grid_supported=False)
        if s['cohort_status']!='CONSISTENT' or (anchor and flags[anchor][0]!='CONSISTENT') or s.get('large_same_settings_scale_discrepancy'):s['status']='HOLD_METADATA_REVIEW'
        elif not anchor or s.get('coefficient_error') or not s.get('detector_grid_supported'):s['status']='HOLD_CALIBRATION'
        elif not explicit_anchor:s['status']='HOLD_ANCHOR_REVIEW'
        elif r['selection_status']!='SELECTED':s['status']='HOLD_SELECTION'
        else:s['status']='REVIEW_REQUIRED'
        statuses.append(s)
    write(d/'calibration_audit.json',{'status':'REVIEW_REQUIRED','production_calibration':False,'anchor':anchor,'metadata_sha256':meta_hash,'scans':statuses,'scope':'within nominal configuration only; cross-group scale not established'})
    return statuses,anchor

def make_plot(d,rows,statuses,anchor):
    import matplotlib.pyplot as plt
    pos={r['DataID']:i for i,r in enumerate(rows)};fig,ax=plt.subplots(figsize=(min(18,max(8,len(rows)*.13)),4.5))
    for panel,marker in zip(PANELS,['o','s','^']):
        a=[(pos[s['DataID']],s.get('cohort_ratios',{}).get(panel)) for s in statuses];a=[(i,v) for i,v in a if v is not None]
        if a:ax.scatter(*zip(*a),label=panel,s=18,marker=marker)
    ax.axhline(1,color='black',ls='--',lw=1);ax.set(yscale='log',ylabel='Response / same-configuration cohort',xlabel='Acquisition order',title=d.name+' — provisional cohort audit');ax.grid(alpha=.2);ax.legend(loc='best')
    if len(rows)<=30:ax.set_xticks(range(len(rows)),[r['DataID'] for r in rows],rotation=65,ha='right')
    for s in statuses:
        if s['cohort_status']!='CONSISTENT':ax.axvline(pos[s['DataID']],color='grey',alpha=.25)
    fig.tight_layout();fig.savefig(d/'cohort.png',dpi=140);plt.close(fig)
    if anchor:
        fig,ax=plt.subplots(figsize=(min(18,max(8,len(rows)*.13)),4.5))
        for panel,marker in zip(PANELS,['o','s','^']):
            a=[(pos[s['DataID']],v['median']) for s in statuses for v in s.get('panel_summary',[]) if v['panel']==panel and v['count']>=20 and v['median'] is not None and np.isfinite(v['median'])]
            if a:ax.scatter(*zip(*a),label=panel,s=18,marker=marker)
        ax.axhline(1,color='black',ls='--',lw=1);ax.set(yscale='log',ylabel='Measured response / anchor response',xlabel='Acquisition order',title=d.name+' — anchor '+anchor);ax.grid(alpha=.2);ax.legend(loc='best')
        if len(rows)<=30:ax.set_xticks(range(len(rows)),[r['DataID'] for r in rows],rotation=65,ha='right')
        fig.tight_layout();fig.savefig(d/'anchor_transfer.png',dpi=140);plt.close(fig)

def embed(p,thumb=False):
    if thumb:
        from PIL import Image
        with Image.open(p) as im:
            im.thumbnail((500,400));b=io.BytesIO();im.convert('RGB').save(b,format='JPEG',quality=82)
        return 'data:image/jpeg;base64,'+base64.b64encode(b.getvalue()).decode()
    return 'data:image/png;base64,'+base64.b64encode(p.read_bytes()).decode()

def report(out,records,groups):
    esc=lambda x:html.escape(str(x if x is not None else ''))
    fields=['DataID','Tube_Section',*SETTINGS,'geometry_status','geometry_reason','selection_status','panel_status','group','cohort_status','calibration_status','strict_bands','reason']
    body=['<!doctype html><meta charset="utf-8"><title>RC4 RMCA full-well audit</title><style>body{font:14px system-ui;margin:24px}table{border-collapse:collapse;width:100%}td,th{padding:6px;border-bottom:1px solid #ccc;text-align:left}th{position:sticky;top:0;background:#eee;color:#222}img{max-width:100%}details{margin:8px 0}input{padding:8px;width:340px}</style><h1>RC4 full-well radiometric metadata consistency audit</h1><p>Measured panel diagnostics, not production calibration. Automatic registrations and group references require review. No science cube processed.</p>']
    for d,rows,statuses,anchor in groups:
        body+=['<h2>'+esc(d.name)+'</h2><p>Configuration '+esc(config_key(rows[0]))+'; anchor '+esc(anchor)+'</p>']
        if (d/'cohort.png').exists():body+=['<img src="'+embed(d/'cohort.png')+'">']
        if (d/'anchor_transfer.png').exists():body+=['<img src="'+embed(d/'anchor_transfer.png')+'">']
    body+=['<h2>Acquisition manifest</h2><input id="q" placeholder="Filter by ID, section, status or reason"><table id="manifest"><thead><tr>'+''.join('<th>'+esc(k)+'</th>' for k in fields)+'</tr></thead><tbody>']
    for r in records:body+=['<tr>'+''.join('<td>'+esc(r.get(k,''))+'</td>' for k in fields)+'</tr>']
    body+=['</tbody></table><script>q.oninput=()=>{for(const r of document.querySelectorAll("#manifest tbody tr"))r.hidden=!r.innerText.toLowerCase().includes(q.value.toLowerCase())}</script><h2>Measured panel registrations (expand)</h2>']
    for r in records:
        p=out/'measurements'/str(r['source_record'])/'registration.png'
        if p.exists():body+=['<details><summary>'+esc(r['DataID'])+' · '+esc(r.get('calibration_status'))+'</summary><img src="'+embed(p,True)+'"></details>']
    (out/'rmca_review.html').write_text('\n'.join(body))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--metadata',type=Path,required=True);p.add_argument('--hsi-root',type=Path,required=True);p.add_argument('--well-id',required=True);p.add_argument('--anchor',required=True,help='Explicit known anchor for its nominal configuration');p.add_argument('--selection',type=Path,help='Optional JSON mapping section to selected DataID');p.add_argument('--workers',type=int,default=12);p.add_argument('--output',type=Path,required=True);p.add_argument('--geometry-only',action='store_true')
    a=p.parse_args();meta,root,out=[v.expanduser().resolve() for v in (a.metadata,a.hsi_root,a.output)]
    if a.workers<1 or not root.is_dir() or not meta.is_file():p.error('Invalid workers or input paths')
    if out.exists() or any(out==x or out in x.parents or x in out.parents for x in (meta,root,ROOT)):p.error('Fresh disjoint output required')
    selection=json.loads(a.selection.read_text()) if a.selection else {};t0=time.monotonic();mh=sha(meta);rows=geometry_audit(read_raw_metadata(meta),a.well_id,root,selection)
    out.mkdir(parents=True);write(out/'source_provenance.json',{'commit':subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),'sha256':{str(p.relative_to(ROOT)):sha(p) for p in [Path(__file__).resolve(),ROOT/'tools/calibration_audit.py',ROOT/'tools/run_raw_section.py',ROOT/'rc4_general/planner.py',ROOT/'rc4_general/metadata_aliases.py',*[ROOT/'upstream/v13_fullwell'/x for x in ('register.py','measure_panels.py','render_gamma_pilot.py','calibrate.py')]]}});write(out/'run_inputs.json',{'metadata':str(meta),'metadata_sha256':mh,'hsi_root':str(root),'well_id':a.well_id,'anchor':a.anchor,'workers':a.workers,'selection':selection,'geometry_only':a.geometry_only,'audit_thresholds':'4 robust MAD with ln(1.1) floor, 2x extreme, >=2 panels, >=3 acquisitions; provisional diagnostic only'})
    ready=[r for r in rows if r['geometry_status']=='READY'];print('[GEOMETRY]',dict(Counter(r['geometry_status'] for r in rows)),flush=True)
    for r in rows:r.update(panel_status='NOT_RUN',calibration_status='HOLD_GEOMETRY' if r['geometry_status']=='HOLD' else 'NOT_RUN',reason=r['geometry_reason'])
    pd.DataFrame(rows).to_csv(out/'geometry_manifest.csv',index=False)
    groups=[];measured={}
    if not a.geometry_only:
        with ProcessPoolExecutor(max_workers=a.workers) as pool:
            futures={pool.submit(measure_job,r,out/'measurements'/str(r['source_record'])):r for r in ready}
            for j,f in enumerate(as_completed(futures),1):
                r=futures[f];did=r['DataID']
                try:measured[did]=Path(f.result());r['panel_status']='MEASURED'
                except Exception as e:r.update(panel_status='HOLD_PANEL',calibration_status='HOLD_PANEL',reason=str(e))
                print(f'[PANEL {j}/{len(ready)}] {did} {r["panel_status"]} elapsed={time.monotonic()-t0:.1f}s',flush=True)
        by={}
        for r in ready:by.setdefault(config_key(r),[]).append(r)
        for j,(key,rs) in enumerate(sorted(by.items()),1):
            rs.sort(key=lambda r:(float(r['d0']),r['DataID']));d=out/'groups'/f'G{j:03d}';d.mkdir(parents=True)
            explicit=a.anchor if any(r['DataID']==a.anchor for r in rs) else None
            for r in rs:r['group']=d.name
            try:
                statuses,anchor=group_calibrate(rs,measured,d,mh,explicit)
                # Compatible with existing single-section command; links are relative, no copied raw data.
                panels=d/'panels';panels.mkdir(exist_ok=True)
                for r in rs:
                    did=r['DataID']
                    if did in measured:(panels/did).symlink_to(os.path.relpath(measured[did],panels),target_is_directory=True)
                lookup={s['DataID']:s for s in statuses}
                for r in rs:
                    if r['DataID'] in lookup:
                        s=lookup[r['DataID']];r.update(cohort_status=s['cohort_status'],calibration_status=s['status'],strict_bands=s.get('strict_bands'),reason=s.get('coefficient_error') or (s['cohort_status'] if s['cohort_status']!='CONSISTENT' else s['status'] if s['status']!='REVIEW_REQUIRED' else 'Visual approval required'))
                make_plot(d,rs,statuses,anchor);groups.append((d,rs,statuses,anchor))
            except Exception as e:
                for r in rs:
                    if r['panel_status']=='MEASURED':r.update(calibration_status='HOLD_GROUP',reason=str(e))
                print('[GROUP HOLD]',d.name,str(e),flush=True);groups.append((d,rs,[],None))
    pd.DataFrame(rows).to_csv(out/'acquisition_manifest.csv',index=False)
    summary={'status':'AUDIT_COMPLETE_REVIEW_REQUIRED','production_calibration':False,'records':len(rows),'geometry':dict(Counter(r['geometry_status'] for r in rows)),'panels':dict(Counter(r['panel_status'] for r in rows)),'calibration':dict(Counter(r['calibration_status'] for r in rows)),'groups':len(groups),'elapsed_s':time.monotonic()-t0,'anchor_measured':a.anchor in measured,'metadata_sha256':mh}
    write(out/'summary.json',summary);report(out,rows,groups);print(json.dumps(summary,indent=2));print('[REPORT]',out/'rmca_review.html',flush=True)
    return 0
if __name__=='__main__':raise SystemExit(main())
