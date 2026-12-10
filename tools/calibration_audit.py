#!/usr/bin/env python3
"""Standalone raw ENVI panel calibration audit; no historical input products."""
import argparse, base64, hashlib, html, json, math, re, sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pandas as pd
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from rc4_general.planner import load_metadata, safe_component, number, vector

PANELS = ('white', 'grey50', 'dark_grey')

def audit_ratios(t, anchor, scan):
    a = t[t.DataID.eq(anchor)][['panel','band','usable','signal_per_exposure']].rename(columns={'usable':'anchor_usable','signal_per_exposure':'anchor_signal'})
    z = t[t.DataID.eq(scan)].merge(a, on=['panel','band'], validate='one_to_one', how='left')
    if len(z)!=672 or z.anchor_usable.isna().any(): raise ValueError('Incomplete reference band grid')
    ok = z.usable & z.anchor_usable & (z.anchor_signal>0) & (z.signal_per_exposure>0)
    z['ratio'] = np.where(ok,z.signal_per_exposure/z.anchor_signal,np.nan)
    return z

def anchor_standard(t, anchor):
    a=t[t.DataID.eq(anchor)&t.panel.eq('white')].sort_values('band')
    if not np.array_equal(a.band.to_numpy(),np.arange(224)): raise ValueError('Incomplete white anchor')
    valid=a.usable.to_numpy(bool)&np.isfinite(a.signal_per_exposure)&(a.signal_per_exposure>0)
    return pd.DataFrame({'band':a.band,'wavelength_nm':a.wavelength_nm,'usable_common_gain':valid.astype(int),'common_gain_DN_per_unit_white_at_exposure1':np.where(valid,a.signal_per_exposure,np.nan)})

def inspect_settings(rows, anchor, scan, z):
    cols=('TopLight','BottomLight','Exposure','FrameRate')
    same=all(math.isclose(float(rows[anchor][k]),float(rows[scan][k]),rel_tol=0,abs_tol=1e-8) for k in cols)
    v=z[z.wavelength_nm.between(430,960)].groupby('panel').ratio.agg(['count','median'])
    supported=v[v['count']>=20]['median'].dropna()
    # New audit policy, not a change to scientific calibration or an inference of exposure.
    suspect=bool(same and len(supported)>=2 and (supported.lt(.5).all() or supported.gt(2).all()))
    return {'nominal_settings_equal':same,'large_same_settings_scale_discrepancy':suspect,'status':'HOLD_METADATA_REVIEW' if suspect else 'REVIEW_REQUIRED','panel_summary':v.reset_index().to_dict('records')}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--metadata',type=Path,required=True);p.add_argument('--hsi-root',type=Path,required=True)
    p.add_argument('--anchor',required=True);p.add_argument('--scan',action='append',required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--panel-rois',type=Path,help='Optional JSON mapping DataID to reviewed panel ROIs')
    a=p.parse_args()
    if a.anchor in a.scan or len(set(a.scan))!=len(a.scan):p.error('Use distinct anchor and transfer IDs')
    root=a.hsi_root.resolve();meta=a.metadata.resolve();out=a.output.resolve()
    if out.exists() or any(out==x or out in x.parents or x in out.parents for x in [root,meta]+([a.panel_rois.resolve()] if a.panel_rois else [])):p.error('Output must be new and disjoint from input paths')
    ids=[a.anchor,*a.scan];rows={}
    records=load_metadata(meta)
    for did in ids:
        safe_component(did,'DataID'); hit=[r for r in records if str(r.get('DataID','')).strip()==did]
        if len(hit)!=1:p.error('Missing/duplicate metadata: '+did)
        r=hit[0]; rows[did]=r
        for k in ('TopLight','BottomLight','Exposure','FrameRate'):
            if number(r[k],k)<=0:p.error(did+' is not eligible top+bottom')
    if len({str(r.get('CoreID','')).strip() for r in rows.values()})!=1:p.error('Different ice cores; review anchor applicability')
    import spectral
    from PIL import Image
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    sys.path.insert(0,str(ROOT/'upstream/v13_fullwell'))
    from register import register, quicklook, overlay, pixel_index
    from measure_panels import measure_scan
    from render_gamma_pilot import wavelengths_nm, check_image
    from calibrate import coefficients
    spectral.settings.envi_support_nonlowercase_params=True
    overrides=json.loads(a.panel_rois.read_text()) if a.panel_rois else {}
    out.mkdir(parents=True); tables=[]; images=[]; provenance=[]; w0=None
    def embed(path):return '<img src="data:image/png;base64,'+base64.b64encode(path.read_bytes()).decode()+'">'
    for did in ids:
        r=rows[did]; stem=safe_component(r['DirName'],'DirName');scan=(root/stem).resolve()
        if root not in scan.parents:raise ValueError('Scan escapes root')
        hdr=scan/'capture'/(stem+'.hdr'); dark=hdr.with_name('DARKREF_'+hdr.name)
        im=spectral.open_image(str(hdr));di=spectral.open_image(str(dark));w=wavelengths_nm(im)
        check_image(im,w);check_image(di,w)
        if di.shape[1:]!=im.shape[1:]:raise ValueError('DARKREF shape mismatch')
        if w0 is None:w0=w.copy()
        if not np.allclose(w,w0,rtol=0,atol=.01):raise ValueError('Anchor wavelength mismatch')
        top=pixel_index(vector(r['PxDimensions'],4,'PxDimensions')[0]);rgb,rs,cs=quicklook(im,top,w)
        d=out/'panels'/did;d.mkdir(parents=True)
        if did in overrides:
            boxes=overrides[did]
            if set(boxes)!=set(PANELS):raise ValueError('Expected three panels')
            q=[]
            for name,b in boxes.items():
                if len(b)!=4 or any(type(v)!=int for v in b):raise ValueError('Expected four native integer coordinates')
                y0,y1,x0,x1=b
                if not (0<=y0<y1<=top and 0<=x0<x1<=im.shape[1]):raise ValueError('Panel outside reference margin')
                q.append(dict(panel=name,row0=y0,row1=y1,col0=x0,col1=x1))
            rois=pd.DataFrame(q)
        else:rois=register(rgb,rs,cs)
        if (rois.row1>top).any():raise ValueError('Panel outside reference margin')
        rois.to_csv(d/'rois.csv',index=False);overlay(rgb,rois,rs,cs,d/'registration.png')
        rec=SimpleNamespace(DataID=did,DirName=stem,hsi_scan_dir=str(scan),Exposure=float(r['Exposure']),configuration='top_plus_bottom')
        t=measure_scan(rec,rois,w);t.to_csv(d/'spectra.csv',index=False);tables.append(t)
        fig,ax=plt.subplots(figsize=(10,4))
        for panel,g in t.groupby('panel'):ax.plot(g.wavelength_nm,g.signal_per_exposure,label=panel)
        ax.set(xlabel='Wavelength (nm)',ylabel='Dark-subtracted DN / exposure',title=did);ax.legend();ax.grid(alpha=.2);fig.tight_layout();fig.savefig(d/'spectra.png',dpi=140);plt.close(fig)
        images += ['<h2>'+html.escape(did)+'</h2>',embed(d/'registration.png'),embed(d/'spectra.png')]
        # Original scanner header/log evidence, not interpreted as a metadata correction.
        logs={f.name:f.read_text(errors='replace')[:16000] for f in sorted(hdr.parent.glob('*.log'))}
        evidence={'DataID':did,'metadata':{k:str(r.get(k,'')) for k in ('CoreID','DirName','TopLight','BottomLight','Exposure','FrameRate','PxDimensions')},'header':str(hdr),'header_sha256':hashlib.sha256(hdr.read_bytes()).hexdigest(),'dark_header_sha256':hashlib.sha256(dark.read_bytes()).hexdigest(),'envi_fields':{str(k):str(v) for k,v in im.metadata.items() if re.search('expos|integrat|gain|frame|light|shutter',str(k),re.I)},'capture_logs':logs,'panel_source':'user_supplied' if did in overrides else 'automatic_proposal'}
        (d/'metadata_evidence.json').write_text(json.dumps(evidence,indent=2));provenance.append(evidence)
    t=pd.concat(tables,ignore_index=True);t.to_csv(out/'panel_spectra.csv',index=False)
    base=anchor_standard(t,a.anchor);base.to_csv(out/'provisional_common_gain.csv',index=False)
    statuses=[]
    for did in ids:
        z=audit_ratios(t,a.anchor,did);d=out/'panels'/did;z.to_csv(d/'transfer.csv',index=False)
        s=inspect_settings(rows,a.anchor,did,z);s['DataID']=did
        try:
            c=coefficients(did,z,base);c.to_csv(d/'provisional_coefficients.csv',index=False)
            strict=c.strict_band.to_numpy(bool);u=base.usable_common_gain.to_numpy(bool);w=base.wavelength_nm.to_numpy();eligible=np.flatnonzero(u&(w>=550)&(w<=900));layer=np.flatnonzero(u&(w>=600)&(w<=750))
            det=eligible[np.linspace(0,len(eligible)-1,24).round().astype(int)] if len(eligible)>=24 else np.array([],int)
            s.update(strict_bands=int(strict.sum()),detector_grid_supported=bool(len(det)==24 and strict[det].all()),layer_grid_supported=bool(len(layer)>0 and strict[layer].all()))
        except ValueError as e:s.update(coefficient_error=str(e))
        fig,ax=plt.subplots(figsize=(10,4))
        for panel,g in z.groupby('panel'):ax.plot(g.wavelength_nm,g.ratio,label=panel)
        ax.axhline(1,color='black',ls='--');ax.set(xlabel='Wavelength (nm)',ylabel='Response / anchor response',title=did+' same-panel transfer');ax.legend();ax.grid(alpha=.2);fig.tight_layout();fig.savefig(d/'transfer.png',dpi=140);plt.close(fig)
        images += ['<h2>'+html.escape(did)+' transfer</h2>',embed(d/'transfer.png')];statuses.append(s)
    result={'status':'REVIEW_REQUIRED','production_calibration':False,'anchor':a.anchor,'gain_definition':'Measured nominal white-panel median dark-subtracted DN / exposure; no grey substitution; provisional relative response, not established historical gain equivalence','metadata_sha256':hashlib.sha256(meta.read_bytes()).hexdigest(),'scans':statuses}
    def clean(obj):
        if isinstance(obj,float) and not math.isfinite(obj):return None
        if isinstance(obj,dict):return {k:clean(v) for k,v in obj.items()}
        if isinstance(obj,list):return [clean(v) for v in obj]
        return obj
    result=clean(result);(out/'calibration_audit.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    (out/'calibration_review.html').write_text('<!doctype html><meta charset="utf-8"><title>Calibration audit</title><style>body{font:16px system-ui;max-width:1100px;margin:auto;padding:24px}img{max-width:100%}pre{white-space:pre-wrap}</style><h1>Standalone measured calibration audit</h1><p>Provisional gain and transfer only. Review target registration and scanner settings; no production coefficients authorized.</p>'+''.join(images)+'<h2>Audit</h2><pre>'+html.escape(json.dumps(result,indent=2))+'</pre><h2>Scanner evidence</h2><pre>'+html.escape(json.dumps(provenance,indent=2))+'</pre>')
    print(json.dumps(result,indent=2));print('REVIEW:',out/'calibration_review.html')
if __name__=='__main__':main()
