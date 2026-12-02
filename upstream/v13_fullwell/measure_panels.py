#!/usr/bin/env python3
"""Measure visually registered same physical panels. No ice recomputation or gain application."""
import argparse, base64, json, time, warnings, traceback, html
from pathlib import Path
from threading import Event, Thread
import numpy as np
import pandas as pd
from render_gamma_pilot import check_image
HERE=Path(__file__).resolve().parent

def summarize(raw,dark):
    raw=np.asarray(raw,np.float32);dark=np.asarray(dark,np.float32)
    assert raw.ndim==3 and dark.shape==raw.shape[1:]
    sat=raw>=4095
    valid=np.isfinite(raw)&(raw>=0)&(~sat)&np.isfinite(dark)[None,:,:]
    v=valid.mean((0,1));s=sat.mean((0,1)); x=np.where(valid,raw-dark[None,:,:],np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        q=np.nanpercentile(x,[10,50,90],axis=(0,1)); d=np.nanmedian(dark,axis=0)
    return d,q,v,s

def measure_scan(r,rois,w):
    import spectral
    spectral.settings.envi_support_nonlowercase_params=True
    cap=Path(r.hsi_scan_dir)/'capture';stem=str(r.DirName)
    im=spectral.open_image(str(cap/(stem+'.hdr')));di=spectral.open_image(str(cap/('DARKREF_'+stem+'.hdr')))
    check_image(im,w);check_image(di,w)
    if im.shape[1]!=di.shape[1]:raise ValueError('Dark and main width mismatch')
    mm=im.open_memmap(interleave='bip',writable=False); dm=di.open_memmap(interleave='bip',writable=False)
    results=[]
    for p in rois.itertuples(index=False):
        r0,r1,c0,c1=map(int,[p.row0,p.row1,p.col0,p.col1]);
        if not(0<=r0<r1<=im.shape[0] and 0<=c0<c1<=im.shape[1]):raise ValueError(f'Panel outside main image: {p.panel}')
        # Sample a regular grid at 2-pixel spacing; same columns for dark subtraction.
        raw=np.asarray(mm[r0:r1:2,c0:c1:2,:],np.float32); dark_raw=np.asarray(dm[:,c0:c1:2,:],np.float32)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning);dark=np.nanmedian(np.where(np.isfinite(dark_raw)&(dark_raw>=0)&(dark_raw<4095),dark_raw,np.nan),axis=0)
        d,q,v,s=summarize(raw,dark); exp=float(r.Exposure)
        results.append(pd.DataFrame(dict(DataID=r.DataID,configuration=r.configuration,panel=p.panel,band=np.arange(len(w)),wavelength_nm=w,exposure=exp,dark_DN=d,signal_p10_DN=q[0],signal_median_DN=q[1],signal_p90_DN=q[2],valid_fraction=v,saturated_fraction=s,sample_pixels=raw.shape[0]*raw.shape[1],signal_per_exposure=q[1]/exp,usable=(v>=.99)&(s<=.005)&(q[1]>=20))))
        print(f'  [PANEL] {p.panel}: {raw.shape[0]*raw.shape[1]} pixels; usable bands={results[-1].usable.sum()}',flush=True)
    return pd.concat(results,ignore_index=True)

def ratios(t):
    b=t[t.DataID.eq('HSIUM-2195')][['panel','band','usable','signal_per_exposure']].rename(columns={'usable':'anchor_usable','signal_per_exposure':'anchor_signal_per_exposure'})
    if b.empty:raise ValueError('HSIUM-2195 anchor missing')
    z=t.merge(b,on=['panel','band'],validate='many_to_one',how='left'); ok=z.usable&z.anchor_usable.fillna(False)&(z.anchor_signal_per_exposure>0)
    z['ratio_to_2195_same_panel']=np.where(ok,z.signal_per_exposure/z.anchor_signal_per_exposure,np.nan)
    return z

def report(out,z,fail):
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    def enc(p):return 'data:image/'+('jpeg' if p.suffix=='.jpg' else 'png')+';base64,'+base64.b64encode(p.read_bytes()).decode()
    plots=[]
    for panel,g in z.groupby('panel'):
        f,ax=plt.subplots(figsize=(11,5))
        for (did,cfg),a in g.groupby(['DataID','configuration']):ax.plot(a.wavelength_nm,a.ratio_to_2195_same_panel,label=f'{did} {cfg}',lw=1)
        ax.axhline(1,color='k',ls='--');ax.set(xlabel='Wavelength (nm)',ylabel='Same-panel signal ratio to HSIUM-2195 (per exposure)',title=panel+' — unsaturated eligible measurements');ax.legend(fontsize=7,ncol=2);f.tight_layout();p=out/(panel+'_ratio.png');f.savefig(p,dpi=130);plt.close(f);plots.append(p)
    summary=z[z.wavelength_nm.between(430,960)].groupby(['DataID','configuration','panel']).agg(median_ratio=('ratio_to_2195_same_panel','median'),valid_bands=('ratio_to_2195_same_panel','count'),max_saturation=('saturated_fraction','max')).reset_index();summary.to_csv(out/'panel_transfer_summary.csv',index=False)
    h=['<!doctype html><html><meta charset="utf-8"><title>RC4 measured panel transfer</title><style>body{font:16px system-ui;max-width:1200px;margin:auto;padding:24px}img{max-width:100%}td,th{padding:6px;border-bottom:1px solid #ddd}</style><h1>RC4 measured same-panel transfer</h1><p>Ratios are exposure corrected, not certified ice calibration factors. Top margin target interiors were selected on the actual discovery images. Red discovery pixels denote saturation in displayed bands only. Native per-band flags govern spectral eligibility.</p>',f'<img src="{enc(HERE/"registered_survey_panels.jpg")}">',summary.to_html(index=False,float_format=lambda v:f'{v:.4g}')]
    h.extend(f'<h2>{p.stem}</h2><img src="{enc(p)}">' for p in plots);h.append('<h2>Failures</h2><pre>'+html.escape(json.dumps(fail,indent=2))+'</pre></html>');(out/'panel_transfer_review.html').write_text(''.join(h))

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--out',type=Path,required=True);a=ap.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    plan=pd.read_csv(HERE/'survey_plan.csv');rois=pd.read_csv(HERE/'panel_rois.csv');w=pd.read_csv(HERE/'common_gain_and_reference_diagnostics.csv').sort_values('band').wavelength_nm.to_numpy();assert len(w)==224 and len(rois)==45 and len(plan)==15
    results=[];fail=[];start=time.monotonic(); total=len(plan)
    for j,r in enumerate(plan.itertuples(index=False)):
        stop=Event();t0=time.monotonic(); print(f'[START] {j+1}/{total} {r.DataID} {r.configuration}',flush=True)
        def heartbeat():
            while not stop.wait(10):
                elapsed=time.monotonic()-start;eta=f'{elapsed*(total-j)/j:.0f}s' if j else 'pending first scan';print(f'[HEARTBEAT] {r.DataID} active={time.monotonic()-t0:.0f}s done={j}/{total} ETA={eta}',flush=True)
        th=Thread(target=heartbeat,daemon=True);th.start()
        try:
            z=measure_scan(r,rois[rois.DataID==r.DataID],w);results.append(z);pd.concat(results,ignore_index=True).to_csv(a.out/'panel_spectra_raw.csv',index=False)
        except Exception as e:fail.append({'DataID':r.DataID,'error':repr(e)});print(traceback.format_exc(),flush=True)
        finally:stop.set();th.join()
        elapsed=time.monotonic()-start;print(f'[PROGRESS] {j+1}/{total} failed={len(fail)} elapsed={elapsed:.1f}s ETA={elapsed*(total-j-1)/(j+1):.1f}s',flush=True)
    (a.out/'run_status.json').write_text(json.dumps({'completed':len(results),'failures':fail},indent=2))
    if not results:raise SystemExit(2)
    z=ratios(pd.concat(results,ignore_index=True));z.to_csv(a.out/'panel_transfer_spectra.csv',index=False);report(a.out,z,fail)
    print('[DONE]',a.out,flush=True)
    if fail:raise SystemExit(2)
if __name__=='__main__':main()
