#!/usr/bin/env python3
"""Automatic measurement and provisional per-band panel transfer, top+bottom only."""
import argparse,json,time,traceback,threading
from pathlib import Path
import numpy as np,pandas as pd
from register import register,quicklook,overlay,pixel_index
from measure_panels import measure_scan
from render_gamma_pilot import check_image
HERE=Path(__file__).resolve().parent

def roi(r):return tuple(pixel_index(getattr(r,k)) for k in ('r0','r1','c0','c1'))
def plan_table():
    p=pd.read_csv(HERE/'plan.csv').rename(columns={'ROI Ytop (px)':'r0','ROI Ybottom (px)':'r1','ROI Xleft (px)':'c0','ROI Xright (px)':'c1','ROI top depth (m)':'d0','ROI bottom depth (m)':'d1'})
    for col in ('r0','r1','c0','c1'):
        p[col]=p[col].map(pixel_index).astype('int64')
    assert len(p)==309 and p.DataID.is_unique and p.deepest20.sum()==22 and (p.light_mode=='top_plus_bottom').all() and p.science_selected.all()
    assert ((p[p.deepest20].TopLight==50)&(p[p.deepest20].BottomLight==100)&(p[p.deepest20].FrameRate==46.29)).all()
    return p

def open_scan(r,w):
    import spectral
    spectral.settings.envi_support_nonlowercase_params=True
    cap=Path(r.hsi_scan_dir)/'capture'; stem=str(r.DirName)
    im=spectral.open_image(str(cap/(stem+'.hdr')));di=spectral.open_image(str(cap/('DARKREF_'+stem+'.hdr')))
    check_image(im,w);check_image(di,w)
    r0,r1,c0,c1=roi(r)
    if not(0<=r0<r1<=im.shape[0] and 0<=c0<c1<=im.shape[1] and di.shape[1]==im.shape[1]):raise ValueError(f'{r.DataID}: ROI {roi(r)} outside {im.shape}, dark {di.shape}')
    return im,di

def verify_metadata(p,meta):
    import re
    for r in p[p.science_selected].itertuples(index=False):
        a=meta[meta.DataID.astype(str)==r.DataID]
        if len(a)!=1:raise ValueError('Missing/duplicate selected metadata '+r.DataID)
        a=a.iloc[0]
        for k in ['TopLight','BottomLight','Exposure','FrameRate']:
            if not np.isclose(float(a[k]),float(getattr(r,k)),rtol=0,atol=1e-8):raise ValueError(f'{r.DataID} changed {k}')
        if str(a.DirName)!=str(r.DirName) or tuple(map(int,re.findall(r'\d+',str(a.PxDimensions))))!=roi(r):raise ValueError('Changed acquisition/ROI '+r.DataID)
        for k,v in [('RC4_roi_depth_top_m',r.d0),('RC4_roi_depth_bottom_m',r.d1)]:
            if k not in a or not np.isclose(float(a[k]),v,rtol=0,atol=1e-8):raise ValueError(f'{r.DataID} changed {k}')

def transfer(t,base,manual):
    # Fixed HSIUM-2195 manual calibration panel, exactly as v7; compare auto controls separately.
    anchor=manual[manual.DataID.eq('HSIUM-2195')][['panel','band','usable','signal_per_exposure']].rename(columns={'usable':'anchor_usable','signal_per_exposure':'anchor_signal'})
    z=t.merge(anchor,on=['panel','band'],validate='many_to_one',how='left'); z['ratio']=np.where(z.usable&z.anchor_usable.fillna(False)&(z.anchor_signal>0),z.signal_per_exposure/z.anchor_signal,np.nan)
    m=manual[['DataID','panel','band','usable','signal_per_exposure']].rename(columns={'usable':'manual_usable','signal_per_exposure':'manual_signal'}); q=t.merge(m,on=['DataID','panel','band'],validate='one_to_one',how='inner');q['auto_manual_ratio']=np.where(q.usable&q.manual_usable&(q.manual_signal>0),q.signal_per_exposure/q.manual_signal,np.nan)
    qc=[]
    for (did,p),a in q[q.wavelength_nm.between(430,960)].groupby(['DataID','panel']):
        v=a.auto_manual_ratio.dropna().to_numpy();err=np.abs(v-1);n=len(v);med=float(np.median(v)) if n else np.nan;p90=float(np.percentile(err,90)) if n else np.nan
        status='PASS' if n>=20 and abs(med-1)<=.05 and p90<=.10 else ('INSUFFICIENT' if n<20 else 'FAIL')
        qc.append(dict(DataID=did,panel=p,bands=n,median_auto_manual=med,p90_absolute_error=p90,status=status))
    qc=pd.DataFrame(qc)
    return z,qc

def coefficients(did,z,base):
    # Prefer white, grey50, dark grey (in that order); disagreement >10% excluded.
    # Single-panel bands retained with explicit flags, no unmeasured extrapolation for science.
    a=z[z.DataID.eq(did)].pivot(index='band',columns='panel',values='ratio').reindex(base.band)
    raw=a[['white','grey50','dark_grey']].to_numpy(float); k=np.full(len(base),np.nan);n=np.isfinite(raw).sum(1);source=[];agreement=np.full(len(base),np.nan)
    u=base.usable_common_gain.to_numpy()==1
    for j,row in enumerate(raw):
        v=row[np.isfinite(row)&(row>0)]; name='unusable'
        if len(v) and u[j]:
            agreement[j]=(max(v)-min(v))/np.median(v) if len(v)>1 else np.nan
            if len(v)==1 or agreement[j]<=.10:
                idx=np.flatnonzero(np.isfinite(row)&(row>0))[0];k[j]=row[idx];name=['white','grey50','dark_grey'][idx]
            else:name='panel_disagreement'
        source.append(name)
    strict=np.isfinite(k)&u; w=base.wavelength_nm.to_numpy(); visible=(w>=430)&(w<=700)&u
    # A fixed grid and fixed RGB weights. Preview-only estimate for small gaps including weak blue edge.
    if strict.sum()<100 or (strict&visible).sum()<.8*visible.sum():raise ValueError(f'{did}: insufficient calibrated spectral coverage')
    kprev=np.interp(w,w[strict],k[strict]);kprev[strict]=k[strict]
    return pd.DataFrame(dict(DataID=did,band=base.band,wavelength_nm=w,strict_transfer=k,preview_transfer=kprev,strict_band=strict.astype(int),preview_estimated=(u&~strict).astype(int),panel_count=n,panel_spread_relative=agreement,selected_panel=source))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--metadata',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);a=ap.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    p=plan_table();verify_metadata(p,pd.read_csv(a.metadata));base=pd.read_csv(HERE/'common_gain_and_reference_diagnostics.csv').sort_values('band');w=base.wavelength_nm.to_numpy();manual=pd.read_csv(HERE/'manual_panel_spectra_v7.csv');mrois=pd.read_csv(HERE/'panel_rois.csv'); out=a.out
    allspec=[];allroi=[];status=[];start=time.monotonic()
    for j,r in enumerate(p.itertuples(index=False)):
        d=out/'panels'/r.DataID;d.mkdir(parents=True,exist_ok=True);t0=time.monotonic();stop=threading.Event()
        print(f'[PANEL START] {j+1}/{len(p)} {r.DataID} {r.configuration}',flush=True)
        def hb():
            while not stop.wait(10):print(f'[PANEL HEARTBEAT] {r.DataID} elapsed={time.monotonic()-t0:.0f}s done={j}/{len(p)} ETA={((time.monotonic()-start)*(len(p)-j)/j) if j else "pending first completion"}',flush=True)
        th=threading.Thread(target=hb,daemon=True);th.start();geom_ok=False
        try:
            im,di=open_scan(r,w);geom_ok=True; rgb,rs,cs=quicklook(im,roi(r)[0],w);Image_save=__import__('PIL.Image',fromlist=['fromarray']);Image_save.fromarray(rgb).save(d/'margin.png');rois=register(rgb,rs,cs);rois['DataID']=r.DataID
            if r.manual_control:
                z=rois.merge(mrois[mrois.DataID.eq(r.DataID)],on=['DataID','panel'],suffixes=('_a','_m'),validate='one_to_one'); ok=(z.row0_a>=z.row0_m)&(z.row1_a<=z.row1_m)&(z.col0_a>=z.col0_m)&(z.col1_a<=z.col1_m)
                if len(z)!=3 or not ok.all():raise ValueError('Automatic ROI outside manual control interior')
            overlay(rgb,rois,rs,cs,d/'registration.png');rois.to_csv(d/'rois.csv',index=False);v=measure_scan(r,rois,w);v.to_csv(d/'spectra.csv',index=False);allspec.append(v);allroi.append(rois);status.append(dict(DataID=r.DataID,deepest20=bool(r.deepest20),geometry_native_ok=True,panel_status='MEASURED'))
        except Exception as e:
            print(traceback.format_exc(),flush=True);status.append(dict(DataID=r.DataID,deepest20=bool(r.deepest20),geometry_native_ok=geom_ok,panel_status='FAILED',reason=str(e)))
        finally:stop.set();th.join()
        pd.DataFrame(status).to_csv(out/'panel_status.csv',index=False);elapsed=time.monotonic()-start;print(f'[PANEL PROGRESS] {j+1}/{len(p)} elapsed={elapsed:.1f}s ETA={elapsed*(len(p)-j-1)/(j+1):.1f}s',flush=True)
    if not allspec:raise RuntimeError('No measured panels')
    t=pd.concat(allspec,ignore_index=True); z,qc=transfer(t,base,manual);t.to_csv(out/'auto_panel_spectra.csv',index=False);z.to_csv(out/'panel_ratios.csv',index=False);qc.to_csv(out/'auto_manual_qc.csv',index=False);pd.concat(allroi).to_csv(out/'auto_rois.csv',index=False)
    # Block automatic calibration if any sufficiently supported control disagrees; still preserve all measurements.
    same=set(p.loc[p.manual_control & p.TopLight.eq(50),'DataID']); eligible_qc=qc[qc.DataID.isin(same)];bad=eligible_qc[eligible_qc.status.eq('FAIL')];anchor=qc[qc.DataID.eq('HSIUM-2195')]; good_controls=eligible_qc[eligible_qc.status.eq('PASS')].groupby('DataID').size(); gate=bad.empty and len(anchor[anchor.status.eq('PASS')])>=2 and (good_controls>=1).sum()>=8
    co=[]; cs=[]
    for r in p[p.deepest20].itertuples(index=False):
        try:
            if not gate:raise ValueError('Automatic/manual control agreement gate failed; review measured overlays and spectra')
            if r.DataID not in set(t.DataID):raise ValueError('No measured automatic panels')
            c=coefficients(r.DataID,z,base);co.append(c);cs.append(dict(DataID=r.DataID,calibration_status='PROVISIONAL_PASS',strict_bands=int(c.strict_band.sum()),preview_estimated=int(c.preview_estimated.sum()),median_transfer=float(c.strict_transfer.median())))
        except Exception as e:cs.append(dict(DataID=r.DataID,calibration_status='HOLD',reason=str(e)))
    pd.DataFrame(cs).to_csv(out/'calibration_status.csv',index=False)
    if co:pd.concat(co,ignore_index=True).to_csv(out/'coefficients.csv',index=False)
    (out/'calibration_gate.json').write_text(json.dumps(dict(control_gate=bool(gate),control_failures=bad.to_dict('records'),anchor_manual_passes=int(len(anchor[anchor.status.eq('PASS')])),note='Automatic registration provisional until native overlays reviewed; same-panel transfer not certified ice transmissivity'),indent=2));print('[PANEL DONE] control_gate=',gate,'ready=',len(co),'/22',flush=True)
if __name__=='__main__':main()
