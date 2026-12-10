#!/usr/bin/env python3
"""Provisional full-well science from an existing measured RMCA; no historical products."""
import argparse, csv, hashlib, json, math, os, shutil, subprocess, sys, time, fcntl
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from collections import Counter
ROOT=Path(__file__).resolve().parents[1]
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
os.environ['MPLBACKEND']='Agg'
sys.path[:0]=[str(ROOT),str(ROOT/'tools'),str(ROOT/'upstream/v13_fullwell')]
import numpy as np
import pandas as pd
from rmca import sha, write, config_key, cohort_scores, classify_cohort, PANELS
from run_raw_section import grid
LOW_IDS=tuple('HSIUM-'+str(x) for x in (1968,1971,1974,1977,1980,1983,1986,1989,1992,1995,1998,2001,2007,2010))
NORMAL={'REVIEW_REQUIRED','HOLD_ANCHOR_REVIEW'}

def read(p):return json.loads(Path(p).read_text())
def candidates(m):
    q=m[m.calibration_status.isin(NORMAL)&m.selection_status.eq('SELECTED')&m.geometry_status.eq('READY')&m.panel_status.eq('MEASURED')].copy()
    low=m[m.DataID.isin(LOW_IDS)].copy()
    if set(low.DataID)!=set(LOW_IDS) or len(low)!=len(LOW_IDS) or not (low.group.eq('G002')&low.Date.astype(str).str.startswith('2026-07-29')&low.geometry_status.eq('READY')&low.panel_status.eq('MEASURED')&low.selection_status.eq('SELECTED')&low.cohort_status.eq('HOLD_RADIOMETRIC_OUTLIER')).all():raise ValueError('Measured low-regime membership does not match reviewed ALHIC-2501 audit')
    low['regime']='G002_LOW_20260729';q['regime']=q.group
    t=pd.concat([q,low],ignore_index=True)
    if t.DataID.duplicated().any() or t.Tube_Section.duplicated().any():raise ValueError('Ambiguous science selection; no automatic duplicate resolution')
    return t

def partial_coefficients(did,z,base):
    """Same per-band white/grey/dark choice and 10% spread as upstream; no aggregate gate.
    Caller must still verify all essential detector/layer bands. Preview interpolation only."""
    a=z[z.DataID.eq(did)].pivot(index='band',columns='panel',values='ratio').reindex(base.band)
    raw=a[list(PANELS)].to_numpy(float);k=np.full(len(base),np.nan);n=np.isfinite(raw).sum(1);source=[];agreement=np.full(len(base),np.nan)
    u=base.usable_common_gain.to_numpy()==1
    for j,row in enumerate(raw):
        v=row[np.isfinite(row)&(row>0)];name='unusable'
        if len(v) and u[j]:
            agreement[j]=(max(v)-min(v))/np.median(v) if len(v)>1 else np.nan
            if len(v)==1 or agreement[j]<=.10:
                idx=np.flatnonzero(np.isfinite(row)&(row>0))[0];k[j]=row[idx];name=PANELS[idx]
            else:name='panel_disagreement'
        source.append(name)
    strict=np.isfinite(k)&u;w=base.wavelength_nm.to_numpy()
    if not strict.any():raise ValueError('No strict calibrated bands')
    kprev=np.interp(w,w[strict],k[strict]);kprev[strict]=k[strict]
    return pd.DataFrame(dict(DataID=did,band=base.band,wavelength_nm=w,strict_transfer=k,preview_transfer=kprev,strict_band=strict.astype(int),preview_estimated=(u&~strict).astype(int),panel_count=n,panel_spread_relative=agreement,selected_panel=source))

def spectrum_support(base,c):
    w=base.wavelength_nm.to_numpy();u=base.usable_common_gain.to_numpy(bool);s=c.strict_band.to_numpy(bool)
    return {name:{'strict':int((u&s&(w>=lo)&(w<=hi)).sum()),'base':int((u&(w>=lo)&(w<=hi)).sum())} for name,lo,hi in [('visible',430,700),('red',600,750),('nir',850,960)]}

def valid_status(s):return s.get('cohort_status')=='CONSISTENT' and not s.get('large_same_settings_scale_discrepancy') and not s.get('coefficient_error') and s.get('detector_grid_supported') and s.get('layer_grid_supported')

def copy_panel(src,dst):
    dst.mkdir(parents=True,exist_ok=True)
    for f in ('rois.csv','metadata_evidence.json','registration.png','spectra.csv'):
        shutil.copy2(src/f,dst/f)

def prepare(m,rmca,out,meta):
    from calibration_audit import anchor_standard,audit_ratios,inspect_settings
    from calibrate import coefficients
    t=candidates(m);selected=[];calroot=out/'calibration';calroot.mkdir()
    normal_base=pd.read_csv(rmca/'groups/G002/provisional_common_gain.csv').sort_values('band');normal_coef=pd.read_csv(rmca/'groups/G002/panels/HSIUM-2195/provisional_coefficients.csv').sort_values('band');nd,nl=grid(normal_base,normal_coef)
    for regime,rs in t.groupby('regime',sort=True):
        d=calroot/regime;d.mkdir();panel=d/'panels';panel.mkdir();is_low=regime.startswith('G002_LOW');rows={r['DataID']:r for r in rs.to_dict('records')};source=rmca/'groups'/str(rs.group.iloc[0]);orig=read(source/'calibration_audit.json');shutil.copy2(source/'calibration_audit.json',d/'original_rmca_audit.json')
        if orig['metadata_sha256']!=sha(meta):raise ValueError('RMCA metadata hash mismatch')
        if not is_low:
            anchor=orig['anchor'];lookup={s['DataID']:s for s in orig['scans']};base=pd.read_csv(source/'provisional_common_gain.csv').sort_values('band');co={}
            for did in sorted(set(rows)|{anchor}):
                s=lookup[did];assert valid_status(s),f'Invalid RMCA candidate {did}'
                c=pd.read_csv(source/'panels'/did/'provisional_coefficients.csv').sort_values('band');grid(base,c);co[did]=(c,dict(s,status='REVIEW_REQUIRED'),False)
            basis='measured RMCA anchor; provisional test authorization only'
        else:
            tabs=[pd.read_csv(source/'panels'/did/'spectra.csv') for did in rows];spectra=pd.concat(tabs,ignore_index=True);scores=cohort_scores(spectra);scores.to_csv(d/'low_regime_scores.csv',index=False)
            # Measured representative anchor, ranked by number of eligible scans, then support
            # of original grid and closeness to the robust within-regime panel median.
            trials=[];trial_summary=[]
            for aid in sorted(rows):
                try:
                    b=anchor_standard(spectra,aid).sort_values('band');cc={};errors={}
                    for did in sorted(rows):
                        try:
                            z=audit_ratios(spectra,aid,did);s=inspect_settings(rows,aid,did,z)
                            state,_=classify_cohort(scores,did,len(rows));s.update(DataID=did,anchor=aid,cohort_status=state)
                            if state!='CONSISTENT' or s['large_same_settings_scale_discrepancy']:raise ValueError('Within-low-regime consistency failed')
                            try:c=coefficients(did,z,b);partial=False
                            except ValueError:c=partial_coefficients(did,z,b);partial=True
                            det,layer=grid(b,c,allow_partial_spectrum=partial)
                            s.update(status='REVIEW_REQUIRED',strict_bands=int(c.strict_band.sum()),detector_grid_supported=True,layer_grid_supported=True,partial_spectrum=partial)
                            cc[did]=(c,s,partial)
                        except Exception as e:errors[did]=str(e)
                    if aid not in cc:raise ValueError('Anchor itself lacks eligible calibration')
                    det,layer=grid(b,cc[aid][0],allow_partial_spectrum=cc[aid][2]);same=int(np.array_equal(det,nd) and np.array_equal(layer,nl));dist=float(scores[scores.DataID.eq(aid)]['median'].abs().median());rank=(len(cc),same,sum(not x[2] for x in cc.values()),-dist)
                    trials.append((rank,aid,b,cc,errors));trial_summary.append(dict(anchor=aid,eligible=len(cc),same_normal_grid=bool(same),full_spectrum=rank[2],distance=dist,errors=errors))
                except Exception as e:trial_summary.append(dict(anchor=aid,error=str(e)))
            write(d/'anchor_trials.json',trial_summary)
            if not trials:
                for did in rows:selected.append(dict(DataID=did,regime=regime,plan_status='HOLD_LOW_CALIBRATION',reason='No low-regime reference supports native mandatory grids'))
                continue
            _,anchor,base,co,errors=max(trials,key=lambda v:v[0]);basis='actual measured low-regime reference ranked against robust within-regime panel median; no normal-scale equivalence'
            for did,reason in errors.items():selected.append(dict(DataID=did,regime=regime,plan_status='HOLD_LOW_CALIBRATION',reason=reason))
        if is_low:base.to_csv(d/'provisional_common_gain.csv',index=False)
        else:shutil.copy2(source/'provisional_common_gain.csv',d/'provisional_common_gain.csv')
        statuses=[]
        for did,(c,s,partial) in co.items():
            dest=panel/did;copy_panel(source/'panels'/did,dest)
            if is_low:c.to_csv(dest/'provisional_coefficients.csv',index=False)
            else:shutil.copy2(source/'panels'/did/'provisional_coefficients.csv',dest/'provisional_coefficients.csv')
            statuses.append(s)
            if did not in rows:continue
            det,layer=grid(base,c,allow_partial_spectrum=partial);selected.append(dict(DataID=did,regime=regime,anchor=anchor,plan_status='PROVISIONAL_TEST',partial_spectrum=partial,strict_bands=int(c.strict_band.sum()),same_normal_detector_grid=bool(np.array_equal(det,nd)),same_normal_layer_grid=bool(np.array_equal(layer,nl)),detector_indices=det.tolist(),layer_indices=layer.tolist(),spectral_support=spectrum_support(base,c),reason=basis))
        write(d/'calibration_audit.json',dict(status='REVIEW_REQUIRED',production_calibration=False,anchor=anchor,metadata_sha256=sha(meta),scans=statuses,scope=basis,operator_registration_review='required for production; automated panel proposal accepted only for provisional batch testing'))
    by={r['DataID']:r for r in selected};plan=[]
    for r in m.to_dict('records'):
        did=r['DataID'];q={k:r.get(k) for k in ['DataID','Tube_Section','source_record','d0','d1','r0','r1','c0','c1','group','calibration_status','selection_status','geometry_status']};q.update(by.get(did,dict(plan_status='NOT_RUN' if r['calibration_status']=='NOT_RUN' else 'HOLD_RMCA',reason=r.get('reason'))));plan.append(q)
    return plan

def job_fingerprint(out,job,meta,runner):
    d=out/'calibration'/job['regime'];did=job['DataID'];a=job['anchor'];files=[d/'calibration_audit.json',d/'provisional_common_gain.csv',d/'panels'/did/'provisional_coefficients.csv',runner]
    for i in {did,a}:
        files.extend([d/'panels'/i/'metadata_evidence.json',d/'panels'/i/'rois.csv'])
    return dict(metadata=sha(meta),files={str(p):sha(p) for p in files})

def products(run,did):
    paths=[run/x for x in ('status.json','inputs.json','noise_diagnostics.json','source_provenance.json','native_config.json','native.log','measured_section.html')];paths+=[p for p in (run/'scans'/did).glob('*') if p.is_file()];paths+=list((run/'shared'/did).glob('contract.json'));paths+=list((run/'shared'/did).glob('quality.npz'))
    required={'bubble_object_table_rc3.csv','bubble_physics_profiles_rc3.csv','strict_depth_map_rc3.csv','optical_profiles_5mm.csv','section_spectrum.csv','spectra_5mm.csv.gz','tilted_layer_candidates_topbottom.csv','HDR.png'}
    if not required.issubset({p.name for p in paths if p.is_file()}) or not all(p.is_file() for p in paths):raise ValueError('Missing retained scientific outputs')
    return {str(p.relative_to(run)):sha(p) for p in paths}

def run_one(out,job,meta,raw,cleanup=True):
    did=job['DataID'];runner=ROOT/'tools/run_raw_section.py';d=out/'calibration'/job['regime'];parent=out/'runs'/did;parent.mkdir(parents=True,exist_ok=True);fp=job_fingerprint(out,job,meta,runner);done=parent/'complete.json'
    if done.exists():
        old=read(done);run=parent/old['attempt'];
        if old['inputs']!=fp or products(run,did)!=old['products']:raise ValueError('Completed output fingerprint changed; refusing reuse: '+did)
        if cleanup:
            for n in ('calibrated.npy','preview_rgb.npy'):(run/'shared'/did/n).unlink(missing_ok=True)
        return dict(DataID=did,status='RESUMED_VERIFIED',attempt=str(run),elapsed_s=0)
    size=(int(job['r1'])-int(job['r0']))*(int(job['c1'])-int(job['c0']))*227*4
    if shutil.disk_usage(out).free<2*size+10*1024**3:raise ValueError('Insufficient per-job free disk headroom')
    i=1
    while (parent/f'attempt_{i:03d}').exists() or (parent/f'attempt_{i:03d}.log').exists():i+=1
    run=parent/f'attempt_{i:03d}';cmd=[sys.executable,'-u',str(runner),'--metadata',str(meta),'--hsi-root',str(raw),'--calibration',str(d),'--scan',did,'--pixel-size-um','100','--noise-policy','measured_or_default','--approve-calibration-for-test','--output',str(run)]
    if job.get('partial_spectrum'):cmd+=['--allow-partial-spectrum']
    t=time.monotonic()
    with (parent/(run.name+'.log')).open('w') as f:rc=subprocess.call(cmd,stdout=f,stderr=subprocess.STDOUT,cwd=ROOT)
    result=dict(DataID=did,attempt=str(run),elapsed_s=time.monotonic()-t,returncode=rc)
    if rc or not (run/'status.json').is_file() or read(run/'status.json').get('status')!='COMPLETE_REVIEW_REQUIRED':return dict(result,status='HOLD_OR_FAILED')
    hashes=products(run,did);write(done,dict(attempt=run.name,inputs=fp,products=hashes))
    if cleanup:
        for n in ('calibrated.npy','preview_rgb.npy'):(run/'shared'/did/n).unlink(missing_ok=True)
    return dict(result,status='COMPLETE_REVIEW_REQUIRED',noise_decision=read(run/'noise_diagnostics.json')['decision'])

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--rmca',type=Path,required=True);p.add_argument('--metadata',type=Path,required=True);p.add_argument('--hsi-root',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--workers',type=int,default=12);p.add_argument('--run',action='store_true');p.add_argument('--approve-provisional-test',action='store_true');p.add_argument('--keep-cubes',action='store_true');p.add_argument('--smoke-only',action='store_true');a=p.parse_args()
    rmca,meta,raw,out=[x.expanduser().resolve() for x in (a.rmca,a.metadata,a.hsi_root,a.output)]
    if a.workers<1 or not raw.is_dir() or not meta.is_file():p.error('Invalid input or worker count')
    if any(out==x or out in x.parents or x in out.parents for x in (rmca,meta,raw,ROOT)):p.error('Output must be disjoint from inputs')
    if a.run and not a.approve_provisional_test:p.error('Explicit provisional test authorization required (not production approval)')
    inputs=read(rmca/'run_inputs.json');assert inputs['metadata_sha256']==sha(meta) and Path(inputs['hsi_root']).resolve()==raw and inputs['well_id']=='ALHIC-2501','RMCA inputs changed'
    fingerprint=dict(metadata=sha(meta),manifest=sha(rmca/'acquisition_manifest.csv'),rmca=str(rmca),raw=str(raw),runner=sha(ROOT/'tools/run_raw_section.py'),orchestrator=sha(Path(__file__)))
    out.parent.mkdir(parents=True,exist_ok=True)
    lock=(out.parent/('.'+out.name+'.lock')).open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    if not out.exists():
        out.mkdir(parents=True);m=pd.read_csv(rmca/'acquisition_manifest.csv');plan=prepare(m,rmca,out,meta);write(out/'plan.json',plan);pd.DataFrame(plan).to_csv(out/'processing_manifest.csv',index=False);write(out/'plan_inputs.json',fingerprint)
    elif read(out/'plan_inputs.json')!=fingerprint:raise ValueError('Existing plan provenance differs')
    plan=read(out/'plan.json');jobs=[r for r in plan if r['plan_status']=='PROVISIONAL_TEST'];print('[PLAN]',dict(Counter(r['plan_status'] for r in plan)),dict(Counter(r['regime'] for r in jobs)),flush=True)
    if not a.run:return 0
    if not jobs:raise ValueError('No eligible provisional science jobs')
    # Keep substantial transient headroom; retained products need additional storage.
    sizes=sorted([(int(r['r1'])-int(r['r0']))*(int(r['c1'])-int(r['c0']))*227*4 for r in jobs],reverse=True)
    reserve=2*sum(sizes[:a.workers])+10*1024**3
    if a.keep_cubes:reserve+=sum(sizes)
    if shutil.disk_usage(out).free<reserve:raise ValueError(f'Insufficient initial disk headroom: require {reserve/1024**3:.1f} GiB (plus retained products during run)')
    # One smoke per regime, use already validated 332 where available; other groups use anchor or first eligible.
    smoke=[]
    for reg in sorted({j['regime'] for j in jobs}):
        q=[j for j in jobs if j['regime']==reg];smoke.append(next((j for j in q if j['DataID']=='HSIUM-2210'),next((j for j in q if j['DataID']==j['anchor']),q[0])))
    results=[];failed=set()
    def batch(items):
        with ThreadPoolExecutor(max_workers=a.workers) as ex:
            fs={ex.submit(run_one,out,j,meta,raw,not a.keep_cubes):j for j in items}
            for f in as_completed(fs):
                j=fs[f]
                try:r=f.result()
                except Exception as e:r=dict(DataID=j['DataID'],status='HOLD_OR_FAILED',error=str(e))
                r['regime']=j['regime'];results.append(r);write(out/'run_results.json',results);pd.DataFrame(results).to_csv(out/'run_results.csv',index=False);print('[SCIENCE]',len(results),len(jobs),r,flush=True)
                if r['status']=='HOLD_OR_FAILED':failed.add(j['regime'])
    batch(smoke)
    blocked=[j for j in jobs if j not in smoke and j['regime'] in failed]
    if not a.smoke_only:batch([j for j in jobs if j not in smoke and j['regime'] not in failed])
    summary=dict(status='PROVISIONAL_REVIEW_REQUIRED',planned=len(jobs),attempted=len(results),outcomes=dict(Counter(r['status'] for r in results)),smoke_blocked_regimes=sorted({j['regime'] for j in blocked}),not_attempted=len(jobs)-len(results),production_calibration=False);write(out/'summary.json',summary);print('[SUMMARY]',summary,flush=True)
    return 1 if any(r['status']=='HOLD_OR_FAILED' for r in results) else 0
if __name__=='__main__':raise SystemExit(main())
