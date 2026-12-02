#!/usr/bin/env python3
"""Read-only comparison of frozen A shapes and native D shape reconstruction.
No optical, layer or full-well products changed. Native NIR seed-stage results
must exist on Jetstream and reproduce exactly before geometry is evaluated.
"""
import os, subprocess, shutil, sys
import saturation_pilot as s
import nir_pilot as n
from saturation_pilot import np,pd,plt,Image,Path,cf,time,json,html,tarfile,argparse,traceback
from scipy.spatial import cKDTree
IDS=[x for x in s.PILOT if x!='HSIUM-1072']
TRACKS=['rc4_density_bubbles_cm2','rc4_projected_bubble_fraction','rc4_volume_proxy_mm3_per_cm2','rc4_display_bubble_eq_diameter_mm_median','rc4_display_bubble_elongation_median','rc4_display_O_orientation_strength','O_orientation_angle_deg_from_vertical']
NAMES=['Census density / cm²','Projected fraction','Volume proxy mm³/cm²','Legacy equivalent diameter (mm)','Native-pixel elongation','Orientation strength','Native axial angle from vertical (°)']
OBJ=['row_px','col_px','rc3_valid_bubble_object','rc4_valid_census_object','rc3_valid_for_orientation','rc3_area_px','rc4_projected_area_mm2','rc4_sphere_equivalent_volume_proxy_mm3','rc3_elongation','rc3_orientation_deg_from_vertical','component_status']
def require(ok,msg):s.require(ok,msg)
def truth(x):return x.astype(str).str.lower().isin(['true','1','1.0','yes']).to_numpy()
def image_mask(p,pattern):return np.asarray(Image.open(s.one(p,pattern)).convert('L'))>0
def coords(obj):return obj[['row_px','col_px']].to_numpy(int)
def pair_indices(a,b,radius=2):
    """Exact-first deterministic greedy unique matching, same rule as seed pilot."""
    aa={tuple(v):i for i,v in enumerate(a)};bb={tuple(v):i for i,v in enumerate(b)}
    require(len(aa)==len(a) and len(bb)==len(b),'Duplicate seeds')
    pairs=[(aa[k],bb[k],0.) for k in sorted(aa.keys()&bb.keys())];useda={i for i,j,d in pairs};usedb={j for i,j,d in pairs}
    if len(a) and len(b):
        edges=[]
        for i,js in enumerate(cKDTree(b).query_ball_point(a,radius)):
            if i not in useda:
                for j in js:
                    if j not in usedb:edges.append((float(np.linalg.norm(a[i]-b[j])),i,j))
        for d,i,j in sorted(edges):
            if i not in useda and j not in usedb:pairs.append((i,j,d));useda.add(i);usedb.add(j)
    return np.asarray(pairs,float).reshape(-1,3)
def axial_diff(a,b):return (np.asarray(b)-np.asarray(a)+90)%180-90

def compare_common(a,d,sa,sd,ba,bd,r,pitch,pp):
    # On the intersection, BOTH methods use the same spatial denominator.
    from bubble_area import quantify
    common=sa&sd; x,y=coords(a),coords(d)
    ia=common[x[:,0],x[:,1]];ib=common[y[:,0],y[:,1]]
    aa=a.loc[ia].reset_index(drop=True);dd=d.loc[ib].reset_index(drop=True)
    ap=truth(aa.rc4_valid_census_object);dp=truth(dd.rc4_valid_census_object)
    # Compare valid objects independently of seed retention. Do not select by successful matches for density.
    av=aa.loc[ap].reset_index(drop=True);dv=dd.loc[dp].reset_index(drop=True)
    pairs=pair_indices(coords(av),coords(dv));ii=pairs[:,0].astype(int);jj=pairs[:,1].astype(int)
    both=pd.DataFrame({'A_row':av.row_px.to_numpy()[ii],'A_col':av.col_px.to_numpy()[ii],'D_row':dv.row_px.to_numpy()[jj],'D_col':dv.col_px.to_numpy()[jj],'distance_px':pairs[:,2]})
    for c in ['rc4_projected_area_mm2','rc4_sphere_equivalent_volume_proxy_mm3','rc3_elongation','rc3_orientation_deg_from_vertical','rc3_valid_for_orientation']:
        both['A_'+c]=av[c].to_numpy()[ii];both['D_'+c]=dv[c].to_numpy()[jj]
    both['A_eq_diameter_physical_mm']=2*np.sqrt(both.A_rc4_projected_area_mm2/np.pi);both['D_eq_diameter_physical_mm']=2*np.sqrt(both.D_rc4_projected_area_mm2/np.pi)
    both['orientation_abs_axial_delta_deg']=np.where(truth(both.A_rc3_valid_for_orientation)&truth(both.D_rc3_valid_for_orientation),np.abs(axial_diff(both.A_rc3_orientation_deg_from_vertical,both.D_rc3_orientation_deg_from_vertical)),np.nan)
    # Quantify common support via the frozen RC4 census implementation, not raw counts on different areas.
    base=pp[[c for c in pp.columns if not c.startswith('rc4_')]].copy()
    margins=r.margins
    ca,_=quantify(base,aa,common,ba,r.d0,r.d1,pitch,margins);cd,_=quantify(base,dd,common,bd,r.d0,r.d1,pitch,margins)
    common_cols=['rc4_center_support_pixels','rc4_center_support_fraction','rc4_usable_projected_area_cm2','rc4_density_status','rc4_density_bubbles_cm2','rc4_valid_bubble_count','rc4_projected_bubble_fraction','rc4_volume_proxy_mm3_per_cm2']
    cp=ca[['depth_center_m']].copy()
    for flag,frame in [('A',ca),('D',cd)]:
        cp=pd.concat([cp,frame[common_cols].add_prefix(flag+'_')],axis=1)
    def frac(x,y):return float(x/y) if y else np.nan
    area=common.sum()*(pitch/1000.)*((r.d1-r.d0)/len(common)*1000.)/100.
    ma=av.rc4_projected_area_mm2.to_numpy();md=dv.rc4_projected_area_mm2.to_numpy()
    summ=dict(common_centers=int(common.sum()),common_area_cm2=area,common_A_seeds=len(aa),common_D_seeds=len(dd),common_A_objects=len(av),common_D_objects=len(dv),common_A_density=frac(len(av),area),common_D_density=frac(len(dv),area),common_D_over_A_count=frac(len(dv),len(av)),common_A_valid_fraction=frac(len(av),len(aa)),common_D_valid_fraction=frac(len(dv),len(dd)),matched_valid_objects=len(both),A_object_retention=frac(len(both),len(av)),D_object_agreement=frac(len(both),len(dv)),common_A_union_fraction=frac((ba&common).sum(),common.sum()),common_D_union_fraction=frac((bd&common).sum(),common.sum()),common_mask_iou=frac((ba&bd&common).sum(),((ba|bd)&common).sum()),common_A_volume_per_cm2=frac(av.rc4_sphere_equivalent_volume_proxy_mm3.sum(),area),common_D_volume_per_cm2=frac(dv.rc4_sphere_equivalent_volume_proxy_mm3.sum(),area),common_valid_windows=int(ca.rc4_density_status.eq('PASS').sum()),median_matched_angle_error_deg=both.orientation_abs_axial_delta_deg.median(),matched_orientation_count=int(both.orientation_abs_axial_delta_deg.notna().sum()))
    for c in ['rc4_projected_area_mm2','eq_diameter_physical_mm','rc4_sphere_equivalent_volume_proxy_mm3','rc3_elongation']:
        x=both['A_'+c];y=both['D_'+c];ratio=(y/x.where(x>0)).replace([np.inf,-np.inf],np.nan);summ['matched_median_ratio_'+c]=ratio.median();summ['matched_p25_ratio_'+c]=ratio.quantile(.25);summ['matched_p75_ratio_'+c]=ratio.quantile(.75)
    return summ,both,cp

def render(r,oldscan,oldsample,newscan,newsample,sa,sd,ba,bd,ap,dp,both,cp):
    h,w=sa.shape;length=min(180,h);step=(r.d1-r.d0)/h;gain=(sd&~sa).sum(1);starts=[('Center (fixed)',(h-length)//2),('Maximum recovered support (selected diagnostic)',int(np.argmax(np.convolve(gain,np.ones(length,dtype=int),mode='valid'))))];pics=[]
    im=np.asarray(Image.open(oldscan/'HDR.png').convert('RGB'));source=[np.asarray(Image.open(s.one(q/'bubbles','*_source.png')).convert('L')) for q in [oldsample,newsample]]
    for title,i in starts:
        j=i+length;ext=[0,w*.1,j*step*1000,i*step*1000];fig,axs=plt.subplots(1,5,figsize=(12,4),sharey=True)
        axs[0].imshow(im[i:j],extent=ext,aspect='equal');axs[0].set_title('Calibrated HDR')
        for k,mask,bm,col in [(0,sa,ba,'A'),(1,sd,bd,'D')]:
            ax=axs[1+k*2];ax.imshow(source[k][i:j],cmap='gray',vmin=0,vmax=255,extent=ext,aspect='equal');ax.set_title(col+' shape source')
            ax=axs[2+k*2];ax.imshow(im[i:j],extent=ext,aspect='equal');ov=np.zeros((length,w,4));ov[~mask[i:j]]=[.9,.1,.1,.24];ov[(bm&mask)[i:j]]=[0,1,1,.55];ax.imshow(ov,extent=ext,aspect='equal');ax.set_title(col+' support / mask')
        for ax in axs:ax.set_xlabel('Across ROI (mm)')
        axs[0].set_ylabel('Depth from ROI top (mm)');fig.suptitle(f'{r.DataID} · {title} · {r.d0+i*step:.4f}–{r.d0+j*step:.4f} m');fig.tight_layout();pics.append(s.data_uri(fig))
    fig,axs=plt.subplots(4,2,figsize=(11,9),sharex=True);ax=axs.flat[0];ax.plot(ap.depth_center_m,ap.rc4_center_support_fraction,label='A');ax.plot(dp.depth_center_m,dp.rc4_center_support_fraction,label='D');ax.axhline(.5,color='gray',ls=':');ax.set_ylabel('Support fraction');ax.legend()
    for ax,c,label in zip(axs.flat[1:],TRACKS,NAMES):
        for pp,mode in [(ap,'A'),(dp,'D')]:
            z=pp[c].where(pp.rc4_density_status.eq('PASS'));ax.plot(pp.depth_center_m,z,label=mode,ls='None' if c==TRACKS[-1] else '-',marker='.' if c==TRACKS[-1] else None,ms=2,lw=.9)
        ax.set_ylabel(label,fontsize=9)
    for ax in axs[-1]:ax.set_xlabel('Depth (m)')
    fig.suptitle('Native full geometry profiles — each mode on its own support');fig.tight_layout();pics.append(s.data_uri(fig))
    fig,axs=plt.subplots(2,2,figsize=(10,6));
    for ax,c,title in zip(axs.flat,['rc4_density_bubbles_cm2','rc4_projected_bubble_fraction','rc4_volume_proxy_mm3_per_cm2'],['Density / cm²','Projected fraction','Volume proxy / cm²']):
        ax.plot(cp.depth_center_m,cp['A_'+c],label='A');ax.plot(cp.depth_center_m,cp['D_'+c],label='D');ax.set(xlabel='Depth (m)',ylabel=title);ax.legend()
    ax=axs.flat[-1];ax.scatter(both.A_eq_diameter_physical_mm,both.D_eq_diameter_physical_mm,s=2,alpha=.3);lim=max([.1]+both.A_eq_diameter_physical_mm.dropna().tolist()+both.D_eq_diameter_physical_mm.dropna().tolist());ax.plot([0,lim],[0,lim],color='gray');ax.set(xlabel='A physical equivalent diameter (mm)',ylabel='D physical equivalent diameter (mm)');fig.suptitle('Identical usable support; matched valid objects for scatter');fig.tight_layout();pics.append(s.data_uri(fig));return pics

def run_one(code,root,prior,out,did):
    p,det=s.load_engine(code,root);base,_=p.standards();plan=p.cal.plan_table();r=next(plan[plan.DataID.eq(did)].itertuples(index=False));r0=r;row=pd.read_csv(root/'chosen.csv').set_index('DataID',drop=False).loc[did];geom=p.Geometry.from_audit(row)
    oldscan=root/'scans'/did;oldsample=root/'ALHIC-2501'/did;newscan=out/'scans'/did;newscan.mkdir(parents=True);newsample=out/'ALHIC-2501'/did
    # Frozen complete fingerprint includes geometry, calibration, profiles and native masks.
    chk=s.read(oldscan/'complete.json')['files'];require(chk==p.fingerprint(root,did),'Frozen v13 completion fingerprint differs')
    p.native.inspect_outputs(root,did,geom);cfg,j=s.config(root,did,det);contract=s.read(root/'shared'/did/'contract.json');cofile=root/'panels'/did/'coefficients.csv';require(p.sha(cofile)==contract['coefficients_sha256'],'Coefficient mismatch')
    for f,k in [('native_header','source_header_sha256'),('dark_header','dark_header_sha256')]:require(p.sha(Path(contract[f]))==contract[k],'Native header changed')
    co=pd.read_csv(cofile,float_precision='round_trip');panel=out/'panels'/did;panel.mkdir(parents=True);shutil.copy2(cofile,panel/'coefficients.csv')
    print(f'[{did}] reconstruct immutable calibrated cube',flush=True);p.prepare_cube(r,base,co,out);shared=out/'shared'/did;fresh=s.read(shared/'contract.json');require(fresh['calibrated_sha256']==contract['calibrated_sha256'],'Rebuilt calibrated cube differs from v13');require(fresh['roi']==contract['roi'],'ROI changed')
    prior_mask=np.load(prior/did/'native_masks.npz');q={k:v for k,v in np.load(shared/'quality.npz').items()};require(np.array_equal(q['sat'],prior_mask['sat_A']),'A native saturation mask differs from NIR pilot');sa=image_mask(oldsample/'bubbles','*_center_support.png');ba=image_mask(oldsample/'shape','*_bubble_mask.png');require(np.array_equal(sa,prior_mask['support_A']),'A support differs from previous pilot')
    a=pd.read_csv(oldscan/'bubble_object_table_rc3.csv');ap=pd.read_csv(oldscan/'bubble_physics_profiles_rc3.csv');require(s.coords_set(coords(a))==s.coords_set(prior_mask['seeds_A']),'Frozen A object seeds differ from pilot')
    w=base.wavelength_nm.to_numpy();grid=n.grids(w,base.usable_common_gain.eq(1).to_numpy())['D'];require(co.sort_values('band').strict_band.to_numpy()[grid].all(),'NIR strict calibration unavailable');require(fresh['detector_band_indices']==contract['detector_band_indices'],'A wavelength grid changed')
    # Native exact D clipping mask from the new raw scan, independent of the saved mask.
    im,_=p.cal.open_scan(r,w);raw=im.open_memmap(interleave='bip',writable=False);rt,rb,xl,xr=p.cal.roi(r);satd=np.empty_like(sa)
    for i in range(0,len(sa),64):
        k=min(len(sa),i+64);satd[i:k]=(np.asarray(raw[rt+i:rt+k,xl:xr,:])[...,grid]==4095).any(-1)
    require(np.array_equal(satd,prior_mask['sat_D']),'D native clipping differs from pilot');del im,raw
    # All clipped per-band values are already NaN in the frozen calibration implementation.
    # Use a separate quality file and contract; keep original all-band flags in new output.
    (shared/'quality.npz').rename(shared/'quality_all_native.npz');q['sat']=satd;np.savez(shared/'quality.npz',**q);fresh.update(detector_band_indices=grid.tolist(),quality_sha256=p.sha(shared/'quality.npz'),experiment='NIR_D_GEOMETRY_ONLY',saturation_policy='any selected D band clipped',all_native_quality_sha256=p.sha(shared/'quality_all_native.npz'));p.write(shared/'contract.json',fresh)
    ctx=s.read(root/'context.json');cmd=[str(ctx['native_args']['rc3_python']),str(code/'engine/run_new_core_workflow_rc3.py'),'--config',str(out/'geometry_config.json'),'--dataid',did,'--noise-params-json',ctx['native_args']['noise_params'],'--allow-manual-detector-window','--skip-overview','--skip-preview'];env=p.native.native_roi_environment(os.environ,geom);env['RC4_V11_SHARED']=str(shared);env['PYTHONUNBUFFERED']='1'
    print(f'[{did}] full native D detector + shape + physics',flush=True)
    with (newscan/'engine.log').open('w') as f:subprocess.run(cmd,env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
    p.native.inspect_outputs(out,did,geom,require_marker=False);sd=image_mask(newsample/'bubbles','*_center_support.png');bd=image_mask(newsample/'shape','*_bubble_mask.png');dj=s.read(s.one(newsample/'bubbles','*_summary.json'));seed=pd.read_csv(s.one(newsample/'bubbles','*_bubbles.csv'));require(np.array_equal(sd,prior_mask['support_D']),'D full reconstruction support differs from seed pilot');require(s.coords_set(coords(seed))==s.coords_set(prior_mask['seeds_D']),'D full reconstruction seeds differ from pilot');require(dj['summary']['selected_band_indices']==grid.tolist(),'Wrong full detector grid')
    prev=pd.read_csv(s.HERE/'seed_baseline.csv');prev=prev[(prev.DataID==did)&(prev['mode']=='D')].iloc[0];require(len(seed)==prev.seeds and sd.sum()==prev.centers and np.isclose(dj['summary']['sigma_residual'],prev.sigma,rtol=1e-7,atol=1e-10),'D baseline summary mismatch')
    for f in ['bubble_object_table_rc3.csv','bubble_physics_profiles_rc3.csv','strict_depth_map_rc3.csv']:shutil.copy2(newsample/'physics'/f,newscan/f)
    from bubble_area import augment
    augment(newscan,r,sd,bd,dj);d=pd.read_csv(newscan/'bubble_object_table_rc3.csv');dp=pd.read_csv(newscan/'bubble_physics_profiles_rc3.csv');require(s.coords_set(coords(d))==s.coords_set(coords(seed)),'Shape stage changed seed inventory');require(np.allclose(ap.depth_center_m,dp.depth_center_m,rtol=0,atol=1e-9),'A/D depth grid differs');require(int(dp.rc4_window_valid.sum())==int(prev.valid_windows),'D supported windows differ from seed pilot')
    pitch=float(dj['config']['pixel_size_um']);require(np.isclose(pitch,j['config']['pixel_size_um']),'Pixel pitch changed');require(dj['summary']['rc4_side_margin_effective_px']==j['summary']['rc4_side_margin_effective_px'],'Side margins changed');r=s.SimpleNamespace(**r._asdict(),margins=dj['summary']['rc4_side_margin_effective_px'])
    z,both,cp=compare_common(a,d,sa,sd,ba,bd,r,pitch,ap);av=ap.rc4_density_status.eq('PASS');dv=dp.rc4_density_status.eq('PASS');z.update(DataID=did,section=r.Tube_Section,Exposure=r.Exposure,FrameRate=r.FrameRate,A_valid_windows=int(av.sum()),D_valid_windows=int(dv.sum()),new_windows=int((~av&dv).sum()),lost_windows=int((av&~dv).sum()),A_total_objects=int(truth(a.rc4_valid_census_object).sum()),D_total_objects=int(truth(d.rc4_valid_census_object).sum()),status='PASS_GEOMETRY_DIAGNOSTIC_ONLY')
    # Explicit separate fallback proposal, never replace even one A-valid measurement.
    f=pd.DataFrame({'depth_center_m':ap.depth_center_m,'A_status':ap.rc4_density_status,'D_status':dp.rc4_density_status,'A_support':ap.rc4_center_support_fraction,'D_support':dp.rc4_center_support_fraction,'proposed_source':np.where(av,'A_FROZEN',np.where(dv,'D_PENDING_ACCEPTANCE','MISSING'))})
    for c in TRACKS:f['A_'+c]=ap[c].where(av);f['D_'+c]=dp[c].where(dv)
    f.to_csv(newscan/'paired_profiles.csv',index=False);cp.to_csv(newscan/'common_support_profiles.csv',index=False);both.to_csv(newscan/'matched_objects.csv.gz',index=False,compression='gzip')
    for name,o in [('A',a),('D',d)]:o[OBJ].to_csv(newscan/(name+'_geometry_objects.csv.gz'),index=False,compression='gzip')
    np.savez_compressed(newscan/'geometry_masks.npz',support_A=sa,support_D=sd,bubble_A=ba,bubble_D=bd)
    pics=render(r,oldscan,oldsample,newscan,newsample,sa,sd,ba,bd,ap,dp,both,cp);(newscan/'fragment.html').write_text('<h2>'+html.escape(did)+'</h2>'+pd.DataFrame([z]).T.to_html(header=False)+''.join('<img src="'+x+'">' for x in pics));p.write(newscan/'result.json',z)
    # Remove only large intermediates created in this isolated output after successful verification.
    for name in ['calibrated.npy','preview_rgb.npy']:(shared/name).unlink()
    require(chk==p.fingerprint(root,did),'Frozen v13 fingerprint changed during experiment');return z

def work(code,root,prior,out,did):
    try:return run_one(code,root,prior,out,did)
    except Exception as e:
        q=out/'scans'/did;q.mkdir(parents=True,exist_ok=True);(q/'error.txt').write_text(traceback.format_exc());return dict(DataID=did,status='HOLD',reason=str(e))

def main():
    a=argparse.ArgumentParser();a.add_argument('--code',required=True,type=Path);a.add_argument('--root',required=True,type=Path);a.add_argument('--prior',required=True,type=Path);a.add_argument('--out',required=True,type=Path);a.add_argument('--workers',type=int,default=2);x=a.parse_args();code,root,prior,out=[v.resolve() for v in (x.code,x.root,x.prior,x.out)];require(all(out!=r and r not in out.parents and out not in r.parents for r in [root,prior,code]),'Output must be disjoint from input trees');p,_=s.load_engine(code,root);require(x.workers>0,'Invalid worker count')
    ctx=s.read(root/'context.json');manifest=s.read(root/'_batch/rc4/reprocessing_manifest.json');hashes=manifest['input_hashes'];config=Path(ctx['config']);require(p.sha(config)==hashes['new_config'],'Frozen config changed');cfg=s.read(config);require(p.sha(Path(cfg['metadata_csv']))==hashes['new_operational_csv'],'Frozen operational metadata changed');require(p.sha(Path(ctx['native_args']['noise_params']))==hashes['noise_params'],'Frozen noise params changed')
    for name,sha in hashes['engine_tree'].items():require(p.sha(code/'engine'/name)==sha,'Engine file changed: '+name)
    require(all((prior/d/'native_masks.npz').is_file() for d in IDS),'Native prior masks missing; use Jetstream NIR pilot output directory, not the compact tarball')
    plan=p.cal.plan_table();sizes=((plan.r1-plan.r0)*(plan.c1-plan.c0))[plan.DataID.isin(IDS)];reserve=int(sizes.nlargest(min(x.workers,len(IDS))).sum()*224*4*1.5+3*2**30);free=shutil.disk_usage(out.parent).free;print(f'[RESOURCE] free={free/2**30:.1f} GiB; scratch reserve={reserve/2**30:.1f} GiB',flush=True);require(free>=reserve,'Insufficient output disk reserve; reduce workers or choose a different output root')
    out.mkdir(parents=True,exist_ok=False);new=p.native.rebase_config(cfg,root,out);new['metadata_csv']=cfg['metadata_csv'];require(Path(new['output_root']).resolve()==out/'ALHIC-2501','Unexpected rebased output root');p.write(out/'geometry_config.json',new)
    for k in ('detector','shape','profile'):require(new.get(k)==cfg.get(k),'Unexpected changed pipeline settings: '+k)
    res=[];start=time.monotonic()
    with cf.ProcessPoolExecutor(max_workers=x.workers) as ex:
        fs={ex.submit(work,code,root,prior,out,d):d for d in IDS}
        while fs:
            ready,_=cf.wait(fs,timeout=10,return_when=cf.FIRST_COMPLETED)
            if not ready:
                detail=[]
                for did in fs.values():
                    f=out/'scans'/did/'engine.log'
                    if f.exists():
                        with f.open('rb') as h:h.seek(max(0,f.stat().st_size-2000));tail=h.read().decode(errors='replace').strip().splitlines()
                        if tail:detail.append(did+': '+tail[-1][:100])
                print(f'[HEARTBEAT] {len(res)}/{len(IDS)} elapsed={time.monotonic()-start:.0f}s '+ ' | '.join(detail),flush=True)
            for f in ready:
                did=fs.pop(f)
                try:z=f.result()
                except Exception as e:z=dict(DataID=did,status='HOLD',reason=str(e))
                res.append(z);print('[SCAN]',did,z['status'],z.get('new_windows'),z.get('reason',''),flush=True);pd.DataFrame(res).to_csv(out/'geometry_summary.csv',index=False)
    q=pd.DataFrame(res);parts=['<!doctype html><meta charset="utf-8"><title>NIR geometry validation</title><style>body{font:15px system-ui;max-width:1300px;margin:auto;padding:20px}img{display:block;max-width:100%}table{border-collapse:collapse;font-size:12px;display:block;overflow-x:auto}td,th{padding:4px;border:1px solid #ccc}h2{border-top:1px solid #aaa;padding-top:16px}</style><h1>Measured RC4 NIR geometry validation</h1><p>A: original frozen v13, D: 850–900 nm 18-band detector with native selected-band clipping exclusion, unchanged shape and profile implementation. Both masks and candidate seeds are checked against the native seed pilot. Cyan = reconstructed union mask on eligible centers, red = unavailable. Same-support comparisons use the intersection of both center masks. Native-pixel orientation and elongation retain legacy definitions; physical equivalent diameter in matched-object analysis uses audited projected area. No optical measurements or layer data changed. No fallback released.</p>',q[[c for c in ['DataID','status','A_valid_windows','D_valid_windows','new_windows','common_D_over_A_count','A_object_retention','D_object_agreement','matched_median_ratio_rc4_projected_area_mm2','median_matched_angle_error_deg'] if c in q]].to_html(index=False)]
    for did in IDS:
        f=out/'scans'/did/'fragment.html';e=f.with_name('error.txt')
        if f.exists():parts.append(f.read_text())
        elif e.exists():parts.append('<h2>'+did+' HOLD</h2><pre>'+html.escape(e.read_text())+'</pre>')
    (out/'measured_geometry_review.html').write_text('\n'.join(parts));archive=out.with_suffix('.tar.gz');names={'paired_profiles.csv','common_support_profiles.csv','matched_objects.csv.gz','A_geometry_objects.csv.gz','D_geometry_objects.csv.gz','geometry_masks.npz','error.txt','result.json','bubble_area_qc.json'}
    with tarfile.open(archive,'x:gz') as t:
        for f in [out/'geometry_summary.csv',out/'measured_geometry_review.html',out/'geometry_config.json']+[f for f in (out/'scans').rglob('*') if f.is_file() and f.name in names]:t.add(f,arcname=str(f.relative_to(out)))
    print('[REVIEW]',archive,flush=True);print(q.status.value_counts().to_string(),flush=True)
if __name__=='__main__':main()
