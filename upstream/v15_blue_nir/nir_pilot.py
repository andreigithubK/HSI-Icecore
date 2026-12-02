#!/usr/bin/env python3
"""Read-only native multi-band seed-stage experiment; no change to v13."""
import saturation_pilot as s
from saturation_pilot import np,pd,plt,Image,Path,SimpleNamespace,cf,time,json,html,tarfile,argparse,traceback
from scipy.spatial import cKDTree
MODES={'A':(550,900,24),'B':(550,900,24),'E':(550,900,18),'C':(800,900,18),'D':(850,900,18)}
LABELS={'A':'A: frozen all-band mask','B':'B: broad 24','E':'E: broad 18 control','C':'C: 800–900 nm','D':'D: 850–900 nm'}

def grids(w,u):
    d={}
    for name,(lo,hi,n) in MODES.items():
        e=np.flatnonzero(u&(w>=lo)&(w<=hi));s.require(len(e)>=n,f'{name}: insufficient common bands');i=e[np.linspace(0,len(e)-1,n).round().astype(int)];s.require(len(np.unique(i))==n,'Duplicate bands');d[name]=i
    return d

def raw_scan(p,r,base,co):
    w=base.wavelength_nm.to_numpy();u=base.usable_common_gain.to_numpy()==1;g=grids(w,u);k=co.sort_values('band');s.require(np.array_equal(k.band,base.band) and np.allclose(k.wavelength_nm,w),'Coefficient wavelength mismatch');strict=k.strict_band.to_numpy()==1;gp=base.common_gain_DN_per_unit_white_at_exposure1.to_numpy()*k.preview_transfer.to_numpy();gs=base.common_gain_DN_per_unit_white_at_exposure1.to_numpy()*k.strict_transfer.to_numpy();s.require(np.allclose(k.preview_transfer.to_numpy()[strict],k.strict_transfer.to_numpy()[strict]),'Strict/preview gain differs')
    ok={name:bool(strict[idx].all() and np.isfinite(gs[idx]).all() and (gs[idx]>0).all()) for name,idx in g.items()};s.require(ok['A'] and ok['B'],'Baseline grid lacks strict gains');union=np.unique(np.concatenate([idx for name,idx in g.items() if ok[name]]));local={name:np.searchsorted(union,idx) for name,idx in g.items() if ok[name]}
    im,di=p.cal.open_scan(r,w);r0,r1,c0,c1=p.cal.roi(r);h,bw=r1-r0,c1-c0;mm=im.open_memmap(interleave='bip',writable=False);dark=p.setup(im,di,p.cal.roi(r),w);kr=p.weights(w,u);cube=np.empty((h,bw,len(union)),np.float32);rgb=np.empty((h,bw,3),np.float32);masks={name:np.zeros((h,bw),bool) for name in local};counts=np.zeros(len(w),np.int64)
    for i in range(0,h,32):
        j=min(h,i+32);raw=np.asarray(mm[r0+i:r0+j,c0:c1,:],np.float32);s.require(not np.any(raw>4095),'Raw DN exceeds 4095');clip=raw==4095;counts+=clip.sum((0,1));a,z,_=p.calibrate_block(raw,dark,gp,u,float(r.Exposure),kr);cube[i:j]=z[...,union];rgb[i:j]=a
        for name in local:masks[name][i:j]=clip.any(-1) if name=='A' else clip[...,g[name]].any(-1)
    return g,local,cube,rgb,masks,counts,ok

def match(a,b,radius=2.):
    """Deterministic nearest-distance greedy one-to-one match; not truth labels."""
    if not len(a) or not len(b):return 0,0,np.nan
    # reserve exact coordinates first; remaining pairs sorted by distance/index.
    aa={tuple(v):i for i,v in enumerate(a)};bb={tuple(v):i for i,v in enumerate(b)};common=aa.keys()&bb.keys();used_a={aa[v] for v in common};used_b={bb[v] for v in common};dist=[0.]*len(common)
    edges=[]
    for i,js in enumerate(cKDTree(b).query_ball_point(a,radius)):
        if i in used_a:continue
        for j in js:
            if j not in used_b:edges.append((float(np.linalg.norm(a[i]-b[j])),i,j))
    for d,i,j in sorted(edges):
        if i not in used_a and j not in used_b:used_a.add(i);used_b.add(j);dist.append(d)
    return len(common),len(dist),float(np.median(dist)) if dist else np.nan

def profile(r,pp,cfg,results):
    h,bw=results['A'][1].shape;step=(r.d1-r.d0)/h;depth=r.d0+np.arange(h)*step;safety=max(12,cfg.shape_patch_radius_px,cfg.spectral_background_outer_px);nom=bw-max(safety,min(cfg.ignore_left_px,int(.10*bw)))-max(safety,min(cfg.ignore_right_px,int(.10*bw)));rows=[]
    for row in pp.itertuples(index=False):
        i,k=np.searchsorted(depth,[row.depth_left_m-1e-10,row.depth_right_m-1e-10]);den=(k-i)*nom;z={'depth_center_m':row.depth_center_m,'edge':row.rc4_density_status=='EDGE_EXCLUDED'}
        for name,(_,mask,coord,_) in results.items():
            n=int(mask[i:k].sum());nc=int(((coord[:,0]>=i)&(coord[:,0]<k)).sum());z['support_'+name]=n/den if den else 0.;z['seeds_'+name]=nc;z['seed_density_'+name]=nc/(n*.1*step*1000/100) if n else np.nan
        rows.append(z)
    return pd.DataFrame(rows)

def render(r,rgb,masks,results,g,w,counts,prof):
    from gamma_curve import gamma_tone
    h,bw=rgb.shape[:2];step=(r.d1-r.d0)/h;length=min(180,h);a=results['A'][1];recovered=np.zeros_like(a)
    for name in ('C','D'):
        if name in results:recovered|=results[name][1]&~a
    # one central crop, one max-recovery crop (not representative sampling).
    starts=[('Central crop',max(0,(h-length)//2)),('Largest NIR support gain',int(np.argmax(np.convolve(recovered.sum(1),np.ones(length,dtype=int),mode='valid'))))];images=[]
    for desc,i in starts:
        j=i+length;ext=[0,bw*.1,j*step*1000,i*step*1000];im=np.nan_to_num(gamma_tone(rgb[i:j],2.1,1.0274677276611328,60.),nan=0.);names=list(results);fig,axs=plt.subplots(2,len(names)+1,figsize=(2.45*(len(names)+1),7.4),sharey=True,squeeze=False)
        axs[0,0].imshow(im,extent=ext,aspect='equal');axs[0,0].set_title('Calibrated HDR');axs[1,0].imshow(im,extent=ext,aspect='equal');ov=np.zeros((length,bw,4));ov[masks['A'][i:j]]=[1,0,0,.85];axs[1,0].imshow(ov,extent=ext,aspect='equal');axs[1,0].set_title('Native all-band clipping')
        for col,name in enumerate(names,1):
            src,mask,coords,_=results[name];axs[0,col].imshow(src[i:j],extent=ext,aspect='equal',cmap='gray',vmin=0,vmax=1);axs[0,col].set_title(LABELS[name],fontsize=9);axs[1,col].imshow(im,extent=ext,aspect='equal');ov=np.zeros((length,bw,4));ov[~mask[i:j]]=[.9,.1,.1,.27];axs[1,col].imshow(ov,extent=ext,aspect='equal');c=coords[(coords[:,0]>=i)&(coords[:,0]<j)];axs[1,col].scatter((c[:,1]+.5)*.1,(c[:,0]+.5)*step*1000,s=6,c='cyan',linewidths=0);axs[1,col].set_title('Support / seeds',fontsize=9)
        for ax in axs[1]:ax.set_xlabel('Across ROI (mm)')
        axs[0,0].set_ylabel('Depth from ROI top (mm)');axs[1,0].set_ylabel('Depth from ROI top (mm)');fig.suptitle(f'{r.DataID} · {desc} · {r.d0+i*step:.4f}–{r.d0+j*step:.4f} m');fig.tight_layout();images.append(s.data_uri(fig))
    fig,axs=plt.subplots(3,1,figsize=(11,8));axs[0].plot(w,counts/(h*bw)*100,color='gray',label='Native clipping');
    for name in ('B','E','C','D'):
        if name in results:axs[0].scatter(w[g[name]],counts[g[name]]/(h*bw)*100,s=12,label=LABELS[name]);axs[1].plot(prof.depth_center_m,prof['support_'+name],label=name);axs[2].plot(prof.depth_center_m,prof['seed_density_'+name].where((prof['support_'+name]>=.5)&~prof.edge),label=name)
    axs[1].plot(prof.depth_center_m,prof.support_A,label='A',color='black',ls='--');axs[2].plot(prof.depth_center_m,prof.seed_density_A.where((prof.support_A>=.5)&~prof.edge),label='A',color='black',ls='--');axs[0].set(xlabel='Wavelength (nm)',ylabel='Clipped samples (%)');axs[1].axhline(.5,ls=':',color='gray');axs[1].set(ylabel='Center support fraction',ylim=(-.03,1.03));axs[2].set(xlabel='Depth (m)',ylabel='Candidate seeds / cm²\n(supported windows only)');[ax.legend(fontsize=8) for ax in axs];fig.tight_layout();images.append(s.data_uri(fig));return images

def run_one(code,root,out,r):
    p,det=s.load_engine(code,root);did=r.DataID;d=out/did;d.mkdir();base,manual=p.standards();old=r.science_state=='PROVISIONAL_PASS';cfg,j=s.config(root,did if old else s.REFERENCE,det)
    if old:
        cfpath=root/'panels'/did/'coefficients.csv';co=pd.read_csv(cfpath);contract=s.read(root/'shared'/did/'contract.json');s.require(s.sha(cfpath)==contract['coefficients_sha256'],'Coefficient hash mismatch');s.require(contract['roi']==list(p.cal.roi(r)) and np.isclose(contract['exposure'],r.Exposure),'ROI or exposure mismatch');s.require(s.sha(Path(contract['native_header']))==contract['source_header_sha256'] and s.sha(Path(contract['dark_header']))==contract['dark_header_sha256'],'Native header hash mismatch')
    else:
        t=p.panel(r,base,d);z,_=p.cal.transfer(t,base,manual);co=p.cal.coefficients(did,z,base);co.to_csv(d/'coefficients.csv',index=False)
    g,local,cube,rgb,masks,counts,ok=raw_scan(p,r,base,co);w=base.wavelength_nm.to_numpy();results={};previous=pd.read_csv(s.HERE/'measured_AB_baseline.csv').set_index('DataID').loc[did]
    if old:
        s.require(np.array_equal(g['A'],contract['detector_band_indices']),'Detector grid changed');quality=root/'shared'/did/'quality.npz';s.require(s.sha(quality)==contract['quality_sha256'],'Quality hash mismatch');q=np.load(quality);s.require(np.array_equal(q['sat'],masks['A']) and np.array_equal(q['sat_counts'],counts),'Native saturation replay mismatch')
    for name in MODES:
        if not ok[name]:continue
        print(f'[{did}] {LABELS[name]}',flush=True);results[name]=s.seed_stage(cube[...,local[name]],masks[name],cfg,det)
        if name in ('A','B'):
            _,su,cc,sigma=results[name];s.require(int(su.sum())==previous[name+'_centers'] and len(cc)==previous[name+'_seed_count'] and np.isclose(sigma,previous['sigma_'+name],rtol=1e-7,atol=1e-10),f'{name}: previous native measurement mismatch')
        if name=='A' and old:
            _,sa,ca,sigma=results[name];sd=root/'ALHIC-2501'/did/'bubbles';orig=pd.read_csv(s.one(sd,'*_bubbles.csv'),usecols=['row_px','col_px']);s.require(np.array_equal(np.asarray(Image.open(s.one(sd,'*_center_support.png')).convert('L'))>0,sa),'A support mismatch');s.require(s.coords_set(ca)==s.coords_set(orig.to_numpy(int)),'A seed mismatch')
    del cube
    pp=pd.read_csv(root/'scans'/(did if old else s.REFERENCE)/'bubble_physics_profiles_rc3.csv');prof=profile(r,pp,cfg,results);prof.to_csv(d/'support_profiles.csv',index=False)
    if old:s.require(np.allclose(prof.support_A,pp.rc4_center_support_fraction,rtol=0,atol=1e-10),'Baseline profile mismatch')
    inter=~prof.edge;sa=results['A'][1];ca=results['A'][2];rows=[]
    for name in MODES:
        base_row=dict(DataID=did,section=r.Tube_Section,Exposure=r.Exposure,FrameRate=r.FrameRate,TopLight=r.TopLight,BottomLight=r.BottomLight,mode=name,band_count=len(g[name]),wavelength_min=w[g[name][0]],wavelength_max=w[g[name][-1]],baseline_native_verified=old,previous_AB_replay=True)
        if name not in results:rows.append(dict(base_row,status='HOLD_STRICT_BANDS'));continue
        src,mask,c,noise=results[name];common=sa&mask;ac=ca[common[ca[:,0],ca[:,1]]];bc=c[common[c[:,0],c[:,1]]];exact,matched,dist=match(ac,bc);aonly=sa&~mask;new=mask&~sa;new_count=int(new[c[:,0],c[:,1]].sum());pvalid=inter&(prof['support_'+name]>=.5);a_valid=inter&(prof.support_A>=.5)
        rows.append(dict(base_row,status='PASS_SEED_DIAGNOSTIC',roi_pixels=mask.size,native_sat_fraction=float(masks[name].mean()),centers=int(mask.sum()),new_centers=int(new.sum()),lost_centers=int(aonly.sum()),seeds=len(c),new_support_seeds=new_count,common_support_centers=int(common.sum()),A_seeds_common=len(ac),variant_seeds_common=len(bc),exact_matches=exact,matches_2px=matched,median_match_distance_px=dist,baseline_retention=matched/len(ac) if len(ac) else np.nan,variant_agreement=matched/len(bc) if len(bc) else np.nan,interior_windows=int(inter.sum()),valid_windows=int(pvalid.sum()),recovered_windows=int((pvalid&~a_valid).sum()),lost_windows=int((a_valid&~pvalid).sum()),sigma=float(noise)))
    pd.DataFrame(rows).to_csv(d/'summary.csv',index=False);pd.DataFrame({'wavelength_nm':w,'clipped_count':counts,'roi_pixels':sa.size,**{name:np.isin(np.arange(len(w)),idx) for name,idx in g.items()}}).to_csv(d/'band_saturation.csv',index=False)
    np.savez_compressed(d/'native_masks.npz',**{f'sat_{n}':v for n,v in masks.items()},**{f'support_{n}':v[1] for n,v in results.items()},**{f'seeds_{n}':v[2] for n,v in results.items()})
    pics=render(r,rgb,masks,results,g,w,counts,prof);(d/'fragment.html').write_text('<h2>'+html.escape(did)+'</h2>'+pd.DataFrame(rows).to_html(index=False)+''.join('<img src="'+x+'">' for x in pics));return rows

def work(code,root,out,row):
    r=SimpleNamespace(**row,manual_control=False);r.configuration=f'{r.TopLight:g}/{r.BottomLight:g}/{r.Exposure:g}/{r.FrameRate:g}'
    try:return run_one(code,root,out,r)
    except Exception as e:
        (out/r.DataID).mkdir(exist_ok=True);(out/r.DataID/'error.txt').write_text(traceback.format_exc());return [dict(DataID=r.DataID,status='HOLD',reason=str(e))]

def main():
    a=argparse.ArgumentParser();a.add_argument('--code',type=Path,required=True);a.add_argument('--root',type=Path,required=True);a.add_argument('--out',type=Path,required=True);a.add_argument('--workers',type=int,default=2);x=a.parse_args();code=x.code.resolve();root=x.root.resolve();out=x.out.resolve();s.require(out!=root and root not in out.parents,'Output overlaps v13');s.require(x.workers>0,'workers must be positive');s.load_engine(code,root);out.mkdir(parents=True,exist_ok=False)
    rows=pd.concat([pd.read_csv(s.HERE/'upper150_exposures.csv'),pd.read_csv(s.HERE/'highfps_controls.csv')],ignore_index=True).set_index('DataID',drop=False);s.require(rows.index.is_unique,'Duplicate pilot IDs');plan=[rows.loc[d].to_dict() for d in s.PILOT];s.require(all(r['geometry']=='GEOMETRY_PASS' for r in plan),'Pilot geometry blocked');res=[];start=time.monotonic();done_count=0
    with cf.ProcessPoolExecutor(max_workers=x.workers) as ex:
        fs={ex.submit(work,code,root,out,r):r['DataID'] for r in plan}
        while fs:
            done,_=cf.wait(fs,timeout=10,return_when=cf.FIRST_COMPLETED)
            if not done:print(f'[HEARTBEAT] {done_count}/{len(plan)} elapsed={time.monotonic()-start:.0f}s active/queued={list(fs.values())}',flush=True)
            for f in done:
                did=fs.pop(f)
                try:z=f.result()
                except Exception as e:z=[dict(DataID=did,status='HOLD',reason=str(e))]
                res.extend(z);done_count+=1;print('[SCAN]',did,[(v.get('mode'),v['status'],v.get('valid_windows')) for v in z],flush=True);pd.DataFrame(res).to_csv(out/'nir_summary.csv',index=False)
    q=pd.DataFrame(res);parts=['<!doctype html><meta charset="utf-8"><title>RC4 NIR native pilot</title><style>body{font:15px system-ui;max-width:1450px;margin:auto;padding:20px}img{max-width:100%;display:block}table{border-collapse:collapse;font-size:11px;display:block;overflow-x:auto}td,th{border:1px solid #ccc;padding:4px}h2{border-top:1px solid #aaa;padding-top:20px}</style><h1>RC4 NIR seed-stage experiment</h1><p>A frozen baseline; B broad 24 detector-mask baseline; E broad 18 control; C 800–900 and D 850–900 nm, both 18 distinct bands. All non-A variants reject saturation in their own selected bands. Strict gain required for every selected band. Spatial settings unchanged; native pixel matching within 2 pixels on mutually eligible area, not ground truth. Seeds are not validated bubble shapes or density. Red shading denotes unavailable center support; cyan dots denote candidate seeds. Central crop and maximum recovered-support crop shown separately.</p>',q.to_html(index=False)]
    for did in s.PILOT:
        f=out/did/'fragment.html';e=out/did/'error.txt'
        if f.exists():parts.append(f.read_text())
        elif e.exists():parts.append('<h2>'+did+' HOLD</h2><pre>'+html.escape(e.read_text())+'</pre>')
    (out/'measured_NIR_review.html').write_text('\n'.join(parts));archive=out.with_suffix('.tar.gz')
    with tarfile.open(archive,'x:gz') as t:
        for f in out.rglob('*'):
            if f.is_file() and f.name not in ('native_masks.npz','fragment.html') and f.suffix in ('.csv','.json','.txt','.html'):t.add(f,arcname=str(f.relative_to(out)))
    print('[REVIEW]',archive,flush=True);print(q.status.value_counts().to_string(),flush=True)
if __name__=='__main__':main()
