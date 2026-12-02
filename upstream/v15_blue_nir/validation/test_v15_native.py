
import sys, tempfile, json, os, subprocess
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import numpy as np, pandas as pd
from PIL import Image
engine=Path(sys.argv[1]).resolve()
sys.path[:0]=[str(engine),str(engine/'engine/hsi_bubble_detector_rc3')]
import parallel as p
import geometry_pilot as g
import run_recovery as v
from routing import make_profile, merge_scan, MODES
import hsi_bubble_detector_core_rc3 as det
from rc4_geometry import Geometry
from bubble_area import augment
with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp);did='HSIUM-SYNTH';geom=Geometry(did,310.,310.12,5,145,20,120,15,105);d0,d1=geom.roi_depth_bounds();h,bw=geom.roi_height,geom.roi_width
    cap=root/'synthetic/capture';cap.mkdir(parents=True);hdr=cap/'synthetic.hdr';hdr.write_text('synthetic header stub; no ENVI IO in detector');(cap/'DARKREF_synthetic.hdr').write_text('synthetic dark')
    r=SimpleNamespace(DataID=did,Tube_Section='SYNTH',r0=geom.rt,r1=geom.rb,c0=geom.xl,c1=geom.xr,d0=d0,d1=d1,Exposure=2.,hsi_scan_dir=str(cap.parent),DirName='synthetic')
    b,m=p.standards();w=b.wavelength_nm.to_numpy();u=b.usable_common_gain.eq(1).to_numpy();gain=b.common_gain_DN_per_unit_white_at_exposure1.to_numpy();rng=np.random.default_rng(14);gain_safe=np.where(u,gain,0).astype(np.float32);dark=np.full((bw,224),203,np.float32);full=np.zeros((geom.rb,geom.xr,224),np.float32)
    optical=rng.normal(.55,.015,(h,bw)).astype(np.float32)
    for y in range(20,h-20,12):
        for x in (20,45,70): optical[y-1:y+2,x-1:x+2]+=1.1
    full[geom.rt:geom.rb,geom.xl:geom.xr,:]=dark[None,:,:]+2*gain_safe[None,None,:]*optical[...,None]
    grids=v.fixed_bands(w,u);grids['A']=g.n.grids(w,u)['A'];clipband=int(grids['A'][8]);assert clipband not in grids['NIR'] and clipband not in grids['BLUE']
    full[geom.rt+85,geom.xl+42,clipband]=4095
    full[geom.rt+50,geom.xl+42,grids['NIR'][0]]=4095
    full[geom.rt+20,geom.xl+42,grids['BLUE'][0]]=4095
    k=pd.DataFrame(dict(DataID=did,band=b.band,wavelength_nm=w,strict_transfer=np.where(u,1.,np.nan),preview_transfer=1.,strict_band=u.astype(int),preview_estimated=0))
    meta=pd.DataFrame([dict(DataID=did,CoreID='ALHIC-2501',CoreDir='ALHIC-2501',Tube_Section='SYNTH',TopLight=50,BottomLight=100,TopDepth=geom.d0,BottomDepth=geom.d1,PxDimensions=', '.join(map(str,geom.roi_tuple())),RC4_physical_y0=geom.y0,RC4_physical_y1=geom.y1,RC4_roi_depth_top_m=d0,RC4_roi_depth_bottom_m=d1,hsi_scan_dir=str(cap.parent),DirName='synthetic')]);mp=root/'meta.csv';meta.to_csv(mp,index=False)
    fake=SimpleNamespace(open_memmap=lambda **kw:full);result={}
    for mode in ['A']:
        dest=root/mode;panel=dest/'panels'/did;panel.mkdir(parents=True);k.to_csv(panel/'coefficients.csv',index=False)
        with patch.object(p.cal,'open_scan',return_value=(fake,None)),patch.object(p,'setup',return_value=dark):p.prepare_cube(r,b,k,dest)
        shared=dest/'shared'/did;contract=p.read(shared/'contract.json');q=dict(np.load(shared/'quality.npz'));grid=grids[mode]
        if mode!='A':
            sat=(full[geom.rt:geom.rb,geom.xl:geom.xr,:][...,grid]==4095).any(-1);q['sat']=sat;np.savez(shared/'quality.npz',**q);contract['detector_band_indices']=grid.tolist();p.write(shared/'contract.json',contract)
        cfg={'metadata_csv':str(mp),'output_root':str(dest/'ALHIC-2501'),'hsi_root':str(root),'python':sys.executable,'detector':{'core_aoi_mode':'metadata','reference_select':'current','spectral_calibration':'none','no_core_mask_auto':True,'verbose':False,'threshold_mad':0.7,'median_size':7,'max_bands':24,'edge_margin_px':3,'ignore_left_px':2,'ignore_right_px':2,'ignore_top_px':2,'ignore_bottom_px':2,'max_spots':0},'shape':{'coord_mode':'image'},'profile':{'window_m':.01,'step_m':.005},'preview':{'embed_images':True}}
        cp=dest/'config.json';p.write(cp,cfg);env=p.native.native_roi_environment(os.environ,geom);env['RC4_V11_SHARED']=str(shared)
        cmd=[sys.executable,str(engine/'engine/run_new_core_workflow_rc3.py'),'--config',str(cp),'--dataid',did,'--noise-params-json',str(engine/'engine/defaults/session_noise_params_rc3_REFERENCE_ONLY_DEFAULT.json'),'--allow-manual-detector-window','--skip-overview','--skip-preview']
        log=dest/'engine.log'
        with log.open('w') as f:proc=subprocess.run(cmd,env=env,stdout=f,stderr=subprocess.STDOUT)
        if proc.returncode:raise RuntimeError(log.read_text()[-8000:])
        p.native.inspect_outputs(dest,did,geom,require_marker=False)
        sample=dest/'ALHIC-2501'/did;sc=sample/'physics';summary=p.read(g.s.one(sample/'bubbles','*_summary.json'));sa=g.image_mask(sample/'bubbles','*_center_support.png');ba=g.image_mask(sample/'shape','*_bubble_mask.png')
        oldcfg=summary['config'].copy();oldcfg['ignore_left_px'],oldcfg['ignore_right_px']=summary['summary']['rc4_side_margin_original_px'];og=det.BottomDetectorConfig(**oldcfg)
        cube=np.load(shared/'calibrated.npy',mmap_mode='r');_,ss,seeds,noise=g.s.seed_stage(cube[...,grid],q['sat'],og,det)
        assert np.array_equal(sa,ss);assert g.s.coords_set(seeds)==g.s.coords_set(pd.read_csv(g.s.one(sample/'bubbles','*_bubbles.csv'))[['row_px','col_px']].to_numpy(int))
        augment(sc,r,sa,ba,summary);obj=pd.read_csv(sc/'bubble_object_table_rc3.csv');prof=pd.read_csv(sc/'bubble_physics_profiles_rc3.csv');assert all(c in obj for c in g.OBJ),set(g.OBJ)-set(obj.columns);assert all(c in prof for c in g.TRACKS),set(g.TRACKS)-set(prof.columns)
        assert g.s.coords_set(g.coords(obj))==g.s.coords_set(seeds)
        result[mode]=(obj,prof,sa,ba,sample,sc,summary)
        print('PASS actual native '+mode+' detector/shape/physics + exact seed-stage agreement:',len(obj),'objects',flush=True)

    a, baseline, a_support, a_mask, sample, sc, a_summary = result["A"]
    a_root = root / "A"
    p.write(a_root / "context.json", {"native_args": {
        "rc3_python": sys.executable,
        "noise_params": str(engine / "engine/defaults/session_noise_params_rc3_REFERENCE_ONLY_DEFAULT.json"),
    }})
    recovery = root / "recovery"
    native_scan = recovery / "scans" / did
    native_scan.mkdir(parents=True)
    wing_grids = v.fixed_bands(w, u)
    clipping = v.band_clipping(full, p.cal.roi(r), wing_grids, (h, bw))
    assert np.array_equal(clipping["JOINT"], clipping["BLUE"] | clipping["NIR"])
    assert clipping["BLUE"].sum() == clipping["NIR"].sum() == 1
    support = {"A": a_support}
    masks = {"A": a_mask}
    objects = {"A": a}
    for mode in MODES[1:]:
        dest = recovery / mode
        dest.mkdir()
        cfg["output_root"] = str(dest / "ALHIC-2501")
        p.write(dest / "geometry_config.json", cfg)
        support[mode], masks[mode], objects[mode], prof = v.run_branch(
            p, engine, a_root, recovery, did, geom, r, shared, contract, q,
            mode, wing_grids[mode], clipping[mode], contract["quality_sha256"], a_summary,
        )
        assert len(prof) == len(baseline)
        print(f"PASS v15 native branch {mode}: {len(objects[mode])} objects", flush=True)
    assert np.array_equal(support["JOINT"], support["BLUE"] & support["NIR"])
    profile, census, matches, routes, mask = make_profile(
        baseline, support, masks, objects, d0, d1, 100,
        a_summary["summary"]["rc4_side_margin_effective_px"])
    assert np.any(routes["BLUE"]) and np.any(routes["NIR"]) and np.any(routes["JOINT"])
    assert np.array_equal(np.logical_or.reduce(list(routes.values())), support["BLUE"] | support["NIR"])
    assert not census.duplicated(["row_px", "col_px"]).any()
    merged = merge_scan(baseline[["depth_center_m", "rc4_density_status",
                                  "rc4_center_support_fraction", "rc4_density_bubbles_cm2"]], profile)
    v.measured_crop(sample / "bubbles" / g.s.one(sample / "bubbles", "*_raw_rgb_cropped.png").name,
                    routes, mask, d0, d1, native_scan / "crop.png")
    assert (native_scan / "crop.png").stat().st_size > 1000
    print("PASS v15 native branch contracts, routes, merge and measured-crop renderer on synthetic input", flush=True)
