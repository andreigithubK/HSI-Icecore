"""Synthetic actual engine integration, measured coefficients and registration checks."""
import os,sys,tempfile,unittest,json,subprocess,shutil
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import numpy as np,pandas as pd
from PIL import Image
import parallel as p
from rc4_geometry import Geometry
import science
HERE=Path(__file__).resolve().parent
class Tests(unittest.TestCase):
 def test_measured_coefficients_and_grid(self):
    b,m=p.standards();z,q=p.cal.transfer(m,b,m);w=b.wavelength_nm.to_numpy();u=b.usable_common_gain.to_numpy()==1;e=np.flatnonzero(u&(w>=550)&(w<=900));d=e[np.linspace(0,len(e)-1,24).round().astype(int)];l=np.flatnonzero(u&(w>=600)&(w<=750));self.assertEqual(len(d),24)
    for did in m[m.configuration.str.startswith('50/')].DataID.unique():
        c=p.cal.coefficients(did,z,b);self.assertTrue(c.strict_band.to_numpy()[d].all());self.assertTrue(c.strict_band.to_numpy()[l].all())
    self.assertEqual(p.cal.plan_table().deepest20.sum(),22)
 def test_real_engine_pipeline(self):
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp);did='HSIUM-SYNTH';g=Geometry(did,310.,310.1,5,405,20,390,15,135);d0,d1=g.roi_depth_bounds();h,bw=g.roi_height,g.roi_width
        cap=root/'synthetic/capture';cap.mkdir(parents=True);hdr=cap/'synthetic.hdr';hdr.write_text('synthetic header stub; no ENVI IO in detector');(cap/'DARKREF_synthetic.hdr').write_text('synthetic dark');
        r=SimpleNamespace(DataID=did,Tube_Section='SYNTH',r0=g.rt,r1=g.rb,c0=g.xl,c1=g.xr,d0=d0,d1=d1,Exposure=2.,hsi_scan_dir=str(cap.parent),DirName='synthetic')
        b,m=p.standards();w=b.wavelength_nm.to_numpy();u=b.usable_common_gain.to_numpy()==1;gain=b.common_gain_DN_per_unit_white_at_exposure1.to_numpy();rng=np.random.default_rng(14);gain_safe=np.where(u,gain,0).astype(np.float32);dark=np.full((bw,224),203,np.float32);full=np.zeros((g.rb,g.xr,224),np.float32)
        optical=rng.normal(.55,.015,(h,bw)).astype(np.float32);optical[180:184]+=1.5
        for y in range(20,h-20,12):
            for x in (20,40,60,80,100): optical[y-1:y+2,x-1:x+2]+=1.1
        full[g.rt:g.rb,g.xl:g.xr,:]=dark[None,:,:]+2*gain_safe[None,None,:]*optical[...,None];full[g.rt+180,g.xl+60,112]=4095
        k=pd.DataFrame(dict(DataID=did,band=b.band,wavelength_nm=w,strict_transfer=np.where(u,1.,np.nan),preview_transfer=1.,strict_band=u.astype(int),preview_estimated=0));panel=root/'panels'/did;panel.mkdir(parents=True);k.to_csv(panel/'coefficients.csv',index=False)
        fake=SimpleNamespace(open_memmap=lambda **kw:full)
        with patch.object(p.cal,'open_scan',return_value=(fake,None)),patch.object(p,'setup',return_value=dark):p.prepare_cube(r,b,k,root)
        shared=root/'shared'/did;cube=np.load(shared/'calibrated.npy',mmap_mode='r');self.assertTrue(np.isnan(cube[...,~u]).all());self.assertTrue(np.isnan(cube[180,60,112]));self.assertAlmostEqual(float(np.nanmedian(cube[10,10])),float(optical[10,10]),places=5)
        meta=pd.DataFrame([dict(DataID=did,CoreID='ALHIC-2501',CoreDir='ALHIC-2501',Tube_Section='SYNTH',TopLight=50,BottomLight=100,TopDepth=g.d0,BottomDepth=g.d1,PxDimensions=', '.join(map(str,g.roi_tuple())),RC4_physical_y0=g.y0,RC4_physical_y1=g.y1,RC4_roi_depth_top_m=d0,RC4_roi_depth_bottom_m=d1,hsi_scan_dir=str(cap.parent),DirName='synthetic')]);mp=root/'meta.csv';meta.to_csv(mp,index=False)
        cfg={'metadata_csv':str(mp),'output_root':str(root/'ALHIC-2501'),'hsi_root':str(root),'python':sys.executable,'detector':{'core_aoi_mode':'metadata','reference_select':'current','spectral_calibration':'none','no_core_mask_auto':True,'verbose':False,'threshold_mad':3,'median_size':7,'max_bands':24,'edge_margin_px':3,'ignore_left_px':2,'ignore_right_px':2,'ignore_top_px':2,'ignore_bottom_px':2,'max_spots':120},'shape':{'coord_mode':'image'},'preview':{'embed_images':True}}
        cp=root/'config.json';cp.write_text(json.dumps(cfg));args=SimpleNamespace(new_output_root=root,rc3_python=Path(sys.executable),rc3_code=HERE/'engine',noise_params=HERE/'engine/defaults/session_noise_params_rc3_REFERENCE_ONLY_DEFAULT.json',retry_failed=False)
        row=pd.Series({'DataID':did,'Geometry snapshot':'GEOMETRY_PASS','TopDepth (m)':g.d0,'BottomDepth (m)':g.d1,'Physical Ytop (px)':g.y0,'Physical Ybottom (px)':g.y1,'ROI Ytop (px)':g.rt,'ROI Ybottom (px)':g.rb,'ROI Xleft (px)':g.xl,'ROI Xright (px)':g.xr})
        self.assertTrue(p.native.run_one(args,row,{'input_hashes':{'test':'synthetic'}},cp));sample=root/'ALHIC-2501'/did;summary=json.loads(next((sample/'bubbles').glob('*_summary.json')).read_text());self.assertEqual(summary['radiometric_mode'],'panel_calibrated_linear_local_contrast');self.assertEqual(summary['radiometric_contract']['DataID'],did)
        obj=pd.read_csv(sample/'physics/bubble_object_table_rc3.csv');self.assertGreater(len(obj),0);np.testing.assert_allclose(obj.rc3_depth_m,d0+obj.rc3_center_row_px*g.scale_m_px,rtol=0,atol=1e-8)
        valid=np.array(Image.open(next((sample/'bubbles').glob('*_valid_mask.png'))));self.assertEqual(valid[180,60],0)
        out=root/'scans'/did;out.mkdir(parents=True);science.copy_bubbles(r,root,out);p.layers(r,root,out);a=science.run_scan(r,b,k,root,out);self.assertEqual(a['native_saturated_pixels'],1);self.assertTrue((np.array(Image.open(out/'HDR_flags.png'))[180,60]==[255,0,0]).all());spec=pd.read_csv(out/'spectra_5mm.csv.gz');self.assertTrue(spec.loc[spec.strict_band.eq(0),'background_median'].isna().all());self.assertEqual(spec.saturated_pixels.sum(),1);self.assertTrue((out/'layer_linear_source.npz').is_file());lay=pd.read_csv(out/'tilted_layer_candidates_topbottom.csv');self.assertTrue('response_calibrated_units' in lay);np.testing.assert_allclose(lay.depth_center_m.to_numpy(float),d0+lay.intercept_y_px.to_numpy(float)*g.scale_m_px,rtol=0,atol=1e-8)
        import report
        preview=report.segment_preview(root,r);self.assertIn('checked onchange',preview.read_text());self.assertIn('data:image/png;base64,',preview.read_text());self.assertIn('bubble_object_table_rc3.csv',preview.read_text())
        print(f'Actual pinned subprocess workflow + calibrated spectral stats + linear layers: {len(obj)} objects, {len(lay)} candidates, {len(spec)} spectral rows; one red saturation pixel',flush=True)
 def test_actual_metadata_prep(self):
    import tarfile
    f=Path(os.environ.get('RC4_PILOT_ARCHIVE','/mnt/data/RC4_v1_5_pilot_review_20261118T071354Z.tar.gz'))
    if not f.exists():self.skipTest('Supply measured pilot archive for metadata contract test')
    with tempfile.TemporaryDirectory() as tmp,tarfile.open(f) as tar:
        t=Path(tmp);old=t/'old';meta=old/'_batch/metadata/operational_metadata.csv';meta.parent.mkdir(parents=True);meta.write_bytes(tar.extractfile('analysis/RC4_full_topbottom/operational_metadata_RC4_derived.csv').read());cfg=old/'config.json';cfg.write_text(json.dumps({'metadata_csv':str(meta),'output_root':str(old/'ALHIC-2501'),'hsi_root':'/data/icecores/July2026','detector':{}}));new=old/'_rc4_runs/v11_test';a=SimpleNamespace(old_output_root=old,new_output_root=new,old_config=cfg,operational_metadata=meta,rc3_code=HERE/'engine',rc3_python=Path(sys.executable),noise_params=HERE/'engine/defaults/session_noise_params_rc3_REFERENCE_ONLY_DEFAULT.json',hsi_root=Path('/data/icecores/July2026'),roi_audit=HERE/'data/Maine_ROI_depth_audit_snapshot.csv',selection=HERE/'data/RC3_prior_topbottom_selection.csv',sections=list(range(318,337))+[338,339,340]);s,c,md,cf,man=p.native.prep(a);self.assertEqual(len(c),22);p.cal.verify_metadata(p.cal.plan_table(),pd.read_csv(md));self.assertEqual(set(c.DataID),set(p.cal.plan_table().query('deepest20').DataID));h=man['input_hashes'];self.assertEqual(p.native.prep(a)[-1]['input_hashes'],h);print('Actual archived pilot metadata: 22 selected, prepared geometry and stable rerun provenance',flush=True)
 def test_queue_parallel(self):
    # Exercise actual scheduler against independent short jobs; no synthetic native run claim.
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp);(root/'progress').mkdir();script=root/'jobs.py';script.write_text("import time,sys,json\nfrom pathlib import Path\np=Path(sys.argv[sys.argv.index('--root')+1]);did=sys.argv[sys.argv.index('--job')+1];a=time.monotonic();time.sleep(1);(p/(did+'.json')).write_text(json.dumps([a,time.monotonic()]))\n")
        with patch.object(p,'__file__',str(script)):result=p.launch_jobs(root,['A','B','C','D'],2)
        self.assertEqual(result,dict.fromkeys('ABCD',0));a,b,c,d=[json.loads((root/(x+'.json')).read_text()) for x in 'ABCD'];self.assertLess(max(a[0],b[0]),min(a[1],b[1]));self.assertLess(max(c[0],d[0]),min(c[1],d[1]));self.assertGreaterEqual(min(c[0],d[0]),min(a[1],b[1]));print('Actual subprocess intervals overlap within worker pairs; maximum concurrency bounded by scheduler',flush=True)
 def test_measured_registration(self):
    import register
    fixture=Path(os.environ.get('RC4_MEASURED_SURVEY_DIR','/mnt/data/RC4_transfer_review_v6'));z=pd.read_csv(HERE/'registration_control_check.csv');m=pd.read_csv(HERE/'panel_rois.csv');count=0
    if not (fixture/z.iloc[0].survey_file).exists():self.skipTest('Supply archived measured survey images via RC4_MEASURED_SURVEY_DIR')
    for did,g in z.groupby('DataID'):
        a=g.iloc[0];q=register.register(np.array(Image.open(fixture/a.survey_file)),int(a.survey_row_stride),int(a.survey_col_stride));r=q.merge(m[m.DataID.eq(did)],on='panel',suffixes=('_a','_m'));self.assertEqual(len(r),3);self.assertTrue(((r.row0_a>=r.row0_m)&(r.row1_a<=r.row1_m)&(r.col0_a>=r.col0_m)&(r.col1_a<=r.col1_m)).all(),did);count+=len(r)
    self.assertEqual(count,45);print('Measured registration: 45/45 automatic strips inside manual target interiors',flush=True)
if __name__=='__main__':unittest.main(verbosity=2)
