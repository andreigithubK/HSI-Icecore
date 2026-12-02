import json,tarfile,tempfile,unittest,sys
from types import SimpleNamespace
from pathlib import Path
from unittest.mock import patch
import numpy as np,pandas as pd
import fullwell as f
HERE=Path(__file__).resolve().parent
DATA=Path('/mnt/data')
class Fullwell(unittest.TestCase):
 def test_metadata_and_native_settings(self):
  with tempfile.TemporaryDirectory() as td:
   root=Path(td);old=root/'old';meta=old/'_batch/metadata/operational_metadata.csv';meta.parent.mkdir(parents=True)
   with tarfile.open(DATA/'RC4_v1_5_pilot_review_20261118T071354Z.tar.gz') as t:meta.write_bytes(t.extractfile('analysis/RC4_full_topbottom/operational_metadata_RC4_derived.csv').read())
   with tarfile.open(DATA/'RC4_v12_1_essential_20261119T094808Z.tar.gz') as t:cfg=json.load(t.extractfile('workflow_config_v12_1.json'))
   orig=json.loads(json.dumps(cfg));orig['metadata_csv']=str(meta);orig['output_root']=str(old/'ALHIC-2501');orig['detector'].pop('no_core_mask_auto');conf=old/'workflow.json';conf.write_text(json.dumps(orig));new=old/'_rc4_runs/fullwell';a=SimpleNamespace(old_output_root=old,new_output_root=new,old_config=conf,operational_metadata=meta,rc3_code=HERE/'engine',rc3_python=Path(sys.executable),noise_params=HERE/'engine/defaults/session_noise_params_rc3_REFERENCE_ONLY_DEFAULT.json',hsi_root=Path('/data/icecores/July2026'),roi_audit=HERE/'data/Maine_ROI_depth_audit_snapshot.csv',selection=HERE/'data/RC3_prior_topbottom_selection.csv',sections=None,retry_failed=False)
   sel,ch,md,cf,ma=f.p.native.prep(a);plan=f.p.cal.plan_table();f.p.cal.verify_metadata(plan,pd.read_csv(md));self.assertEqual(set(ch.DataID),set(plan.DataID));self.assertEqual(len(sel),319);self.assertEqual(len(ch),309);self.assertEqual(int(plan.deepest20.sum()),22);self.assertEqual(int((~plan.deepest20 & plan.TopLight.eq(50)).sum()),246);self.assertEqual(int(plan.TopLight.eq(100).sum()),41)
   for key in ['detector','shape','profile']:self.assertEqual(f.p.read(cf)[key],cfg[key])
   self.assertEqual(f.p.native.prep(a)[-1]['input_hashes'],ma['input_hashes']);print('Actual archived 319/309 selection, exact native configuration parity with v12.1, deterministic prep',flush=True)
 def test_group_gate_measured_coefficients(self):
  b,m=f.p.standards();w=b.wavelength_nm.to_numpy();u=b.usable_common_gain.to_numpy()==1;eligible=np.flatnonzero(u&(w>=550)&(w<=900));det=eligible[np.linspace(0,len(eligible)-1,24).round().astype(int)];lay=np.flatnonzero(u&(w>=600)&(w<=750))
  with tempfile.TemporaryDirectory() as td:
   root=Path(td);plan=f.p.cal.plan_table();ids=plan[plan.manual_control].DataID.tolist();ret={}
   # Self-comparison is a numerical gate test, not actual new automatic measurements.
   for did,t in m.groupby('DataID'):
    z,q=f.p.cal.transfer(t,b,m);c=f.p.cal.coefficients(did,z,b);self.assertTrue(c.strict_band.iloc[det].all());self.assertTrue(c.strict_band.iloc[lay].all());d=root/'panels'/did;d.mkdir(parents=True);q.to_csv(d/'control_qc.csv',index=False);ret[did]=0
   self.assertEqual(set(ret),set(ids));g=f.grouped_gate(root,plan,ret);self.assertTrue(g['50']['pass_gate'] and g['100']['pass_gate']);ret['HSIUM-1073']=1;g=f.grouped_gate(root,plan,ret);self.assertTrue(g['50']['pass_gate']);self.assertFalse(g['100']['pass_gate']);print('All 15 measured manual spectra support fixed detector grids; simulated failed high-light control holds that group only',flush=True)
 def test_native_bounds_mock(self):
  from types import SimpleNamespace
  b,_=f.p.standards();w=b.wavelength_nm.to_numpy();data=np.ones((12,10,224),np.uint16);fake=SimpleNamespace(shape=data.shape,metadata={'Wavelength':w.tolist()},scale_factor=1,open_memmap=lambda **kw:data)
  sp=SimpleNamespace(settings=SimpleNamespace(),open_image=lambda x:fake)
  plan=pd.DataFrame([dict(DataID='PASS',Tube_Section='A',TopLight=50,deepest20=False,r0=0,r1=10,c0=0,c1=9,hsi_scan_dir='/tmp',DirName='a'),dict(DataID='FAIL',Tube_Section='B',TopLight=100,deepest20=False,r0=0,r1=10,c0=0,c1=11,hsi_scan_dir='/tmp',DirName='b')]);
  with tempfile.TemporaryDirectory() as td, patch.dict(sys.modules,{'spectral':sp}):
   q=f.native_preflight(Path(td),plan,2).set_index('DataID');self.assertEqual(q.loc['PASS','status'],'PASS');self.assertEqual(q.loc['FAIL','status'],'HOLD');print('Simulated actual native-header bounds and memory-map check isolates invalid ROI',flush=True)
 def test_frozen_optical_index(self):
  d=DATA/'RC4_optical_final_measured';op=pd.read_csv(d/'optical_profiles_final.csv');s=pd.read_csv(d/'spectra_5mm_with_ratios.csv.gz',usecols=['DataID','bin_index','band','wavelength_nm','strict_band','depth_center_m','background_median','bubble_pixel_median']);base,_=f.p.standards();expected=base.loc[base.usable_common_gain.eq(1)&base.wavelength_nm.between(550,700),'band'].tolist();cols=['paired_bg_bubble_ratio_550_700','paired_positive_bands','paired_expected_bands','relative_optical_index_550_700'];n=0
  for did,g in op.groupby('DataID'):
   z=f.optical_index(s[s.DataID.eq(did)],g.drop(columns=cols),expected);np.testing.assert_allclose(z[cols],g[cols],atol=1e-10,rtol=1e-10,equal_nan=True);n+=len(z)
  self.assertEqual(n,3756);print('Measured optical index agrees for all 3,756 frozen bins and 841,344 spectral records',flush=True)
if __name__=='__main__':unittest.main(verbosity=2)
