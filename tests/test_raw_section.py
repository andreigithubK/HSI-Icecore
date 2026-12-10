import sys, tempfile, unittest, subprocess
from pathlib import Path
from unittest.mock import patch
import numpy as np, pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'tools'))
import run_raw_section as m

def tables():
    w=np.linspace(397,1004,224); b=pd.DataFrame(dict(band=np.arange(224),wavelength_nm=w,usable_common_gain=1,common_gain_DN_per_unit_white_at_exposure1=100.));c=pd.DataFrame(dict(band=np.arange(224),wavelength_nm=w,strict_band=1,strict_transfer=1.,preview_transfer=1.));return b,c

class Tests(unittest.TestCase):
    def test_grid(self):
        b,c=tables();d,l=m.grid(b,c);self.assertEqual(len(d),24);self.assertTrue(b.wavelength_nm.iloc[d].between(550,900).all());self.assertTrue(b.wavelength_nm.iloc[l].between(600,750).all())
    def test_fallback(self):
        self.assertEqual(m.noise_decision(False,'measured_or_default'),'DEFAULT_FIXED_GRID');self.assertEqual(m.noise_decision(True,'measured_or_default'),'MEASURED_FIXED_GRID');self.assertEqual(m.noise_decision(False,'require_measured'),'HOLD_NOISE')
        with self.assertRaises(ValueError):m.noise_decision(True,'unknown')
    def test_missing_required_band(self):
        b,c=tables();d,_=m.grid(b,c);c.loc[d[10],'strict_band']=0;c.loc[d[10],'strict_transfer']=np.nan
        with self.assertRaisesRegex(ValueError,'strict radiometric support'):m.grid(b,c)
    def test_invalid_transfer(self):
        b,c=tables();c.loc[80,'strict_transfer']=0
        with self.assertRaises(ValueError):m.grid(b,c)
    def test_hold(self):
        s={'DataID':'x','status':'REVIEW_REQUIRED','detector_grid_supported':True,'layer_grid_supported':True};self.assertEqual(m.approve_status({'scans':[s]},'x'),s)
        for bad in ({'status':'HOLD_METADATA_REVIEW'},{'large_same_settings_scale_discrepancy':True},{'layer_grid_supported':False},{'coefficient_error':'failed'}):
            with self.assertRaises(ValueError):m.approve_status({'scans':[dict(s,**bad)]},'x')
    def test_stage_committed_source_only(self):
        # On a real checkout this exercises the actual source adaptation.
        if not (ROOT/'.git').exists():self.skipTest('Requires Git checkout')
        with tempfile.TemporaryDirectory() as d:
            dest=Path(d)/'code';v=m.stage_source(dest);self.assertTrue(v['commit']);self.assertIn('sample=root/r.CoreDir/did',(dest/'science.py').read_text());self.assertIn('sample=root/core_dir/did',(dest/'src/rc4_native_rerun.py').read_text());self.assertFalse((dest/'plan.csv').exists());self.assertTrue(all(p.suffix=='.py' for p in dest.rglob('*') if p.is_file()))
            self.assertEqual({k for k in v['original_sha256'] if v['original_sha256'][k]!=v['staged_sha256'][k]},{'science.py','parallel.py','src/rc4_native_rerun.py'})
if __name__=='__main__':unittest.main()
