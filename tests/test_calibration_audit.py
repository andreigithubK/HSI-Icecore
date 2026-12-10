import importlib.util
from pathlib import Path
import unittest
import numpy as np
import pandas as pd

spec=importlib.util.spec_from_file_location('calibration_audit',Path(__file__).resolve().parents[1]/'tools/calibration_audit.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)

class CalibrationAuditTests(unittest.TestCase):
    def setUp(self):
        self.t=pd.DataFrame([dict(DataID=did,panel=p,band=b,wavelength_nm=400+b*2.7,usable=True,signal_per_exposure=scale*sig) for did,scale in [('A',1),('B',.30),('C',.98)] for p,sig in [('white',100),('grey50',50),('dark_grey',25)] for b in range(224)])
        self.rows={d:dict(TopLight=50,BottomLight=100,Exposure=1,FrameRate=46.29) for d in ('A','B','C')}
    def test_anchor_gain(self):
        base=m.anchor_standard(self.t,'A');self.assertEqual(len(base),224);self.assertTrue((base.common_gain_DN_per_unit_white_at_exposure1==100).all())
    def test_discrepancy(self):
        z=m.audit_ratios(self.t,'A','B');self.assertTrue(np.allclose(z.ratio,.3));self.assertEqual(m.inspect_settings(self.rows,'A','B',z)['status'],'HOLD_METADATA_REVIEW')
    def test_normal_is_not_approval(self):
        z=m.audit_ratios(self.t,'A','C');self.assertEqual(m.inspect_settings(self.rows,'A','C',z)['status'],'REVIEW_REQUIRED')
    def test_ineligible_band(self):
        self.t.loc[(self.t.DataID=='A')&(self.t.panel=='white')&(self.t.band==2),'usable']=False
        self.assertEqual(m.anchor_standard(self.t,'A').iloc[2].usable_common_gain,0)
        z=m.audit_ratios(self.t,'A','B');self.assertTrue(z.loc[(z.panel=='white')&(z.band==2),'ratio'].isna().all())
    def test_missing_band(self):
        with self.assertRaises(ValueError):m.audit_ratios(self.t.iloc[1:],'A','B')
if __name__=='__main__':unittest.main()
