import sys,unittest
from pathlib import Path
import numpy as np,pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
from run_rmca_well import candidates,partial_coefficients,LOW_IDS,valid_status,spectrum_support
from run_raw_section import grid

class TestRMCAWell(unittest.TestCase):
    def base(self):
        w=np.linspace(400,1000,224);return pd.DataFrame(dict(band=np.arange(224),wavelength_nm=w,usable_common_gain=1,common_gain_DN_per_unit_white_at_exposure1=100.))
    def ratios(self,b):
        return pd.DataFrame([dict(DataID='x',band=i,panel=p,ratio=1.) for i in b.band for p in ['white','grey50','dark_grey']])
    def test_partial_preserves_required_grid_and_default_gate(self):
        b=self.base();z=self.ratios(b);z.loc[z.band.isin(b[b.wavelength_nm<550].band),'ratio']=np.nan;c=partial_coefficients('x',z,b)
        with self.assertRaises(ValueError):grid(b,c)
        d,l=grid(b,c,allow_partial_spectrum=True);self.assertEqual(len(d),24);self.assertTrue(c.strict_band.iloc[d].all());self.assertTrue(c.strict_band.iloc[l].all())
        self.assertTrue(c.loc[c.strict_band.eq(0),'strict_transfer'].isna().all())
    def test_mandatory_band_cannot_be_interpolated(self):
        b=self.base();z=self.ratios(b);c=partial_coefficients('x',z,b);d,l=grid(b,c);z.loc[z.band.eq(d[0]),'ratio']=np.nan;c=partial_coefficients('x',z,b)
        with self.assertRaises(ValueError):grid(b,c,allow_partial_spectrum=True)
    def test_panel_disagreement(self):
        b=self.base();z=self.ratios(b);z.loc[z.band.eq(2)&z.panel.eq('grey50'),'ratio']=1.25;c=partial_coefficients('x',z,b);self.assertEqual(c.strict_band.iloc[2],0);self.assertEqual(c.selected_panel.iloc[2],'panel_disagreement')
    def test_no_measurement(self):
        b=self.base();z=self.ratios(b);z['ratio']=np.nan
        with self.assertRaises(ValueError):partial_coefficients('x',z,b)
    def manifest(self):
        r=dict(group='G002',Date='2026-07-29 00:00:00',geometry_status='READY',selection_status='SELECTED',panel_status='MEASURED',cohort_status='HOLD_RADIOMETRIC_OUTLIER',calibration_status='HOLD_METADATA_REVIEW')
        rows=[dict(r,DataID=d,Tube_Section=d) for d in LOW_IDS];rows.append(dict(r,DataID='normal',Tube_Section='normal',calibration_status='REVIEW_REQUIRED',cohort_status='CONSISTENT'));return pd.DataFrame(rows)
    def test_candidates(self):
        t=candidates(self.manifest());self.assertEqual(len(t),15);self.assertEqual(sum(t.regime.eq('G002_LOW_20260729')),14)
    def test_duplicate_section_rejected(self):
        m=self.manifest();m.loc[0,'Tube_Section']='normal'
        with self.assertRaises(ValueError):candidates(m)
    def test_unverified_low_membership_rejected(self):
        m=self.manifest();m.loc[0,'panel_status']='HOLD_PANEL'
        with self.assertRaises(ValueError):candidates(m)
    def test_hold_not_promoted(self):
        self.assertFalse(valid_status(dict(cohort_status='HOLD_RADIOMETRIC_OUTLIER',detector_grid_supported=True,layer_grid_supported=True)))
if __name__=='__main__':unittest.main()
