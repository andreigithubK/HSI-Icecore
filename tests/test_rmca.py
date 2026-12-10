import math,sys,unittest,tempfile
from pathlib import Path
import numpy as np,pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
from rmca import config_key,cohort_scores,classify_cohort,choose_anchor,read_raw_metadata,clean

def fixture(scales):
    return pd.DataFrame([dict(DataID=did,panel=p,band=b,wavelength_nm=400+2.7*b,usable=True,signal_per_exposure=s*(b+100)*q) for did,s in scales.items() for p,q in [('white',1.),('grey50',.5),('dark_grey',.2)] for b in range(224)])
class RMCA(unittest.TestCase):
    def test_settings(self):
        self.assertEqual(config_key(dict(TopLight='50',BottomLight='100',Exposure='1',FrameRate='46.29')),(50.,100.,1.,46.29))
        with self.assertRaises(ValueError):config_key(dict(TopLight=0,BottomLight=100,Exposure=1,FrameRate=46.29))
    def test_controls_and_outlier(self):
        scales={'A':1,'B':.95,'C':1.05,'D':1.02,'E':.30};s=cohort_scores(fixture(scales))
        self.assertEqual(classify_cohort(s,'E',5)[0],'HOLD_RADIOMETRIC_OUTLIER')
        self.assertTrue(all(classify_cohort(s,i,5)[0]=='CONSISTENT' for i in 'ABCD'))
        self.assertEqual(choose_anchor(s,list('ABCD'),explicit='A'),'A')
        self.assertIn(choose_anchor(s,list('ABCD')),list('ABCD'))
    def test_small_group(self):
        s=cohort_scores(fixture({'A':1,'B':1}))
        self.assertEqual(classify_cohort(s,'A',2)[0],'HOLD_INSUFFICIENT_COHORT')
    def test_single_panel(self):
        t=fixture({'A':1,'B':1,'C':1,'D':1});t.loc[t.DataID.eq('D')&t.panel.eq('white'),'signal_per_exposure']*=.3
        self.assertEqual(classify_cohort(cohort_scores(t),'D',4)[0],'REVIEW_SINGLE_PANEL')
    def test_missing_support(self):
        t=fixture({'A':1,'B':1,'C':1});t.loc[t.DataID.eq('C')&~t.panel.eq('white'),'usable']=False
        self.assertEqual(classify_cohort(cohort_scores(t),'C',3)[0],'HOLD_INSUFFICIENT_COHORT')
    def test_duplicate_csv_headers(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'a.csv';p.write_text('DataID,DataID\nA,B\n')
            with self.assertRaises(ValueError):read_raw_metadata(p)
    def test_json_clean(self):self.assertEqual(clean({'a':np.float64(np.nan),'b':np.int64(2)}),{'a':None,'b':2})
if __name__=='__main__':unittest.main()
