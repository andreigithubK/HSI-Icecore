import importlib.util
import tempfile
import unittest
from pathlib import Path

SRC=Path(__file__).resolve().parents[1]/'tools/compare_csv.py'
spec=importlib.util.spec_from_file_location('compare_csv',SRC)
m=importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

class ComparisonTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.a=Path(self.tmp.name)/'baseline.csv'
        self.b=Path(self.tmp.name)/'new.csv'
        self.base='depth_center_m,RC4_scan_id,rc4_density_bubbles_cm2\n0.01,HSIUM-2010,1.0\n0.02,HSIUM-2010,2.0\n'
        self.a.write_text(self.base)
    def test_identical(self):
        self.b.write_text(self.base)
        self.assertEqual(m.compare(self.a,self.b,scan='HSIUM-2010',scan_col='RC4_scan_id')['status'],'PASS')
    def test_numeric_changed(self):
        self.b.write_text(self.base.replace(',2.0',',3.0'))
        r=m.compare(self.a,self.b,scan='HSIUM-2010',scan_col='RC4_scan_id')
        self.assertEqual(r['status'],'FAIL')
        self.assertEqual(r['sample_discrepancies'][0]['key'],'0.02')
    def test_missing_row(self):
        self.b.write_text(self.base.splitlines()[0]+'\n'+self.base.splitlines()[1]+'\n')
        self.assertEqual(m.compare(self.a,self.b)['status'],'FAIL')
    def test_duplicate(self):
        self.b.write_text(self.base+self.base.splitlines()[1]+'\n')
        with self.assertRaises(ValueError):m.compare(self.a,self.b)
    def test_tolerance(self):
        self.b.write_text(self.base.replace(',2.0',',2.00000000001'))
        self.assertEqual(m.compare(self.a,self.b)['status'],'PASS')

if __name__=='__main__':unittest.main()
