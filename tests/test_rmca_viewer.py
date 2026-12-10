import sys,tempfile,unittest,json
from pathlib import Path
import pandas as pd,numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
import build_rmca_viewer as b
class TestViewer(unittest.TestCase):
 def test_nonoverlap(self):b.check_overlap([(1,2,'a'),(2,3,'b')])
 def test_overlap(self):
  with self.assertRaises(ValueError):b.check_overlap([(1,2.1,'a'),(2,3,'b')])
 def test_positive_ratio(self):
  r=b.ratio(pd.Series([2.,-1.,0.,4.]),pd.Series([4.,2.,3.,0.]));self.assertEqual(r.iloc[0],.5);self.assertTrue(r.iloc[1:].isna().all())
 def test_paired_index(self):
  o=pd.DataFrame({'bin_index':[0,1],'bubble_visible':[4,4],'background_visible':[2,2],'background_nir':[1,1]});s=pd.DataFrame({'bin_index':[0,0,0,1],'strict_band':[1,1,0,1],'wavelength_nm':[600,650,600,700],'background_median':[2,4,100,0],'bubble_pixel_median':[4,4,1,2]});z=b.optical_derived(o,s);self.assertAlmostEqual(z.relative_optical_index_550_700.iloc[0],.75/1.75);self.assertTrue(pd.isna(z.relative_optical_index_550_700.iloc[1]));self.assertTrue(b.optical_derived(o).relative_optical_index_550_700.isna().all())
 def test_completion_integrity(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d);r=p/'attempt_001';r.mkdir();f=r/'a';f.write_text('measured bytes');(p/'complete.json').write_text(json.dumps({'attempt':'attempt_001','products':{'a':b.sha(f)}}));self.assertEqual(b.verify_completion(p)[0],r);f.write_text('changed');self.assertRaises(ValueError,b.verify_completion,p)
 def test_path_escape(self):
  with tempfile.TemporaryDirectory() as d:self.assertRaises(ValueError,b.safe_path,Path(d),'../escape')
 def test_null_and_script_escape(self):
  z=b.dumps({'value':float('nan'),'label':'</script>'});self.assertNotIn('</script>',z);self.assertIsNone(json.loads(z)['value'])
 def test_thumbnail_parser(self):
  p=b.Thumbnails();p.feed('<details><summary>HSIUM-123 | text</summary><img alt="HDR" src="data:image/jpeg;base64,abc"><img alt="profiles" src="other"></details>');self.assertEqual(p.images,{'HSIUM-123':'data:image/jpeg;base64,abc'})
if __name__=='__main__':unittest.main()
