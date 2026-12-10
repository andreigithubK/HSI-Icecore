import sys, tempfile, unittest, warnings
from pathlib import Path
from unittest.mock import patch
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
import build_rmca_viewer as b
class ViewerDefault(unittest.TestCase):
 def test_public_only(self):
  with tempfile.TemporaryDirectory() as t:
   out=Path(t)
   def convert(cmd,check):
    self.assertTrue(check);self.assertEqual(Path(cmd[1]).name,'build_public_rmca_viewer.py')
    self.assertTrue(Path(cmd[2]).is_file());Path(cmd[3]).write_text('public')
   with patch.object(b.subprocess,'run',side_effect=convert):
    p=b.write_viewer(out,'@@DATA@@',{'a':1},False,12)
   self.assertEqual(p.name,'ALHIC-2501_RC4_public.html');self.assertEqual(list(out.iterdir()),[p])
 def test_scientific_opt_in(self):
  with tempfile.TemporaryDirectory() as t:
   with patch.object(b.subprocess,'run') as run:
    p=b.write_viewer(Path(t),'@@DATA@@',{'a':1},True,12)
    run.assert_not_called();self.assertEqual(p.name,'RC4_fullwell.html');self.assertEqual(p.read_text(),'{"a":1}')
 def test_fragmentation_fix(self):
  f=pd.DataFrame({str(i):[i,i+1] for i in range(130)})
  with warnings.catch_warnings():
   warnings.simplefilter('error',pd.errors.PerformanceWarning)
   q=b.with_provenance(f,'S','G002','MEASURED_FIXED_GRID','X')
  self.assertEqual(q.columns.tolist(),['DataID',*f.columns,'RC4_regime','RC4_noise_decision','RC4_section_id','RC4_calibration_approval'])
  pd.testing.assert_frame_equal(q[f.columns],f)
  self.assertTrue(q.RC4_regime.eq('G002').all())
 def test_empty_table(self):
  f=pd.DataFrame({'DataID':[],'x':[]});q=b.with_provenance(f,'S','G002','MEASURED_FIXED_GRID','X');self.assertEqual(len(q),0)
if __name__=='__main__':unittest.main()
