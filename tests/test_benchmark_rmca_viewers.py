import sys, unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
import benchmark_rmca_viewers as b
class Historical(unittest.TestCase):
 def test_one_to_one(self):
  i,j=b.match_depth([1,1.005,1.010],[1.001,1.006,1.015],.0025);self.assertEqual(i.tolist(),[0,1]);self.assertEqual(j.tolist(),[0,1])
 def test_quality(self):
  f='rc4_density_bubbles_cm2';r=b.compare_rows([[1,0,2],[1.005,2,3]],[[1,'PASS',4],[1.005,'PASS',5]],[f],[f],'bubble','X','G',0,.0025);self.assertEqual(len(r),1);self.assertEqual(r[0]['delta'],2)
 def test_angle(self):
  r=b.compare_rows([[1,0,89]],[[1,'PASS',-89]],[b.ANGLE],[b.ANGLE],'bubble','X','G',0,.0025);self.assertEqual(r[0]['delta'],2)
if __name__=='__main__':unittest.main()
