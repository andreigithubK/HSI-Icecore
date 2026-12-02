import sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"tools"))
from benchmark_auto_roi import comparison
class ROIComparison(unittest.TestCase):
    def test_identical(self):
        self.assertEqual(comparison((1,11,2,12),(1,11,2,12))["intersection_over_union"],1)
    def test_partial(self):
        r=comparison((0,10,0,10),(5,15,0,10))
        self.assertAlmostEqual(r["intersection_over_union"],1/3)
        self.assertEqual(r["manual_coverage"],0.5)
        self.assertEqual(r["edge_delta_px"]["top"],5)
