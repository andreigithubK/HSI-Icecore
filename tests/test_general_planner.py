import sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from rc4_general.planner import prepare,geometry,load_metadata
ROOT=Path(__file__).resolve().parents[1]
def row(**kw):
    return dict(dict(DataID="SCAN-01",CoreID="TEST-WELL",CoreDir="TEST-WELL",Tube_Section="TEST-WELL-1",DirName="scan1",TopLight="50",BottomLight="100",Exposure="2",FrameRate="30",PxDimensions="20,80,10,30",TopDepth="10",BottomDepth="11",Ytop_X="0,12",Ybottom_X="100,12"),**kw)
class GeneralPlanner(unittest.TestCase):
    def test_another_well(self):
        r=prepare([row()], "TEST-WELL","/tmp/hsi",verify_headers=False)[0]
        self.assertEqual(r["status"],"METADATA_PASS");self.assertAlmostEqual(r["d0"],10.2);self.assertAlmostEqual(r["d1"],10.8)
    def test_bad_roi(self):
        self.assertEqual(prepare([row(PxDimensions="20,120,10,30")],"TEST-WELL","/tmp/hsi",verify_headers=False)[0]["status"],"HOLD")
    def test_duplicate_section(self):
        rows=[row(),row(DataID="SCAN-02",DirName="scan2")]
        self.assertTrue(all(r["status"]=="HOLD" for r in prepare(rows,"TEST-WELL","/tmp/hsi",verify_headers=False)))
        self.assertEqual([r["status"] for r in prepare(rows,"TEST-WELL","/tmp/hsi",{"TEST-WELL-1":"SCAN-02"},False)],["EXCLUDED","METADATA_PASS"])
    def test_top_only(self):
        self.assertEqual(prepare([row(BottomLight="0")],"TEST-WELL","/tmp/hsi",verify_headers=False)[0]["status"],"EXCLUDED")
    def test_archived_geometry(self):
        p=ROOT/"upstream/v13_fullwell/plan.csv"
        if not p.exists():self.skipTest("Private benchmark data not bundled")
        rows=load_metadata(p);self.assertEqual(len(rows),309)
        for r in rows:
            g=geometry(r)
            self.assertAlmostEqual(g["d0"],float(r["ROI top depth (m)"]),places=8)
            self.assertAlmostEqual(g["d1"],float(r["ROI bottom depth (m)"]),places=8)

    def test_missing_roi_pending(self):
        r=prepare([row(PxDimensions="")],"TEST-WELL","/tmp/hsi",verify_headers=False)[0]
        self.assertEqual(r["status"],"AUTO_ROI_REQUIRED")
    def test_bad_manual_does_not_fallback(self):
        r=prepare([row(PxDimensions="invalid")],"TEST-WELL","/tmp/hsi",verify_headers=False)[0]
        self.assertEqual(r["status"],"HOLD")
    def test_force_auto_requires_measured_data(self):
        r=prepare([row()],"TEST-WELL","/tmp/hsi",verify_headers=False,roi_mode="auto")[0]
        self.assertEqual(r["status"],"AUTO_ROI_REQUIRED")

    def test_auto_axial_constraint_width_unchanged(self):
        from rc4_general.planner import constrain_auto_roi
        self.assertEqual(constrain_auto_roi((-10,120,2,80),row()),(0,100,2,80))
    def test_auto_missing_physical_markers(self):
        from rc4_general.planner import constrain_auto_roi
        with self.assertRaises(ValueError):constrain_auto_roi((0,90,2,80),row(Ytop_X=""))
