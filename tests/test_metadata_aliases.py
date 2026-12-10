import csv, tempfile, unittest
from pathlib import Path
from rc4_general.metadata_aliases import normalize_markers
from rc4_general.planner import load_metadata, geometry, prepare

ROW = dict(DataID="HSIUM-2186", CoreID="ALHIC-2501", Tube_Section="ALHIC2501-330", DirName="ICF_ALHIC2501-330_0002", TopLight="50", BottomLight="100", Exposure="1", FrameRate="46.29", TopDepth="317.62", BottomDepth="318.65", PxDimensions="1290, 7350, 526, 721", **{"Ytop_ X":"1110, 845", "Ybottom_ X":"7748, 825"})

class MetadataAliases(unittest.TestCase):
    def test_original_csv_header_and_geometry(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"original.csv"
            with p.open("w",newline="") as f:
                w=csv.DictWriter(f,fieldnames=ROW);w.writeheader();w.writerow(ROW)
            raw=p.read_bytes();r=load_metadata(p)[0];self.assertEqual(raw,p.read_bytes())
            self.assertEqual(r["Ytop_X"],"1110, 845");self.assertEqual(r["Ytop_ X"],"1110, 845")
            g=geometry(r);self.assertEqual((g["r0"],g["r1"],g["c0"],g["c1"]),(1290,7350,526,721))
            self.assertAlmostEqual(g["d0"],317.62+180*1.03/6638,places=9)
            self.assertAlmostEqual(g["d1"],317.62+6240*1.03/6638,places=9)
            self.assertEqual(prepare([r],r["CoreID"],Path(d),verify_headers=False,roi_mode="metadata")[0]["status"],"METADATA_PASS")
    def test_conflicting_alias_is_rejected(self):
        with self.assertRaisesRegex(ValueError,"Conflicting metadata columns"):
            normalize_markers(dict(ROW,Ytop_X="1111, 845"))
    def test_equal_aliases_are_accepted(self):
        r=normalize_markers(dict(ROW,Ytop_X="1110,845"));self.assertEqual(r["Ytop_X"],"1110,845")
    def test_canonical_only(self):
        r={"Ytop_X":"1110,845","Ybottom_X":"7748,825"};self.assertEqual(normalize_markers(r),r)
    def test_empty_canonical(self):
        self.assertEqual(normalize_markers(dict(ROW,Ytop_X=""))["Ytop_X"],ROW["Ytop_ X"])
    def test_invalid_geometry_still_rejected(self):
        r=normalize_markers(dict(ROW,PxDimensions="900, 7350, 526, 721"))
        with self.assertRaisesRegex(ValueError,"ROI outside"):
            geometry(r)
    def test_selection_reports_reason(self):
        r=normalize_markers(dict(ROW,PxDimensions="900, 7350, 526, 721"))
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaisesRegex(ValueError,"ROI outside"):
                prepare([r],r["CoreID"],Path(d),{r["Tube_Section"]:r["DataID"]},False,"metadata")
