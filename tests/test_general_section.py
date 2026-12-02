import sys,tempfile,unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"tools"))
from run_well_section import stage
class GeneralSection(unittest.TestCase):
    def test_staged_identity_changes_only(self):
        source=ROOT/"upstream/v13_fullwell"
        if not (source/"plan.csv").is_file():self.skipTest("Private benchmark archive missing")
        before=(source/"science.py").read_bytes()
        with tempfile.TemporaryDirectory() as tmp:
            dest=Path(tmp)/"v13";stage(source,dest)
            self.assertIn("sample=root/r.CoreDir/did",(dest/"science.py").read_text())
            self.assertIn("sample=root/core_dir/did",(dest/"src/rc4_native_rerun.py").read_text())
            for f in dest.rglob("*.py"):compile(f.read_bytes(),str(f),"exec")
        self.assertEqual(before,(source/"science.py").read_bytes())
