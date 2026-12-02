import sys
import tempfile
import unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"tools"))
from portable_v15 import stage, UPSTREAM

class PortableV15(unittest.TestCase):
    def test_runtime_stage(self):
        before = {p.name:p.read_bytes() for p in UPSTREAM.glob("*.py")}
        with tempfile.TemporaryDirectory() as t:
            d=stage(Path(t)/"v15")
            for p in d.glob("*.py"):
                compile(p.read_bytes(),str(p),"exec")
            self.assertIn("command = [sys.executable,", (d/"run_recovery.py").read_text())
            staged=(d/"run_recovery.py").read_text()
            self.assertIn('category=pd.errors.PerformanceWarning, module=r"^bubble_area$"',staged)
            self.assertIn("wait(queue, timeout=10,",staged)
            self.assertNotIn("elapsed / finished",staged)
            self.assertIn('config["python"] = sys.executable',(d/"portable_pilot.py").read_text())
        self.assertEqual(before,{p.name:p.read_bytes() for p in UPSTREAM.glob("*.py")})

    def test_warning_scope(self):
        import warnings
        import pandas as pd
        with tempfile.TemporaryDirectory() as t:
            d=stage(Path(t)/"v15")
            src=(d/"run_recovery.py").read_text()
            rule=src[src.index("import warnings"):src.index("import frozen_v13")]
            with warnings.catch_warnings(record=True) as got:
                warnings.simplefilter("always")
                exec(rule, {"pd":pd})
                for module, category, message in [
                    ("bubble_area",pd.errors.PerformanceWarning,"DataFrame is highly fragmented. example"),
                    ("bubble_area",RuntimeWarning,"DataFrame is highly fragmented. example"),
                    ("other",pd.errors.PerformanceWarning,"DataFrame is highly fragmented. example"),
                    ("bubble_area",pd.errors.PerformanceWarning,"Different warning")]:
                    warnings.warn_explicit(message,category,module+".py",55,module=module)
            self.assertEqual(len(got),3)
