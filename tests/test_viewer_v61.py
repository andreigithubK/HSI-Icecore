"""Test portable viewer integration without private measured inputs."""
import importlib.util
import sys
import unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
TOOLS=ROOT/"upstream/viewer_v6_1/tools"
sys.path.insert(0,str(TOOLS))
from test_background import BackgroundTests
class ViewerIntegration(unittest.TestCase):
    def test_template(self):
        s=(TOOLS/"rc4_viewer_template.html").read_text()
        self.assertIn("Full icecore",s)
        self.assertNotIn("Full well",s)
        self.assertIn("function enhanceValues",s)
        self.assertIn("displayedBackground(id,g,background)",s)
        self.assertIn("id=\"background-mode\"",s)
        self.assertIn((TOOLS/"background_enhance.js").read_text(),s)
        for f in ["tools/rc4.py","tools/build_viewer.sh"]:
            self.assertIn("upstream/viewer_v6_1/tools/build_rc4_viewer.py",(ROOT/f).read_text())
