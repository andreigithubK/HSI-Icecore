import hashlib, sys, unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
from restore_rmca_background import patch, MARK, replace_once, JS
from build_public_rmca_viewer import strip_exports, EXPORT_IDS
class RestoreBackground(unittest.TestCase):
    def test_template(self):
        path=Path(__file__).resolve().parents[1]/'tools'/'rmca_viewer_template.html'
        s=path.read_text();self.assertEqual(s.count('id="background-mode"'),1);self.assertIn('@@DATA@@',s);self.assertIn(JS,s)
        head,rest=s.split(MARK,1);data,tail=rest.split('</script>',1);h,t=strip_exports(head,tail)
        self.assertIn('id="background-mode"',h);self.assertIn('displayedBackground',t)
        for i in EXPORT_IDS:self.assertNotIn('id="'+i+'"',h)
    def test_double_patch_rejected(self):
        s=(Path(__file__).resolve().parents[1]/'tools'/'rmca_viewer_template.html').read_text()
        with self.assertRaisesRegex(ValueError,'Already patched'):patch(s)
    def test_source_anchor(self):
        for s in ('','xx'):
            with self.assertRaises(ValueError):replace_once(s,'x','y')
        self.assertEqual(replace_once('x','x','y'),'y')
if __name__=='__main__':unittest.main()
