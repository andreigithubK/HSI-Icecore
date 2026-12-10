import sys,unittest,base64,io
from pathlib import Path
from PIL import Image
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
from build_public_rmca_viewer import split_html,strip_exports,nonimage_digest,compact,EXPORT_IDS

class PublicViewer(unittest.TestCase):
    def test_template_removes_exports(self):
        template=Path(__file__).resolve().parents[1]/'tools'/'rmca_viewer_template.html'
        head,data,tail=split_html(template.read_text().replace('@@DATA@@','{}'))
        h,t=strip_exports(head,tail)
        for key in EXPORT_IDS:
            self.assertNotIn(f'id="{key}"',h)
            self.assertNotIn(f"$('{key}')",t)
        self.assertNotIn('text/csv',t)
        self.assertIn("$('search').oninput=inventory",t)
        self.assertIn("$('focus').onclick",t)
    def test_nonimage_preserved(self):
        buf=io.BytesIO();Image.new('RGB',(100,300)).save(buf,'PNG')
        uri='data:image/png;base64,'+base64.b64encode(buf.getvalue()).decode()
        a={'id':'test','hdr':uri,'background':uri,'bubble':[[1,2]],'background_sha256':'original'}
        b=compact(a,(50,150),78)
        self.assertEqual(nonimage_digest({'sections':[a]}),nonimage_digest({'sections':[b]}))
        self.assertNotEqual(a['hdr'],b['hdr'])
        self.assertEqual(Image.open(io.BytesIO(base64.b64decode(b['hdr'].split(',')[1]))).size,(50,150))
    def test_missing_handler_rejected(self):
        with self.assertRaises(ValueError):strip_exports('','')
if __name__=='__main__':unittest.main()
