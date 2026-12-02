import hashlib, io, json, tempfile, unittest
from pathlib import Path
from PIL import Image
from build_rc4_viewer import find_background, BACKGROUND_SUFFIX

class BackgroundTests(unittest.TestCase):
    def test_verified_and_fail_closed(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp); did="HSIUM-2010"
            rel=Path("well")/did/"shape"/("core"+BACKGROUND_SUFFIX)
            p=root/rel; p.parent.mkdir(parents=True)
            Image.new("L",(294,6495),127).save(p)
            manifest=root/"scans"/did/"complete.json"; manifest.parent.mkdir(parents=True)
            record={"status":{"DataID":did},"files":{str(rel):hashlib.sha256(p.read_bytes()).hexdigest()}}
            manifest.write_text(json.dumps(record))
            _,preview,label=find_background(did,(294,6495),[root])
            self.assertIn("archive verified",label)
            with Image.open(io.BytesIO(preview)) as im:
                self.assertEqual(im.size,(163,3600))
            self.assertIsNone(find_background(did,(295,6495),[root])[1])
            Image.new("L",(294,6495),128).save(p)
            self.assertIsNone(find_background(did,(294,6495),[root])[1])
            manifest.unlink()
            self.assertIsNone(find_background(did,(294,6495),[root])[1])

if __name__=="__main__": unittest.main()
