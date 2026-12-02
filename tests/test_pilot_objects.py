import gzip
from pathlib import Path
import sys
import tempfile
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"tools"))
from compare_pilot_objects import compare
class PilotObjects(unittest.TestCase):
    def test_gzip_timestamp(self):
        with tempfile.TemporaryDirectory() as t:
            a,b=Path(t)/"a",Path(t)/"b"
            for i in range(9):
                for root,mtime in [(a,1),(b,2)]:
                    f=root/"scans"/str(i)/"routed_objects.csv.gz"
                    f.parent.mkdir(parents=True)
                    f.write_bytes(gzip.compress(b"depth,x\n1,2\n",mtime=mtime))
            self.assertEqual(compare(a,b)["status"],"PASS")
            f=b/"scans"/"0"/"routed_objects.csv.gz"
            f.write_bytes(gzip.compress(b"changed"))
            self.assertEqual(compare(a,b)["status"],"HOLD")
            f.unlink()
            self.assertEqual(compare(a,b)["counts"]["HOLD"],1)
