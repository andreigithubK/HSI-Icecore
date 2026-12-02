#!/usr/bin/env python3
"""Compare decompressed v15 object tables without editing either run."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

def digest(path):
    h = hashlib.sha256()
    with gzip.open(path, "rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()

def compare(reference, replay):
    from collections import Counter
    files = lambda root: {p.parent.name: p for p in (root / "scans").glob("*/routed_objects.csv.gz")}
    old, new = files(reference), files(replay)
    rows = []
    for did in sorted(old.keys() | new.keys()):
        try:
            a, b = digest(old[did]), digest(new[did])
            rows.append(dict(DataID=did, reference=a, replay=b, status="PASS" if a == b else "DIFFERENT"))
        except (KeyError, OSError, EOFError) as e:
            rows.append(dict(DataID=did, status="HOLD", reason=str(e)))
    counts = Counter(r["status"] for r in rows)
    return dict(status="PASS" if len(rows)==9 and counts["PASS"]==9 else "HOLD", scope="nine pilot object tables; exact decompressed bytes", counts=dict(counts), records=rows)

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reference",type=Path,required=True)
    p.add_argument("--replay",type=Path,required=True)
    args=p.parse_args()
    if args.reference.resolve()==args.replay.resolve():
        p.error("Select two different runs")
    r=compare(args.reference,args.replay)
    print(json.dumps(r,indent=2))
    return 0 if r["status"]=="PASS" else 2
if __name__=="__main__":
    raise SystemExit(main())
