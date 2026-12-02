#!/usr/bin/env python3
"""Check the immutable v15 pilot reference embedded in this source release."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--require-preview', action='store_true', help='Require private measured HTML as well as public-source checks')
args=parser.parse_args()
ROOT=Path(__file__).resolve().parents[1]
ref=json.loads((ROOT/'upstream/v15_blue_nir/reference.json').read_text())
with (ROOT/'upstream/v15_blue_nir/validation/measured_replay_summary.csv').open(newline='') as f:
    rows=list(csv.DictReader(f))
counts={k:sum(int(r[k]) for r in rows) for k in ('recovered','seam_duplicates','passing_union','volume_windows')}
errors=[]
if len(rows)!=10:errors.append('Expected ten archived pilot acquisition records')
if counts['recovered']!=955:errors.append('Archived measured recovery count differs from 955')
if not set(ref['pilot']).issubset(set(r['DataID'] for r in rows)):
    errors.append('Frozen gated-pilot inventory is missing from archived validation')
if any(int(r['recovered']) != 0 for r in rows if r['DataID'] not in ref['pilot']):
    errors.append('Non-gated control unexpectedly has recovered windows')
if counts['volume_windows']!=0:errors.append('Unexpected original volume-window acceptance')
if len(ref['v13_review_sha256'])!=7:errors.append('Incomplete frozen v13 review hash inventory')
html=ROOT/'evidence/archived_v15_measured_pilot_preview.html'
if html.is_file():
    source=html.read_text(errors='replace')[:12000]
    if 'measured' not in source.lower() or 'data:image/png;base64' not in source:
        errors.append('HTML is not the archived measured-image preview')
elif args.require_preview:
    errors.append('Archived measured HTML preview missing')
result={'status':'PASS' if not errors else 'FAIL','evidence_type':'ARCHIVED_VALIDATION_ONLY_NOT_NEW_REPLAY',
        'pilot_scans':len(rows),'gated_scans':len(ref['pilot']),'non_gated_zero_recovery_control_scans':len(rows)-len(ref['pilot']),'totals':counts,'frozen_review_hashes':len(ref['v13_review_sha256']),
        'measured_preview_sha256':hashlib.sha256(html.read_bytes()).hexdigest() if html.is_file() else None,'errors':errors}
out=ROOT/'reports/archived_evidence_check.json';out.parent.mkdir(parents=True,exist_ok=True)
out.write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
raise SystemExit(0 if not errors else 2)
