#!/usr/bin/env python3
"""Strict CSV regression comparison on a named acquisition, with JSON evidence."""
import argparse
import csv
import json
import math
from pathlib import Path


def read_csv(path, scan, scan_col):
    with path.open(newline='', encoding='utf-8-sig') as f:
        reader = csv.DictReader(f)
        fields = reader.fieldnames or []
        if scan_col and scan_col not in fields:
            raise ValueError(f'{path} missing scan column {scan_col}')
        rows = list(reader)
    if scan_col:
        rows = [r for r in rows if r[scan_col] == scan]
    if not rows:
        raise ValueError(f'No rows for {scan or "table"} in {path}')
    return rows, fields


def numeric(s):
    if s is None or not s.strip():
        return None
    try:
        return float(s)
    except ValueError:
        return None


def compare(reference, candidate, scan='', scan_col='', key='depth_center_m', rtol=1e-10, atol=1e-10):
    a, afields = read_csv(Path(reference), scan, scan_col)
    b, bfields = read_csv(Path(candidate), scan, scan_col)
    if key not in afields or key not in bfields:
        raise ValueError(f'Missing key column {key}')
    def index(rows):
        result = {}
        for row in rows:
            k = row[key].strip()
            if k in result:
                raise ValueError(f'Duplicate key {key}={k}')
            result[k] = row
        return result
    aidx, bidx = index(a), index(b)
    missing_keys = sorted(set(aidx) - set(bidx))
    added_keys = sorted(set(bidx) - set(aidx))
    cols = sorted(set(afields) & set(bfields) - {key})
    discrepancies = []
    numeric_checked = 0
    exact_checked = 0
    for k in sorted(set(aidx) & set(bidx)):
        for col in cols:
            x, y = aidx[k][col], bidx[k][col]
            xn, yn = numeric(x), numeric(y)
            if xn is not None and yn is not None:
                numeric_checked += 1
                if math.isnan(xn) and math.isnan(yn):
                    same = True
                else:
                    same = math.isclose(xn, yn, rel_tol=rtol, abs_tol=atol)
            elif (x is None or x.strip() == '' or x.strip().lower() == 'nan') and (y is None or y.strip() == '' or y.strip().lower() == 'nan'):
                same = True
            else:
                exact_checked += 1
                same = x.strip() == y.strip()
            if not same and len(discrepancies) < 100:
                discrepancies.append({'key': k, 'column': col, 'archived': x, 'replayed': y})
    result = dict(status='PASS' if not missing_keys and not added_keys and not discrepancies and not (set(afields)^set(bfields)) else 'FAIL',
                  scan=scan, archived_rows=len(a), replayed_rows=len(b), key=key,
                  common_columns=len(cols)+1, archived_only_columns=sorted(set(afields)-set(bfields)),
                  replay_only_columns=sorted(set(bfields)-set(afields)),
                  missing_keys=missing_keys[:100], added_keys=added_keys[:100],
                  numeric_cells_checked=numeric_checked, text_cells_checked=exact_checked,
                  discrepancy_count_at_least=len(discrepancies), sample_discrepancies=discrepancies,
                  rtol=rtol, atol=atol)
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archived', type=Path, required=True)
    p.add_argument('--replayed', type=Path, required=True)
    p.add_argument('--scan', default='')
    p.add_argument('--scan-column', default='')
    p.add_argument('--key', default='depth_center_m')
    p.add_argument('--rtol', type=float, default=1e-10)
    p.add_argument('--atol', type=float, default=1e-10)
    p.add_argument('--report', type=Path, required=True)
    a = p.parse_args()
    result = compare(a.archived, a.replayed, a.scan, a.scan_column, a.key, a.rtol, a.atol)
    a.report.parent.mkdir(parents=True, exist_ok=True)
    a.report.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k in ['status','scan','archived_rows','replayed_rows','numeric_cells_checked','discrepancy_count_at_least']},indent=2))
    return 0 if result['status']=='PASS' else 2


if __name__ == '__main__':
    raise SystemExit(main())
