#!/usr/bin/env python3
"""Fail-closed inventory and source provenance for a measured RC4 replay."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path

HERE=Path(__file__).resolve().parents[1]

def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1<<20),b''):
            h.update(block)
    return h.hexdigest()

def contained(child, parent):
    return child == parent or parent in child.parents

def check(args):
    files={k:Path(getattr(args,k)).expanduser().resolve() for k in ('v13_code','v13_run','rc3_code','hsi_root','metadata','output')}
    code,run,rc3,hsi,meta,out=[files[k] for k in ('v13_code','v13_run','rc3_code','hsi_root','metadata','output')]
    errors=[]
    def need(cond,msg):
        if not cond:errors.append(msg)
    need((code/'parallel.py').is_file(),'Missing v13 parallel.py source')
    need((code/'engine/run_new_core_workflow_rc3.py').is_file(),'Missing frozen v13 native engine')
    need((run/'context.json').is_file(),'Missing v13 context.json')
    need((run/'chosen.csv').is_file(),'Missing v13 chosen.csv')
    need((rc3/'lab_paths.env').is_file() or (rc3 == code/'engine' and (rc3/'run_new_core_workflow_rc3.py').is_file()),'Missing RC3 lab_paths.env or bundled native engine')
    need(hsi.is_dir(),'Missing measured HSI root')
    need(meta.is_file(),'Missing corrected metadata CSV')
    need((run/'review/fullwell_bubble_primary.csv').is_file(),'Missing archived v13 review bubble table')
    need((run/'panels'/args.scan/'coefficients.csv').is_file(),'Missing frozen per-scan calibration coefficients')
    need((run/'shared'/args.scan/'contract.json').is_file(),'Missing frozen per-scan input contract')
    for root in (code,run,rc3,hsi,meta.parent):
        need(not contained(out,root) and not contained(root,out),'Output overlaps an input: '+str(root))
    need(not out.exists(),'Output already exists (use a fresh path)')
    meta_rows=0
    selected_rows=[]
    if meta.is_file():
        with meta.open(newline='',encoding='utf-8-sig') as f:
            rows=csv.DictReader(f)
            if 'DataID' not in (rows.fieldnames or []):errors.append('Metadata missing DataID')
            else:
                selected_rows=[r for r in rows if r.get('DataID','')==args.scan]
                meta_rows=len(selected_rows)
        need(meta_rows==1,f'Metadata has {meta_rows} records for {args.scan}, expected 1')
        if meta_rows==1:
            r=selected_rows[0]
            for col in ('TopLight','BottomLight'):
                if col in r:
                    try:need(float(r[col])>0,f'{args.scan}: {col} not positive: {r[col]}')
                    except ValueError:errors.append(f'{args.scan}: invalid {col}: {r[col]}')
    base=run/'review/fullwell_bubble_primary.csv'
    frozen=json.loads((HERE/'upstream/v15_blue_nir/reference.json').read_text())['v13_review_sha256']
    for name,expect in frozen.items():
        path=run/'review'/name
        need(path.is_file(),'Frozen v13 review missing: '+name)
        if path.is_file():need(sha(path)==expect,'Archived v13 SHA-256 mismatch: '+name)
    if (run/'context.json').is_file():
        try:
            context=json.loads((run/'context.json').read_text())
            for name,expected in context.get('source',{}).items():
                path=code/name
                need(path.is_file() and sha(path)==expected,'Frozen v13 source hash mismatch: '+name)
            config=Path(context.get('config',''))
            need(config.is_file(),'Frozen config missing: '+str(config))
            if config.is_file():
                conf=json.loads(config.read_text())
                orig=Path(conf.get('metadata_csv',''))
                if orig.is_file() and meta.is_file():
                    need(sha(orig)==sha(meta),'Corrected metadata differs from original frozen metadata hash')
        except (ValueError,KeyError,OSError) as exc:
            errors.append('Unreadable frozen context: '+str(exc))
    result={'status':'BLOCKED' if errors else 'PASS','scan':args.scan,'section':args.section,'paths':{k:str(v) for k,v in files.items()},'errors':errors,'source_sha256':{},'mode':'measured_input_preflight_only'}
    for label,path in [('metadata',meta),('v13_parallel',code/'parallel.py'),('archived_review',base)]:
        if path.is_file():result['source_sha256'][label]=sha(path)
    return result

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('v13_code','v13_run','rc3_code','hsi_root','metadata','output'):
        p.add_argument('--'+k.replace('_','-'),required=True)
    p.add_argument('--scan',default='HSIUM-2010')
    p.add_argument('--section',type=int,default=269)
    p.add_argument('--report',type=Path,required=True)
    a=p.parse_args()
    res=check(a)
    a.report.parent.mkdir(parents=True,exist_ok=True)
    a.report.write_text(json.dumps(res,indent=2)+'\n')
    print(json.dumps(res,indent=2))
    return 0 if res['status']=='PASS' else 2
if __name__=='__main__':raise SystemExit(main())
