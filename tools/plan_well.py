#!/usr/bin/env python3
import argparse,csv,json,sys
from collections import Counter
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from rc4_general.planner import prepare,load_metadata

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--config",type=Path,required=True)
    p.add_argument("--metadata-only",action="store_true",help="Audit geometry without opening ENVI; not execution-ready")
    p.add_argument("--scan", help="Restrict the review to a single DataID")
    a=p.parse_args()
    cfg=json.loads(a.config.read_text())
    for key in ("metadata","hsi_root","output_root"):
        if not Path(cfg[key]).expanduser().is_absolute():p.error(key+" must be absolute")
    out=Path(cfg["output_root"]).expanduser().resolve()
    hsi=Path(cfg["hsi_root"]).expanduser().resolve()
    meta=Path(cfg["metadata"]).expanduser().resolve()
    if out.exists() or any(out==x or out in x.parents or x in out.parents for x in (hsi,meta)):
        p.error("Output must be a new directory disjoint from inputs")
    out.mkdir(parents=True)
    mode=cfg.get("roi_mode","auto_fallback")
    detect=None
    if not a.metadata_only and mode!="metadata":
        from rc4_general.auto_roi import detector
        detect=detector(Path(__file__).resolve().parents[1]/"upstream/v13_fullwell/engine",out/"roi_qa")
    rows=load_metadata(meta)
    if a.scan:rows=[r for r in rows if r.get("DataID")==a.scan]
    plan=prepare(rows,cfg["well_id"],hsi,cfg.get("selection"),not a.metadata_only,mode,detect)
    from rc4_general.auto_roi import write_review
    write_review(plan,out/"measured_roi_review.html")
    cols=list(dict.fromkeys(k for r in plan for k in r))
    with (out/"acquisition_plan.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=cols);w.writeheader();w.writerows(plan)
    summary=dict(well_id=cfg["well_id"],counts=dict(Counter(r["status"] for r in plan)),metadata_only=a.metadata_only)
    (out/"plan_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2))
if __name__=="__main__":main()
