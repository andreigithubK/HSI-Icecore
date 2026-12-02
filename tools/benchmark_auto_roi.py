#!/usr/bin/env python3
"""Compare measured RC3 automatic ROI with audited v13 manual geometry."""
import argparse,base64,hashlib,html,json,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from rc4_general.planner import load_metadata,geometry
from rc4_general.auto_roi import detector

def comparison(manual,auto):
    m0,m1,m2,m3=manual;a0,a1,a2,a3=auto
    overlap=max(0,min(m1,a1)-max(m0,a0))*max(0,min(m3,a3)-max(m2,a2))
    ma=(m1-m0)*(m3-m2);aa=(a1-a0)*(a3-a2)
    if min(ma,aa)<=0:raise ValueError("Invalid rectangle")
    return dict(manual_roi=list(manual),auto_roi=list(auto),
                edge_delta_px=dict(zip(("top","bottom","left","right"),[a-m for a,m in zip(auto,manual)])),
                manual_area_px=ma,auto_area_px=aa,overlap_px=overlap,
                intersection_over_union=overlap/(ma+aa-overlap),
                manual_coverage=overlap/ma,auto_inside_manual=overlap/aa)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--hsi-root",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    p.add_argument("--scan",default="HSIUM-2010")
    a=p.parse_args()
    archive=ROOT/"upstream/v13_fullwell"
    rows=[r for r in load_metadata(archive/"plan.csv") if r["DataID"]==a.scan]
    if len(rows)!=1:p.error("Expected one audited acquisition")
    row=rows[0];m=geometry(row)
    if float(row["TopLight"])<=0 or float(row["BottomLight"])<=0:p.error("Not top+bottom")
    manual=tuple(m[k] for k in ("r0","r1","c0","c1"))
    hsi=a.hsi_root.resolve();out=a.out.resolve()
    if any(out==x or out in x.parents or x in out.parents for x in (hsi,archive.resolve())):
        p.error("Output overlaps measured/source inputs")
    stem=row["DirName"];scan=(hsi/stem).resolve()
    if hsi not in scan.parents:p.error("Scan path outside HSI root")
    out.mkdir(parents=True,exist_ok=False)
    start=time.monotonic()
    print(f"[ROI] {a.scan} · loading measured full-frame ENVI",flush=True)
    detect=detector(archive/"engine",out/"qa")
    info=dict(scan=a.scan,well=row["CoreID"],section=row["Tube_Section"],manual_roi=list(manual),
              illumination="top+bottom",manual_depth_m=[m["d0"],m["d1"]])
    header=scan/"capture"/(stem+".hdr")
    info["native_header_sha256"]=hashlib.sha256(header.read_bytes()).hexdigest()
    png=out/"qa"/(a.scan+".png")
    try:
        auto,_=detect(scan,stem,a.scan)
        info.update(comparison(manual,auto))
        auto_row=dict(row,PxDimensions=",".join(map(str,auto)))
        try:
            g=geometry(auto_row)
            info.update(auto_depth_m=[g["d0"],g["d1"]],
                        depth_edge_delta_mm=[1000*(g["d0"]-m["d0"]),1000*(g["d1"]-m["d1"])],
                        geometry_status="VALID_PHYSICAL_ENDPOINTS")
        except ValueError as exc:
            info.update(geometry_status="HOLD",geometry_reason=str(exc))
        info["status"]="REVIEW_REQUIRED"
    except (ValueError,OSError,RuntimeError) as exc:
        info.update(status="HOLD",reason=str(exc))
    info["elapsed_s"]=round(time.monotonic()-start,3)
    if png.is_file():
        from PIL import Image,ImageDraw
        with Image.open(png) as im:
            im=im.convert("RGB");draw=ImageDraw.Draw(im)
            # QA already contains red automated ROI; draw manual outline in cyan.
            r0,r1,c0,c1=manual
            draw.rectangle((c0,r0,c1-1,r1-1),outline=(0,255,255),width=3)
            for y in (int(round(m["RC4_physical_y0"])),int(round(m["RC4_physical_y1"]))):
                draw.line((0,y,im.width-1,y),fill=(0,255,0),width=2)
            im.save(out/"measured_roi_comparison.png")
        image=base64.b64encode((out/"measured_roi_comparison.png").read_bytes()).decode()
        table="".join(f"<tr><th>{html.escape(k)}</th><td>{html.escape(str(v))}</td></tr>" for k,v in info.items())
        (out/"measured_roi_comparison.html").write_text(
            '<!doctype html><meta charset="utf-8"><title>RC4 measured ROI comparison</title>'
            '<style>body{font:16px system-ui;max-width:1100px;margin:2rem auto;padding:1rem}th,td{text-align:left;padding:.4rem;border-bottom:1px solid #ccc;overflow-wrap:anywhere}img{max-width:100%;height:auto}table{width:100%}</style>'
            f'<h1>{html.escape(a.scan)} — measured automatic ROI benchmark</h1>'
            '<p>Cyan: audited manual ROI. Red: RC3 automatic ROI (when detected). Green: physical axial markers. Yellow: internal detector component when available. Review required; overlap alone does not certify scientific acceptance.</p>'
            f'<table>{table}</table><h2>Measured HSI broadband source</h2><img alt="Measured HSI image with manual and automatic ROI outlines" src="data:image/png;base64,{image}">')
    (out/"roi_regression.json").write_text(json.dumps(info,indent=2)+"\n")
    print(json.dumps(info,indent=2),flush=True)
    return 0 if info["status"]=="REVIEW_REQUIRED" else 2
if __name__=="__main__":raise SystemExit(main())
