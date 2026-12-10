"""Metadata-driven top+bottom acquisition selection and audited crop geometry."""
import csv
import math
import re
from collections import Counter
from pathlib import Path
from rc4_general.metadata_aliases import normalize_markers

def number(value, name):
    try: value=float(value)
    except (TypeError,ValueError): raise ValueError("Invalid "+name) from None
    if not math.isfinite(value):raise ValueError("Invalid "+name)
    return value

def safe_component(value,name):
    value=str(value).strip()
    if not value or value in (".","..") or not re.fullmatch(r"[A-Za-z0-9_.-]+",value):
        raise ValueError("Unsafe or empty "+name)
    return value

def vector(value,n,name):
    parts=re.split(r"\s*,\s*",str(value).strip().strip("()[]"))
    if len(parts)!=n:raise ValueError(f"{name} requires {n} comma-separated coordinates")
    return [number(x,name) for x in parts]

def load_metadata(path):
    path=Path(path)
    if path.suffix.lower()==".csv":
        with path.open(newline="",encoding="utf-8-sig") as f:return [normalize_markers(r) for r in csv.DictReader(f)]
    if path.suffix.lower() in (".xlsx",".ods"):
        import pandas as pd
        return [normalize_markers(r) for r in pd.read_excel(path,dtype=str).fillna("").to_dict("records")]
    raise ValueError("Metadata must be CSV, XLSX or ODS")

def geometry(row):
    rt,rb,xl,xr=vector(row["PxDimensions"],4,"PxDimensions")
    if any(v!=int(v) for v in (rt,rb,xl,xr)):raise ValueError("Noninteger ROI")
    def physical(key,marker):
        val=row.get(key,"")
        if str(val).strip():return number(val,key)
        return vector(row.get(marker,""),2,marker)[0]
    y0=physical("RC4_physical_y0","Ytop_X");y1=physical("RC4_physical_y1","Ybottom_X")
    top=number(row["TopDepth"],"TopDepth");bottom=number(row["BottomDepth"],"BottomDepth")
    if not (bottom>top and 0<=y0<=rt<rb<=y1 and 0<=xl<xr):raise ValueError("ROI outside physical endpoints or invalid depth")
    scale=(bottom-top)/(y1-y0)
    return dict(r0=int(rt),r1=int(rb),c0=int(xl),c1=int(xr),d0=top+(rt-y0)*scale,d1=top+(rb-y0)*scale,
                RC4_physical_y0=y0,RC4_physical_y1=y1,
                RC4_roi_depth_top_m=top+(rt-y0)*scale,RC4_roi_depth_bottom_m=top+(rb-y0)*scale,
                axial_pitch_um=scale*1e6)

def constrain_auto_roi(candidate,row):
    def marker(key,raw):
        v=row.get(key,"")
        return number(v,key) if str(v).strip() else vector(row.get(raw,""),2,raw)[0]
    y0=marker("RC4_physical_y0","Ytop_X");y1=marker("RC4_physical_y1","Ybottom_X")
    if y0<0 or y1<=y0:raise ValueError("Invalid physical endpoints")
    r0,r1,c0,c1=candidate
    result=max(r0,math.ceil(y0)),min(r1,math.floor(y1)),c0,c1
    if result[0]>=result[1]:raise ValueError("No overlap with physical depth interval")
    return result

def prepare(rows,well_id,hsi_root,selection=None,verify_headers=True,roi_mode="auto_fallback",auto_detector=None):
    root=Path(hsi_root).resolve()
    well_id=safe_component(well_id,"well_id")
    if roi_mode not in ("metadata","auto","auto_fallback"):raise ValueError("Invalid roi_mode")
    selection=selection or {}
    relevant=[dict(r) for r in rows if str(r.get("CoreID","")).strip()==well_id]
    if not relevant:raise ValueError("No metadata rows for "+well_id)
    ids=Counter(str(r.get("DataID","")).strip() for r in relevant)
    plan=[]
    for row in relevant:
        rec=dict(row);rec.update(status="HOLD",reason="")
        try:
            did=safe_component(row["DataID"],"DataID")
            if ids[did]!=1:raise ValueError("Duplicate DataID")
            section=safe_component(row["Tube_Section"],"Tube_Section")
            if number(row["TopLight"],"TopLight")<=0 or number(row["BottomLight"],"BottomLight")<=0:
                rec.update(status="EXCLUDED",reason="Not top+bottom");plan.append(rec);continue
            if str(row.get("is_standard","")).strip().lower() in ("1","1.0","true","yes"):
                rec.update(status="EXCLUDED",reason="Reference acquisition");plan.append(rec);continue
            if number(row["Exposure"],"Exposure")<=0 or number(row["FrameRate"],"FrameRate")<=0:
                raise ValueError("Nonpositive exposure or frame rate")
            stem=safe_component(row["DirName"],"DirName")
            core=safe_component(row.get("CoreDir") or well_id,"CoreDir")
            scan=(root/stem).resolve()
            if root not in scan.parents:raise ValueError("Scan outside HSI root")
            rec.update(CoreDir=core,hsi_scan_dir=str(scan),light_mode="top_plus_bottom")
            auto=roi_mode=="auto" or (roi_mode=="auto_fallback" and not str(row.get("PxDimensions","")).strip())
            if auto:
                if not verify_headers or auto_detector is None:
                    rec.update(status="AUTO_ROI_REQUIRED",reason="Measured ROI detection pending")
                    plan.append(rec);continue
                candidate,qa=auto_detector(scan,stem,did)
                rec.update(roi_source="auto_rc3",auto_roi_candidate=",".join(map(str,candidate)),roi_qa=qa)
                # Preserve transverse bounds. Intersect only longitudinal bounds
                # with independently measured physical markers; never invent them.
                try:
                    final=constrain_auto_roi(candidate,row)
                except ValueError as exc:
                    rec.update(status="HOLD",reason=str(exc),depth_registration="PROVISIONAL")
                    plan.append(rec);continue
                row["PxDimensions"]=",".join(map(str,final))
                rec["PxDimensions"]=row["PxDimensions"]
                rec["auto_roi_axial_clipped"]=final!=tuple(candidate)
                # Stored ROI depth belongs to old crop; recompute, never borrow it.
                for key in ("RC4_roi_depth_top_m","RC4_roi_depth_bottom_m"):row.pop(key,None)
            else:
                rec["roi_source"]="metadata"
            g=geometry(row);rec.update(g)
            for key in ("RC4_roi_depth_top_m","RC4_roi_depth_bottom_m"):
                if str(row.get(key,"")).strip() and not math.isclose(float(row[key]),g[key],abs_tol=1e-8,rel_tol=0):
                    raise ValueError("Stored ROI depth inconsistent: "+key)
            if verify_headers:
                import spectral
                spectral.settings.envi_support_nonlowercase_params=True
                im=spectral.open_image(str(scan/"capture"/(stem+".hdr")))
                dk=spectral.open_image(str(scan/"capture"/("DARKREF_"+stem+".hdr")))
                if g["r1"]>im.shape[0] or g["c1"]>im.shape[1] or dk.shape[1:]!=im.shape[1:]:
                    raise ValueError("ROI or dark reference shape mismatch")
                rec.update(lines=im.shape[0],samples=im.shape[1],bands=im.shape[2])
            if section in selection and selection[section]!=did:
                rec.update(status="EXCLUDED",reason="Explicit alternative acquisition")
            else:
                rec.update(status="AUTO_ROI_REVIEW" if auto else ("READY" if verify_headers else "METADATA_PASS"),
                           reason="Review measured automatic ROI before science execution" if auto else "")
        except (KeyError,ValueError,OSError,RuntimeError,ImportError) as exc:rec["reason"]=str(exc)
        plan.append(rec)
    eligible=("READY","METADATA_PASS")
    counts=Counter(r["Tube_Section"] for r in plan if r["status"] in eligible)
    for r in plan:
        if r["status"] in eligible and counts[r["Tube_Section"]]>1:
            r.update(status="HOLD",reason="Multiple eligible top+bottom acquisitions; explicit selection required")
    for section,did in selection.items():
        if not any(r.get("Tube_Section")==section and r.get("DataID")==did and r["status"] in (*eligible,"AUTO_ROI_REQUIRED","AUTO_ROI_REVIEW") for r in plan):
            matches=[r for r in plan if r.get("Tube_Section")==section and r.get("DataID")==did]
            reason="; ".join(str(r.get("reason") or r.get("status")) for r in matches) or "No matching acquisition"
            raise ValueError(f"Explicit selection not eligible: {section} / {did}: {reason}")
    return plan
