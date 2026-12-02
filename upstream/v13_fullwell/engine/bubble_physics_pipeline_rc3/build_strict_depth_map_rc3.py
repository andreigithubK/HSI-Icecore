#!/usr/bin/env python
"""
build_detector_image_depth_map_rc2.py

Build a canonical DataID -> image pixel/depth mapping table for ALHIC2302 bottom-bubble products.

Priority of mapping sources (RC2b strict):
  1) Existing v10/background summary with image_depth_top_m/image_depth_bottom_m
  2) Detector local sidecar CSV/JSON metadata containing image/crop depth or crop rows
  3) Full metadata PxDimensions, but ONLY if the actual detector PNG size matches the PxDimensions ROI
  4) Layer-table exact pixel rows as DIAGNOSTIC fallback only, disabled by default
  5) Optional bottom-aligned crop assumption, disabled by default

Layer-table rows are not an independent source of image geometry; they are derived
from the same downstream processing. They are useful for debugging but should not
be accepted silently for production review crops.

The output CSV is intended to be the single source of truth for preview/crop scripts.
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from PIL import Image


def norm(x: Any) -> str:
    return re.sub(r"[^a-z0-9]+", "", str(x).strip().lower())


def find_col(df: pd.DataFrame, candidates: list[str]) -> str | None:
    cols = list(df.columns)
    for c in candidates:
        if c in cols:
            return c
    nmap = {norm(c): c for c in cols}
    for c in candidates:
        k = norm(c)
        if k in nmap:
            return nmap[k]
    keys = [norm(c) for c in candidates]
    for c in cols:
        nc = norm(c)
        if any(k and (k in nc or nc in k) for k in keys):
            return c
    return None


def parse_pxdimensions(v) -> tuple[float, float, float, float] | None:
    try:
        vals = [float(x.strip()) for x in str(v).split(",")]
        if len(vals) == 4:
            return vals[0], vals[1], vals[2], vals[3]
    except Exception:
        pass
    return None


def read_global_metadata(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    data_col = find_col(df, ["DataID", "data_id", "id"])
    top_col = find_col(df, ["TopDepth", "top_depth_m", "top_depth", "top"])
    bot_col = find_col(df, ["BottomDepth", "bottom_depth_m", "bottom_depth", "bottom"])
    px_col = find_col(df, ["PxDimensions", "px_dimensions", "pxdims"])
    if not data_col or not top_col or not bot_col:
        raise SystemExit(f"Could not resolve required metadata columns DataID/TopDepth/BottomDepth. Available: {list(df.columns)}")
    cols = [data_col, top_col, bot_col] + ([px_col] if px_col else [])
    out = df[cols].copy()
    out.columns = ["DataID", "TopDepth", "BottomDepth"] + (["PxDimensions"] if px_col else [])
    if "PxDimensions" not in out.columns:
        out["PxDimensions"] = ""
    out["DataID"] = out["DataID"].astype(str)
    out["TopDepth"] = pd.to_numeric(out["TopDepth"], errors="coerce")
    out["BottomDepth"] = pd.to_numeric(out["BottomDepth"], errors="coerce")
    px = out["PxDimensions"].apply(parse_pxdimensions)
    out["roi_row0_original"] = [p[0] if p else np.nan for p in px]
    out["roi_row1_original"] = [p[1] if p else np.nan for p in px]
    out["roi_col0_original"] = [p[2] if p else np.nan for p in px]
    out["roi_col1_original"] = [p[3] if p else np.nan for p in px]
    out.attrs["metadata_rows_total"] = len(out)
    out.attrs["metadata_rows_missing_pxdimensions"] = int(out["roi_row0_original"].isna().sum())
    return out


def image_size(path: Path) -> tuple[int, int] | tuple[float, float]:
    try:
        with Image.open(path) as im:
            w, h = im.size
        return int(h), int(w)
    except Exception:
        return np.nan, np.nan


def list_images(root: Path) -> list[Path]:
    exts = {".png", ".jpg", ".jpeg", ".tif", ".tiff", ".webp"}
    if not root or not root.exists():
        return []
    return [p for p in root.rglob("*") if p.is_file() and p.suffix.lower() in exts]


def list_sidecars(root: Path) -> list[Path]:
    if not root or not root.exists():
        return []
    return [p for p in root.rglob("*") if p.is_file() and p.suffix.lower() in {".csv", ".json"}]


def score_image(path: Path, data_id: str, prefer: str = "processed") -> float:
    s = str(path).lower()
    did = data_id.lower()
    if did not in s:
        return -1e9
    score = 0.0
    # Prefer actual display/source images over masks/diagnostic plots.
    good = ["source", "raw_rgb_cropped", "bottom_v0", "display", "gray", "rgb"]
    bad = ["mask", "outline", "overlay", "background", "residual", "weight", "compare", "plot", "hist", "summary"]
    for k in good:
        if k in s:
            score += 20
    for k in bad:
        if k in s:
            score -= 40
    if path.suffix.lower() == ".png":
        score += 1
    score -= len(path.parts) * 0.01
    return score


def choose_image(paths: list[Path], data_id: str) -> Path | None:
    cands = [(score_image(p, data_id), p) for p in paths]
    cands = [(sc, p) for sc, p in cands if sc > -1e8]
    if not cands:
        return None
    return max(cands, key=lambda x: x[0])[1]


def flatten_json(obj: Any, prefix: str = "") -> dict[str, Any]:
    out = {}
    if isinstance(obj, dict):
        for k, v in obj.items():
            nk = f"{prefix}.{k}" if prefix else str(k)
            out.update(flatten_json(v, nk))
    elif isinstance(obj, list):
        for i, v in enumerate(obj[:20]):
            nk = f"{prefix}.{i}" if prefix else str(i)
            out.update(flatten_json(v, nk))
    else:
        out[prefix] = obj
    return out


def read_sidecar_records(sidecars: list[Path], data_id: str) -> list[tuple[Path, dict[str, Any]]]:
    records = []
    did = data_id.lower()
    for p in sidecars:
        if did not in str(p).lower():
            continue
        try:
            if p.suffix.lower() == ".json":
                d = json.loads(p.read_text(encoding="utf-8"))
                records.append((p, flatten_json(d)))
            elif p.suffix.lower() == ".csv":
                df = pd.read_csv(p)
                if len(df) == 0:
                    continue
                # Prefer row with DataID if present; otherwise first row.
                data_col = find_col(df, ["DataID", "data_id", "id"])
                if data_col and (df[data_col].astype(str) == str(data_id)).any():
                    row = df[df[data_col].astype(str) == str(data_id)].iloc[0]
                else:
                    row = df.iloc[0]
                records.append((p, row.to_dict()))
        except Exception:
            continue
    return records


def rec_get(rec: dict[str, Any], candidates: list[str]) -> float:
    nmap = {norm(k): k for k in rec.keys()}
    for c in candidates:
        k = norm(c)
        if k in nmap:
            try:
                v = float(rec[nmap[k]])
                if np.isfinite(v):
                    return v
            except Exception:
                pass
    # contains fallback
    keys = [norm(c) for c in candidates]
    for k0, orig in nmap.items():
        if any(k and (k in k0 or k0 in k) for k in keys):
            try:
                v = float(rec[orig])
                if np.isfinite(v):
                    return v
            except Exception:
                pass
    return np.nan


def mapping_from_sidecars(records, meta_row):
    top = float(meta_row["TopDepth"])
    bottom = float(meta_row["BottomDepth"])
    rr0 = float(meta_row["roi_row0_original"])
    rr1 = float(meta_row["roi_row1_original"])
    cc0 = float(meta_row["roi_col0_original"])
    cc1 = float(meta_row["roi_col1_original"])
    roi_h = rr1 - rr0
    for path, rec in records:
        # Exact depth fields win.
        dtop = rec_get(rec, ["image_depth_top_m", "depth_top_m", "crop_depth_top_m", "display_depth_top_m"])
        dbot = rec_get(rec, ["image_depth_bottom_m", "depth_bottom_m", "crop_depth_bottom_m", "display_depth_bottom_m"])
        if np.isfinite(dtop) and np.isfinite(dbot) and dbot != dtop:
            row0 = rec_get(rec, ["source_row0", "roi_info.source_row0", "roi_info.core_row0_full", "core_row0_full", "crop_row0", "roi_info.crop_row0", "row0", "image_row0"])
            row1 = rec_get(rec, ["source_row1", "roi_info.source_row1", "roi_info.core_row1_full", "core_row1_full", "crop_row1", "roi_info.crop_row1", "row1", "image_row1"])
            col0 = rec_get(rec, ["source_col0", "roi_info.source_col0", "roi_info.core_col0_full", "core_col0_full", "crop_col0", "roi_info.crop_col0", "col0", "image_col0"])
            col1 = rec_get(rec, ["source_col1", "roi_info.source_col1", "roi_info.core_col1_full", "core_col1_full", "crop_col1", "roi_info.crop_col1", "col1", "image_col1"])
            coord = str(rec.get("roi_info.source_crop_coord_system", rec.get("source_crop_coord_system", "depth_fields")))
            return dict(
                mapping_status="ok",
                mapping_source="detector_sidecar_exact_depth",
                detector_metadata_path=str(path),
                image_depth_top_m=dtop,
                image_depth_bottom_m=dbot,
                source_row0=row0,
                source_row1=row1,
                source_col0=col0,
                source_col1=col1,
                source_crop_coord_system=coord,
            )
        # Crop row fields.
        row0 = rec_get(rec, [
            "image_row0", "display_row0", "crop_row0", "crop_y0", "bottom_crop_row0", "source_row0",
            "row0", "r0", "roi_crop_row0", "crop_start_row", "start_row", "y0"
        ])
        row1 = rec_get(rec, [
            "image_row1", "display_row1", "crop_row1", "crop_y1", "bottom_crop_row1", "source_row1",
            "row1", "r1", "roi_crop_row1", "crop_end_row", "end_row", "y1"
        ])
        col0 = rec_get(rec, ["image_col0", "display_col0", "crop_col0", "crop_x0", "source_col0", "col0", "c0", "x0"])
        col1 = rec_get(rec, ["image_col1", "display_col1", "crop_col1", "crop_x1", "source_col1", "col1", "c1", "x1"])
        if np.isfinite(row0) and np.isfinite(row1) and row1 != row0 and roi_h > 0:
            # Decide coordinate system.
            nkeys = " ".join(norm(k) for k in rec.keys())
            if "original" in nkeys or "full" in nkeys or (rr0 <= row0 <= rr1 and rr0 <= row1 <= rr1):
                frac0 = (row0 - rr0) / roi_h
                frac1 = (row1 - rr0) / roi_h
                coord = "original_full_rows"
            else:
                # Treat as local rows inside metadata ROI.
                frac0 = row0 / roi_h
                frac1 = row1 / roi_h
                coord = "metadata_roi_local_rows"
            d0 = top + frac0 * (bottom - top)
            d1 = top + frac1 * (bottom - top)
            return dict(
                mapping_status="ok",
                mapping_source="detector_sidecar_crop_rows",
                detector_metadata_path=str(path),
                image_depth_top_m=float(d0),
                image_depth_bottom_m=float(d1),
                source_row0=float(row0),
                source_row1=float(row1),
                source_col0=float(col0) if np.isfinite(col0) else np.nan,
                source_col1=float(col1) if np.isfinite(col1) else np.nan,
                source_crop_coord_system=coord,
            )
    return None


def mapping_from_layer_table(layer_df: pd.DataFrame, data_id: str):
    if layer_df is None or len(layer_df) == 0:
        return None
    data_col = find_col(layer_df, ["DataID", "data_id", "id"])
    if not data_col:
        return None
    sub = layer_df[layer_df[data_col].astype(str) == str(data_id)].copy()
    required = ["interval_left_m", "interval_right_m", "interval_top_row_px", "interval_bottom_row_px", "display_height_px", "display_width_px"]
    if sub.empty or any(c not in sub.columns for c in required):
        return None
    rows = []
    for _, r in sub.iterrows():
        try:
            d0 = float(r["interval_left_m"]); d1 = float(r["interval_right_m"])
            y0 = float(r["interval_top_row_px"]); y1 = float(r["interval_bottom_row_px"])
            h = float(r["display_height_px"]); w = float(r["display_width_px"])
        except Exception:
            continue
        if not all(np.isfinite(v) for v in [d0,d1,y0,y1,h,w]) or y1 == y0 or h <= 1:
            continue
        slope = (d1 - d0) / (y1 - y0)
        depth_top = d0 - y0 * slope
        depth_bottom = depth_top + (h - 1) * slope
        rows.append((depth_top, depth_bottom, h, w, slope))
    if not rows:
        return None
    a = np.array(rows, dtype=float)
    return dict(
        mapping_status="ok",
        mapping_source="layer_table_exact_row_px",
        detector_metadata_path="",
        image_depth_top_m=float(np.nanmedian(a[:,0])),
        image_depth_bottom_m=float(np.nanmedian(a[:,1])),
        source_row0=np.nan,
        source_row1=np.nan,
        source_col0=np.nan,
        source_col1=np.nan,
        source_crop_coord_system="layer_display_rows",
        display_height_px=float(np.nanmedian(a[:,2])),
        display_width_px=float(np.nanmedian(a[:,3])),
    )


def mapping_from_full_metadata(meta_row, img_h, img_w):
    rr0 = float(meta_row["roi_row0_original"]); rr1 = float(meta_row["roi_row1_original"])
    cc0 = float(meta_row["roi_col0_original"]); cc1 = float(meta_row["roi_col1_original"])
    roi_h = rr1 - rr0; roi_w = cc1 - cc0
    h_ok = np.isfinite(img_h) and np.isfinite(roi_h) and abs(float(img_h) - roi_h) <= max(2, 0.01 * roi_h)
    w_ok = (not np.isfinite(img_w)) or (not np.isfinite(roi_w)) or abs(float(img_w) - roi_w) <= max(2, 0.01 * roi_w)
    if h_ok and w_ok:
        return dict(
            mapping_status="ok",
            mapping_source="global_metadata_full_roi",
            detector_metadata_path="",
            image_depth_top_m=float(meta_row["TopDepth"]),
            image_depth_bottom_m=float(meta_row["BottomDepth"]),
            source_row0=rr0,
            source_row1=rr1,
            source_col0=cc0,
            source_col1=cc1,
            source_crop_coord_system="full_metadata_roi",
        )
    return None


def mapping_from_bottom_aligned(meta_row, img_h):
    rr0 = float(meta_row["roi_row0_original"]); rr1 = float(meta_row["roi_row1_original"])
    roi_h = rr1 - rr0
    if not (np.isfinite(img_h) and np.isfinite(roi_h) and img_h > 1 and img_h <= roi_h + 2):
        return None
    row1 = rr1
    row0 = rr1 - float(img_h)
    top = float(meta_row["TopDepth"]); bottom = float(meta_row["BottomDepth"])
    d0 = top + ((row0 - rr0) / roi_h) * (bottom - top)
    d1 = bottom
    return dict(
        mapping_status="warning_assumption",
        mapping_source="assumed_bottom_aligned_crop",
        detector_metadata_path="",
        image_depth_top_m=float(d0),
        image_depth_bottom_m=float(d1),
        source_row0=float(row0),
        source_row1=float(row1),
        source_col0=np.nan,
        source_col1=np.nan,
        source_crop_coord_system="assumed_full_rows_bottom_aligned",
    )


def load_v10_summaries(v10_root: Path | None):
    rows = []
    if not v10_root or not v10_root.exists():
        return pd.DataFrame()
    for p in v10_root.rglob("*_background_summary.csv"):
        try:
            df = pd.read_csv(p)
            if len(df):
                r = df.iloc[0].to_dict()
                r["background_summary_path"] = str(p)
                rows.append(r)
        except Exception:
            pass
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--detector-root", type=Path, required=True)
    ap.add_argument("--metadata", type=Path, required=True)
    ap.add_argument("--out-csv", type=Path, required=True)
    ap.add_argument("--out-summary", type=Path, required=True)
    ap.add_argument("--scan-list", type=Path)
    ap.add_argument("--layers-csv", type=Path)
    ap.add_argument("--v10-root", type=Path)
    ap.add_argument("--allow-layer-table-fallback", action="store_true",
                    help="Allow downstream layer-table row pixels as a diagnostic fallback. Default: disabled.")
    ap.add_argument("--allow-bottom-aligned-fallback", action="store_true")
    args = ap.parse_args()

    meta = read_global_metadata(args.metadata)
    if args.scan_list and args.scan_list.exists():
        scan = pd.read_csv(args.scan_list)
        dc = find_col(scan, ["DataID", "data_id", "id"])
        ids = list(scan[dc].astype(str).unique()) if dc else list(meta["DataID"].astype(str).unique())
    else:
        ids = list(meta["DataID"].astype(str).unique())

    layer_df = pd.read_csv(args.layers_csv) if args.layers_csv and args.layers_csv.exists() else None
    images = list_images(args.detector_root)
    sidecars = list_sidecars(args.detector_root)
    v10_summary = load_v10_summaries(args.v10_root)

    out_rows = []
    for data_id in ids:
        mhit = meta[meta["DataID"].astype(str) == str(data_id)]
        if mhit.empty:
            continue
        meta_row = mhit.iloc[0]
        img = choose_image(images, data_id)
        img_h, img_w = image_size(img) if img else (np.nan, np.nan)
        mapping = None
        # 1. v10 summary exact mapping if present
        if len(v10_summary):
            sid_col = find_col(v10_summary, ["data_id", "DataID", "prefix"])
            if sid_col:
                ss = v10_summary[v10_summary[sid_col].astype(str).str.contains(str(data_id), regex=False, na=False)]
                if len(ss):
                    r = ss.iloc[0]
                    dtop = pd.to_numeric(r.get("image_depth_top_m", np.nan), errors="coerce")
                    dbot = pd.to_numeric(r.get("image_depth_bottom_m", np.nan), errors="coerce")
                    if np.isfinite(dtop) and np.isfinite(dbot) and dbot != dtop:
                        mapping = dict(
                            mapping_status="ok",
                            mapping_source="v10_background_summary",
                            detector_metadata_path=str(r.get("background_summary_path", "")),
                            image_depth_top_m=float(dtop), image_depth_bottom_m=float(dbot),
                            source_row0=pd.to_numeric(r.get("source_row0", np.nan), errors="coerce"),
                            source_row1=pd.to_numeric(r.get("source_row1", np.nan), errors="coerce"),
                            source_col0=pd.to_numeric(r.get("source_col0", np.nan), errors="coerce"),
                            source_col1=pd.to_numeric(r.get("source_col1", np.nan), errors="coerce"),
                            source_crop_coord_system=str(r.get("source_crop_coord_system", "v10_summary")),
                        )
        # 2. detector sidecar
        if mapping is None:
            # RC4: exact native detector JSON is the sole authority for mapping.
            exact = [p for p in sidecars if p.name.startswith(data_id+'_') and p.name.endswith('_summary.json')]
            if len(exact)!=1: raise ValueError(f'RC4 missing/ambiguous detector summary {data_id}: {exact}')
            rec=json.loads(exact[0].read_text())
            inf=rec.get('roi_info',{})
            if inf.get('depth_mapping_source')!='RC4_physical_markers_crop_compensated': raise ValueError('RC4 detector sidecar missing corrected depth contract')
            mapping = mapping_from_sidecars(read_sidecar_records(exact, data_id), meta_row)
            if mapping is None or mapping['mapping_source']!='detector_sidecar_exact_depth':raise ValueError('RC4 exact depth mapping required')
        # 3. full metadata ROI, but only when the actual PNG size matches PxDimensions.
        if mapping is None:
            mapping = mapping_from_full_metadata(meta_row, img_h, img_w)
        # 4. layer table row pixels are diagnostic only; do not accept silently.
        if mapping is None and args.allow_layer_table_fallback:
            mapping = mapping_from_layer_table(layer_df, data_id)
            if mapping is not None:
                mapping["mapping_status"] = "warning_layer_table_fallback"
        # 5. optional bottom crop assumption
        if mapping is None and args.allow_bottom_aligned_fallback:
            mapping = mapping_from_bottom_aligned(meta_row, img_h)
        if mapping is None:
            mapping = dict(
                mapping_status="missing",
                mapping_source="none",
                detector_metadata_path="",
                image_depth_top_m=np.nan,
                image_depth_bottom_m=np.nan,
                source_row0=np.nan,
                source_row1=np.nan,
                source_col0=np.nan,
                source_col1=np.nan,
                source_crop_coord_system="unknown",
            )
        out = dict(
            DataID=data_id,
            detector_root=str(args.detector_root),
            detector_image_path=str(img) if img else "",
            image_height_px=int(img_h) if np.isfinite(img_h) else np.nan,
            image_width_px=int(img_w) if np.isfinite(img_w) else np.nan,
            TopDepth=float(meta_row["TopDepth"]),
            BottomDepth=float(meta_row["BottomDepth"]),
            roi_row0_original=float(meta_row["roi_row0_original"]),
            roi_row1_original=float(meta_row["roi_row1_original"]),
            roi_col0_original=float(meta_row["roi_col0_original"]),
            roi_col1_original=float(meta_row["roi_col1_original"]),
            roi_height_px=float(meta_row["roi_row1_original"] - meta_row["roi_row0_original"]) if np.isfinite(meta_row["roi_row1_original"]) and np.isfinite(meta_row["roi_row0_original"]) else np.nan,
            roi_width_px=float(meta_row["roi_col1_original"] - meta_row["roi_col0_original"]) if np.isfinite(meta_row["roi_col1_original"]) and np.isfinite(meta_row["roi_col0_original"]) else np.nan,
        )
        out["image_matches_roi_height"] = bool(np.isfinite(img_h) and np.isfinite(out["roi_height_px"]) and abs(float(img_h) - out["roi_height_px"]) <= max(2, 0.01 * out["roi_height_px"]))
        out["image_matches_roi_width"] = bool(np.isfinite(img_w) and np.isfinite(out["roi_width_px"]) and abs(float(img_w) - out["roi_width_px"]) <= max(2, 0.01 * out["roi_width_px"]))
        out.update(mapping)
        d0 = out.get("image_depth_top_m", np.nan); d1 = out.get("image_depth_bottom_m", np.nan)
        if np.isfinite(d0) and np.isfinite(d1) and np.isfinite(img_h) and img_h > 1:
            out["depth_m_per_pixel"] = (float(d1) - float(d0)) / float(img_h)
        else:
            out["depth_m_per_pixel"] = np.nan
        out_rows.append(out)

    out_df = pd.DataFrame(out_rows)
    args.out_csv.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(args.out_csv, index=False)
    counts = out_df["mapping_source"].value_counts(dropna=False).to_dict() if len(out_df) else {}
    missing = int((out_df["mapping_status"].astype(str) == "missing").sum()) if len(out_df) else 0
    unsafe = int(out_df["mapping_status"].astype(str).str.startswith("warning").sum()) if len(out_df) else 0
    lines = [
        "Detector image depth map RC3 strict / lab core-AOI aware",
        "============================",
        f"detector_root: {args.detector_root}",
        f"metadata:      {args.metadata}",
        f"scan_list:     {args.scan_list}",
        f"layers_csv:    {args.layers_csv}",
        f"v10_root:      {args.v10_root}",
        f"out_csv:       {args.out_csv}",
        "",
        f"rows:          {len(out_df)}",
        f"metadata rows missing PxDimensions: {meta.attrs.get('metadata_rows_missing_pxdimensions')}",
        f"missing:       {missing}",
        f"warning/unsafe:{unsafe}",
        "mapping_source counts:",
        json.dumps(counts, indent=2),
        "",
        "Rows with mapping_status=missing or warning_* must be inspected before trusting review crops.",
    ]
    args.out_summary.write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
