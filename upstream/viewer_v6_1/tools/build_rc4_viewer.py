#!/usr/bin/env python3
"""Build the ALHIC-2501 RC4 viewer from the review tables and archived HDRs."""
import argparse
import base64
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import hashlib
from html import escape
import io
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import quote

from PIL import Image


BUBBLE_FIELDS = (
    "rc4_center_support_fraction", "rc4_density_bubbles_cm2", "rc4_projected_bubble_fraction",
    "rc4_valid_bubble_count", "rc4_usable_projected_area_cm2",
    "rc4_display_bubble_eq_diameter_mm_median", "rc4_display_bubble_area_mm2_median",
    "rc4_display_bubble_elongation_median", "O_orientation_angle_deg_from_vertical",
    "rc4_display_O_orientation_strength", "rc4_volume_proxy_mm3_per_cm2",
)
OPTICAL_FIELDS = (
    "relative_optical_index_550_700", "bubble_background_visible_ratio",
    "background_visible", "bubble_visible", "background_nir", "bubble_nir",
    "background_red", "bubble_red", "background_nir_visible_ratio",
)
TRACE_FIELDS = ("x0_px", "x1_px", "y0_px", "y1_px")
IMAGE_KINDS = ("HDR.png", "HDR_flags.png")
# These audited depth holds apply to the frozen ALHIC-2501 v13 geometry.
FROZEN_DEPTH_HOLDS = {"HSIUM-1548", "HSIUM-1883", "HSIUM-1931"}


def rows(path, required):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        missing = set(required) - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path.name}: missing fields {', '.join(sorted(missing))}")
        yield from reader


def numeric(value):
    if value is None or not str(value).strip():
        return None
    value = float(value)
    return value if math.isfinite(value) else None


def required(row, field):
    value = numeric(row[field])
    if value is None:
        raise ValueError(f"Missing finite {field} in scan {row.get('DataID', row.get('RC4_scan_id'))}")
    return value


def confirmed(row, name):
    return row[name].strip().lower() in {"true", "1"}


def section_number(section):
    if not section.replace("-", "").upper().startswith("ALHIC2501"):
        raise ValueError(f"Unexpected core in section {section!r}; this viewer is for ALHIC-2501")
    try:
        return int(section.rsplit("-", 1)[1])
    except (IndexError, ValueError):
        raise ValueError(f"Invalid section identifier: {section!r}") from None


def scan_inventory(review, bubble_path, excluded):
    status = {}
    for row in rows(review/"fullwell_status.csv", ("DataID","section","TopLight","BottomLight")):
        did = row["DataID"]
        if did in status:
            raise ValueError(f"Duplicate acquisition in fullwell_status.csv: {did}")
        status[did] = row

    profiles = defaultdict(list)
    names, held = {}, set()
    fields = ("RC4_scan_id","RC4_section_id","RC4_illumination_group","depth_center_m",
              "rc4_density_status",*BUBBLE_FIELDS[:5])
    kinds = {"PASS":0,"LOW_SUPPORT":2,"MISSING":2,"EDGE_EXCLUDED":3}
    for row in rows(bubble_path, fields):
        did, label, lamps = (row["RC4_"+field] for field in ("scan_id","section_id","illumination_group"))
        if did not in status:
            raise ValueError(f"{bubble_path.name}: {did} has no RC4 acquisition metadata")
        info = status[did]
        if section_number(label) != section_number(info["section"]):
            raise ValueError(f"Section mismatch for {did}")
        top, bottom = required(info,"TopLight"), required(info,"BottomLight")
        if section_number(label) in excluded or top <= 0 or bottom <= 0:
            continue
        if lamps != f"{top:g}/{bottom:g}":
            raise ValueError(f"Illumination mismatch for {did}")
        identity = [did,label,lamps]
        if names.setdefault(did,identity) != identity:
            raise ValueError(f"Conflicting bubble profile identifiers for {did}")
        depth = required(row,"depth_center_m")
        kind = kinds.get(row["rc4_density_status"])
        if kind is None:
            raise ValueError(f"Unexpected density status for {did}: {row['rc4_density_status']}")
        if row.get("RC4_detector_source") == "BLUE_NIR_ROUTED_PROVISIONAL" and kind == 0:
            kind = 1
        if row.get("RC4_geometry_QC") == "HOLD_DEPTH_SCALE" or did in FROZEN_DEPTH_HOLDS:
            held.add(did)
        numbers = [numeric(row.get(field)) for field in BUBBLE_FIELDS]
        profiles[did].append([depth,kind,*(numbers if kind in (0,1) else [numbers[0]]+[None]*10)])
    for did, profile in profiles.items():
        profile.sort(key=lambda r:r[0])
        if any(a[0] == b[0] for a,b in zip(profile,profile[1:])):
            raise ValueError(f"Duplicate bubble profile depths for {did}")
        if did in held:
            profiles[did] = [[r[0],4]+[None]*11 for r in profile]
    if not profiles:
        raise ValueError("No top+bottom bubble profiles in the requested scope")
    ordered = sorted(profiles,key=lambda k:profiles[k][0][0])
    return [names[k]+[profiles[k]] for k in ordered], names, held


def select_bubble_table(review, explicit):
    if explicit is not None:
        return explicit
    baseline = review/"fullwell_bubble_primary.csv"
    for candidate in (review/"fullwell_bubble_primary_v15.csv",
                      review.parent/"fullwell_bubble_primary_v15.csv"):
        if candidate.is_file():
            return candidate
    digest = hashlib.sha256(baseline.read_bytes()).hexdigest()
    matches = []
    for run in sorted(review.parent.parent.glob("ALHIC2501_RC4_v15*")):
        for candidate in sorted(run.rglob("fullwell_bubble_primary_v15.csv")):
            manifest = candidate.with_name("frozen_v13_products.csv")
            if candidate.is_file() and manifest.is_file() and any(
                row["product"] == baseline.name and row["sha256"] == digest
                for row in rows(manifest, ("product","sha256"))
            ):
                resolved = candidate.resolve()
                if resolved not in matches:
                    matches.append(resolved)
    if len(matches) > 1:
        raise ValueError("Multiple matching v15 bubble tables; select one with --bubble-profiles")
    return matches[0] if matches else baseline


def add_baseline_diameters(review, profiles):
    """The compact v13 aggregate omits shape columns present in the scan products."""
    baseline = {section[0]:section[3] for section in profiles
                if any(row[1] == 0 and row[7] is None for row in section[3])}
    if not baseline:
        return 0
    count = 0
    for info in rows(review/"fullwell_status.csv", ("DataID","source_root")):
        did = info["DataID"]
        if did not in baseline:
            continue
        rel = Path("scans")/did/"bubble_physics_profiles_rc3.csv"
        paths = [review.parent/rel]
        if info["source_root"]:
            paths.insert(0,Path(info["source_root"])/rel)
        path = next((path for path in paths if path.is_file()), None)
        if path is None:
            continue
        with path.open(newline="", encoding="utf-8-sig") as stream:
            reader = csv.DictReader(stream)
            fields = set(reader.fieldnames or ())
            diameter = next((name for name in (BUBBLE_FIELDS[5],"bubble_eq_diameter_mm_median") if name in fields),None)
            if diameter is None or not {"depth_center_m","rc4_density_status"} <= fields:
                continue
            source = sorted(reader,key=lambda r:required(r,"depth_center_m"))
        profile = baseline[did]
        if len(source) != len(profile) or any(
            abs(required(r,"depth_center_m")-p[0]) > 1e-8 for r,p in zip(source,profile)
        ):
            print(f"[RC4 viewer] Skipping diameter source with different depth grid: {did}",flush=True)
            continue
        for measured, row in zip(source,profile):
            if row[1] == 0 and row[7] is None and measured["rc4_density_status"] == "PASS":
                value = numeric(measured[diameter])
                if value is not None and value > 0:
                    row[7] = value
                    count += 1
    return count


def optical_profiles(review, names, held):
    path = review/"fullwell_optical_profiles_final.csv"
    out = {did:[] for did in names}
    fields = ("RC4_scan_id","depth_center_m","rc4_optical_edge_safe",*OPTICAL_FIELDS)
    for row in rows(path,fields):
        did = row["RC4_scan_id"]
        if did not in out:
            continue
        vals = [numeric(row[field]) for field in OPTICAL_FIELDS]
        kind = (4 if did in held else 6 if not confirmed(row,"rc4_optical_edge_safe") else
                8 if all(v is None for v in vals) else 7 if names[did][2] == "100/100" else 5)
        out[did].append([required(row,"depth_center_m"),kind,*(vals if kind in (5,7) else [None]*len(vals))])
    for records in out.values():
        records.sort(key=lambda r:r[0])
    return out


def geometry_and_layers(review, names, held):
    geometry = {}
    fields = ("DataID","mapping_status","image_matches_roi_height","image_matches_roi_width",
              "image_depth_top_m","image_depth_bottom_m","image_width_px","image_height_px")
    for row in rows(review/"fullwell_strict_depth_map_rc3.csv",fields):
        did = row["DataID"]
        if did not in names or did in held or row["mapping_status"] != "ok":
            continue
        if not all(confirmed(row,k) for k in fields[2:4]):
            continue
        top,bottom,w,h = (required(row,k) for k in fields[4:])
        if did in geometry or not (0 <= top < bottom and w >= 1 and h >= 1 and w.is_integer() and h.is_integer()):
            raise ValueError(f"Invalid or duplicate audited image geometry for {did}")
        geometry[did] = [names[did][1],top,bottom,int(w),int(h)]
    if not geometry:
        raise ValueError("No validated depth maps in the requested scope")

    layers = defaultdict(list)
    fields = ("DataID","depth_center_m","angle_image_deg","polarity","candidate_id",
              "review_status","detection_route",*TRACE_FIELDS,"score")
    for row in rows(review/"fullwell_tilted_layer_candidates_topbottom.csv",fields):
        did = row["DataID"]
        if did not in geometry:
            continue
        _,top,bottom,w,_ = geometry[did]
        z,angle = required(row,"depth_center_m"),required(row,"angle_image_deg")
        x0,x1,y0,y1 = (required(row,k) for k in TRACE_FIELDS)
        if not (top <= z <= bottom and 0 <= x0 < x1 <= w):
            raise ValueError(f"Out-of-bounds layer candidate {row['candidate_id']} for {did}")
        if row["polarity"] not in {"dark_band","bright_seam_or_band"}:
            raise ValueError(f"Unknown layer polarity for {did}: {row['polarity']}")
        layers[did].append([z,angle,row["polarity"]=="dark_band",row["candidate_id"],
                           row["review_status"],row["detection_route"],x0,x1,y0,y1,
                           required(row,"score")])
    for records in layers.values():
        records.sort(key=lambda r:r[0])
    return geometry,layers


def find_hdr(did, candidates, shape, roots):
    for kind,size,digest,recorded in sorted(candidates,key=lambda r:r[0] != "HDR.png"):
        rel = [p for root in roots for p in (root/"scans"/did/kind,root/did/kind,
                                            root/f"{did}_{kind}",root/f"{did}.png")]
        for path in dict.fromkeys([*rel,recorded]):
            if not path.is_file() or path.stat().st_size != size:
                continue
            data = path.read_bytes()
            if hashlib.sha256(data).hexdigest() != digest:
                continue
            with Image.open(io.BytesIO(data)) as im:
                if im.size != shape:
                    continue
                rgb = im.convert("RGB")
            rgb.thumbnail((430,3600),Image.Resampling.LANCZOS)
            with io.BytesIO() as stream:
                rgb.save(stream,"JPEG",quality=88,optimize=True)
                image = stream.getvalue()
            suffix = " · baked-in saturation flags" if kind == "HDR_flags.png" else ""
            return did,image,"Measured HDR · archive verified"+suffix
    return did,None,None


BACKGROUND_SUFFIX = "_background_holes_removed_inpainted_telea.png"


def find_background(did, shape, roots):
    """Resolve the native RC3 Telea preview only from a matching completion manifest."""
    for root in roots:
        root = root.resolve()
        manifest = root / "scans" / did / "complete.json"
        if not manifest.is_file():
            continue
        try:
            record = json.loads(manifest.read_text())
            if record["status"]["DataID"] != did:
                continue
            files = record["files"]
            matches = [(Path(name), digest) for name, digest in files.items()
                       if Path(name).parent.name == "shape"
                       and Path(name).parent.parent.name == did
                       and Path(name).name.endswith(BACKGROUND_SUFFIX)]
            if len(matches) != 1:
                continue
            rel, digest = matches[0]
            path = (root / rel).resolve()
            if rel.is_absolute() or not path.is_relative_to(root):
                continue
            data = path.read_bytes()
            if hashlib.sha256(data).hexdigest() != digest:
                continue
            with Image.open(io.BytesIO(data)) as im:
                if im.size != shape:
                    continue
                gray = im.convert("L")
            gray.thumbnail((430,3600),Image.Resampling.LANCZOS)
            with io.BytesIO() as stream:
                gray.save(stream,"PNG",optimize=True)
                return did,stream.getvalue(),"Background · Telea bubble removal · archive verified"
        except (OSError, ValueError, KeyError, TypeError, AttributeError):
            continue
    return did,None,None


def hdr_manifest(review, geometry):
    assets, candidates = {}, defaultdict(list)
    for row in rows(review/"partition_manifest.csv",("DataID","product","path","bytes","sha256")):
        did, kind = row["DataID"],row["product"]
        if did not in geometry or kind not in IMAGE_KINDS:
            continue
        digest, size, path = row["sha256"],int(row["bytes"]),Path(row["path"])
        if len(digest) != 64 or any(c not in "0123456789abcdef" for c in digest) or size <= 0:
            raise ValueError(f"Invalid HDR manifest entry for {did}")
        entry = [did,kind,size]
        previous = assets.setdefault(digest,entry)
        if previous[0] != did:
            raise ValueError(f"Ambiguous HDR checksum for {did}")
        if kind == "HDR.png":
            assets[digest] = entry
        candidates[did].append((kind,size,digest,path))
    return assets,candidates


def data_uri(data, mime):
    return f"data:{mime};base64," + base64.b64encode(data).decode("ascii")


def safe_json(value):
    return json.dumps(value,separators=(",",":"),allow_nan=False).replace("<","\\u003c")


def acquisition_overview(review, names, held, excluded):
    states = {
        "available": ("#27785d", "Profile available"),
        "held": ("#b86927", "Held or excluded"),
        "blocked": ("#864d84", "Geometry blocked"),
        "missing": ("#b7c2be", "No selected acquisition"),
    }
    inventory = {}
    sources = (("fullwell_status.csv", "available"), ("geometry_blocked.csv", "blocked"))
    for filename, default in sources:
        path = review / filename
        if not path.is_file():
            continue
        section_field = "Tube_Section" if default == "blocked" else "section"
        for row in rows(path, (section_field, "DataID")):
            section = section_number(row[section_field])
            did = row["DataID"]
            if section in excluded:
                state = "held"
            elif default == "blocked":
                state = default
            elif did not in names or did in held or row.get("science_state") == "HOLD":
                state = "held"
            else:
                state = "available"
            inventory.setdefault(section, (state, did, numeric(row.get("FrameRate")), numeric(row.get("Exposure"))))

    end = max(inventory)
    left, right = 86, 1040
    cell = (right - left) / end
    x = lambda s: left + (s - 0.5) * cell
    svg = ['<svg class="acquisition-overview" viewBox="0 0 1050 246" role="img" aria-labelledby="overview-svg-title">',
           '<title id="overview-svg-title">Section availability, frame rate and exposure by core section number</title>']
    legend = ['<ul class="legend" aria-label="Section availability legend">']
    for color, label in states.values():
        legend.append(f'<li style="--dot:{color}">{label}</li>')
    legend.append("</ul>")
    svg.append('<text x="0" y="24">Availability</text>')
    for section in range(1, end + 1):
        state, did, fps, exposure = inventory.get(section, ("missing", "", None, None))
        color, label = states[state]
        title = " · ".join(part for part in (f"Section {section}", did, label,
                         f"{fps:g} fps" if fps is not None else "",
                         f"Exposure setting {exposure:g}" if exposure is not None else "") if part)
        svg.append(f'<rect x="{x(section)-cell/2:.3f}" y="9" width="{cell:.3f}" height="21" fill="{color}"><title>{escape(title)}</title></rect>')

    for index, top, bottom, label in ((2, 52, 106, "Frame rate (fps)"), (3, 134, 188, "Exposure setting")):
        values = sorted({record[index] for record in inventory.values() if record[index] is not None})
        svg.append(f'<text x="0" y="{top-7}">{label}</text>')
        if not values:
            svg.append(f'<text x="{left}" y="{top+20}">No recorded values</text>')
            continue
        low, high = values[0], values[-1]
        scale = high - low or 1
        def y(value):
            return bottom - (bottom - top) * ((value-low)/scale if high != low else 0.5)
        ticks = values if len(values) <= 3 else [low, values[len(values)//2], high]
        for tick in ticks:
            svg.append(f'<path d="M{left} {y(tick):.2f}H{right}" stroke="#d7e3df"/>'
                       f'<text x="{left-7}" y="{y(tick)+4:.2f}" text-anchor="end">{tick:.4g}</text>')
        for section, record in sorted(inventory.items()):
            value = record[index]
            if value is None:
                continue
            color = states[record[0]][0]
            title = escape(f"Section {section} · {record[1]} · {label} {value:g}")
            svg.append(f'<circle cx="{x(section):.3f}" cy="{y(value):.3f}" r="1.6" fill="{color}"><title>{title}</title></circle>')
    step = 50 if end > 100 else 10
    for section in sorted({1, *range(step, end, step), end}):
        if section != end and end - section < 0.44 * step:
            continue
        svg.append(f'<path d="M{x(section):.3f} 198v5" stroke="#83978e"/>'
                   f'<text x="{x(section):.3f}" y="219" text-anchor="middle">{section}</text>')
    svg.append(f'<text x="{(left+right)/2:g}" y="241" text-anchor="middle">Core section number</text></svg>')
    return "".join(legend + svg)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--review-dir",type=Path,required=True,help="RC4 v13 review directory")
    ap.add_argument("--bubble-profiles",type=Path,help="Optional RC4 v15 primary bubble CSV")
    ap.add_argument("--hdr-root",type=Path,action="append",default=[],help="Additional HDR search root; repeat as needed")
    ap.add_argument("--background-root",type=Path,action="append",default=[],help="Full icecore run root containing scans/*/complete.json and native shape products; repeat for frozen runs")
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--mode",choices=("embedded","directory"),default="embedded")
    ap.add_argument("--exclude-section",type=int,action="append",default=[22],help="Exclude an additional section; section 22 is held by default")
    ap.add_argument("--workers",type=int,default=12)
    args = ap.parse_args()
    if args.workers < 1:
        ap.error("--workers must be positive")
    out = args.out.resolve()
    image_dir = out.with_name(out.stem+"_HDR")
    if out.exists() or (args.mode=="directory" and image_dir.exists()):
        ap.error("Output already exists; choose a new name")
    review = args.review_dir
    bubble_path = select_bubble_table(review,args.bubble_profiles)
    profiles,names,held = scan_inventory(review,bubble_path,set(args.exclude_section))
    recovered = add_baseline_diameters(review,profiles) if bubble_path.name == "fullwell_bubble_primary.csv" else 0
    diameters = sum(row[7] is not None for section in profiles for row in section[3])
    print(f"[RC4 viewer] Bubble source {bubble_path}; diameter values {diameters:,} ({recovered:,} from per-scan v13 profiles)",flush=True)
    if not diameters:
        print("[RC4 viewer] No measured diameters available; pass --bubble-profiles with the v15 primary CSV.",flush=True)
    optical = optical_profiles(review,names,held)
    geometry,layers = geometry_and_layers(review,names,held)
    assets,candidates = hdr_manifest(review,geometry)
    print(f"[RC4 viewer] {len(profiles)} profiles, {len(geometry)} registered sections. Checking HDR archive.",flush=True)
    root_paths = [root.resolve() for root in args.hdr_root]
    background_roots = list(dict.fromkeys([*args.background_root,*root_paths,review.parent]))
    context = review.parent / "context.json"
    if context.is_file():
        frozen = json.loads(context.read_text()).get("frozen")
        if frozen:
            background_roots.append(Path(frozen))
    out.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(prefix=".rc4-viewer-",dir=out.parent) as temp:
        stage = Path(temp)
        staged_images = stage/image_dir.name
        if args.mode=="directory":
            staged_images.mkdir()
        images, missing = {}, []
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            futures = {pool.submit(find_hdr,did,candidates[did],tuple(g[3:]),root_paths):did
                       for did,g in geometry.items()}
            for i, future in enumerate(as_completed(futures),1):
                did,image,label = future.result()
                if image is None:
                    missing.append(did)
                elif args.mode=="directory":
                    file = did+".jpg"
                    (staged_images/file).write_bytes(image)
                    images[did] = ["./"+quote(image_dir.name)+"/"+file,label]
                else:
                    images[did] = [data_uri(image,"image/jpeg"),label]
                if i % 10 == 0 or i == len(futures):
                    print(f"[RC4 viewer] HDR checked {i}/{len(futures)} · verified {len(images)}",flush=True)
        backgrounds, missing_background = {}, []
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            futures = {pool.submit(find_background,did,tuple(g[3:]),background_roots):did
                       for did,g in geometry.items()}
            for i, future in enumerate(as_completed(futures),1):
                did,image,label = future.result()
                if image is None:
                    missing_background.append(did)
                elif args.mode=="directory":
                    file = did+"_background.png"
                    (staged_images/file).write_bytes(image)
                    backgrounds[did] = ["./"+quote(image_dir.name)+"/"+file,label]
                else:
                    backgrounds[did] = [data_uri(image,"image/png"),label]
                if i % 10 == 0 or i == len(futures):
                    print(f"[RC4 viewer] Background checked {i}/{len(futures)} · verified {len(backgrounds)}",flush=True)
        bundle = dict(backgrounds=dict(sorted(backgrounds.items())),geometry=geometry,layers=layers,images=dict(sorted(images.items())),shallow={},assets=assets)
        overview = review/"fullwell_profiles.png"
        fallback = ('<img alt="RC4 measured full icecore profiles" src="'+data_uri(overview.read_bytes(),"image/png")+'">'
                    if overview.is_file() else "")
        summary = (f"{len(profiles)} acquisitions · {sum(map(len,layers.values())):,} layer candidates · "
                   f"{len(images)}/{len(geometry)} registered HDR images; {len(backgrounds)}/{len(geometry)} registered Telea backgrounds. Bubble source {bubble_path.name}. "
                   f"{diameters:,} diameter measurements. Held depth scales {len(held)}. Excluded sections {', '.join(map(str,sorted(set(args.exclude_section))))}.")
        replacements = {"linked-data":safe_json(bundle),"profile-data":safe_json(profiles),
                        "optical-data":safe_json(optical),"crop-data":"{}",
                        "overview":fallback,"build-summary":escape(summary),
                        "acquisition-overview":acquisition_overview(review,names,held,set(args.exclude_section))}
        template = Path(__file__).with_name("rc4_viewer_template.html").read_text(encoding="utf-8")
        for key,value in replacements.items():
            marker = "@@"+key+"@@"
            if template.count(marker)!=1:
                raise ValueError(f"Missing or duplicate viewer template marker: {marker}")
            template = template.replace(marker,value,1)
        temporary_viewer = stage/out.name
        temporary_viewer.write_text(template,encoding="utf-8")
        if args.mode=="directory":
            staged_images.rename(image_dir)
        temporary_viewer.rename(out)
    print(f"[RC4 viewer] {out}",flush=True)
    if missing_background:
        print(f"[RC4 viewer] Background unavailable or failed archive verification ({len(missing_background)}): "+", ".join(sorted(missing_background)),flush=True)
    if missing:
        print(f"[RC4 viewer] HDR unavailable or failed archive verification ({len(missing)}): "+", ".join(sorted(missing)),flush=True)


if __name__=="__main__":
    main()
