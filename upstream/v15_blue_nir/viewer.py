"""Self-contained measured recovery viewer with depth navigation and CSV export."""
import base64
from html import escape
from io import BytesIO
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

COLORS = {"A": "#39845d", "JOINT": "#7355a7", "BLUE": "#1f6ec5", "NIR": "#ad5a15"}
SOURCES = {"A_V13": "#39845d", "BLUE_NIR_ROUTED_PROVISIONAL": "#7355a7",
           "MISSING": "#d28755", "EDGE_EXCLUDED": "#bcbcbc"}
COLUMNS = ["depth_center_m", "rc4_density_bubbles_cm2", "rc4_projected_bubble_fraction",
           "rc4_volume_proxy_mm3_per_cm2", "rc4_center_support_fraction", "RC4_detector_source",
           "shape_support_fraction", "rc4_display_bubble_eq_diameter_mm_median",
           "rc4_display_bubble_elongation_median", "O_orientation_angle_deg_from_vertical",
           "RC4_geometry_QC", "RC4_original_density_status", "rc4_valid_bubble_count",
           "rc4_usable_projected_area_cm2", "shape_supported_objects"] + [
               f"{prefix}_{mode}" for prefix in ("support_pixels", "objects") for mode in COLORS
           ]


def measured_crop(native, routes, bubbles, d0, d1, output):
    rgb = np.asarray(Image.open(native).convert("RGB"))
    gain = np.logical_or.reduce([mask for name, mask in routes.items() if name != "A"])
    if rgb.shape[:2] != gain.shape:
        raise ValueError("Native image and routed mask have different shapes")
    h, w = gain.shape
    length = min(h, 220)
    counts = gain.sum(axis=1)
    start = int(np.argmax(np.convolve(counts, np.ones(length), mode="valid")))
    stop = start + length
    pitch_y = (d1-d0)/h
    extent = (0, w * .1, (d0+stop*pitch_y)*1000, (d0+start*pitch_y)*1000)
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.5), sharey=True, layout="constrained")
    for ax, title in zip(axes, ["Measured HDR", "Detector support by route", "Routed bubble pixel mask"]):
        ax.imshow(rgb[start:stop], extent=extent, aspect="equal")
        ax.set(title=title, xlabel="Across core (mm)")
    axes[0].set_ylabel("Depth (mm)")
    overlay = np.zeros((length, w, 4))
    from matplotlib.colors import to_rgb
    for mode, mask in routes.items():
        overlay[mask[start:stop]] = (*to_rgb(COLORS[mode]), .53)
    axes[1].imshow(overlay, extent=extent, aspect="equal")
    overlay.fill(0)
    overlay[bubbles[start:stop]] = (.1, 1, .95, .65)
    axes[2].imshow(overlay, extent=extent, aspect="equal")
    fig.savefig(output, dpi=126)
    plt.close(fig)


def uri(path):
    return "data:image/png;base64," + base64.b64encode(Path(path).read_bytes()).decode()


def overview(data, statuses):
    fig, plots = plt.subplots(3, 1, figsize=(12, 4.7), sharex=True, layout="constrained")
    spectra = data.loc[data.RC4_geometry_QC.ne("HOLD_DEPTH_SCALE")]
    for ax, column, title in zip(plots, (COLUMNS[4], COLUMNS[1], COLUMNS[2]),
                                 ("Center support", "Bubbles/cm²", "Projected fraction")):
        for key, color in SOURCES.items():
            subset = spectra[spectra.RC4_detector_source.eq(key)]
            ax.scatter(subset.depth_center_m, subset[column], s=3, color=color, alpha=.75)
        ax.set_ylabel(title)
        ax.grid(alpha=.17)
    plots[-1].set(xlabel="Depth (m)", xlim=(min(0, statuses.top_m.min()), statuses.bottom_m.max()))
    buf = BytesIO()
    fig.savefig(buf, dpi=140, format="png")
    plt.close(fig)
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode()


def write_viewer(path, data, statuses, crops, results, *, pilot=False):
    ordered = statuses.sort_values("top_m")
    sections = data.groupby("RC4_scan_id", sort=False)
    entries = []
    for row in ordered.itertuples(index=False):
        if row.DataID not in sections.groups:
            continue
        section = sections.get_group(row.DataID).sort_values("depth_center_m")
        entries.append(dict(id=row.DataID, section=row.section, crop=uri(crops[row.DataID]) if row.DataID in crops else "",
                            grid=json.loads(section.reindex(columns=COLUMNS).to_json(orient="values", double_precision=13))))
    payload = json.dumps(entries, separators=(",", ":"), ensure_ascii=False).replace("</", "<\\/")
    counts = data.RC4_detector_source.value_counts().rename_axis("Window source").reset_index(name="Windows")
    legends = " ".join(f'<span style="color:{v}">● {escape(k)}</span>' for k, v in SOURCES.items())
    routes = " ".join(f'<span style="color:{v}">● {escape(k)}</span>' for k, v in COLORS.items())
    title = "ALHIC-2501 RC4 v15 measured pilot replay" if pilot else "ALHIC-2501 RC4 v15 measured full-well recovery"
    intent = ("The well overview shows measured v13 profiles with the routed result overlaid only on the archived pilot acquisitions. "
              "Blank intervals remain in the profile. The native full-well recovery has yet to run."
              if pilot else "The well overview shows measured v13 profiles with provisional recovery in original low-support windows.")
    html = f'''<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>{title}</title>
<style>
body{{font:16px/1.45 system-ui,sans-serif;color:#183443;max-width:1200px;margin:auto;padding:24px}}
h1,h2{{line-height:1.2}} img,canvas{{display:block;width:100%;height:auto;margin:12px 0}}
span{{display:inline-block;margin-right:12px}} table{{border-collapse:collapse;font-size:14px}}
td,th{{text-align:left;padding:5px 10px;border-bottom:1px solid #ddd}} button,select{{padding:8px;font:inherit}}
#sectionPlot{{border:1px solid #d7e0e3}} .scroll{{overflow:auto}} [hidden]{{display:none!important}}
</style></head><body><h1>{title}</h1><p>{intent}</p>
{counts.to_html(index=False,border=0)}<p>{legends}</p>
<img src="{overview(data, statuses)}" alt="Measured full-well support, density and projected bubble fraction">
<h2>Section profiles</h2>
<label>Acquisition <select id="scan"></select></label>
<label>Series <select id="metric"></select></label>
<button type="button" id="csv">Download section CSV</button>
<p id="cursor" aria-live="polite"></p>
<canvas id="sectionPlot" width="1000" height="270" aria-label="Depth profile for the selected acquisition"></canvas>
<p id="cropLabels">{"" if pilot else routes}</p><img id="crop" alt="Measured core crop and native support overlay">
<p>Recovery values are provisional. Bubble density uses deduplicated centers and the area of the routed support. Projected fraction uses the routed binary mask. Shape summaries use objects with a complete local support patch. The volume proxy is blank if any counted object lacks that support. Existing optical and layer outputs are separate.</p>
<h2>Acquisition status</h2><div class="scroll">{results.to_html(index=False,border=0,escape=True)}</div>
<script>
const sections={payload};
const columns={json.dumps(COLUMNS)};
const colors={json.dumps(SOURCES)};
const scan=document.getElementById('scan'), metric=document.getElementById('metric'), crop=document.getElementById('crop');
const canvas=document.getElementById('sectionPlot'), ctx=canvas.getContext('2d');
const cursor=document.getElementById('cursor');
const tracks=[[1,'Bubble density (cm⁻²)'],[2,'Projected bubble fraction'],[3,'Volume proxy (mm³/cm²)'],
[4,'Center support fraction'],[6,'Shape sample fraction'],[7,'Median equivalent diameter (mm)'],
[8,'Median elongation'],[9,'Orientation from vertical (°)']];
for(const [i,s] of sections.entries()) scan.add(new Option(s.id+' · '+s.section,i));
const firstCrop=sections.findIndex(s=>s.crop);
if(firstCrop>=0) scan.selectedIndex=firstCrop;
for(const [i,label] of tracks) metric.add(new Option(label,i));
let bounds=[];
function update(){{
  const s=sections[+scan.value], index=+metric.value;
  crop.hidden=!s.crop; document.getElementById('cropLabels').hidden=!s.crop;
  if(s.crop) crop.src=s.crop; else crop.removeAttribute('src');
  const valid=s.grid.filter(row=>row[index]!==null && row[10]!=='HOLD_DEPTH_SCALE');
  const a=s.grid[0][0], b=s.grid.at(-1)[0], dx=Math.max(b-a,0.005);
  const ys=valid.map(row=>row[index]);
  const low=ys.length?Math.min(0,...ys):0, high=Math.max(low+1e-9,...ys,ys.length?low:1);
  bounds=[a,dx];
  ctx.clearRect(0,0,1000,270);
  ctx.strokeStyle='#c9d4dc'; ctx.strokeRect(75,15,900,210);
  ctx.font='15px system-ui'; ctx.fillStyle='#183443';
  ctx.fillText(a.toFixed(3)+' m',75,252); ctx.fillText(b.toFixed(3)+' m',900,252);
  ctx.fillText(high.toPrecision(3),5,26); ctx.fillText(low.toPrecision(2),5,225);
  if(!valid.length) ctx.fillText('No valid windows for this series',350,125);
  for(const row of valid){{
    const x=75+900*(row[0]-a)/dx, y=225-206*(row[index]-low)/(high-low);
    ctx.fillStyle=colors[row[5]]||'#354156'; ctx.fillRect(x-1.2,y-1.2,2.4,2.4);
  }}
  cursor.textContent=s.grid[0][10]==='HOLD_DEPTH_SCALE'?'Depth scale held for review':s.grid.length+' profile windows';
}}
canvas.addEventListener('pointermove',event=>{{
  const rect=canvas.getBoundingClientRect(), x=(event.clientX-rect.left)*1000/rect.width;
  const depth=bounds[0]+bounds[1]*Math.max(0,Math.min(1,(x-75)/900));
  const rows=sections[+scan.value].grid;
  const row=rows.reduce((a,b)=>Math.abs(a[0]-depth)<Math.abs(b[0]-depth)?a:b);
  const value=row[10]==='HOLD_DEPTH_SCALE'?null:row[+metric.value];
  cursor.textContent=row[0].toFixed(3)+' m · '+(value===null?'unavailable':Number(value).toPrecision(4))+' · '+row[5];
}});
document.getElementById('csv').addEventListener('click',()=>{{
  const s=sections[+scan.value];
  const csv=[columns.join(','),...s.grid.map(row=>row.map(v=>v??'').join(','))].join(String.fromCharCode(10));
  const url=URL.createObjectURL(new Blob([csv],{{type:'text/csv'}}));
  const a=document.createElement('a'); a.href=url; a.download=s.id+'_RC4_v15_profile.csv'; a.click();
  setTimeout(()=>URL.revokeObjectURL(url),1000);
}});
scan.addEventListener('change',update); metric.addEventListener('change',update);
if(sections.length) update();
</script></body></html>'''
    path.write_text(html, encoding="utf-8")
