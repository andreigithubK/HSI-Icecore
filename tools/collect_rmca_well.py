#!/usr/bin/env python3
"""Compact measured full-well review archive, excluding raw cubes and full object tables."""
import argparse,base64,html,io,json,shutil,tarfile
from pathlib import Path
from PIL import Image

def read(p):return json.loads(p.read_text())
def thumbnail(p,size):
    with Image.open(p) as im:
        im.thumbnail(size);b=io.BytesIO();im.convert('RGB').save(b,format='JPEG',quality=82);return b.getvalue()
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();root=a.root.resolve();out=a.output.resolve()
    if out.exists() or root in out.parents or out in root.parents:p.error('Choose a fresh sibling output directory')
    out.mkdir(parents=True);plan=read(root/'plan.json');lookup={x['DataID']:x for x in plan};e=html.escape
    for f in ('processing_manifest.csv','plan_inputs.json','summary.json','run_results.csv','run_results.json'):
        if (root/f).is_file():shutil.copy2(root/f,out/f)
    for f in (root/'calibration').glob('*/anchor_trials.json'):
        dest=out/'calibration'/f.parent.name;dest.mkdir(parents=True,exist_ok=True);shutil.copy2(f,dest/f.name)
    body=['<!doctype html><meta charset="utf-8"><title>RC4 measured full-well review</title><style>body{font:15px system-ui;max-width:1200px;margin:auto;padding:20px}details{border-bottom:1px solid #ccc;padding:10px}img{max-width:95%;vertical-align:top}input{padding:8px;width:300px}.images{display:flex;gap:10px;align-items:start;flex-wrap:wrap}</style><h1>RC4 measured full-well provisional review</h1><p>Only completed acquisitions are shown with actual measured HDR and profile plots. Review required; cross-regime optical comparability is not established.</p><input id="q" placeholder="Filter DataID, section or regime">']
    n=0
    for done in sorted((root/'runs').glob('*/complete.json'),key=lambda f:float(lookup[f.parent.name]['d0'])):
        did=done.parent.name;j=lookup[did];run=done.parent/read(done)['attempt'];s=run/'scans'/did;d=out/'sections'/did;d.mkdir(parents=True)
        for f in ('status.json','inputs.json','noise_diagnostics.json','source_provenance.json'):
            shutil.copy2(run/f,d/f)
        for f in ('bubble_physics_profiles_rc3.csv','optical_profiles_5mm.csv','section_spectrum.csv','strict_depth_map_rc3.csv','tilted_layer_candidates_topbottom.csv','radiometric_status.json','area_census.json','layer_config.json'):
            if (s/f).is_file():shutil.copy2(s/f,d/f)
        for f in s.glob('*area*.json'):shutil.copy2(f,d/f.name)
        (d/'native_tail.log').write_text('\n'.join((run/'native.log').read_text(errors='replace').splitlines()[-80:])+'\n')
        imgs=[]
        for src,size,name in [(s/'HDR.png',(250,1200),'HDR'),(run/'measured_profiles.png',(850,650),'profiles'),(run/'measured_spectrum.png',(850,400),'spectrum')]:
            if src.is_file():
                b=thumbnail(src,size);imgs.append('<img alt="'+name+'" src="data:image/jpeg;base64,'+base64.b64encode(b).decode()+'">')
        status=read(run/'status.json');title=f'{did} | {j["Tube_Section"]} | {j["regime"]} | {j["d0"]:.3f}–{j["d1"]:.3f} m | {status.get("noise_decision", "")}';body.append('<details><summary>'+e(title)+'</summary><p>'+e(str({k:status.get(k) for k in ('bubble_objects','physical_windows','optical_bins','layer_candidates')}))+'</p><p>Strict bands: '+e(str(j['strict_bands']))+'; same original detector/layer grid: '+e(str((j['same_normal_detector_grid'],j['same_normal_layer_grid'])))+'</p><div class="images">'+''.join(imgs)+'</div></details>');n+=1
    body.append('<script>q.oninput=()=>{for(const d of document.querySelectorAll("details"))d.hidden=!d.querySelector("summary").textContent.toLowerCase().includes(q.value.toLowerCase())}</script>')
    (out/'measured_fullwell_review.html').write_text('\n'.join(body));archive=out.with_name(out.name+'.tar.gz')
    with tarfile.open(archive,'w:gz') as t:t.add(out,arcname=out.name)
    print(f'[REVIEW] {n} measured sections; {archive} ({archive.stat().st_size/1024**2:.1f} MiB)')
if __name__=='__main__':main()
