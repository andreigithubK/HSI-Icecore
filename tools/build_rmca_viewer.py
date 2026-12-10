#!/usr/bin/env python3
"""Aggregate verified Increment 5 sections and build a self-contained measured viewer."""
import argparse,ast,base64,csv,gzip,hashlib,html,io,json,math,re,shutil,subprocess,sys
from tempfile import TemporaryDirectory
from concurrent.futures import ThreadPoolExecutor
from html.parser import HTMLParser
from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image

BUBBLE={
 'rc4_density_bubbles_cm2':('Bubble density','bubbles/cm²','Valid bubble seeds / usable projected area.'),
 'rc4_projected_bubble_fraction':('Projected bubble fraction','fraction','Bubble mask union / usable center support; not porosity.'),
 'rc4_display_bubble_eq_diameter_mm_median':('Equivalent diameter','mm','Median projected circle-equivalent diameter.'),
 'rc4_display_bubble_area_mm2_median':('Bubble area','mm²','Median projected bubble area.'),
 'rc4_display_bubble_elongation_median':('Elongation','ratio','Major / minor projected axes.'),
 'O_orientation_angle_deg_from_vertical':('Orientation from vertical','°','Axial orientation, wraps at ±90°; raw only.'),
 'rc4_display_O_orientation_strength':('Orientation strength','fraction','Weighted agreement of eligible projected axes.'),
 'rc4_volume_proxy_mm3_per_cm2':('Volume proxy','mm³/cm²','Sphere-equivalent volume proxy per projected area; not measured porosity.'),
 'rc4_center_support_fraction':('Center support','fraction','Usable center-search pixels / nominal search area. Valid density requires ≥0.50 plus edge safety.'),
 'rc4_valid_bubble_count':('Valid bubble count','count','Accepted seeds in overlapping 10 mm windows; do not sum to count unique objects.'),
 'rc4_usable_projected_area_cm2':('Usable area','cm²','Projected search support area per window.')}
OPT={
 'background_visible':('Visible background','relative','430–700 nm; calibrated camera response, not absolute transmissivity.'),
 'bubble_visible':('Visible bubbles','relative','430–700 nm; median bubble-pixel response.'),
 'background_red':('Red background','relative','600–750 nm.'),'bubble_red':('Red bubbles','relative','600–750 nm.'),
 'background_nir':('NIR background','relative','850–960 nm.'),'bubble_nir':('NIR bubbles','relative','850–960 nm.'),
 'bubble_background_visible_ratio':('Visible bubble / background','ratio','Positive finite visible responses only.'),
 'background_nir_visible_ratio':('Background NIR / visible','ratio','Positive finite broadband responses only.'),
 'relative_optical_index_550_700':('Paired optical index','fraction','Median of positive matched-band background/bubble ratios R, then R/(1+R), 550–700 nm. Requires retained per-bin spectra.')}
LAYERS=['depth_center_m','angle_image_deg','polarity','candidate_id','review_status','detection_route','x0_px','x1_px','y0_px','y1_px','score']
FILES={'bubble':'bubble_physics_profiles_rc3.csv','optical':'optical_profiles_5mm.csv','spectrum':'section_spectrum.csv','layers':'tilted_layer_candidates_topbottom.csv','geometry':'strict_depth_map_rc3.csv'}
def read(p):return json.loads(p.read_text())
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024**2),b''):h.update(b)
 return h.hexdigest()
def truth(x):return str(x).strip().lower() in ('true','1','1.0','yes')
def clean(x):
 if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
 if isinstance(x,(list,tuple)):return [clean(v) for v in x]
 if isinstance(x,np.generic):return clean(x.item())
 if isinstance(x,float) and not math.isfinite(x):return None
 return x
def dumps(x):return json.dumps(clean(x),allow_nan=False,separators=(',',':')).replace('<','\\u003c')
def check_overlap(intervals):
 ordered=sorted(intervals)
 for a,b in zip(ordered,ordered[1:]):
  if a[1]>b[0]+1e-8:raise ValueError(f'Overlapping selected ROI depths: {a}, {b}')
def ratio(a,b):return (a/b).where((a>0)&(b>0)&np.isfinite(a)&np.isfinite(b))
def optical_derived(o,spectra=None):
 o=o.copy();o['bubble_background_visible_ratio']=ratio(o.bubble_visible,o.background_visible);o['background_nir_visible_ratio']=ratio(o.background_nir,o.background_visible)
 o['relative_optical_index_550_700']=np.nan
 if spectra is not None:
  s=spectra[(spectra.strict_band==1)&spectra.wavelength_nm.between(550,700)].copy();s['ratio']=ratio(s.background_median,s.bubble_pixel_median)
  r=s.groupby('bin_index').ratio.median();o['relative_optical_index_550_700']=o.bin_index.map(r/(1+r))
 return o
def safe_path(root,rel):
 p=(root/rel).resolve()
 if Path(rel).is_absolute() or not p.is_relative_to(root.resolve()):raise ValueError(f'Unsafe path {rel}')
 return p
def verify_completion(parent):
 done=read(parent/'complete.json');run=safe_path(parent,done['attempt']);hashes=done['products']
 for rel,h in hashes.items():
  p=safe_path(run,rel)
  if not p.is_file() or sha(p)!=h:raise ValueError(f'Completion digest mismatch {p}')
 return run,hashes
class Thumbnails(HTMLParser):
 def __init__(self):super().__init__();self.insummary=False;self.did=None;self.images={}
 def handle_starttag(self,tag,attrs):
  a=dict(attrs)
  if tag=='details':self.did=None
  if tag=='summary':self.insummary=True
  if tag=='img' and self.did and a.get('alt')=='HDR':self.images[self.did]=a['src']
 def handle_endtag(self,tag):
  if tag=='summary':self.insummary=False
 def handle_data(self,s):
  if self.insummary and (m:=re.search(r'\bHSIUM-\d+\b',s)):self.did=m.group()
def image_uri(p,shape):
 with Image.open(p) as im:
  if im.size!=shape:raise ValueError(f'Image geometry mismatch: {p}')
  im=im.convert('RGB');im.thumbnail((430,3600),Image.Resampling.LANCZOS);b=io.BytesIO();im.save(b,'JPEG',quality=85,optimize=True)
 return 'data:image/jpeg;base64,'+base64.b64encode(b.getvalue()).decode()
def frame_records(df,fields):return clean(df[fields].astype(object).where(pd.notna(df[fields]),None).values.tolist())
def with_provenance(f,did,regime,noise,section):
 # Add columns together; no fragmentation warning suppression required.
 values=dict(RC4_regime=regime,RC4_noise_decision=noise,RC4_section_id=section,
             RC4_calibration_approval='PROVISIONAL_REVIEW_REQUIRED')
 metadata=pd.DataFrame(values,index=f.index)
 # Preserve existing column positions in the unlikely case of a name collision.
 if set(values)&set(f.columns):
  raise ValueError('Unexpected pre-existing aggregate provenance columns')
 pieces=[f,metadata] if 'DataID' in f else [pd.DataFrame({'DataID':did},index=f.index),f,metadata]
 return pd.concat(pieces,axis=1)

def write_viewer(out,template,payload,scientific,workers):
 # Only the requested HTML is retained. Scientific aggregates remain independent.
 if scientific:
  target=out/'RC4_fullwell.html'
  target.write_text(template.replace('@@DATA@@',dumps(payload)),encoding='utf8')
 else:
  target=out/'ALHIC-2501_RC4_public.html'
  with TemporaryDirectory(prefix='.public-source-',dir=out) as tmp:
   source=Path(tmp)/'RC4_fullwell.html'
   source.write_text(template.replace('@@DATA@@',dumps(payload)),encoding='utf8')
   subprocess.run([sys.executable,str(Path(__file__).with_name('build_public_rmca_viewer.py')),
                   str(source),str(target),'--workers',str(workers)],check=True)
 return target

def load_one(root,job,meta,preview,thumbs):
 did=job['DataID']; hashes={}; bg=None;bgsha=None
 if preview:run=root/'sections'/did;s=run;hdr=thumbs[did]
 else:
  run,hashes=verify_completion(root/'runs'/did);s=run/'scans'/did
  for f in FILES.values():
   if str((s/f).relative_to(run)) not in hashes:raise ValueError(f'Unverified required product {did}/{f}')
  if str((s/'HDR.png').relative_to(run)) not in hashes:raise ValueError('Unverified HDR '+did)
 status=read(run/'status.json');inp=read(run/'inputs.json');noise=read(run/'noise_diagnostics.json')
 if status['status']!='COMPLETE_REVIEW_REQUIRED' or status['scan']!=did or inp['scan']!=did or inp['anchor']!=job['anchor']:raise ValueError('Wrong completion identity/anchor '+did)
 for key,col in [('detector_band_indices','detector_indices'),('layer_band_indices','layer_indices')]:
  if inp[key]!=ast.literal_eval(job[col]):raise ValueError('Changed planned spectral grid '+did)
 frames={k:pd.read_csv(s/v) for k,v in FILES.items()};g=frames['geometry']
 if len(g)!=1:raise ValueError('Invalid depth table '+did)
 g=g.iloc[0];d0,d1=float(g.image_depth_top_m),float(g.image_depth_bottom_m);w,h=int(g.image_width_px),int(g.image_height_px)
 if g.DataID!=did or g.mapping_status!='ok' or not all(truth(g[k]) for k in ('image_matches_roi_height','image_matches_roi_width')) or not np.allclose([d0,d1],[job['d0'],job['d1']],rtol=0,atol=1e-8) or d1<=d0:raise ValueError('Depth/ROI mismatch '+did)
 if not preview:
  hdr=image_uri(s/'HDR.png',(w,h)); candidates=list(run.glob(f'*/{did}/shape/*_background_holes_removed_inpainted_telea.png'))
  if len(candidates)==1:bg=image_uri(candidates[0],(w,h));bgsha=sha(candidates[0])
 p=frames['bubble'];o=frames['optical'];l=frames['layers'];sp=frames['spectrum'];
 for k in ('bubble','optical','layers'):
  f=frames[k]
  if not f.empty and not f.DataID.eq(did).all():raise ValueError('Profile identity mismatch '+did)
 for f in (p,o):
  if f.depth_center_m.duplicated().any() or not f.depth_center_m.is_monotonic_increasing:raise ValueError('Nonmonotonic profile '+did)
 if not o.depth_center_m.between(d0-1e-8,d1+1e-8).all():raise ValueError('Optical depth outside ROI '+did)
 if len(l) and not (l.depth_center_m.between(d0-1e-8,d1+1e-8)&(l.x0_px>=0)&(l.x1_px<=w+1e-8)&(l.x0_px<l.x1_px)).all():raise ValueError('Layer coordinates outside ROI '+did)
 if not sp.set_index('band').loc[inp['detector_band_indices']+inp['layer_band_indices'],'strict_band'].eq(1).all():raise ValueError('Missing required strict bands '+did)
 if len(p)!=status['physical_windows'] or len(o)!=status['optical_bins'] or len(l)!=status['layer_candidates']:raise ValueError('Status count mismatch '+did)
 if int(sp.strict_band.sum())!=int(job['strict_bands']):raise ValueError('Strict coverage differs from plan '+did)
 bad=p.rc4_density_status.ne('PASS');pview=p.copy();pview.loc[bad,[k for k in BUBBLE if k!='rc4_center_support_fraction']]=np.nan
 spectra=None
 if not preview:
  sf=s/'spectra_5mm.csv.gz'
  if str(sf.relative_to(run)) not in hashes:raise ValueError('Unverified per-bin spectra '+did)
  spectra=pd.read_csv(sf)
 o=optical_derived(o,spectra);frames['optical']=o
 ov=o.copy();ov.loc[~ov.rc4_optical_edge_safe.map(truth),list(OPT)]=np.nan
 # Original full tables are exported unchanged except provenance and explicitly derived optical columns.
 for k,f in frames.items():
  frames[k]=with_provenance(f,did,job['regime'],noise['decision'],meta['Tube_Section'])
 m={k:meta.get(k) for k in ('Tube_Section','TopLight','BottomLight','Exposure','FrameRate','Date','Notes','TopDepth','BottomDepth')}
 v=dict(id=did,meta=m,d0=d0,d1=d1,width=w,height=h,regime=job['regime'],anchor=inp['anchor'],noise=noise['decision'],strict=int(sp.strict_band.sum()),partial=truth(job['partial_spectrum']),hdr=hdr,background=bg,background_sha256=bgsha,
  bubble=frame_records(pview,['depth_center_m','rc4_density_status',*BUBBLE]),optical=frame_records(ov,['depth_center_m','rc4_optical_edge_safe',*OPT]),layers=frame_records(l,LAYERS),spectrum=frame_records(sp,['wavelength_nm','background_median_of_bins','bubble_median_of_bins','strict_band']),valid=int((~bad).sum()),windows=len(p),source='review thumbnail, original completion hashes unavailable' if preview else 'verified Increment 5 completion',paired=not preview)
 return clean(v),frames

def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--root',type=Path,required=True);ap.add_argument('--rmca-manifest',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);ap.add_argument('--workers',type=int,default=12);ap.add_argument('--review-input',action='store_true',help='Build a measured compact-archive preview, not a live verification.');ap.add_argument('--scientific',action='store_true',help='Opt in to higher-resolution scientific HTML with CSV exports; default: compact public HTML without exports.');a=ap.parse_args()
 if a.review_input and not a.scientific:ap.error('--review-input requires --scientific (diagnostic preview, not a publishable viewer)')
 root=a.root.resolve();out=a.output.resolve();preview=a.review_input
 if a.workers<1 or out.exists() or root in out.parents or out in root.parents:ap.error('Choose a fresh sibling output and positive worker count')
 plan=pd.read_csv(root/'processing_manifest.csv');meta=pd.read_csv(a.rmca_manifest);results=pd.read_csv(root/'run_results.csv');inputs=read(root/'plan_inputs.json');
 if sha(a.rmca_manifest)!=inputs['manifest']:raise ValueError('RMCA manifest SHA does not match Increment 5 inputs')
 if not plan.DataID.is_unique or not meta.DataID.is_unique or not results.DataID.is_unique:raise ValueError('Duplicate acquisition identifiers')
 if set(plan.DataID)!=set(meta.DataID):raise ValueError('Processing manifest does not cover original RMCA inventory')
 complete=set(results.loc[results.status.isin(['COMPLETE_REVIEW_REQUIRED','RESUMED_VERIFIED']),'DataID']);selected=plan[plan.DataID.isin(complete)].sort_values('d0');
 if set(selected.DataID)!=complete or not selected.plan_status.eq('PROVISIONAL_TEST').all():raise ValueError('Completion/plan mismatch')
 check_overlap(list(zip(selected.d0,selected.d1,selected.DataID)))
 if not len(selected):raise ValueError('No completed sections')
 lookup=meta.set_index('DataID',drop=False).to_dict('index');thumbs={}
 if preview:
  t=Thumbnails();t.feed((root/'measured_fullwell_review.html').read_text());thumbs=t.images
 out.mkdir();views=[];allframes={k:[] for k in FILES}
 def one(job):
  v,fs=load_one(root,job,lookup[job['DataID']],preview,thumbs)
  return v,fs
 with ThreadPoolExecutor(max_workers=a.workers) as pool:
  for i,(v,fs) in enumerate(pool.map(one,selected.to_dict('records')),1):
   views.append(v)
   if not preview:
    for k,f in fs.items():allframes[k].append(f)
   if i%25==0 or i==len(selected):print(f'[VIEWER] {i}/{len(selected)}',flush=True)
 if not preview:
  for k,fs in allframes.items():
   pd.concat(fs,ignore_index=True).to_csv(out/f'fullwell_{k}.csv.gz',index=False,compression={'method':'gzip','compresslevel':1});print('[AGGREGATE]',k,flush=True)
 inventory=meta[['DataID','Tube_Section','TopDepth','BottomDepth','TopLight','BottomLight','Exposure','FrameRate','Date','Notes','status','geometry_reason','calibration_status','selection_status']].merge(plan[['DataID','plan_status','reason','regime']],on='DataID',validate='one_to_one');inventory['completed']=inventory.DataID.isin(complete);inventory.to_csv(out/'fullwell_inventory.csv',index=False)
 info=clean(inventory.astype(object).where(pd.notna(inventory),None).to_dict('records'));lo=float(meta.TopDepth.min());hi=float(meta.BottomDepth.max());length=sum(v['d1']-v['d0'] for v in views)
 payload=dict(sections=views,inventory=info,depth=[lo,hi],bubbleFields=BUBBLE,opticalFields=OPT,layerFields=LAYERS,preview=preview,length=length)
 template=Path(__file__).with_name('rmca_viewer_template.html').read_text();assert template.count('@@DATA@@')==1
 target=write_viewer(out,template,payload,a.scientific,a.workers)
 summary=dict(viewer_mode='scientific' if a.scientific else 'public',viewer_file=target.name,viewer_sha256=sha(target),status='PROVISIONAL_REVIEW_REQUIRED',source='COMPACT_MEASURED_REVIEW' if preview else 'VERIFIED_LIVE_COMPLETIONS',sections=len(views),metadata_records=len(info),length_m=length,depth_min=lo,depth_max=hi,bubble_windows=sum(v['windows'] for v in views),valid_windows=sum(v['valid'] for v in views),layers=sum(len(v['layers']) for v in views),backgrounds=sum(v['background'] is not None for v in views),paired_optical_index_sections=sum(v['paired'] for v in views),rmca_manifest_sha256=sha(a.rmca_manifest))
 (out/'viewer_summary.json').write_text(json.dumps(summary,indent=2));print('[VIEWER COMPLETE]',summary,flush=True)
if __name__=='__main__':main()
