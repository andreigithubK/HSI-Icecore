#!/usr/bin/env python3
"""Offline contrast-stretch inspection and directional seam/layer candidate search."""
import argparse,base64,hashlib,html,json,math,threading,time,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image
from scipy.ndimage import gaussian_filter,map_coordinates,maximum_filter

class Progress:
 def __init__(self):
  self.lock=threading.Lock();self.stop=threading.Event();self.stage='starting';self.done=0;self.total=0;self.start=time.monotonic()
  self.thread=threading.Thread(target=self.loop,daemon=True);self.thread.start()
 def set(self,stage,total):
  with self.lock:self.stage=stage;self.done=0;self.total=total;self.start=time.monotonic()
  self.emit()
 def advance(self):
  with self.lock:self.done+=1
 def emit(self):
  with self.lock:
   elapsed=time.monotonic()-self.start;eta=f'{elapsed/self.done*(self.total-self.done):.0f}s' if self.done else 'estimating'
   print(f'[PROGRESS] {self.stage}: {self.done}/{self.total} elapsed={elapsed:.0f}s ETA={eta}',flush=True)
 def loop(self):
  while not self.stop.wait(10):self.emit()
 def close(self):self.stop.set();self.thread.join()

def stretch(luminance,black,white):return np.uint8(np.clip((luminance-black)/(white-black),0,1)*255+.5)

def search(rgb,progress=None,ignore_red=False,search_width=320,max_candidates=20,valid_mask=None):
 h,w=rgb.shape[:2];factor=min(1,search_width/w)
 if rgb.ndim==2:
  if valid_mask is None or valid_mask.shape!=rgb.shape:raise ValueError('Linear layer input needs validity mask')
  size=(max(1,round(w*factor)),max(1,round(h*factor)))
  def resize(x):return np.asarray(Image.fromarray(x.astype(np.float32)).resize(size,Image.Resampling.BILINEAR))
  support=resize(valid_mask);lum=resize(np.where(valid_mask,rgb,0))/np.maximum(support,1e-9)
  hh,ww=lum.shape;fx=ww/w;fy=hh/h;valid=support>=.999
 else:
  resized=np.asarray(Image.fromarray(rgb).resize((max(1,round(w*factor)),max(1,round(h*factor))),Image.Resampling.BILINEAR))
  hh,ww=resized.shape[:2];fx=ww/w;fy=hh/h
  lum=resized@np.array([.2126,.7152,.0722]);valid=np.ones((hh,ww),bool)
 if ignore_red:
  original_ink=(rgb[:,:,0]>170)&(rgb[:,:,1]<100)&(rgb[:,:,2]<100)&(rgb[:,:,0]>1.7*rgb[:,:,1])
  # Conservatively propagate only actual painted pixels through resizing.
  ink=np.asarray(Image.fromarray(original_ink.astype('uint8')*255).resize((ww,hh),Image.Resampling.BILINEAR))>0
  valid &= ~ink
 xs=np.arange(math.ceil(.123*ww),math.floor(.890*ww),dtype=float);xc=(ww-1)/2
 if len(xs)<30 or hh<100:raise ValueError('Image too small for directional search')
 unit=ww/365;offset=55*unit;step=max(1,3*unit)
 bs=np.arange(0,hh,step);angles=np.arange(-75,76,3);xx=np.broadcast_to(xs,(len(bs),len(xs)))
 records=[];sigmas=[6*unit,10*unit,14*unit]
 if progress:progress.set('directional search (bright + dark; no feature exclusion zones)',len(sigmas)*len(angles))
 for sigma in sigmas:
  support=gaussian_filter(valid.astype(float),sigma=(sigma,3*unit))
  field=gaussian_filter(np.where(valid,lum,0),sigma=(sigma,3*unit))/np.maximum(support,1e-9)
  for angle in angles:
   yy=bs[:,None]+np.tan(np.deg2rad(angle))*(xs[None,:]-xc)
   good=(yy-offset>=0)&(yy+offset<hh)
   for delta in [0,-offset,offset]:good &= map_coordinates(support,[yy+delta,xx],order=1,mode='nearest')>.6
   mid=map_coordinates(field,[yy,xx],order=1,mode='nearest')
   refs=(map_coordinates(field,[yy-offset,xx],order=1,mode='nearest')+map_coordinates(field,[yy+offset,xx],order=1,mode='nearest'))/2
   contrast=refs-mid;n=good.sum(axis=1)
   mean=np.divide(np.where(good,contrast,0).sum(axis=1),n,out=np.full(len(bs),np.nan),where=n>0)
   # Find intercept-local peaks for each sign and angle; global matching below.
   for sign,polarity in [(1,'dark_band'),(-1,'bright_seam_or_band')]:
    response=mean*sign;peaks=(response==maximum_filter(np.nan_to_num(response,nan=-np.inf),size=7,mode='nearest'))&(n>=.8*len(xs))&(response>0)
    for j in np.flatnonzero(peaks):
     v=(contrast[j]*sign)[good[j]]
     blocks=[]
     for indices in np.array_split(np.arange(len(xs)),3):
      ok=good[j,indices];blocks.append(float(np.mean(contrast[j,indices][ok]*sign)) if ok.any() else None)
     records.append({'polarity':polarity,'response_display_units':float(response[j]),'angle_image_deg':float(np.rad2deg(np.arctan(np.tan(np.deg2rad(angle))*fx/fy))),'intercept_y_px':float(bs[j]/fy),'center_x_px':float(xc/fx),'sigma_rows_native_px':float(sigma/fy),'flank_offset_rows_native_px':float(offset/fy),'usable_column_fraction':float(n[j]/len(xs)),'positive_column_fraction':float((v>0).mean()),'left_response':blocks[0],'middle_response':blocks[1],'right_response':blocks[2]})
   if progress:progress.advance()
 # Suppress near-duplicate traces across angle and ribbon scale, separately by sign.
 selected=[];suppress=55*unit/fy
 for polarity in ['bright_seam_or_band','dark_band']:
  accepted=[]
  for row in sorted((r for r in records if r['polarity']==polarity),key=lambda r:r['response_display_units'],reverse=True):
   if all(abs(row['intercept_y_px']-a['intercept_y_px'])>suppress for a in accepted):
    row=dict(row);row['rank_within_polarity']=len(accepted)+1;accepted.append(row)
   if len(accepted)>=max_candidates:break
  selected.extend(accepted)
 for i,row in enumerate(selected,1):
  row['candidate_id']=('B' if row['polarity'].startswith('bright') else 'D')+str(row['rank_within_polarity'])
  # Label possible contrast side-lobes; keep them in the search and export.
  others=[r for r in selected if r['polarity']!=row['polarity'] and r['response_display_units']>2*row['response_display_units']]
  row['near_stronger_opposite_contrast']=any(abs(row['intercept_y_px']-r['intercept_y_px'])<=1.5*row['flank_offset_rows_native_px'] and abs(row['angle_image_deg']-r['angle_image_deg'])<=12 for r in others)
  row['review_status']='unvalidated_image_candidate'
 return selected,{'search_shape':[hh,ww],'native_shape':[h,w],'angles_search_deg':[-75,75,3],'reference_width':365,'sigmas_reference_px':[6,10,14],'flank_reference_px':55,'interior_width_fraction':[.123,.890],'annotation_pixels_ignored':bool(ignore_red),'correction':'Linear calibrated response, native saturation excluded' if rgb.ndim==2 else 'No contrast stretch applied to the detection input; source rendered RGB luminance only.'}

def page(items,out,black,white):
 # Self-contained: data-URI PNGs permit offline canvas inspection without fetch/file-origin access.
 payload=[]
 for item in items:
  payload.append({'name':item['name'],'image':'data:image/png;base64,'+base64.b64encode(item['source'].read_bytes()).decode(),'candidates':item['candidates'],'csv':item['csv']})
 data=json.dumps(payload).replace('<','\\u003c')
 document='''<!doctype html><html><head><meta charset="utf-8"><title>RC3 contrast stretch and layer search</title><style>body{font:16px Arial;background:#17191b;color:#eee;margin:20px}a{color:#8ddaff}header{max-width:1100px}button,input,select{font:inherit;margin:5px}label{display:inline-block}canvas{width:auto;max-width:100%;height:auto;background:#000}.views{display:grid;grid-template-columns:1fr 1fr;gap:15px}section{min-width:0}.scroll{max-height:80vh;overflow:auto;border:1px solid #555}table{border-collapse:collapse;font-size:13px}td,th{padding:5px;border-bottom:1px solid #555;text-align:right}tr{cursor:pointer}tr.active{background:#254c60}pre{white-space:pre-wrap}#hint{color:#ffc870}</style></head><body><header><h1>Contrast stretch + seam/layer search</h1><p>All bright and dark feature regions remain in the search. Candidates are ranked image contrasts, not confirmed fractures or geological layers. Dark responses beside a bright seam may be contrast side-lobes. Image angles are not physically calibrated inclinations.</p><label>Acquisition <select id="scan"></select></label><br><label>Black <input id="black" type="number" min="0" max="254" value="BLACK"></label><label>White <input id="white" type="number" min="1" max="255" value="WHITE"></label><button id="reset">Reset 100–220</button><button id="full">Full range 0–255</button><button id="save">Save stretched view</button><br><label><input id="overlay" type="checkbox" checked>Candidate overlays</label><label>Display width <input id="width" type="range" min="200" max="1000" value="540"></label><button id="native">Native width</button><p id="hint"></p><p>Changing the stretch changes only the right display, not the search scores or source pixels. Click a table row to highlight a candidate. Each panel scrolls independently; inspect at native width for faint bands.</p><p id="links"></p></header><div class="views"><section><h2>Original RGB</h2><div class="scroll"><canvas id="original"></canvas></div></section><section><h2>Grayscale stretch + search</h2><div class="scroll"><canvas id="result"></canvas></div></section></div><h2>Ranked bright and dark candidates</h2><div style="overflow:auto"><table id="table"></table></div><script>
const ITEMS=PAYLOAD;let active=0,selected=null,pixels=null,img=new Image();
const el=id=>document.getElementById(id);const left=el('original'),right=el('result');
ITEMS.forEach((r,i)=>{const o=document.createElement('option');o.value=i;o.textContent=r.name;el('scan').append(o)});
function displayWidth(){for(const c of [left,right])c.style.width=el('width').value+'px'}
function draw(){if(!pixels)return;let lo=Number(el('black').value),hi=Number(el('white').value);if(!(hi>lo)){el('hint').textContent='White must exceed black.';return}el('hint').textContent='';const cx=right.getContext('2d'),out=cx.createImageData(right.width,right.height);let low=0,high=0;
for(let k=0;k<pixels.data.length;k+=4){const v=.2126*pixels.data[k]+.7152*pixels.data[k+1]+.0722*pixels.data[k+2];if(v<lo)low++;if(v>hi)high++;const g=Math.max(0,Math.min(255,(v-lo)*255/(hi-lo)));out.data[k]=out.data[k+1]=out.data[k+2]=g;out.data[k+3]=255}cx.putImageData(out,0,0);
if(el('overlay').checked){for(const c of ITEMS[active].candidates){if(selected!==null&&c.candidate_id!==selected)continue;if(selected===null&&c.rank_within_polarity>5)continue;const slope=Math.tan(c.angle_image_deg*Math.PI/180),x0=.123*right.width,x1=.890*right.width;cx.strokeStyle=c.polarity==='dark_band'?'#00d5ff':'#ffbd48';cx.lineWidth=Math.max(1,right.width/300);cx.beginPath();cx.moveTo(x0,c.intercept_y_px+slope*(x0-c.center_x_px));cx.lineTo(x1,c.intercept_y_px+slope*(x1-c.center_x_px));cx.stroke();cx.font=Math.max(12,right.width/30)+'px Arial';cx.fillStyle=cx.strokeStyle;cx.fillText(c.candidate_id,x0+5,c.intercept_y_px-8)}}
const n=right.width*right.height;el('hint').textContent='Display clipping (whole image, includes borders): black '+(100*low/n).toFixed(2)+'%, white '+(100*high/n).toFixed(2)+'%. This is not sensor saturation.';displayWidth()}
function load(){active=Number(el('scan').value);selected=null;const r=ITEMS[active];el('table').textContent='';const head=document.createElement('tr');['ID','Type','Image angle','Center row','Response','Positive columns','Near stronger opposite contrast'].forEach(t=>{const th=document.createElement('th');th.textContent=t;head.append(th)});el('table').append(head);
for(const c of r.candidates){const tr=document.createElement('tr');[c.candidate_id,c.polarity,c.angle_image_deg.toFixed(1)+'°',c.intercept_y_px.toFixed(1),c.response_display_units.toFixed(2),(100*c.positive_column_fraction).toFixed(0)+'%',c.near_stronger_opposite_contrast?'review side-lobe':''].forEach(t=>{const td=document.createElement('td');td.textContent=t;tr.append(td)});tr.onclick=()=>{selected=selected===c.candidate_id?null:c.candidate_id;for(const row of el('table').rows)row.classList.remove('active');if(selected)tr.classList.add('active');draw()};el('table').append(tr)}
el('links').textContent='';const a=document.createElement('a');a.href=r.csv;a.textContent='Candidate CSV';el('links').append(a);img.onload=()=>{left.width=right.width=img.width;left.height=right.height=img.height;const cx=left.getContext('2d',{willReadFrequently:true});cx.drawImage(img,0,0);pixels=cx.getImageData(0,0,img.width,img.height);draw()};img.src=r.image}
el('scan').onchange=load;for(const id of ['black','white','overlay'])el(id).oninput=draw;el('width').oninput=displayWidth;el('native').onclick=()=>{el('width').value=Math.min(1000,img.width);displayWidth()};el('reset').onclick=()=>{el('black').value=100;el('white').value=220;draw()};el('full').onclick=()=>{el('black').value=0;el('white').value=255;draw()};el('save').onclick=()=>{const a=document.createElement('a');a.download=ITEMS[active].name+'_inspection.png';a.href=right.toDataURL('image/png');a.click()};load();
</script></body></html>'''.replace('PAYLOAD',data).replace('BLACK',str(black)).replace('WHITE',str(white))
 (out/'RC3_stretch_layer_search.html').write_text(document)

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--images',nargs='+',type=Path,required=True);p.add_argument('--outdir',type=Path,required=True)
 p.add_argument('--black',type=float,default=100);p.add_argument('--white',type=float,default=220);p.add_argument('--search-width',type=int,default=320);p.add_argument('--max-candidates',type=int,default=20);p.add_argument('--ignore-red-annotations',action='store_true',help='Use only for explicitly annotated images, not natural RGB previews.')
 a=p.parse_args()
 if not 0<=a.black<a.white<=255:p.error('Need 0 <= black < white <=255')
 if not 120<=a.search_width<=640:p.error('search-width must be 120–640')
 if a.max_candidates<1:p.error('max-candidates must be positive')
 if a.outdir.exists():raise FileExistsError(a.outdir)
 for f in a.images:
  if not f.is_file():raise FileNotFoundError(f)
 stems=[f.stem for f in a.images]
 if len(stems)!=len(set(stems)):raise ValueError('Duplicate input basenames')
 a.outdir.mkdir(parents=True);progress=Progress();items=[];manifest=[]
 try:
  for ordinal,path in enumerate(a.images,1):
   progress.set(f'image {ordinal}/{len(a.images)}: {path.name}',1)
   rgb=np.asarray(Image.open(path).convert('RGB'));lum=rgb@np.array([.2126,.7152,.0722])
   Image.fromarray(stretch(lum,a.black,a.white)).save(a.outdir/(path.stem+'_gray_stretch.png'))
   rows,settings=search(rgb,progress,a.ignore_red_annotations,a.search_width,a.max_candidates)
   csv=path.stem+'_layer_candidates.csv';pd.DataFrame(rows).to_csv(a.outdir/csv,index=False)
   items.append({'name':path.stem,'source':path,'candidates':rows,'csv':csv})
   manifest.append({'source_filename':path.name,'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'settings':settings,'candidates':len(rows)})
  progress.set('writing offline review page and result archive',1);page(items,a.outdir,a.black,a.white)
  (a.outdir/'provenance.json').write_text(json.dumps({'stretch':[a.black,a.white],'inputs':manifest,'limits':'Candidate ranking only; no calibrated false-alarm rate, geological classification or physical inclination. No native HSI cubes or corrected spectra changed.'},indent=2))
  archive=a.outdir.with_suffix('.zip')
  with zipfile.ZipFile(archive,'x',zipfile.ZIP_DEFLATED,compresslevel=1) as z:
   for f in a.outdir.iterdir():z.write(f,a.outdir.name+'/'+f.name)
  progress.advance();progress.emit();print('REVIEW HTML: '+str(a.outdir/'RC3_stretch_layer_search.html'));print('RESULT ZIP: '+str(archive))
 finally:progress.close()

if __name__=='__main__':main()
