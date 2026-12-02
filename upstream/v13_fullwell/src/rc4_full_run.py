#!/usr/bin/env python3
"""RC4: full-well HSI/top+bottom-only combined native bubble-mask, spectrum, tilted-layer pipeline.

Native processing is run separately from scratch using the installed RC3 engine.
This science stage consumes only fresh RC4 native detector products and fails on
missing/stale masks. ROI and depth follow the reviewed Maine geometry audit.
"""
from __future__ import annotations
import argparse,base64,hashlib,html,json,os,subprocess,sys,threading,time,traceback
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
import numpy as np,pandas as pd
from PIL import Image
from rc4_geometry import Geometry,is_topbottom
from rc4_reference_profile import read_and_profile
from rc3_layer_search_two_v1 import search

HERE=Path(__file__).resolve().parent;BASE=HERE.parent

def shafile(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for s in iter(lambda:f.read(1024*1024),b''):h.update(s)
 return h.hexdigest()

def jsonwrite(p,o):
 t=p.with_suffix(p.suffix+'.tmp');t.write_text(json.dumps(o,indent=2,default=str));t.replace(p)

def stage_status(out,did):
 p=out/'scans'/did/'status.json'
 return json.loads(p.read_text()) if p.is_file() else None

def select(audit,prior,oper):
 audit=audit.loc[audit.CoreID.astype(str).str.replace('-','').eq('ALHIC2501')].copy()
 duplicates=audit.DataID.duplicated()
 if duplicates.any():raise ValueError('Duplicate audit DataIDs')
 chosen=prior[(prior.light_mode=='top_plus_bottom')&(prior.status=='selected')].copy()
 if chosen.DataID.duplicated().any():raise ValueError('Duplicate selected top+bottom DataIDs')
 chosen=chosen.merge(audit,on='DataID',how='left',validate='one_to_one',indicator=True)
 if any(chosen['_merge']!='both'):raise ValueError('Selected DataID missing in audit: '+str(chosen.loc[chosen['_merge']!='both','DataID'].tolist()))
 chosen=chosen.drop(columns='_merge')
 merged=chosen.merge(oper,on='DataID',how='left',suffixes=('','_oper'),validate='one_to_one')
 if merged.DataID.duplicated().any():raise ValueError('Non-unique operational DataID')
 # Select DataIDs from existing verified top+bottom selection AND independently check lighting fields.
 for _,r in merged.iterrows():
  if not is_topbottom(r):raise ValueError('Selection includes non-top+bottom illumination: '+str(r.DataID))
  if 'TopLight_oper' in merged.columns and not (pd.notna(r['TopLight_oper']) and pd.notna(r['BottomLight_oper']) and float(r['TopLight_oper'])>0 and float(r['BottomLight_oper'])>0):
   raise ValueError('Operational metadata has non-top+bottom/missing lighting: '+str(r.DataID))
 if 'CoreID_oper' in merged:
  bad=merged.CoreID_oper.astype(str).str.replace('-','').ne('ALHIC2501')
  if bad.any():raise ValueError('Wrong core in operational metadata')
 return merged

def prepare_metadata(oper,sel,dest):
 # Keep the original RC3 operational CSV schema, and patch only fields that
 # actually exist. Original XY endpoint markers may not survive conversion
 # from the corrected ODS to the derived operational CSV. Never invent X.
 # Along-core depth is determined independently by audited physical Y, ROI Y,
 # TopDepth and BottomDepth; missing original X is tracked, not fabricated.
 import re
 if oper.DataID.duplicated().any():raise ValueError('Nonunique operational DataID')
 required={'DataID','PxDimensions','TopDepth','BottomDepth'}
 missing=required-set(oper.columns)
 if missing:raise ValueError('Operational CSV missing necessary RC4 fields: '+', '.join(sorted(missing)))
 current=oper.copy();idx={str(did):i for i,did in enumerate(current.DataID)}
 changes=[];endpoint_provenance=[]
 for col in ['RC4_physical_y0','RC4_physical_y1','RC4_roi_depth_top_m','RC4_roi_depth_bottom_m']:
  current[col]=float('nan')
 for col in ['TopDepth','BottomDepth','Thickness','Length_inPixels','pixelsPerDistance']:
  if col in current.columns:current[col]=pd.to_numeric(current[col],errors='coerce').astype(float)
 def original_pair(value):
  numbers=re.findall(r'[-+]?\d+(?:\.\d+)?',str(value))
  return (float(numbers[0]),float(numbers[1])) if len(numbers)==2 else None
 for _,r in sel.iterrows():
  did=str(r.DataID)
  if r.get('Geometry snapshot')!='GEOMETRY_PASS':continue
  if did not in idx:raise ValueError('Selected DataID absent from operational CSV: '+did)
  geom=Geometry.from_audit(r);i=idx[did]
  update={'PxDimensions':', '.join(map(str,geom.roi_tuple())),'TopDepth':geom.d0,'BottomDepth':geom.d1,
          'Thickness':geom.d1-geom.d0,'valid_depth':1,'Length_inPixels':geom.y1-geom.y0,
          'pixelsPerDistance':geom.scale_m_px*1000}
  top,bottom=geom.roi_depth_bounds()
  update.update(RC4_physical_y0=geom.y0,RC4_physical_y1=geom.y1,RC4_roi_depth_top_m=top,RC4_roi_depth_bottom_m=bottom)
  # Locate aliases such as "Ytop, X", "Ytop_ X" and "Ytop_X". If absent,
  # the corrected physical Y is still available in the Maine audit; record
  # missing X in a sidecar, but do not create a fictional coordinate pair.
  for label,y in [('Ytop',geom.y0),('Ybottom',geom.y1)]:
   aliases=[name for name in current.columns if re.sub(r'[^a-z0-9]','',name.lower())==label.lower()+'x']
   if not aliases:
    endpoint_provenance.append({'DataID':did,'endpoint':label,'physical_y_px':y,
      'original_marker_x_px':'','operational_field':'',
      'status':'ORIGINAL_X_NOT_IN_OPERATIONAL_CSV',
      'physical_y_authority':'Maine corrected geometry audit'})
    continue
   for col in aliases:
    pair=original_pair(current.at[i,col])
    if pair is None:
     raise ValueError(f'{did}: cannot preserve original X in {col}={current.at[i,col]!r}; obtain corrected source metadata')
    update[col]=f'{int(y) if y==int(y) else y}, {int(pair[1]) if pair[1]==int(pair[1]) else pair[1]}'
    endpoint_provenance.append({'DataID':did,'endpoint':label,'physical_y_px':y,
      'original_marker_x_px':pair[1],'operational_field':col,
      'status':'ORIGINAL_X_PRESERVED_Y_CORRECTED',
      'physical_y_authority':'Maine corrected geometry audit'})
  for col,new in update.items():
   if col not in current.columns:continue
   old=current.at[i,col];current.at[i,col]=new
   if str(old)!=str(new):changes.append({'DataID':did,'column':col,'old':str(old),'new':str(new),
      'authority':'Maine ROI depth audit (physical Y) / original operational X retained if available'})
 dest.parent.mkdir(parents=True,exist_ok=True)
 current.to_csv(dest,index=False)
 pd.DataFrame(changes,columns=['DataID','column','old','new','authority']).to_csv(
  dest.with_name('metadata_update_changelog.csv'),index=False)
 pd.DataFrame(endpoint_provenance,columns=['DataID','endpoint','physical_y_px',
  'original_marker_x_px','operational_field','status','physical_y_authority']).to_csv(
  dest.with_name('metadata_endpoint_provenance.csv'),index=False)
 n_missing=sum(p['status']=='ORIGINAL_X_NOT_IN_OPERATIONAL_CSV' for p in endpoint_provenance)
 if n_missing:
  print(f'[RC4 METADATA WARNING] {n_missing} physical endpoint X values are absent from the RC3 operational CSV; '
        'authoritative physical Y and ROI come from the Maine audit; no X values were invented. '
        'Review metadata_endpoint_provenance.csv.',flush=True)
 return current

def proc_one(r,args,updated_meta):
 did=str(r.DataID);
 if args.native and not (args.rc3_output/'ALHIC-2501'/did/'logs/.rc3_done').is_file():raise RuntimeError('Native RC4 completion not verified: '+did)
 folder=args.out/'scans'/did;folder.mkdir(parents=True,exist_ok=True)
 statusfile=folder/'status.json';fingerprint={'code_sha256':{x.name:shafile(x) for x in [Path(__file__),HERE/'rc4_reference_profile.py',HERE/'rc4_geometry.py',HERE/'render_optics_previews_v1.py',HERE/'rc3_layer_search_two_v1.py']},'metadata_sha256':shafile(updated_meta),'dataid':did,'roi':str(tuple(r[c] for c in ['ROI Ytop (px)','ROI Ybottom (px)','ROI Xleft (px)','ROI Xright (px)']))}
 if statusfile.exists():
  previous=json.loads(statusfile.read_text())
  if previous.get('fingerprint')!=fingerprint:
   raise ValueError('Stale output/code/metadata fingerprint; choose a NEW --out path (old run preserved)')
  if previous.get('status')=='completed' and not args.force:
   return previous
 t0=time.monotonic();st={'DataID':did,'section':str(r.Tube_Section),'fingerprint':fingerprint,'status':'running','stages':{},'elapsed_s':0}
 def advance(stage,fn):
  begin=time.monotonic()
  try:
   outcome=fn();st['stages'][stage]={'status':'ok','elapsed_s':round(time.monotonic()-begin,2),'details':outcome}
   print(f'[RC4 STAGE] {did} {stage} OK elapsed={time.monotonic()-begin:.1f}s',flush=True)
  except Exception as exc:
   st['stages'][stage]={'status':'failed','error':repr(exc),'traceback':traceback.format_exc()[-3200:]}
   print(f'[RC4 STAGE] {did} {stage} FAILED {exc}',flush=True)
  jsonwrite(statusfile,st)
  return st['stages'][stage]['status']=='ok'
 geom=Geometry.from_audit(r)
 outprev=folder/'preview';png=outprev/(f'{did}_{r.Tube_Section}_preview_natural_hdr.png')
 def render():
  if png.exists():return {'image':str(png),'sha256':shafile(png)}
  outprev.mkdir(exist_ok=True)
  cmd=[sys.executable,str(HERE/'render_optics_previews_v1.py'),'--metadata',str(updated_meta),'--hsi-root',str(args.hsi_root),'--dataids',did,'--outdir',str(outprev),'--workers','1','--no-optimal-exposure-selection','--no-16bit-tiff']
  p=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1'),timeout=args.render_timeout)
  (folder/'render.log').write_text(p.stdout)
  if p.returncode:raise RuntimeError(f'render exit={p.returncode}: '+p.stdout[-700:])
  if not png.is_file():
   files=list(outprev.glob(f'{did}_*preview_natural_hdr.png'))
   if len(files)!=1:raise FileNotFoundError(f'Expected one native preview; found {files}')
   files[0].rename(png)
  return {'image':str(png),'sha256':shafile(png)}
 if advance('render_topbottom_preview',render):
  def layers():
   arr=np.asarray(Image.open(png).convert('RGB'))
   if arr.shape[:2]!=(geom.roi_height,geom.roi_width):
    raise ValueError(f'Rendered shape {arr.shape[:2]} differs from audited PxDimensions {(geom.roi_height,geom.roi_width)}')
   results,config=search(arr,search_width=320,max_candidates=80)
   df=pd.DataFrame(results)
   df['DataID']=did
   df['native_original_y_px']=geom.rt+df.intercept_y_px
   df['depth_center_m']=df.native_original_y_px.map(geom.depth_from_original_row)
   df['depth_status']='ROI_NATIVE_MAP_0_BASED_HALF_OPEN_PENDING_PIXEL_ORIGIN_CONFIRMATION'
   df['section']=str(r.Tube_Section)
   df.to_csv(folder/'tilted_layer_candidates_topbottom.csv',index=False)
   return {'candidates':len(df),'geometry':config,'interpretation':'2D image contrast candidates, not confirmed layers or physical angles'}
  advance('tilted_layers_topbottom',layers)
 if args.native:
  def spectra():
   root=args.rc3_output/'ALHIC-2501'/did
   return read_and_profile(updated_meta,r,geom,args.hsi_root,root,folder)
  advance('native_spectral_bubble_mask',spectra)
 else:
  st['stages']['native_spectral_bubble_mask']={'status':'not_run','reason':'--native absent'}
 st['status']=('completed' if args.native else 'preview_complete_native_pending') if all(v.get('status')=='ok' for k,v in st['stages'].items() if k!='native_spectral_bubble_mask' or args.native) else 'partial'
 st['elapsed_s']=round(time.monotonic()-t0,2);jsonwrite(statusfile,st)
 return st

def join_csv(out,name,dest):
 files=sorted((out/'scans').glob('*/'+name))
 if not files:return 0
 a=[]
 for f in files:
  try:a.append(pd.read_csv(f))
  except Exception:pass
 if not a:return 0
 pd.concat(a,ignore_index=True).to_csv(dest,index=False)
 return len(a)

def plot_data_uri(df,depth,xcols,title,ylabel):
 import matplotlib;matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 from io import BytesIO
 f,ax=plt.subplots(figsize=(9,2.7),dpi=100)
 for key,label in xcols:ax.plot(df[depth],df[key],label=label,lw=1)
 ax.set_xlabel('Depth (m)' if depth!='wavelength_nm' else 'Wavelength (nm)')
 ax.set_ylabel(ylabel);ax.set_title(title);ax.grid(alpha=.2);ax.legend(loc='best',fontsize=8)
 f.tight_layout();buf=BytesIO();f.savefig(buf,format='png');plt.close(f)
 return 'data:image/png;base64,'+base64.b64encode(buf.getvalue()).decode('ascii')

def plot_html_section(folder,r):
 did=str(r.DataID);png=list((folder/'preview').glob(f'{did}*_preview_natural_hdr.png'))
 if not png:return None
 img_uri='data:image/png;base64,'+base64.b64encode(png[0].read_bytes()).decode()
 plots='';links=[]
 for f in ['tilted_layer_candidates_topbottom.csv','profile_5mm_topbottom.csv','spectrum_topbottom.csv','native_rows_topbottom.csv']:
  if (folder/f).exists():links.append(f'<a href="{html.escape(f)}" download>{html.escape(f)}</a>')
 p=folder/'profile_5mm_topbottom.csv'
 if p.exists():
  df=pd.read_csv(p)
  cols=[(v+'_relative_to_scan_median',v.replace('_',' ')) for v in ['visible_430_700','red_600_750','nir_850_960']]
  plots+='<h2>Top+bottom, bubble-excluded relative reference signal</h2><img src="'+plot_data_uri(df,'depth_center_m',cols,did,'Relative to scan median')+'">'
 p=folder/'spectrum_topbottom.csv'
 if p.exists():
  df=pd.read_csv(p);plots+='<h2>Measured top+bottom HSI spectral curve</h2><img src="'+plot_data_uri(df,'wavelength_nm',[('relative_reference_signal_median','median')],did,'Reference-normalized signal')+'">'
 c=folder/'tilted_layer_candidates_topbottom.csv'
 if c.exists():
  df=pd.read_csv(c).sort_values('response_display_units',ascending=False).head(20)
  plots+='<h2>Ranked tilted image candidates (unvalidated)</h2>'+df[['candidate_id','polarity','depth_center_m','angle_image_deg','response_display_units','positive_column_fraction']].round(3).to_html(index=False)
 content=f'''<!doctype html><html><meta charset="utf-8"><title>ALHIC-2501 RC4 {html.escape(did)}</title>
<style>body{{font:15px/1.5 system-ui;background:#f6f8fb;color:#122b3a;max-width:1200px;margin:25px auto;padding:0 20px}}img{{max-width:100%}}.sample{{height:75vh;overflow:auto;background:#202832;display:inline-block;max-width:100%}}a{{margin-right:14px;color:#056d92}}table{{border-collapse:collapse}}td,th{{border-bottom:1px solid #ddd;padding:5px}}</style>
<h1>ALHIC-2501 {html.escape(str(r.Tube_Section))} · {html.escape(did)}</h1><p><b>Top+bottom only.</b> Audited ROI {html.escape(str(tuple(r[k] for k in ['ROI Ytop (px)','ROI Ybottom (px)','ROI Xleft (px)','ROI Xright (px)'])))}. ROI depth interval {float(r['ROI top depth (m)']):.5f}–{float(r['ROI bottom depth (m)']):.5f} m.</p>
<p><b>Scientific status:</b> relative radiometry, provisional reference geometry. Tilted structures are image candidates, not confirmed geological layers; physical inclination needs X-axis scale. Pixel index convention awaiting source confirmation.</p>
<div>{' | '.join(links)}</div><h2>Actual native HSI preview (top+bottom)</h2><div class="sample"><img src="{img_uri}" alt="Real hyperspectral top+bottom scan"></div>{plots}</html>'''
 (folder/'viewer.html').write_text(content)
 return True

def assemble(args,sel):
 args.out.mkdir(parents=True,exist_ok=True)
 for name in ['tilted_layer_candidates_topbottom.csv','profile_5mm_topbottom.csv','spectrum_topbottom.csv','native_rows_topbottom.csv']:
  n=join_csv(args.out,name,args.out/('full_core_'+name))
  print('[ASSEMBLE]',name,'scans',n,flush=True)
 st=[]
 for _,r in sel.iterrows():
  did=str(r.DataID);s=stage_status(args.out,did)
  if s:st.append({'DataID':did,'section':str(r.Tube_Section),'geometry':r['Geometry snapshot'],'status':s['status'],**{k:v['status'] for k,v in s.get('stages',{}).items()}})
  else:st.append({'DataID':did,'section':str(r.Tube_Section),'geometry':r['Geometry snapshot'],'status':'not_processed'})
 status=pd.DataFrame(st);status.to_csv(args.out/'full_core_status.csv',index=False)
 sections=[]
 for _,r in sel.iterrows():
  did=str(r.DataID);folder=args.out/'scans'/did
  if folder.exists() and plot_html_section(folder,r):sections.append((float(r['TopDepth (m)']),did,r.Tube_Section))
 sections.sort()
 links=''.join(f'<tr><td>{a:.4f} m</td><td>{html.escape(str(c))}</td><td><a href="scans/{b}/viewer.html">{b}</a></td></tr>' for a,b,c in sections)
 msg=f'{len(sections)} native HSI viewers assembled; {len(sel)} selected top+bottom scans in prior RC3 plan. Geometry blocks and not-run stages retained in CSV.'
 (args.out/'INDEX.html').write_text('<!doctype html><html><meta charset="utf-8"><title>ALHIC-2501 RC4 full-well top+bottom</title><style>body{font:15px system-ui;max-width:1080px;margin:25px auto;padding:20px}td,th{padding:7px 12px;border-bottom:1px solid #ddd}table{border-collapse:collapse}a{color:#06709a}</style><h1>ALHIC-2501 · RC4 top+bottom full-well index</h1><p>'+msg+'</p><p>Relative measured spectral signal; unvalidated 2D layer candidates. No bottom-only measurements. New native HSI images require the Jetstream run.</p><p><a href="full_core_status.csv">All scan statuses (CSV)</a> | <a href="selected_topbottom_RC4.csv">Selection (CSV)</a></p><table><tr><th>Top depth</th><th>Section</th><th>Measured viewer</th></tr>'+links+'</table></html>')
 return len(sections)

def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--operational-metadata',type=Path,required=True,help='Existing RC3 operational_metadata.csv, read-only')
 p.add_argument('--roi-audit',type=Path,default=BASE/'data/Maine_ROI_depth_audit_snapshot.csv')
 p.add_argument('--selection',type=Path,default=BASE/'data/RC3_prior_topbottom_selection.csv')
 p.add_argument('--rc3-output',type=Path,required=True,help='Existing RC3 sample root containing ALHIC-2501/DataID/masks')
 p.add_argument('--hsi-root',type=Path,required=True)
 p.add_argument('--out',type=Path,required=True)
 p.add_argument('--workers',type=int,default=2)
 p.add_argument('--native',action='store_true',help='Re-read real cubes + exact RC3 masks; measured spectra & 5mm profiles')
 p.add_argument('--sections',nargs='*',type=int)
 p.add_argument('--plan-only',action='store_true')
 p.add_argument('--assemble-only',action='store_true')
 p.add_argument('--force',action='store_true',help='Recompute in existing per-scan folders; never erase original RC3 outputs')
 p.add_argument('--render-timeout',type=int,default=7200)
 args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
 audit=pd.read_csv(args.roi_audit);prior=pd.read_csv(args.selection);oper=pd.read_csv(args.operational_metadata,low_memory=False)
 sel=select(audit,prior,oper);sel['review_status']=np.where(sel['Geometry snapshot'].eq('GEOMETRY_PASS'),'geometry_pass','geometry_blocked')
 sel.to_csv(args.out/'selected_topbottom_RC4.csv',index=False)
 stage=sel[sel['Geometry snapshot'].eq('GEOMETRY_PASS')].copy()
 if args.sections:stage=stage[stage.Tube_Section.astype(str).str.extract(r'-(\d+)(?:\D.*)?$')[0].astype(float).isin(args.sections)].copy()
 metadata_csv=args.out/'operational_metadata_RC4_derived.csv'
 if not args.assemble_only:prepare_metadata(oper,sel,metadata_csv)
 print('[PLAN] prior top+bottom selections=',len(sel),'geometry pass=',len(sel[sel['Geometry snapshot'].eq('GEOMETRY_PASS')]),'run scans=',len(stage),'native=',args.native,flush=True)
 if args.plan_only:return
 if args.assemble_only:assemble(args,sel);return
 start=time.monotonic();done=0;errs=0;lock=threading.Lock();stop=threading.Event()
 def heartbeat():
  while not stop.wait(10):
   with lock:
    elapsed=time.monotonic()-start;eta=f'{elapsed/done*(len(stage)-done):.0f}s' if done else 'estimating'
    print(f'[RC4 HEARTBEAT] {done}/{len(stage)} elapsed={elapsed:.0f}s ETA={eta} errors={errs}',flush=True)
 thread=threading.Thread(target=heartbeat,daemon=True);thread.start()
 try:
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
   jobs=[pool.submit(proc_one,r,args,metadata_csv) for _,r in stage.iterrows()]
   for future in as_completed(jobs):
    try:
     status=future.result()
     if status['status']!='completed':errs+=1
    except Exception as e:errs+=1;print('[RC4 ERROR]',str(e),flush=True)
    with lock:done+=1;elapsed=time.monotonic()-start;eta=f'{elapsed/done*(len(stage)-done):.0f}s' if done else 'estimating';print(f'[RC4 PROGRESS] {done}/{len(stage)} elapsed={elapsed:.0f}s ETA={eta} errors={errs}',flush=True)
 finally:stop.set();thread.join()
 assemble(args,sel)
 jsonwrite(args.out/'RC4_provenance.json',{'version':'RC4 full top+bottom v1.5','input_sha256':{str(p):shafile(p) for p in [args.roi_audit,args.selection,args.operational_metadata]},'pixel_indexing':'zero-based half-open working assumption, not confirmed by sketch','reference_registration':'HSIUM-2195 v1.3g preliminary; spatial validation pending','data':'native cubes and NEWLY REGENERATED RC4 detector/shape/physics masks; no historical mask reuse','bottom_only_tested':False,'errors':errs})
 if errs:sys.exit(2)

if __name__=='__main__':main()
