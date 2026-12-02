#!/usr/bin/env python3
"""Lossless streaming exports of fresh RC4 top+bottom detector/physics CSV tables."""
from pathlib import Path
import argparse,csv,json,hashlib
import pandas as pd
from rc4_geometry import Geometry

def export_one(rows,root,filename,output):
 sources=[];union=[];seen=set()
 for _,r in rows.iterrows():
  did=str(r.DataID)
  p=root/'ALHIC-2501'/did/'physics'/filename
  if not p.is_file():continue
  if not (p.parent.parent/'logs/.rc3_done').is_file():continue
  with p.open(newline='') as f:headers=next(csv.reader(f),[])
  for name in headers:
   if name not in seen:union.append(name);seen.add(name)
  sources.append((did,str(r.Tube_Section),r,p))
 if not sources:return {'source_scans':0,'rows':0,'missing_scans':len(rows)}
 fields=['RC4_DataID','RC4_section','RC4_ROI_top_depth_m','RC4_ROI_bottom_depth_m']+[name for name in union if name not in ('RC4_DataID','RC4_section','RC4_ROI_top_depth_m','RC4_ROI_bottom_depth_m')]
 count=0;temp=output.with_suffix(output.suffix+'.tmp')
 with temp.open('w',newline='') as f:
  writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader()
  for did,section,row,p in sources:
   geom=Geometry.from_audit(row);top,bottom=geom.roi_depth_bounds()
   with p.open(newline='') as src:
    reader=csv.DictReader(src)
    for record in reader:
     writer.writerow({'RC4_DataID':did,'RC4_section':section,'RC4_ROI_top_depth_m':f'{top:.9f}',
       'RC4_ROI_bottom_depth_m':f'{bottom:.9f}',**record})
     count+=1
 temp.replace(output)
 return {'source_scans':len(sources),'rows':count,'missing_scans':len(rows)-len(sources),'path':str(output)}

def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--audit',type=Path,required=True)
 p.add_argument('--selection',type=Path,required=True)
 p.add_argument('--fresh-rc4-root',type=Path,required=True)
 p.add_argument('--out',type=Path,required=True)
 a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
 audit=pd.read_csv(a.audit);sel=pd.read_csv(a.selection)
 selected=sel[(sel.light_mode=='top_plus_bottom')&(sel.status=='selected')].merge(audit,on='DataID')
 selected=selected[selected['Geometry snapshot']=='GEOMETRY_PASS']
 manifest={}
 for kind,file,out in [('bubble_objects','bubble_object_table_rc3.csv','full_core_bubble_objects_RC4.csv'),
                       ('bubble_profiles','bubble_physics_profiles_rc3.csv','full_core_bubble_physics_profiles_RC4.csv'),
                       ('depth_map','strict_depth_map_rc3.csv','full_core_strict_depth_map_RC4.csv')]:
  manifest[kind]=export_one(selected,a.fresh_rc4_root,file,a.out/out)
 (a.out/'RC4_native_exports_manifest.json').write_text(json.dumps(manifest,indent=2))
 print(json.dumps(manifest,indent=2),flush=True)
if __name__=='__main__':main()
