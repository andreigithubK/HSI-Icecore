#!/usr/bin/env python3
"""Measure user-reviewed reference panels in raw ENVI using published RC4 code.
This is calibration evidence, not final common-gain or transfer calibration.
"""
import argparse,base64,html,json,sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pandas as pd
import spectral
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'upstream/v13_fullwell'))
from measure_panels import measure_scan
from render_gamma_pilot import wavelengths_nm,check_image

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--header',type=Path,required=True)
    p.add_argument('--dataid',required=True)
    p.add_argument('--exposure',type=float,required=True)
    p.add_argument('--panels',type=Path,required=True,help='Reviewed JSON mapping panel names to [row0,row1,col0,col1]')
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();hdr=a.header.resolve();out=a.output.resolve()
    if hdr.parent.name!='capture' or hdr.suffix.lower()!='.hdr':p.error('Expected original scan header in capture/ directory')
    if not np.isfinite(a.exposure) or a.exposure<=0:p.error('Exposure must be positive')
    if out.exists() or out in hdr.parents or hdr.parent.parent in out.parents:p.error('Choose fresh output outside raw scan')
    if out in a.panels.resolve().parents:p.error('Output contains panel annotation input')
    spectral.settings.envi_support_nonlowercase_params=True
    im=spectral.open_image(str(hdr));w=wavelengths_nm(im);check_image(im,w)
    dark=hdr.with_name('DARKREF_'+hdr.name);di=spectral.open_image(str(dark));check_image(di,w)
    rois=json.loads(a.panels.read_text());rows=[]
    if set(rois)!={'white','grey50','dark_grey'}:p.error('Provide reviewed white, grey50 and dark_grey panel ROIs')
    for name,box in rois.items():
        if len(box)!=4 or any(type(x)!=int for x in box):p.error('ROI must contain four integers')
        r0,r1,c0,c1=box
        if not(0<=r0<r1<=im.shape[0] and 0<=c0<c1<=im.shape[1] and r1-r0>=4 and c1-c0>=4):p.error('Invalid panel ROI '+name)
        rows.append(dict(panel=name,row0=r0,row1=r1,col0=c0,col1=c1))
    r=SimpleNamespace(hsi_scan_dir=str(hdr.parent.parent),DirName=hdr.stem,DataID=a.dataid,Exposure=a.exposure,configuration='user_reviewed')
    t=measure_scan(r,pd.DataFrame(rows),w)
    out.mkdir(parents=True);t.to_csv(out/'panel_spectra_raw.csv',index=False)
    fig,ax=plt.subplots(figsize=(9,4.5))
    for panel,g in t.groupby('panel'):
        ax.plot(g.wavelength_nm,g.signal_per_exposure,label=panel)
    ax.set(xlabel='Wavelength (nm)',ylabel='Dark-subtracted DN / exposure',title='Measured reference panels');ax.legend();fig.tight_layout();fig.savefig(out/'panel_spectra.png',dpi=140);plt.close(fig)
    mm=im.open_memmap(interleave='bip',writable=False);cards=[]
    idx=[int(np.argmin(abs(w-v))) for v in (650,550,450)]
    for row in rows:
        y0,y1,x0,x1=[row[k] for k in ('row0','row1','col0','col1')]
        z=np.stack([np.asarray(mm[y0:y1,x0:x1,i],float) for i in idx],axis=-1)
        z=np.uint8(np.clip(np.nan_to_num(z)/4095,0,1)*255);imout=out/(row['panel']+'.png');Image.fromarray(z).save(imout)
        cards.append('<h2>'+html.escape(row['panel'])+'</h2><p>'+html.escape(str([y0,y1,x0,x1]))+'</p><img src="data:image/png;base64,'+base64.b64encode(imout.read_bytes()).decode()+'">')
    plot=base64.b64encode((out/'panel_spectra.png').read_bytes()).decode()
    (out/'panel_review.html').write_text('<!doctype html><meta charset="utf-8"><title>Measured reference panels</title><style>body{font:16px system-ui;max-width:1000px;margin:auto}img{max-width:100%}</style><h1>Measured reference panels — '+html.escape(a.dataid)+'</h1><p>Raw DN panel crops and measured dark-subtracted spectra. No final gain or scientific calibration is asserted.</p>'+''.join(cards)+'<h2>Panel spectra</h2><img src="data:image/png;base64,'+plot+'">')
    (out/'input_inventory.json').write_text(json.dumps(dict(header=str(hdr),dark=str(dark),dataid=a.dataid,exposure=a.exposure,panels=rois,status='MEASURED_PANEL_EVIDENCE_REVIEW_REQUIRED'),indent=2))
    print(out/'panel_review.html')
if __name__=='__main__':main()
