#!/usr/bin/env python3
"""Raw measured ENVI preview; uncalibrated DN display only."""
import argparse,csv,json,base64,html,sys
from pathlib import Path
import numpy as np
from PIL import Image
import spectral
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"upstream/v13_fullwell"))
from render_gamma_pilot import wavelengths_nm,check_image
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--header',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    hdr=a.header.resolve();out=a.output.resolve()
    if out.exists() or out in hdr.parents or hdr.parent in out.parents:p.error('Use fresh output outside capture')
    spectral.settings.envi_support_nonlowercase_params=True;im=spectral.open_image(str(hdr));w=wavelengths_nm(im);check_image(im,w)
    idx=[int(np.argmin(abs(w-v))) for v in (650,550,450)]
    mm=im.open_memmap(interleave='bip',writable=False);sy=max(1,(im.shape[0]+1599)//1600);sx=max(1,(im.shape[1]+799)//800)
    rgb=np.stack([np.asarray(mm[::sy,::sx,i],float) for i in idx],axis=-1)
    for j in range(3):
        z=rgb[...,j];lo,hi=np.nanpercentile(z,[2,98]);rgb[...,j]=np.clip((z-lo)/max(hi-lo,1e-9),0,1)
    out.mkdir(parents=True);Image.fromarray(np.uint8(np.nan_to_num(rgb)*255)).save(out/'raw_DN_preview.png')
    with (out/'wavelengths.csv').open('w',newline='') as fh:
        wr=csv.writer(fh);wr.writerow(['band_zero_based','wavelength_nm']);wr.writerows(enumerate(w))
    (out/'inventory.json').write_text(json.dumps(dict(shape=list(im.shape),header=str(hdr),preview_bands=idx,meaning='raw DN percentile display only'),indent=2))
    refs=sorted(str(x.name) for x in hdr.parent.glob('*.hdr'))
    (out/'capture_headers.json').write_text(json.dumps(refs,indent=2))
    picture=base64.b64encode((out/'raw_DN_preview.png').read_bytes()).decode()
    (out/'raw_review.html').write_text('<!doctype html><meta charset="utf-8"><title>Raw measured scan</title><style>body{font:16px system-ui;max-width:1100px;margin:auto}img{max-width:100%}</style><h1>'+html.escape(hdr.stem)+'</h1><p>Uncalibrated DN display, independent channel stretch. Original shape '+html.escape(str(im.shape))+'; preview sampling row stride '+str(sy)+', column stride '+str(sx)+'. Not a scientific calibrated image.</p><img src="data:image/png;base64,'+picture+'"><h2>Capture headers</h2><pre>'+html.escape('\n'.join(refs))+'</pre>')
    print(out/'raw_review.html')
if __name__=='__main__':main()
