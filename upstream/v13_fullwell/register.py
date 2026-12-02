"""Conservative three-strip registration on measured top-margin quicklooks."""
import numpy as np
from scipy.ndimage import gaussian_filter1d
from PIL import Image,ImageDraw
import pandas as pd

def register(rgb,rs,cs):
    y=np.median(np.asarray(rgb,float)[:,250//cs:700//cs].mean(2),axis=1)
    if len(y)<300 or rgb.shape[1]*cs<700: raise ValueError('Insufficient panel margin')
    y=gaussian_filter1d(y,3); g=gaussian_filter1d(y,5,order=1)
    best=None
    for d in range(round(190/rs),round(365/rs)+1):
        i=np.arange(round(.9*d),len(y)-round(1.7*d)); c=i+d//2
        if not len(i): continue
        good=(c-d>=0)&(c+d<len(y)); i=i[good];c=c[good]
        if not len(i):continue
        score=np.minimum(-g[i],g[i+d]); score=np.where(np.minimum(y[c-d],y[c+d])-y[c]>3,score,-np.inf)
        j=score.argmax(); k=(float(score[j]),int(i[j]),d)
        if best is None or k>best:best=k
    if best is None or best[0]<.5:raise ValueError(f'No confident dark-panel edge pair: {best}')
    s,i,d=best; center=(i+d/2)*rs-.02*d*rs; spacing=.96*d*rs; half=.045*spacing
    rows=[]
    for p,offset in [('grey50',-1),('dark_grey',0),('white',1)]:
        c=center+offset*spacing; lo=int(round(c-half));hi=int(round(c+half))
        if not 0<=lo<hi<=rgb.shape[0]*rs:raise ValueError('Strip out of image')
        rows.append(dict(panel=p,row0=lo,row1=hi,col0=250,col1=700,edge_score=s,spacing_native_px=spacing))
    return pd.DataFrame(rows)

def pixel_index(value):
    """Accept integer-valued CSV coordinates only; never truncate geometry."""
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f'Boolean pixel coordinate: {value!r}')
    n=float(value)
    if not np.isfinite(n) or not n.is_integer() or n<0:
        raise ValueError(f'Invalid non-integral pixel coordinate: {value!r}')
    return int(n)

def quicklook(im,top,w):
    top=pixel_index(top)
    if not 0<top<=im.shape[0]:raise ValueError(f'Panel margin bound {top} outside native rows {im.shape[0]}')
    rs=max(1,int(np.ceil(top/900)));cs=max(1,int(np.ceil(im.shape[1]/900)))
    mm=im.open_memmap(interleave='bip',writable=False);ix=[int(np.argmin(abs(w-v))) for v in (650,550,460)]
    x=np.asarray(mm[:top:rs,::cs,:][...,ix],np.float32);z=np.where(np.isfinite(x)&(x>=0)&(x<4095),x,np.nan)
    lo,hi=np.nanpercentile(z,[1,99]);f=np.rint(np.clip((np.nan_to_num(z,nan=lo)-lo)/max(hi-lo,1),0,1)*255).astype(np.uint8);f[(x==4095).any(-1)]=[255,0,0]
    return f,rs,cs

def overlay(rgb,rois,rs,cs,path):
    im=Image.fromarray(rgb);d=ImageDraw.Draw(im)
    for r in rois.itertuples():
        d.rectangle((r.col0/cs,r.row0/rs,(r.col1-1)/cs,(r.row1-1)/rs),outline='cyan',width=2);d.text((r.col0/cs,r.row0/rs),r.panel,fill='white',stroke_width=1,stroke_fill='black')
    im.save(path)
