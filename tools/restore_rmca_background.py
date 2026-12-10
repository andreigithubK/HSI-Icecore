#!/usr/bin/env python3
"""Restore RC4 v6.1 display-only background controls, without changing embedded data."""
import argparse, hashlib, json, re
from pathlib import Path

CONTROL='''<label>Background display<select id="background-mode"><option value="stretch" selected>Contrast stretch</option><option value="original">Original Telea</option><option value="layers">Local layer contrast</option></select></label><label>Background gamma<select id="background-gamma"><option value="1">1.0 · linear</option><option value="0.65" selected>0.65 · brighter</option><option value="0.45">0.45 · strong lift</option></select></label>'''
NOTE='''<p class="muted">Background display only: section-wide 2–98% contrast stretch with gamma; local layer contrast uses 60 mm axial trend removal and nominal 5 mm transverse × 1.5 mm axial smoothing (100 µm transverse pitch). Image derivatives limit effective resolution. Neither mode changes calibrated spectra, bubble profiles, layer scores or HDR traces.</p>'''
JS='''// RC4 v6.1 background display enhancement, independent of scientific data.
let backgroundEnhancedCache=null;
function bgQuantile(a,q){const stride=Math.max(1,Math.floor(a.length/50000)),v=[];for(let i=0;i<a.length;i+=stride)v.push(a[i]);v.sort((x,y)=>x-y);return v[Math.floor(q*(v.length-1))]}
function bgBoxAxis(a,w,h,r,vertical){const out=new Float32Array(a.length),n=vertical?h:w,lines=vertical?w:h;r=Math.min(Math.max(0,r),n-1);const idx=(l,i)=>vertical?i*w+l:l*w+i;for(let l=0;l<lines;l++){let sum=0;for(let i=0;i<=r;i++)sum+=a[idx(l,i)];for(let i=0;i<n;i++){const lo=Math.max(0,i-r),hi=Math.min(n-1,i+r);out[idx(l,i)]=sum/(hi-lo+1);if(i-r>=0)sum-=a[idx(l,i-r)];if(i+r+1<n)sum+=a[idx(l,i+r+1)]}}return out}
function bgEnhanceValues(a,w,h,depthMm,nativeW,mode,gamma){let signal=a;if(mode==='layers'){const ry=Math.max(1,Math.round(h/depthMm*.75)),rx=Math.max(1,Math.round(w/(nativeW*.1)*2.5));signal=bgBoxAxis(bgBoxAxis(a,w,h,rx,false),w,h,ry,true);const trend=bgBoxAxis(signal,w,h,Math.max(1,Math.round(h/depthMm*30)),true);signal=signal.map((v,i)=>v-trend[i]);const scale=Math.max(1,bgQuantile(signal.map(Math.abs),.97));return signal.map(v=>Math.round(127.5+127.5*Math.max(-1,Math.min(1,v/scale))))}const lo=bgQuantile(signal,.02),hi=bgQuantile(signal,.98);if(hi<=lo)return a;return signal.map(v=>Math.round(255*Math.pow(Math.max(0,Math.min(1,(v-lo)/(hi-lo))),gamma)))}
function displayedBackground(s,im){const mode=$('background-mode').value,gamma=Number($('background-gamma').value);if(mode==='original')return im;const key=[s.id,mode,gamma].join(':');if(backgroundEnhancedCache?.key===key)return backgroundEnhancedCache.canvas;const cv=document.createElement('canvas');cv.width=im.naturalWidth;cv.height=im.naturalHeight;const c=cv.getContext('2d',{willReadFrequently:true});c.drawImage(im,0,0);const data=c.getImageData(0,0,cv.width,cv.height),a=new Float32Array(cv.width*cv.height);for(let i=0;i<a.length;i++)a[i]=data.data[i*4];const enhanced=bgEnhanceValues(a,cv.width,cv.height,(s.d1-s.d0)*1000,s.width,mode,gamma);for(let i=0;i<a.length;i++)data.data[i*4]=data.data[i*4+1]=data.data[i*4+2]=enhanced[i];c.putImageData(data,0,0);backgroundEnhancedCache={key,canvas:cv};return cv}
'''
MARK='<script id="data" type="application/json">'
def replace_once(s,old,new):
    if s.count(old)!=1: raise ValueError('Expected unique source anchor: '+old[:100])
    return s.replace(old,new,1)
def patch_parts(head,tail):
    if 'id="background-mode"' in head: raise ValueError('Already patched')
    anchor='<label><span>Layer traces</span>'
    head=replace_once(head,anchor,CONTROL+anchor)
    head=replace_once(head,'<figcaption>Telea background · display only</figcaption>','<figcaption id="bg-caption">Telea background · display only</figcaption>')
    head=replace_once(head,'<h3>Measured section spectrum</h3>',NOTE+'<h3>Measured section spectrum</h3>')
    tail=replace_once(tail,'async function drawImg(',JS+'async function drawImg(')
    tail=replace_once(tail,'if(version!==renderVersion)return;let fraction=',"if(version!==renderVersion)return;if(id==='background')im=displayedBackground(s,im);let fraction=")
    tail=replace_once(tail,"$('bgfig').hidden=!s.background;", "$('bgfig').hidden=!s.background;$('background-mode').disabled=!s.background;$('background-gamma').disabled=!s.background||$('background-mode').value!=='stretch';text('bg-caption','Telea · '+$('background-mode').selectedOptions[0].textContent+($('background-mode').value==='stretch'?' · γ '+$('background-gamma').value:''));")
    tail=replace_once(tail,"for(let id of ['span','traces'])$(id).onchange=detail;", "for(let id of ['span','traces','background-mode','background-gamma'])$(id).onchange=detail;")
    return head,tail

def patch(text):
    if text.count(MARK)!=1: raise ValueError('Missing or duplicate data marker')
    head,rest=text.split(MARK,1);data,tail=rest.split('</script>',1)
    head,tail=patch_parts(head,tail)
    return head+MARK+data+'</script>'+tail,hashlib.sha256(data.encode()).hexdigest()

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('source',type=Path);ap.add_argument('output',type=Path);a=ap.parse_args()
    if a.output.exists():ap.error('Choose a fresh output file')
    out,digest=patch(a.source.read_text(encoding='utf8'));a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open('x',encoding='utf8') as f:f.write(out)
    print(json.dumps(dict(status='PASS',embedded_payload_sha256=digest,bytes=a.output.stat().st_size,output=str(a.output)),indent=2))
if __name__=='__main__':main()
