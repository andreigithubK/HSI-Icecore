#!/usr/bin/env python3
"""Build a compact, export-free public viewer from a completed RC4 live HTML.
No raw HSI processing; the entire non-image payload is preserved.
"""
import argparse, base64, hashlib, io, json, re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from PIL import Image

MARKER='<script id="data" type="application/json">'
EXPORT_IDS=('rawcsv','optcsv','medcsv','layercsv','sectioncsv','spectrumcsv','invcsv')

def split_html(text):
    if text.count(MARKER)!=1: raise ValueError('Expected exactly one RC4 data block')
    head,rest=text.split(MARKER,1)
    data,tail=rest.split('</script>',1)
    return head,json.loads(data),tail

def nonimage_digest(data):
    copy={**data,'sections':[{k:v for k,v in s.items() if k not in ('hdr','background')} for s in data['sections']]}
    return hashlib.sha256(json.dumps(copy,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()

def strip_exports(head,tail):
    for name in EXPORT_IDS:
        pat=r'<button\b[^>]*\bid="'+name+r'"[^>]*>.*?</button>'
        head,n=re.subn(pat,'',head,flags=re.S)
        if n!=1: raise ValueError('Expected one export button: '+name)
        # All seven handlers are adjacent expression-bodied assignments in the original template.
        # Stop at the next DOM assignment or the subsequent score setup, not semicolons in strings.
        pat=r"\$\('"+name+r"'\)\.onclick=.*?;(?=\$\('|let maxScore)"
        tail,n=re.subn(pat,'',tail,flags=re.S)
        if n!=1: raise ValueError('Expected one export handler: '+name)
    tail,n=re.subn(r'function download\(name,header,rows\).*?(?=function inventory\(\))','',tail,flags=re.S)
    if n!=1: raise ValueError('Expected one download helper block')
    if any(f"$(' {k}')".replace(' ','') in tail for k in EXPORT_IDS) or 'rawCsv(' in tail or 'function download(' in tail or 'text/csv' in tail:
        raise ValueError('Remaining CSV export code')
    head=head.replace('<title>RC4 · independent full-well viewer</title>','<title>RC4 · public full-well viewer</title>')
    head=head.replace('<h1>RC4 · full-well ice-core profiles</h1>','<h1>RC4 · full-well ice-core profiles</h1><p class="muted">Public viewer · measured image derivatives · interactive visualization only</p>',1)
    return head,tail

def compact(section, size, quality):
    result=dict(section)
    for k in ('hdr','background'):
        uri=section.get(k)
        if not uri: raise ValueError(f"Missing {k}: {section['id']}")
        if not uri.startswith('data:image/'): raise ValueError('Expected embedded image')
        with Image.open(io.BytesIO(base64.b64decode(uri.split(',',1)[1],validate=True))) as src:
            src.load();im=src.convert('RGB');im.thumbnail(size,Image.Resampling.LANCZOS)
            out=io.BytesIO();im.save(out,'JPEG',quality=quality,optimize=True)
        result[k]='data:image/jpeg;base64,'+base64.b64encode(out.getvalue()).decode('ascii')
    return result

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('source',type=Path);ap.add_argument('output',type=Path);ap.add_argument('--workers',type=int,default=12);ap.add_argument('--max-width',type=int,default=220);ap.add_argument('--max-height',type=int,default=2000);ap.add_argument('--quality',type=int,default=78);a=ap.parse_args()
    if a.output.exists() or a.workers<1 or min(a.max_width,a.max_height)<1 or not 1<=a.quality<=95:ap.error('Fresh output and valid compression parameters required')
    head,data,tail=split_html(a.source.read_text(encoding='utf8'))
    if data.get('preview') or not data.get('sections'):raise ValueError('Use the completed live viewer, not the compact preview')
    head,tail=strip_exports(head,tail);digest=nonimage_digest(data)
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        data['sections']=list(pool.map(lambda s:compact(s,(a.max_width,a.max_height),a.quality),data['sections']))
    if nonimage_digest(data)!=digest: raise ValueError('Non-image payload changed')
    html=head+MARKER+json.dumps(data,separators=(',',':'),allow_nan=False).replace('<','\\u003c')+'</script>'+tail
    b=html.encode('utf8')
    if len(b)>=95*2**20:raise ValueError('Public file exceeds 95 MiB; use smaller image bounds')
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open('xb') as f:f.write(b)
    print(json.dumps(dict(status='PASS',sections=len(data['sections']),images=2*len(data['sections']),removed_csv_controls=len(EXPORT_IDS),nonimage_sha256=digest,bytes=len(b),source_bytes=a.source.stat().st_size,source_sha256=hashlib.file_digest(a.source.open('rb'),'sha256').hexdigest(),public_sha256=hashlib.sha256(b).hexdigest(),image_max_px=[a.max_width,a.max_height],jpeg_quality=a.quality),indent=2))
if __name__=='__main__':main()
