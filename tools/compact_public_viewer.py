#!/usr/bin/env python3
"""Create an embedded, web-size RC4 viewer from an existing approved measured HTML.
No scientific data are recalculated; full numeric payloads are preserved.
"""
import argparse, base64, io, json, re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from PIL import Image

def compact_source(src, workers):
    match = re.search(r'<script id="linked-data"[^>]*>(.*?)</script>', src, re.S)
    if not match:
        raise ValueError("Missing linked-data")
    data = json.loads(match[1])
    def compact(item):
        did, v = item
        if not v[0].startswith('data:image/'):
            raise ValueError("An embedded source viewer is required")
        with Image.open(io.BytesIO(base64.b64decode(v[0].split(',',1)[1]))) as im:
            im = im.convert('RGB')
        im.thumbnail((180,1600), Image.Resampling.LANCZOS)
        b = io.BytesIO()
        im.save(b, 'JPEG', quality=78, optimize=True)
        return did, ['data:image/jpeg;base64,' + base64.b64encode(b.getvalue()).decode(), v[1] + ' · web-size derivative']
    for key in ('images','backgrounds'):
        if key in data:
            with ThreadPoolExecutor(max_workers=workers) as pool:
                data[key] = dict(pool.map(compact, data[key].items()))
    out = src[:match.start(1)] + json.dumps(data, separators=(',',':')).replace('<','\\u003c') + src[match.end(1):]
    banner = 'Public measured RC4 viewer. Web-size registered image derivatives; full measured numerical profiles retained.'
    out = re.sub(r'<body[^>]*>', lambda m:m[0]+'<aside style="background:#e8eef3;color:#173340;padding:12px 20px;font:14px system-ui">'+banner+'</aside>',out,count=1)
    for k in ('profile-data','optical-data','crop-data'):
        pat = r'<script id="'+k+r'"[^>]*>(.*?)</script>'
        if re.search(pat,src,re.S)[1] != re.search(pat,out,re.S)[1]:
            raise ValueError("Numerical payload changed: "+k)
    return out, len(data.get('images',{})), len(data.get('backgrounds',{}))

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('source',type=Path)
    ap.add_argument('output',type=Path)
    ap.add_argument('--workers',type=int,default=12)
    args=ap.parse_args()
    if args.output.exists():ap.error("Choose a fresh output path")
    if args.workers<1:ap.error("Positive worker count required")
    out,hdr,bg=compact_source(args.source.read_text(encoding='utf8'),args.workers)
    size=len(out.encode('utf8'))
    if size>=95*2**20:ap.error("Result exceeds 95 MiB; use directory-mode assets instead")
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with args.output.open('x',encoding='utf8') as f:f.write(out)
    print(f"PASS {hdr} HDR, {bg} backgrounds, {size/2**20:.2f} MiB")
if __name__=='__main__':main()
