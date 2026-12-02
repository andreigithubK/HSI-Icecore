"""Offline measured-image report, with real image data and physical-depth trace overlays."""
import base64,html,io,json,math
from pathlib import Path
import numpy as np,pandas as pd
from PIL import Image,ImageDraw
from coherent_layers import BENCHMARK_ID,BENCHMARK_LEFT_M,BENCHMARK_RIGHT_M,guide_for,matches_guide

def uri(im):
    f=io.BytesIO();im.convert('RGB').save(f,format='JPEG',quality=88,subsampling=0);return 'data:image/jpeg;base64,'+base64.b64encode(f.getvalue()).decode()

def trace(im,rows,top,step,lo,hi,with_lines=True,width=275,height=1000,annotation=False):
    """Exact zero-based native row coordinates over real HDR, no intensity transformations."""
    h,w=im.height,im.width
    r0=max(0,int(math.floor((lo-top)/step)));r1=min(h,int(math.ceil((hi-top)/step)))
    if r1<=r0:raise ValueError('Empty crop')
    height=min(height,max(150,round((r1-r0)*.6)))
    out=Image.new('RGB',(width+85,height+32),'white');out.paste(im.crop((0,r0,w,r1)).resize((width,height),Image.Resampling.LANCZOS),(80,15));d=ImageDraw.Draw(out)
    xx=lambda x:80+x/w*width; yy=lambda y:15+(y-r0)/(r1-r0)*height
    for y in np.linspace(r0,r1,6):
        d.text((2,yy(y)-5),f'{top+y*step:.3f} m',fill='#233746')
    if with_lines:
        for q in rows:
            if max(q['y0_px'],q['y1_px'])<r0 or min(q['y0_px'],q['y1_px'])>=r1:continue
            color='#00eaff' if q['polarity']=='dark_band' else '#ffbd3f'
            # Draw on a clipped overlay so steep traces cannot cross the depth labels.
            layer=Image.new('RGBA',(width,height));ld=ImageDraw.Draw(layer)
            ld.line([(xx(q['x0_px'])-80,yy(q['y0_px'])-15),(xx(q['x1_px'])-80,yy(q['y1_px'])-15)],fill=color,width=2)
            out.paste(layer,(80,15),layer)
        if annotation:
            ld=ImageDraw.Draw(out);ld.line([(xx(0),yy((BENCHMARK_LEFT_M-top)/step)),(xx(w-1),yy((BENCHMARK_RIGHT_M-top)/step))],fill='#f4e64b',width=2)
    return out

def build(out,items,kind):
    out=Path(out);out.mkdir(exist_ok=True,parents=True)
    summary=[dict(DataID=i['id'],section=i['section'],status=i.get('status','OK'),automatic=len(i.get('rows',[])),guided=len(i.get('guided',[]))) for i in items]
    body=['<!doctype html><html lang="en"><meta charset="utf-8"><title>RC4 coherent tilted-layer review</title><style>body{font:15px/1.5 system-ui;margin:25px auto;padding:0 18px;max-width:1300px;color:#233746}img{max-width:100%;height:auto}section{border-top:1px solid #b9c6ce;padding:15px 0}table{border-collapse:collapse;font-size:13px}td,th{padding:5px 8px;border-bottom:1px solid #d5dfe5}details{margin:8px 0}.pair{display:flex;gap:16px;flex-wrap:wrap}.pair div{flex:0 1 auto}</style><h1>RC4 · coherent tilted-band detector</h1>',f'<p>{html.escape(kind)}</p><p>Automatic candidates: {sum(x["automatic"] for x in summary)}. No fixed quota. Cyan = dark candidate; amber = bright candidate; yellow = user-marked benchmark. Red pixels in the primary HDR are saturation flags, not layer candidates. Robust contrast score is exploratory, not a probability of false alarm. The annotated band is a development control, not held-out validation.</p>',pd.DataFrame(summary).to_html(index=False)]
    for i in items:
        if not i.get('image'):continue
        if i['id']==BENCHMARK_ID:
            im=Image.open(i['image']).convert('RGB');b=i.get('benchmark') or {};g=[q for q in i.get('rows',[]) if matches_guide(q,guide_for(i['id'],i['top'],i['step']),im.width)]
            body+=['<h2>Mandatory positive control · section 322</h2><p>'+html.escape(json.dumps(b))+'</p><div class="pair">',f'<div><p>Actual HDR · no trace</p><img src="{uri(trace(im,[],i["top"],i["step"],310.28,310.54,False,width=365,height=660))}"></div>',f'<div><p>Yellow: user mark; cyan: blind automatic match (if any)</p><img src="{uri(trace(im,g,i["top"],i["step"],310.28,310.54,True,width=365,height=660,annotation=True))}"></div>','</div>']
            if g:body.append(pd.DataFrame(g)[['score','block_agreement','angle_image_deg','intercept_y_px','review_status']].to_html(index=False))
            break
    for i in items:
        if not i.get('image'):continue
        rows=i['rows'];im=Image.open(i['image']).convert('RGB');top=i['top'];step=i['step'];source=im.height*step+top
        body.append(f'<section><h2>{html.escape(i["section"])} · {html.escape(i["id"])} · {len(rows)} automatic candidates</h2><details><summary>Show actual full ROI and matching overlays</summary><div class="pair">')
        for mode in [False,True]:body.append(f'<div><p>{"Candidate traces" if mode else "Original measured HDR"}</p><img loading="lazy" src="{uri(trace(im,rows,top,step,top,source,mode,width=260,height=1400))}"></div>')
        body.append('</div></details>')
        if rows:
            d=pd.DataFrame(rows);d['depth_center_m']=top+d.intercept_y_px*step;body.append(d[['candidate_id','polarity','depth_center_m','angle_image_deg','score','block_agreement','trace_span_px','detection_route','log_score','texture_score','review_status']].round(4).to_html(index=False))
        else:body.append('<p>No automatic candidate met the criteria.</p>')
        body.append('</section>')
    p=out/'coherent_layer_measured_review.html';p.write_text(''.join(body)+'</html>');return p
