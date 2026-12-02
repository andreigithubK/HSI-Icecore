"""Layer screening using native linear intensity and corroborating dark-band cues.
No location or DataID is used in blind search. Scores are empirical, not p-values.
"""
import time
import numpy as np
from scipy.ndimage import uniform_filter
from coherent_layers import search_coherent as legacy_search, guide_for, matches_guide, FIELDS as BASE_FIELDS
FIELDS=BASE_FIELDS+['detection_route','log_score','texture_score','cue_endpoint_mismatch_px','log_block_agreement','texture_block_agreement']

def endpoint_distance(a,b):
    return max(abs(a['y0_px']-b['y0_px']),abs(a['y1_px']-b['y1_px']))

def texture_cues(signal,valid):
    s=np.asarray(signal,np.float32);v=np.asarray(valid,bool)&np.isfinite(s)&(s>0)
    if not v.any():return np.zeros_like(s),v,np.zeros_like(s),v.copy()
    med=float(np.median(s[v]));x=np.zeros_like(s)
    # log relative to one scalar for numerical conditioning; no section-based display scaling.
    x[v]=np.log(np.maximum(s[v],med*.05)/med)
    n=uniform_filter(v.astype(np.float32),9,mode='reflect')
    m=uniform_filter(x,9,mode='reflect')/np.maximum(n,1e-6)
    m2=uniform_filter(x*x,9,mode='reflect')/np.maximum(n,1e-6)
    tex=np.maximum(m2-m*m,0)
    return x,v,tex,v&(n>=.95)

def search_layers(signal,valid,depth_step_m,*,threshold=3.5,edge_m=.025,progress=True,min_agreement=6):
    t=time.monotonic();signal=np.asarray(signal);valid=np.asarray(valid,bool)&np.isfinite(signal)
    if threshold<2:raise ValueError('Strong route threshold must be >=2')
    if progress:print('[LAYER CUE 1/3] Linear contrast',flush=True)
    linear,cfg=legacy_search(signal,valid,depth_step_m,threshold=2.,edge_m=edge_m,progress=progress,min_agreement=min_agreement)
    x,v,tex,tv=texture_cues(signal,valid)
    if progress:print('[LAYER CUE 2/3] Log brightness',flush=True)
    logs,_=legacy_search(x,v,depth_step_m,threshold=2.4,edge_m=edge_m,progress=progress,min_agreement=min_agreement)
    if progress:print('[LAYER CUE 3/3] Local log texture variance',flush=True)
    textures,_=legacy_search(tex,tv,depth_step_m,threshold=2.4,edge_m=edge_m,progress=progress,min_agreement=min_agreement)
    logs=[q for q in logs if q['polarity']=='dark_band'];textures=[q for q in textures if q['polarity']=='dark_band']
    tol=12.;out=[]
    for a in linear:
        strong=a['score']>=threshold;match=None
        if a['polarity']=='dark_band':
            for b in logs:
                ab=endpoint_distance(a,b)
                if ab>tol:continue
                for c in textures:
                    distance=max(ab,endpoint_distance(a,c),endpoint_distance(b,c))
                    if distance>tol:continue
                    key=(min(b['score'],c['score']),-distance)
                    if match is None or key>match[0]:match=(key,b,c,distance)
        if not strong and match is None:continue
        q=dict(a);q.update(detection_route='strong_linear' if strong else 'weak_dark_multicue',log_score=None,texture_score=None,cue_endpoint_mismatch_px=None,log_block_agreement=None,texture_block_agreement=None)
        if match:
            _,b,c,d=match;q.update(log_score=b['score'],texture_score=c['score'],cue_endpoint_mismatch_px=d,log_block_agreement=b['block_agreement'],texture_block_agreement=c['block_agreement'])
        out.append(q)
    # Deduplication already done by the original linear search. Recompute flags from accepted rows only.
    for i,q in enumerate(out):
        q['near_stronger_opposite_contrast']=any(a['polarity']!=q['polarity'] and a['score']>1.3*q['score'] and endpoint_distance(q,a)<=1.5*max(q['flank_offset_rows_native_px'],a['flank_offset_rows_native_px']) for a in out)
        q['review_status']='possible_side_lobe' if q['near_stronger_opposite_contrast'] else ('narrow_trace_review' if q['trace_span_px']<140 else 'coherent_candidate_not_geological_confirmation')
        q['rank_within_polarity']=sum(a['polarity']==q['polarity'] for a in out[:i+1]);q['candidate_id']=('D' if q['polarity']=='dark_band' else 'B')+str(q['rank_within_polarity'])
    cfg.update(algorithm='coherent_linear_plus_dark_multicue_v2',threshold=threshold,weak_linear_threshold=2.,weak_log_threshold=2.4,weak_texture_threshold=2.4,texture_window_px=9,texture_valid_fraction=.95,cue_endpoint_tolerance_px=tol,candidate_count=len(out),strong_count=sum(q['detection_route']=='strong_linear' for q in out),weak_count=sum(q['detection_route']=='weak_dark_multicue' for q in out),note='Development thresholds; correlated cues, not independent significance tests. Bright features use original linear route.',elapsed_s=time.monotonic()-t)
    if progress:print(f'[LAYER CUES DONE] strong={cfg["strong_count"]} additional weak dark={cfg["weak_count"]} elapsed={cfg["elapsed_s"]:.1f}s',flush=True)
    return out,cfg

def benchmark(signal,valid,top,step,rows,dataid):
    # Annotation is consulted only AFTER the full blind search completes.
    guide=guide_for(dataid,top,step)
    if guide is None:return None,[]
    blind=[x for x in rows if matches_guide(x,guide,signal.shape[1])]
    return dict(DataID=dataid,expected_left_m=top+guide['left_row']*step,expected_right_m=top+guide['right_row']*step,tolerance_m=guide['tolerance_rows']*step,automatic_match_count=len(blind),guided_match_count=0,status='AUTOMATIC_MATCH' if blind else 'NOT_RECOVERED',note='Development benchmark used in choosing cue thresholds; not independent validation.'),[]
