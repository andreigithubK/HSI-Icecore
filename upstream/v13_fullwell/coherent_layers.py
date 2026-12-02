"""Coherent inclined-band search on calibrated linear signal; no forced quota.
Scores are robust empirical contrast scores, not calibrated p-values.
"""
import numpy as np
from scipy.ndimage import gaussian_filter1d, uniform_filter1d, maximum_filter1d
import time

FIELDS=['polarity','response_calibrated_units','angle_image_deg','intercept_y_px','center_x_px','sigma_rows_native_px','flank_offset_rows_native_px','usable_column_fraction','positive_column_fraction','left_response','middle_response','right_response','score','block_agreement','trace_span_px','x0_px','x1_px','y0_px','y1_px','rank_within_polarity','candidate_id','near_stronger_opposite_contrast','review_status']

def search_coherent(signal,valid,depth_step_m,*,threshold=3.5,edge_m=.025,progress=True,min_agreement=6,guide=None):
    t=time.monotonic();signal=np.asarray(signal);valid=np.asarray(valid,bool)&np.isfinite(signal)
    if not (0<threshold and 1<=min_agreement<=8 and edge_m>=0):raise ValueError("Invalid search criteria")
    if signal.ndim!=2 or valid.shape!=signal.shape or not depth_step_m>0:raise ValueError('Invalid layer source or depth step')
    h,w=signal.shape;xc=(w-1)/2
    # Downsample by local area averaging (never fill invalid pixels); preserve native slope coordinates.
    dy=4;dx=2;nh=h//dy;nw=w//dx
    if nw<25 or nh<70:raise ValueError('Insufficient layer search geometry')
    v=valid[:nh*dy,:nw*dx].reshape(nh,dy,nw,dx);z=np.where(v,signal[:nh*dy,:nw*dx].reshape(nh,dy,nw,dx),0).sum((1,3));n=v.sum((1,3));z=np.divide(z,n,out=np.zeros_like(z,dtype=np.float32),where=n>0);mask=n>=.75*dy*dx
    ys=np.arange(nh);xs=np.arange(nw)*dx+(dx-1)/2;yc=(dy-1)/2
    use=np.flatnonzero((xs>=.07*w)&(xs<=.93*w));xs=xs[use];z=z[:,use];mask=mask[:,use]
    # Eight independent spatial blocks; require at least 7 coherent blocks across both flanks.
    groups=np.array_split(np.arange(len(xs)),8);col=np.arange(len(xs))[None,:]
    # Dense intercept/slope grid, with maximum 75 degree native image slope; include zero.
    maxshift=np.tan(np.deg2rad(75))*(xs[-1]-xs[0])/dy;step=3.; shifts=np.arange(-int(maxshift//step),int(maxshift//step)+1)*step
    scales=(2.,4.,8.,16.,24.,32.);edge=edge_m/depth_step_m;recs=[];last=t
    for j,shift in enumerate(shifts):
        slope=shift*dy/(xs[-1]-xs[0]);off=np.rint(slope*(xs-xc)/dy).astype(int);Y=ys[:,None]+off[None,:];inside=(Y>=0)&(Y<nh);Y=np.clip(Y,0,nh-1);ok=inside&mask[Y,col];a=z[Y,col]
        bm=[];bn=[]
        for g in groups:
            cnt=ok[:,g].sum(1);bm.append(np.where(ok[:,g],a[:,g],0).sum(1));bn.append(cnt)
        bm=np.asarray(bm,dtype=np.float32).T;bn=np.asarray(bn,dtype=np.float32).T;den=bn.sum(1);trace_y=ys*dy+yc;left=trace_y+slope*(xs[0]-xc);right=trace_y+slope*(xs[-1]-xc)
        for sig in scales:
            offset=int(round(3*sig));sn=gaussian_filter1d(bn,sig,axis=0);sf=gaussian_filter1d(bm,sig,axis=0)/np.maximum(sn,1e-6)
            # Each of the two flanks must agree in sign; guards against step edges and one-sided lobes.
            l=np.roll(sf,offset,axis=0)-sf;r=np.roll(sf,-offset,axis=0)-sf;diff=(l+r)*.5
            good=(sn>=.65*np.array([len(g) for g in groups])) & (np.roll(sn,offset,axis=0)>=.65*np.array([len(g) for g in groups])) & (np.roll(sn,-offset,axis=0)>=.65*np.array([len(g) for g in groups]))
            enough=good.sum(1)>=min_agreement; interior=(np.minimum(left,right) >= edge+offset*dy+3*sig*dy)&(np.maximum(left,right)<h-edge-offset*dy-3*sig*dy)&enough
            if interior.sum()<50:continue
            avg=np.divide(np.where(good,diff,0).sum(1),good.sum(1),out=np.zeros(nh),where=good.sum(1)>0)
            center=np.median(avg[interior]);mad=max(1e-10,1.4826*np.median(np.abs(avg[interior]-center)))
            # Local RMS of globally winsorized residuals increases threshold in heterogeneous ice.
            resid=avg-center;local=np.sqrt(uniform_filter1d(np.where(interior,np.minimum(resid**2,(4*mad)**2),mad**2),size=min(max(151,int(18*sig)//2*2+1),nh//2*2-1),mode='nearest'));noise=np.maximum(mad*.75,local)
            for sign,pol in [(1,'dark_band'),(-1,'bright_seam_or_band')]:
                resp=sign*avg;score=sign*resid/noise;agree=((sign*l>0)&(sign*r>0)&good).sum(1);peaks=(score==maximum_filter1d(score,size=max(3,int(sig)*2+1)))&interior&(score>=threshold)&(agree>=min_agreement)&(resp>0)
                if guide is not None:
                    # Expected endpoints refer to the full native ROI width. Restrict the diagnostic
                    # to the annotated neighborhood; never add these to blind detections.
                    y0=trace_y-slope*xc;y1=trace_y+slope*(w-1-xc)
                    peaks &= (np.abs(y0-guide['left_row'])<=guide['tolerance_rows']) & (np.abs(y1-guide['right_row'])<=guide['tolerance_rows']) & (pol==guide['polarity'])
                for k in np.flatnonzero(peaks):
                    blocks=sign*diff[k];recs.append(dict(polarity=pol,response_calibrated_units=float(resp[k]),angle_image_deg=float(np.rad2deg(np.arctan(slope))),intercept_y_px=float(trace_y[k]),center_x_px=float(xc),sigma_rows_native_px=float(sig*dy),flank_offset_rows_native_px=float(offset*dy),usable_column_fraction=float(den[k]/len(xs)),positive_column_fraction=float(agree[k]/8),left_response=float(blocks[:3].mean()),middle_response=float(blocks[3:5].mean()),right_response=float(blocks[5:].mean()),score=float(score[k]),block_agreement=int(agree[k]),trace_span_px=float(xs[-1]-xs[0]),x0_px=float(xs[0]),x1_px=float(xs[-1]),y0_px=float(left[k]),y1_px=float(right[k])))
        now=time.monotonic()
        if progress and (now-last>=10 or j==len(shifts)-1):print(f'[COHERENT LAYERS] angles={j+1}/{len(shifts)} elapsed={now-t:.1f}s ETA={(now-t)*(len(shifts)-j-1)/(j+1):.1f}s',flush=True);last=now
    selected=[]
    for q in sorted(recs,key=lambda v:v['score'],reverse=True):
        # Duplicate suppression uses both endpoint positions, not only center depth.
        if any(q['polarity']==a['polarity'] and max(abs(q['y0_px']-a['y0_px']),abs(q['y1_px']-a['y1_px'])) <= max(24,2*q['sigma_rows_native_px'],2*a['sigma_rows_native_px']) for a in selected):continue
        selected.append(q)
    for i,q in enumerate(selected):
        q['near_stronger_opposite_contrast']=any(a['polarity']!=q['polarity'] and a['score']>1.3*q['score'] and max(abs(q['y0_px']-a['y0_px']),abs(q['y1_px']-a['y1_px']))<=1.5*max(q['flank_offset_rows_native_px'],a['flank_offset_rows_native_px']) for a in selected)
        q['review_status']='guided_review_only' if guide is not None else ('possible_side_lobe' if q['near_stronger_opposite_contrast'] else ('narrow_trace_review' if q['trace_span_px']<140 else 'coherent_candidate_not_geological_confirmation'))
        q['rank_within_polarity']=sum(a['polarity']==q['polarity'] for a in selected[:i+1]);q['candidate_id']=('D' if q['polarity']=='dark_band' else 'B')+str(q['rank_within_polarity'])
    return selected,dict(algorithm='coherent_multiscale_v1',threshold=threshold,edge_m=edge_m,block_agreement_min=min_agreement,block_count=8,scales_sigma_px=[s*dy for s in scales],flank_offset_sigma=3,angular_extent_deg=75,angle_count=len(shifts),score_definition='local winsorized RMS with robust per-slope scale floor; exploratory, not p-value',native_shape=[h,w],candidate_count=len(selected),guided=guide is not None,search_mode='annotation_constrained' if guide is not None else 'blind')


BENCHMARK_ID='HSIUM-2162'
# Screenshot reference: line endpoints extrapolated to full width, approximate.
BENCHMARK_LEFT_M=310.3476
BENCHMARK_RIGHT_M=310.4685
BENCHMARK_TOL_M=.010

def guide_for(dataid,top,step):
    if dataid!=BENCHMARK_ID:return None
    return dict(left_row=(BENCHMARK_LEFT_M-top)/step,right_row=(BENCHMARK_RIGHT_M-top)/step,tolerance_rows=BENCHMARK_TOL_M/step,polarity='dark_band')

def matches_guide(row,guide,width):
    if guide is None or row['polarity']!=guide['polarity']:return False
    slope=np.tan(np.deg2rad(row['angle_image_deg']));y=row['intercept_y_px'];x=row['center_x_px'];tol=guide['tolerance_rows']
    return bool(abs(y-slope*x-guide['left_row'])<=tol and abs(y+slope*(width-1-x)-guide['right_row'])<=tol)

def benchmark(signal,valid,top,step,rows,dataid):
    guide=guide_for(dataid,top,step)
    if guide is None:return None,[]
    blind=[x for x in rows if matches_guide(x,guide,signal.shape[1])]
    guided,_=search_coherent(signal,valid,step,threshold=2.,guide=guide,progress=False)
    return dict(DataID=dataid,expected_left_m=BENCHMARK_LEFT_M,expected_right_m=BENCHMARK_RIGHT_M,tolerance_m=BENCHMARK_TOL_M,automatic_match_count=len(blind),guided_match_count=len(guided),status='AUTOMATIC_MATCH' if blind else ('GUIDED_ONLY' if guided else 'NOT_RECOVERED'),guide_threshold=2.,blind_threshold=3.5),guided
