"""Review and refit the clipped projected width of the posterior post.
Study-specific endpoint sampling, held constant across the comparison.
"""
from plate_trace import *
import hashlib
from functools import lru_cache
from height_surface import sizes
@lru_cache(None)
def pixel():
    m=json.loads((SRC/'aperture.json').read_bytes())
    b=(SRC/'aperture.txt').read_bytes()
    assert hashlib.sha256(b).hexdigest()==m['mask_sha256']
    a=np.array([list(t) for t in b.decode('ascii').splitlines()],dtype='int8')
    A=np.zeros((111,1233),dtype='int8')
    A[m['y0']:,m['x0']:]=a
    v=pd.read_csv(R/'data/source/mount_route.csv').iloc[:12]
    t=pd.read_csv(SRC/'mount_pixels.csv')
    return A,v,t
def rows_for(j,threshold=3,bridge=0):
    a,v,t=pixel()
    r=v.iloc[j]
    rows=[]
    for z in t[t.guide==j].itertuples():
        row=a[z.y]>=threshold
        lo,hi=r.window_left,r.window_right
        anchor=np.flatnonzero(row[lo:hi])+lo
        if threshold==3:
            assert anchor[0]==z.left and anchor[-1]==z.right and len(anchor)==z.foreground
        a0=dict(guide=j,y=z.y,threshold=threshold,bridge=bridge,original_left=z.left,original_right=z.right,
                original_span=z.width,left_reaches=bool(row[lo] and row[lo-1]),right_reaches=bool(row[hi-1]and row[hi]))
        if len(anchor)==0:
            rows.append(dict(**a0,usable=False,reason='empty'));continue
        c=int(anchor[np.argmin(abs(anchor-np.median(anchor)))])
        fg=np.flatnonzero(row)
        u=np.searchsorted(fg,c)
        i=h=u
        while i and fg[i]-fg[i-1]<=bridge+1:i-=1
        while h+1<len(fg)and fg[h+1]-fg[h]<=bridge+1:h+=1
        lo1,hi1=map(int,(fg[i],fg[h]))
        # The boundary to each adjacent visual guide must include background.
        ok=lo1>int(v.iloc[j-1].tip_x_visual)+1 and hi1<int(v.iloc[j+1].tip_x_visual)-1
        rows.append(dict(**a0,usable=ok,reason='ok'if ok else'joined',left=lo1,right=hi1,span=hi1-lo1+1,
                         foreground=h-i+1,center=c))
    return pd.DataFrame(rows)
def fit(bars,j,threshold=3,bridge=0,trim=False):
    a,v,t=pixel()
    ref=v.iloc[j];rows=rows_for(j,threshold,bridge)
    use=rows[rows.usable]
    if trim:
        cut=int(len(use)*.1)
        if cut:use=use.iloc[cut:-cut]
    details=dict(post=j,threshold=threshold,bridge=bridge,trim=trim,n1=len(rows),n2=len(use),
        left_out=int(rows.left_reaches.sum()),right_out=int(rows.right_reaches.sum()),
        w0=float(rows.original_span.median()),excluded=int((~rows.usable).sum()))
    if len(use)<20:return None,details
    cal=json.loads((SRC/'mount_calibration.json').read_bytes());px=cal['scale_px_per_m']
    slope,origin,*_=theilslopes((use.left+use.right).to_numpy()/2,use.y.to_numpy(),method='joint')
    root=origin+ref.approx_arch_y*slope
    width=use.span.median()
    out=replace(bars[j],a=float(width/px),x=float((root-cal['x_origin'])/px),slope=float(-slope))
    details.update(width=width,q25=use.span.quantile(.25),q75=use.span.quantile(.75),x_root=root,
           slope=out.slope,angle=np.rad2deg(np.arctan(out.slope)),min_span=min(use.span),max_span=max(use.span))
    return out,details
def generate():
    bars,v,m=mounting()
    out={}
    t=[];fits=[];a=[];geo=[];vc=[]
    for j in range(1,11):
        a.extend(rows_for(j).to_dict('records'))
    for name,sites,threshold,bg,tr in [
        ('focal',[1],3,0,False),('span',[1],3,0,False),('line',[1],3,0,False),
        ('trim',[1],3,0,True),('hole1',[1],3,1,False),('hole2',[1],3,2,False),('all',list(range(1,11)),3,0,False),
        *[('mask'+str(n),[1],n,0,False)for n in [1,2,4,5]]]:
        q=bars.copy();eligible=True
        for i in sites:
            x,info=fit(bars,i,threshold,bg,tr)
            fits.append(dict(case=name,**info))
            if x is None:eligible=False;continue
            if name=='span':q[i]=replace(bars[i],a=x.a)
            elif name=='line':q[i]=replace(x,a=bars[i].a)
            else:q[i]=x
        if eligible:
            w=margins(q,v)
            for h in w:vc.append(dict(case=name,**h))
            valid=all(h['valid']for h in w)
            if valid:out[name]=q[1:]
            t.append(dict(case=name,eligible=True,valid=valid,min_space_mm=min(c['sep']for c in w)*1000,min_out_mm=min(c['outward']for c in w)*1000,
                       min_arm_bound_mm=min(c['arm_lower']for c in w)*1000,w1_mm=q[1].a*1000,x1=q[1].x,slope1=q[1].slope))
            for j,b in enumerate(q):geo.append(dict(case=name,post=j,**vars(b)))
        else:t.append(dict(case=name,eligible=False,valid=False))
    csv('aperture_observations',a);csv('aperture_fits',fits);csv('aperture_cases',t)
    csv('aperture_checks',vc);csv('aperture_geometry',geo)
    return out
if __name__=='__main__':
    d=generate()
    print(pd.read_csv(P/'aperture_cases.csv').round(6).to_string(index=False))
    print(pd.read_csv(P/'aperture_fits.csv').query("case=='focal'").to_string(index=False))

