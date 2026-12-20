"""Registration checks and a second-projective challenge. No absolute scale from photographs."""
from spine_profiles import transects,guide,U,profiles,depth
from plate_trace import *
from aperture import fit
from scipy.ndimage import map_coordinates
def along_y(path):
    from PIL import Image
    from spine_profiles import key
    import hashlib
    assert hashlib.sha256(path.read_bytes()).hexdigest()==key
    with Image.open(path)as f:
        im=np.asarray(f.crop((2070,350,2410,542)).convert('L'),float)
    yy=np.arange(395,481)
    return np.rint(im[yy-350]).astype('uint8')
def crossing(z,t=135.,pitch=.25,seed=None,n=8.):
    if seed is None:seed=len(z)//2
    if not z[seed]<t:return None
    out=[]
    k=int(n/pitch)+1
    for arr in [z[seed::-1],z[seed:]]:
        if len(arr)<k:return None
        ok=np.flatnonzero(np.convolve((arr>=t).astype('int32'),np.ones(k,'int32'),mode='valid')==k)
        if not len(ok):return None
        i=int(ok[0])
        a,b=float(arr[i-1]),float(arr[i])
        d=(i-1+(t-a)/(b-a))*pitch
        if not 10<=d<=54:return None
        out.append(d)
    return out
def modal(x):
    n=len(x)
    return float(np.median(x))if n else None
def readout(widths):
    a=widths[:,0];b=widths[:,1]
    active=np.all(np.isfinite(widths),axis=1)
    if active.sum()<5:return {'count':int(active.sum())}
    a=a[active];b=b[active]
    v,w=modal(a),modal(b)
    row=dict(count=len(a),first=v,second=w,target=v/w,paired=modal(a/b))
    for e in (1,2,3):
        row['low'+str(e)]=(v-2*e)/(w+2*e);row['high'+str(e)]=(v+2*e)/(w-2*e)
    return row
def quality():
    with np.load(SRC/'Raleigh_profiles.npz',allow_pickle=False)as f:d=f['light']/32.
    p=pd.read_csv(P/'Raleigh_edges.csv')
    p=p[(p.method=='normal')&(p.post<3)]
    center=(depth>=.35)&(depth<=.65)
    reports=[]
    for k in (105,135,165):
        y=p[p.threshold==k].pivot(index='depth',columns='post',values='width').sort_index().values
        for tag,c in [('raw',center),('review',center&(depth!=.50))]:
            reports.append(dict(screen=tag,threshold=k,**readout(y[c])))
        y=[]
        for i in range(2):
            v=[crossing(q,k)for q in d[0,i]]
            widths=np.array([sum(z)if z is not None else np.nan for z in v])
            keep=widths.copy()
            for j in range(1,len(v)-1):
                if widths[j]+8<min(widths[j-1],widths[j+1]):keep[j]=np.nan
            y.append(keep)
        reports.append(dict(screen='8px',threshold=k,**readout(np.array(y).T[center])))
    csv('Raleigh_review',reports)
    return next(d for d in reports if d['screen']=='review'and d['threshold']==135)
def register(img):
    logs=[]
    for y,row in enumerate(img,395):
        q=[]
        for k in [0,1]:
            a,b=guide[k]
            s=(y-a[1])/(b[1]-a[1])
            x=int(round(a[0]+s*(b[0]-a[0])))
            h=crossing(row,135.,1.,x-2070,5)
            if h is None:break
            q.append((x-h[0],x+h[1],s))
        if len(q)<2:continue
        (l,r,u),(x,z,v)=q
        if l-z<4:continue
        d=(l+r-x-z)/2
        logs.append(dict(y=y,x11=l,x12=r,x21=x,x22=z,depth1=u,depth2=v,
                        width1=r-l,width2=z-x,pitch=d,f1=(r-l)/d,f2=(z-x)/d))
    a=pd.DataFrame(logs)
    # Inspect for abrupt changes in the left or right edge (same rule on both forms).
    keep=np.ones(len(a),bool)
    for key in ['x11','x12','x21','x22']:
        v=a[key].values
        keep &= abs(v-a[key].rolling(15,center=True,min_periods=1).median().values)<8.
    a['used']=keep
    csv('Raleigh_pitch',a.to_dict('records'))
    u=a[a.used]
    assert len(u)>=10
    return dict(count=len(u),u=u.f1.median(),v=u.f2.median(),s=.5*(u.depth1.median()+u.depth2.median()))
def controls(z,d):
    base=mounting()[0]
    one=fit(base,1)[0]
    bars=[base[0],one,*base[2:]]
    a,b=bars[1:3]
    yy=1-d['s']
    pitch=b.at(yy)[0]-a.at(yy)[0]
    rows=[]
    def post(x,y):
        u=bars.copy();u[1]=replace(a,a=x);u[2]=replace(b,a=y)
        return u
    for op in ['sum','keep1','keep2']:
        for name in ['target','low1','high1']:
            r=z[name]
            x=dict(sum=(a.a+b.a)*r/(1+r),keep1=a.a,keep2=b.a*r)[op]
            yield op+'_'+name,post(x,x/r)
    yield 'pitch',post(pitch*d['u'],pitch*d['v'])
    for i in [1,2]:
        t=bars.copy();t[i]=replace(t[i],a=.060*1277/1090,w=.039*1277/1090)
        yield 'posterior'+str(i),t
def models(z,d):
    ref,v,m=mounting()
    data=[];checks=[];out={};cases=[]
    for name,bars in controls(z,d):
        q=margins(bars,v)
        ok=all(k['valid']for k in q)
        for k in q:checks.append(dict(case=name,**k))
        data.append(dict(case=name,valid=ok,AP1_mm=bars[1].a*1000,AP2_mm=bars[2].a*1000,
                  rho=bars[1].a/bars[2].a,clearance_mm=min(u['sep']for u in q)*1000,
                  out_mm=min(u['outward']for u in q)*1000,arm_mm=min(u['arm_lower']for u in q)*1000))
        if ok:out[name]=bars[1:]
        for j,a in enumerate(bars):cases.append(dict(case=name,post=j,**vars(a)))
    csv('photo_cases',data);csv('photo_checks',checks);csv('photo_geometry',cases)
    return out
def main():
    target=SRC/'Raleigh_horizontal.npz'
    path=Path(os.environ.get('TITAN_RALEIGH',str(R/'work/search/collection3.jpg')))
    if '--save'in sys.argv:
        if target.exists():raise FileExistsError('already exists')
        np.savez_compressed(target,scan=along_y(path))
    with np.load(target,allow_pickle=False)as f:im=f['scan']
    if '--original'in sys.argv:assert np.array_equal(im,along_y(path))
    obs=quality();q=register(im)
    print(obs,q,flush=True)
    write('photo_reading.json',dict(central=obs,pitch=q))
    cases=models(obs,q)
    if '--plan'in sys.argv:return
    from aperture_mech import load_ops
    prior=load_ops()
    need=sorted({key for b in cases.values()for v in req(b)for key in v})
    ops={k:prior[k]for k in need if k in prior}
    new=[k for k in need if k not in prior]
    meta=[];cc={}
    with ProcessPoolExecutor(min(4,int(os.environ.get('TITAN_WORKERS','4'))))as pool:
        for i,(k,H0,z)in enumerate(pool.map(one,new)):
            ops[k]=H0;meta.append(dict(i=i,key=k,**z));cc['surface'+str(i)]=H0
    write('photo_operators.json',dict(needed=need,new=meta))
    np.savez_compressed(P/'photo_surface.npz',**cc)
    D={k:diag(C,(len(C)//4-1)//2)for k,C in ops.items()}
    ref=mounting()[0][1:];rows=[]
    for name,bars in cases.items():
        for mode,inp in [('own',None),('frozen',ref)]:
            g=grid(make(bars,inp),D)
            rows.append(dict(case=name,budget=mode,**g))
            print(name,mode,g['G_cap'],g['G_top'],flush=True)
    csv('photo_grid',rows)
    from trace_direct import direct
    direct(cases,ops,pd.DataFrame(rows),'photo',ref)
if __name__=='__main__':main()

