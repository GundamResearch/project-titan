"""Swap A and B sections under common loads and compare the two designs.
Exact signs are conditional on finite-element inputs. Keep volume and link
material matched within each form in the primary exchange.
"""
from breadth import *
from plate_trace import mounting,graph,H,diag,one
from paired import ratio,energy
from bernstein import tile,coupling,parts as intervals
from share_bound import coupling_body
from continuous_dp import Tiler,certify
from optical import controls
@lru_cache(1)
def partners():
    root=D.parent/'probe'
    d=json.loads((root/'photo_reading.json').read_bytes())
    b=next(x for k,x in controls(d['central'],d['pitch'])if k=='pitch')
    a=base('focal')[0]['bars'][1]
    return dict(wide=a[0]['a'],narrow=a[1]['a'],pitch1=b[1].a,pitch2=b[2].a)
def plans():
    first,v,m=mounting()
    for tag,ap,partner,width in product(['focal','all'],spans(),partners(),[39.,29.25,48.75]):
        std=base(tag)[0]
        u=[Bar(**t)for t in std['bars'][1]]
        a,b=u[:2];AA=spans()[ap]*.001*1277/1090;BB=partners()[partner]
        ax=width*.001*1277/1090;bx=.040
        for order,adjust in [('AB','base'),('BA','volume'),('BA','raw')]:
            s=a.h/b.h if adjust=='volume'else 1.
            h1,h2=(replace(a,a=AA,w=ax),replace(b,a=BB,w=bx))if order=='AB'else(replace(a,a=BB,w=bx/s),replace(b,a=AA,w=ax*s))
            VA=a.h*AA*ax;VB=b.h*BB*bx
            a1,a2=[z.h*z.a*z.w for z in (h1,h2)]
            sa,sb=(a1,a2)if order=='AB'else(a2,a1)
            if adjust!='raw':assert abs(sa/VA-1)<1.e-12 and abs(sb/VB-1)<1.e-12
            w=[h1,h2,*u[2:]]
            r=margins([first[0],*w],v)
            eligible=all(row['valid']for row in r)
            meta=dict(case=tag,AP=ap,partner=partner,width=width,order=order,adjust=adjust,valid=eligible,
                      A_mm=AA*1000,B_mm=BB*1000,A_ratio=sa/VA,B_ratio=sb/VB,ap1=h1.a,ap2=h2.a,w1=h1.w,w2=h2.w,
                      min_space=min(g['sep']for g in r),exit=min(g['outward']for g in r),arm=min(g['arm_lower']for g in r))
            yield meta,make(w)
def prepare(cases):
    keys=sorted({k for m,q in cases if m['valid']for z in q['keys'] for k in z})
    need=[k for k in keys if k not in load_ops()]
    print('operator count',len(keys),'new',len(need),flush=True)
    v={};stats=[]
    with ProcessPoolExecutor(workers())as pool:
        for i,(k,c,g)in enumerate(pool.map(one,need)):
            v['s'+str(i)]=c;stats.append(dict(h=k[0],a=k[1],w=k[2],slope=k[3],level=k[4],**g))
            if i%25==0:print('built',i,flush=True)
    np.savez_compressed(D/'exchange_response.npz',**v)
    dump('exchange_keys',need);csv('exchange_assembly',stats)
@lru_cache(1)
def get():
    ops=load_ops().copy()
    with np.load(D/'exchange_response.npz',allow_pickle=False)as f:
        for i,k in enumerate(json.loads((D/'exchange_keys.json').read_bytes())):ops[tuple(k)]=f['s'+str(i)]
    return ops
@lru_cache(128)
def arrays(k):
    x=get()[k];n=(len(x)//4-1)//2
    return Body(x,n),diag(x,n)
def panel(t,i,iv):
    c=[t.get(i,l)for l in iv]
    return [[np.concatenate(a,axis=0)for a in zip(*[pair[f]for pair in c])]for f in [0,1]]
@lru_cache(2)
def suffix(tag):
    q,b=base(tag);t=Tiler(q,b)
    g=Net(t,[[(HI,HI)],[(HI,HI)],*t.root[2:]])
    n,e,_=diff(g)
    c=n[-1]+1
    for j in range(7,1,-1):
        c=n[j]+1+(e[j]+sum(v[j]for v in g.err)+c[None,:]).max(1)
    return c,panel(t,2,t.root[2]),q
def upper2(tag,t):
    # Later gaps are identical, including the heights defining the polynomial partitions.
    tail,u,ref=suffix(tag)
    for z,f in zip(t.t['keys'],ref['keys']):assert z[2:]==f[2:]
    assert t.t['V'][2:]==ref['V'][2:]and t.t['axes']==ref['axes']
    a=panel(t,0,[(HI,HI)]);b=panel(t,1,t.root[1])
    def term(r,q):
        s,e=coupling(r[0][2],q[0][1]);h,f=coupling(r[1][2],q[1][1])
        return s-h+e+f
    e=term(a,b);x=term(b,u)
    assert np.all(e==e[:1])
    z=a[0][0][0]-a[1][0][0]+2+b[0][0]-b[1][0]
    assert sum(map(array_bound,[e,x,tail,z]))<(1<<60)
    y=z+(x+tail[None,:]).max(1)
    return int((y+e[0]).max()),int(y.max())
def bounds(task):
    m,q=task
    tag=m['case']
    blocks=[[arrays(k)[0]for k in row]for row in q['keys']]
    mats={k:arrays(k)[1]for row in q['keys']for k in row}
    outs=[]
    for budget in ['fixed','own']:
        model=q if budget=='own' else dict(q,V=base(tag)[0]['V'])
        p=Tiler(model,blocks)
        ub=upper2(tag,p)
        G=[graph(model,mats,i)for i in range(2)]
        for j in [0,1]:
            a,b=[(n,e.copy(),z)for n,e,z in G]
            if j:
                a[1][0]=0.;b[1][0]=0.
            n=a[0]-b[0];n[0,:-1]=-1.e8
            ix=trace(n,a[1]-b[1]);assert ix[0]==16
            loc=[F(k+2,20)for k in ix]
            v=case_point(model,coupling_body(blocks,[1-j]+[1]*7),loc)
            for g,ref in zip([a,b],v):
                assert abs(energy(g,ix)/(np.mean(ref)/S)-1)<2.e-8
            lo=int(v[0][0]-v[1][1]);hi=ub[j];deep=False
            assert lo<=hi
            if lo<=0<=hi:
                body=Tiler(model,coupling_body(blocks,[1-j]+[1]*7))
                out=certify(Net(body,[[(HI,HI)],*body.root[1:]]),'delta',F(1,10**7))
                lo=max(lo,int(np.floor(F(out['lower_exact'])*S))-1)
                hi=min(hi,int(np.ceil(F(out['upper_exact'])*S))+1)
                deep=True
            allowed=np.ones((9,17),bool);allowed[0,:-1]=False
            peak,x,y,w,_,_=ratio(a,b,-1,allowed)
            top=energy(a,[16]*9)/energy(b,[16]*9)
            outs.append(dict(**m,budget=budget,paired=1-j,delta_lo=lo/S,delta_hi=hi/S,
                            sign=1 if lo>0 else -1 if hi<0 else 0,refined=deep,Gmax_grid=peak,
                            Gtop=top,where='/'.join(map(str,H[ix])),where_ratio='/'.join(map(str,H[x]))))
    return outs
def main():
    cases=list(plans())
    csv('exchange_geometry',[q for q,_ in cases])
    print('admissible',sum(1 for q,w in cases if q['valid']),'of',len(cases),flush=True)
    if '--reuse'not in sys.argv:prepare(cases)
    good=[(m,q)for m,q in cases if m['valid']]
    if '--pilot'in sys.argv:good=good[:4]
    out=[]
    with ProcessPoolExecutor(workers())as pool:
        for i,v in enumerate(pool.map(bounds,good)):
            out.extend(v)
            if i%30==0:print('cases',i,flush=True)
    if '--pilot'in sys.argv:return
    csv('exchange',out)
    a=pd.DataFrame(out)
    p=a.pivot(index=['case','partner','AP','width','budget','paired'],columns='adjust',values=['sign','Gmax_grid','Gtop'])
    p.columns=['_'.join(v)for v in p.columns]
    t=p.reset_index()
    csv('exchange_match',t)
    print(t.query('AP=="table" and width==39 and budget=="fixed" and paired==1').round(4).to_string(index=False))
    print('unresolved',sum(a.sign==0),'refined',a.refined.sum(),flush=True)
if __name__=='__main__':main()
