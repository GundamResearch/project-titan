"""Independent entry placement. Coefficients of full-width traction in a rotating cut.
The two moving levels can be equal, or only one face moves. Exact signs use
stored numerical operators. The volume budget is held to the 0.90 link.
"""
from pathlib import Path
from functools import lru_cache
from fractions import Fraction as F
from math import comb,lcm,gcd
from concurrent.futures import ProcessPoolExecutor
import json,os,sys
import numpy as np,pandas as pd
from bernstein import knots,poly,vec,scale,quadratic,Body,bern,mul,LO,HI,S
from height_surface import task,operator
from pelvic_bound import Bar,frac,geometry,system,tail,EA
from chain_test import unit,force_cases,OUT,P,Two,Net
from turning import fixed
from path_drive import SUPPORTS
import bridge_width as bridge
J=OUT/'junction';J.mkdir(exist_ok=True)
def save(name,y):
    t=pd.DataFrame(y)
    t.to_csv(J/(name+'.csv'),index=False,lineterminator='\n',float_format='%.15g')
def saveproof(name,d):
    (J/(name+'.json')).write_text(json.dumps(d,separators=(',',':'),allow_nan=False),encoding='utf8')
def jobs():return min(int(os.environ.get('TITAN_WORKERS','3')),5)
@lru_cache(None)
def setup(tag,ap):
    q,b=unit(tag)
    if ap!='mount':
        z,q2,_=bridge.build_cached(tag,ap,'heavy',39.,1)
        t=z(['physical']*2)
        return q2,t.b
    return q,b
@lru_cache(None)
def sacral(f):
    bars,C,axes,_=tail([.4,1.][f])
    A,t=operator(task(bars[2],1))
    return bars,Body(A,t['nz']),axes
def face(b,s,p):
    h=frac(b.h)*p
    return [frac(b.x)+h*frac(b.slope)+s*frac(b.a)/2,frac(b.z)+h]
def site(mode,side,l,r):
    return (l,r) if mode=='equal' or mode==side else (HI,HI)
def position(S1,D1,ax,span):
    v=[]
    for p,t in zip(*span):
        u=face(S1,1,p);w=face(D1,-1,t)
        x,y=[h-frac(j)for h,j in zip(u,ax)]
        q,d=[b-a for a,b in zip(u,w)]
        assert min(q-frac(g.slope)*d for g in [S1,D1])>0
        v.extend([x,y,q,d])
    a,z=scale(v);a=a.reshape(2,4).T.copy();a[:,1]-=a[:,0]
    s=mul(a[1],a[2])-mul(a[0],a[3])
    assert min(bern(s))>0
    return a[2:],z,s
def qpoly(grid,M,den):
    return [F(int(x),den)for x in quadratic(grid,M)]
def linprod(G,M,fixed,den):
    i=np.any(G!=0,axis=0);j=np.flatnonzero(fixed)
    tiny=M[np.ix_(i,j)]@fixed[j]
    return [F(int(x),den)for x in G[:,i]@tiny]
@lru_cache(None)
def endpoints(tag,ap,f):
    cfg=system(tag,f)
    q,posts=setup(tag,ap)
    bars,S1,axes=sacral(f)
    D1=posts[f][0];d1=Bar(**q['bars'][f][0]);d2=Bar(**q['bars'][f][1])
    y,_=geometry(bars[1],bars[2],axes[1])
    z,_=geometry(d1,d2,q['axes'][0])
    anchors=[]
    for post,d in [(S1,y),(D1,z)]:
        k,h=poly(post.nz,HI,HI)
        w,den=scale(d)
        fixed=np.kron(k[0],w)
        anchors.append((fixed,h*den))
    a,b,c=[sum(row)for row in cfg['self']];u=cfg['cross'][0]
    cond={'tie':b-u*u/(a-cfg['self'][0][2]),'ordinary':b-u*u/a,'one':b}
    assert min(cond.values())>0
    q1=Bar(**q['bars'][1][0])
    sac=sacral(1)[0][-1]
    V=frac(EA*np.linalg.norm(sac.at(.9,1)-q1.at(.9,-1)))
    if ap=='mount':assert V==cfg['V'][2]
    return bars[-1],d1,axes[-1],S1,D1,anchors,cond,V
@lru_cache(2600)
def pieces(tag,ap,f,mode,l,r):
    L,R,ax,s,t,anc,pivot,V=endpoints(tag,ap,f)
    span=[site(mode,c,l,r)for c in ('S1','D1')]
    q,sc,g=position(L,R,ax,span)
    data=[];cross=[]
    for i,post in enumerate((s,t)):
        k,d=poly(post.nz,*span[i]);Y=vec(q,k)*sc
        a,e=anc[i]
        B=post.cross.T if i==0 else post.cross
        data.append(qpoly(Y,post.C[1-i],post.d*d*d))
        cross.append(linprod(Y,B,a,post.d*d*e))
    # Linear in the joint moment carried by the moving link.
    # Internal S1 link is upper and its other end is on S2.
    slope=mul(q[0],q[0])+mul(q[1],q[1])
    y=mul(slope,slope)
    other=list(data[1]);full=np.add(*data)
    for j,h in enumerate(y):
        c=F(int(h),1)/V
        full[j]+=c;other[j]+=c
    B=-np.array(cross[1],object)
    Z=mul(cross[0],cross[0])
    A={'clamp':np.array(other,dtype=object),'open':full}
    for name,x in pivot.items():A[name]=full-Z/x
    H=mul(g,g)
    assert min(bern(A['clamp']))>0
    if l==r==HI and ap=='mount':
        test=system(tag,f)
        assert all(F(v[0])/H[0]==test['A'][name]for name,v in A.items())
        assert B[0]/g[0]==test['per_moment']
    return g,H,A,B,cross[0]
@lru_cache(None)
def loads(tag,kind):
    d=next(a for a in force_cases(tag)if a['kind']==kind)
    return tuple((frac(d['load'][f][0]),frac(d['drive'][f]))for f in [0,1])
def addto(a,b):
    z=np.array([F()]*max(len(a),len(b)),object)
    z[:len(a)]+=a;z[:len(b)]+=b
    return z
@lru_cache(None)
def layout(tag,ap,kind,pattern):
    if pattern=='opt':
        if ap=='mount':
            d=json.loads((P/'mass_bounds.json').read_bytes())
            item=next(a['fixed']['delta']for a in d if a['case']==tag and a['kind']==kind)
            return F(item['lo']),F(item['hi']),tuple(F(x)for x in item['points']),511
        x=pd.read_csv(OUT/'views/bridge_paths.csv')
        y=x.query('case==@tag and AP==@ap and load==@kind and width==39').iloc[0]
        q,b=setup(tag,ap)
        # A zero-compliance D1 was used to get the breadth intercept.
        # Restore the high face work of D1. This constant does not affect the optimizer.
        extra=F()
        for f in (0,1):
            a,c=[Bar(**u)for u in q['bars'][f][:2]]
            v,_=geometry(a,c,q['axes'][0])
            ff=bridge.upper_section(b[f][0])[2:,2:]
            extra+=(-1)**f*bridge.work(ff,v,v)*loads(tag,kind)[f][0]**2
        return (bridge.intercept(tag,ap,kind,'min')+extra,bridge.intercept(tag,ap,kind,'max')+extra,tuple(map(F,y.positions.split(','))),511)
    if pattern=='four':
        t=pd.read_csv(OUT/'pathways/slope_bounds.csv')
        a=t.query('case==@tag and level==1 and mask==15').iloc[0]
        return F(int(a.lo_units),S),F(int(a.hi_units),S),tuple(HI-LO*i for i in range(9)),15
    q,b=setup(tag,ap)
    d=next(a for a in force_cases(tag)if a['kind']==kind)
    t=Two(q,b,d['load'])
    g=Net(t,[[(HI,HI)]for _ in range(9)])
    v,w=fixed(g,9)
    weight=F(1077,1000)**2 if pattern=='plus' else F(1)
    return v[0]-weight*w[1],v[1]-weight*w[0],(HI,)*9,511
def levels(tag,ap,mode):
    n=[]
    for f in (0,1):
        p=endpoints(tag,ap,f)
        for j,side in enumerate(['S1','D1']):
            if side==mode or mode=='equal':n.append(p[3+j].nz)
    return sorted(set(knots(n))|{F(i,20)for i in range(2,19)})

# Rows contain Q, Aopen, Aordinary, Atie, B*g, C*g in a single integer scale.
# Q=g^2, A/Q is compliance. The signed D1 interaction per gap moment is B/g.
# The S1 interaction has sign opposite the sign of C/g.
K=250000
PF=1<<67
labels=['zero','lock','every','some']
def controls(tag,ap,mode,l,r):
    result=[]
    for f in (0,1):
        g,H,A,B,C=pieces(tag,ap,f,mode,l,r)
        v=[H,A['open'],A['ordinary'],A['tie'],mul(B,g),mul(C,g)]
        tt=np.array([bern(z)for z in v],dtype=object)
        num,_=scale(tt.ravel())
        table=num.reshape(tt.shape)
        assert min(table[0])>0 and min(table[3])>0
        result.extend(table)
    return np.array(result,object)
@lru_cache(None)
def cutmats(N):
    L=np.array([[comb(j,i)<<(N-j)if i<=j else 0 for i in range(N+1)]for j in range(N+1)],object).T
    return L,L[::-1,::-1]
def split(G):
    a,b=cutmats(G.shape[1]-1)
    return G@a,G@b
def meas(G):
    # Outward fixed-point intervals from positive-denominator Bernstein controls.
    a=[]
    for n in [0,6]:
        H,O,Y,T,Z,C=G[n:n+6]
        assert min(H)>0
        def bound(N):
            q=(N*PF)//H
            return (F(int(min(q)),PF),F(int(max(q))+1,PF))
        e=bound(O)
        data={}
        for name,h in [('ordinary',Y),('tie',T)]:
            w=bound(h)
            if min(C)>=0:data[name]=w
            elif max(C)<=0:data[name]=e
            else:data[name]=(min(e[0],w[0]),max(e[1],w[1]))
            assert data[name][0]>0
        data['open']=e
        data.update(b=bound(Z),sense=1 if min(C)>0 else -1 if max(C)<0 else 0)
        a.append(data)
    return a
def terms(ax,k):
    a,b,m=ax
    # Compactified coordinate t=k/(k+K). Moment on the link cannot be negative.
    if m*(1-k)<K*k*b:
        return (m*m,-m*m),(0,K)
    v=a*m*m+2*m*b
    return (v,-v-K*b*b),(F(1),K*a-1)
def prod(a,b):
    x,y=a;u,v=b
    return (x*u,x*v+y*u,y*v)
def signs(x,co,weight):
    cuts={F(),F(1)}
    for a,b,m in co:
        assert m>0 and a>0
        if b>0:cuts.add(m/(m+K*b))
    cuts=sorted(cuts);vals=[]
    for lo,hi in zip(cuts,cuts[1:]):
        (r,y),(z,v)=[terms(c,(lo+hi)/2)for c in co]
        A,B,C=[x*i+j-weight*h for i,j,h in zip(prod(y,v),prod(r,v),prod(z,y))]
        ev=lambda q:A+q*(B+C*q)
        vals.append(ev(lo))
        if C:
            top=-B/(2*C)
            if lo<top<hi:vals.append(ev(top))
        vals.append(ev(hi))
    return (vals[0],vals[-1],min(vals),max(vals))
def params(bound,region,f,strong):
    # The minimized work is increasing in a and b for z>=0.
    if strong:q=int(f==0)
    else:q=int(f==1)
    p=region['post'][f]
    M,m=region['input'][f]
    return bound[f][p][q],bound[f]['b'][q]*M,m
def status(data,s):
    low=[params(data,s,f,False)for f in [0,1]]
    high=[params(data,s,f,True)for f in [0,1]]
    a=signs(s['lo'],low,s['weight'])
    b=signs(s['hi'],high,s['weight'])
    assert not any(lo>0>hi for lo,hi in zip(a,b))
    return tuple(1 if l>0 else -1 if h<0 else 0 for l,h in zip(a,b))
def options(tag,ap):
    for kind,plan in [('heavy','opt'),('common','opt'),('heavy','uniform'),('heavy','plus'),('heavy','four')]:
        if plan=='four'and (tag!='all'or ap!='mount'):continue
        if ap!='mount'and plan in ['plus','uniform']:continue
        low,high,where,mask=layout(tag,ap,kind,plan)
        assert 0<=high-low<F(1,100)
        w=F(1077,1000)**2 if plan=='plus' else F(1)
        for post in ['ordinary','tie','near_worst','near_best']:
            z=SUPPORTS[post]
            if isinstance(z,str):z=(z,z)
            yield dict(case=tag,AP=ap,kind=kind,pattern=plan,posterior=post,post=z,weight=w,
              lo=low,hi=high,where=where,mask=mask,input=loads(tag,kind))
def keys(t):return {x:t[x]for x in ['case','AP','mode','kind','pattern','posterior']}
def out_points(q,l,data):
    a,b=[params(data,q,f,False)for f in [0,1]]
    out=dict(**keys(q),p=float(l),low=float(q['lo']),high=float(q['hi']),weight=float(q['weight']))
    flags=status(data,q)
    out.update(zip(labels,flags))
    for row,pref,v in zip([a,b],['S','H'],data):
        c,u,m=row
        out.update({pref+'a':float(c),pref+'b':float(u),pref+'m':float(m),pref+'active_post':v['sense'],
                    pref+'release':float(m/u)if u>0 else None})
    return out
def search(qs,G,l,r,runs,eps):
    val=meas(G);nextset=[]
    for j,u in qs:
        test=status(val,u)
        if min(abs(x)for x in test)or r-l<=eps:
            runs[j].append([l,r,test])
        else:nextset.append((j,u))
    if nextset:
        a,b=split(G);m=(l+r)/2
        search(nextset,a,l,m,runs,eps)
        search(nextset,b,m,r,runs,eps)
def merge(u,runs):
    merged=[]
    for l,r,test in runs:
        if merged and merged[-1][2]==test:
            assert merged[-1][1]==l;merged[-1][1]=r
        else:merged.append([l,r,test])
    assert merged[0][0]==LO and merged[-1][1]==HI
    assert all(a[1]==b[0]for a,b in zip(merged,merged[1:]))
    for l,r,test in merged:
        yield dict(**keys(u),low=float(l),high=float(r),left=str(l),right=str(r),**dict(zip(labels,test)))
def job(t):
    tag,ap,mode=t
    v=levels(tag,ap,mode)
    eps=F(1,100000) if ap=='mount' else F(1,25000)
    setups=[dict(s,mode=mode)for s in options(tag,ap)]
    runs=[[]for _ in setups];grid=[]
    for l,r in zip(v,v[1:]):
        g=controls(*t,l,r)
        search(list(enumerate(setups)),g,l,r,runs,eps)
        if (l*20).denominator==1:
            dat=meas(g[:,:1]);grid.extend([out_points(s,l,dat)for s in setups])

    for f in (0,1):
        pieces(tag,ap,f,mode,HI,HI)
    dat=meas(g[:,[-1]])
    grid.extend([out_points(s,HI,dat)for s in setups])
    print(tag,ap,mode,len(v)-1,len(grid),sum(map(len,runs)),flush=True)
    out=[row for s,z in zip(setups,runs)for row in merge(s,z)]
    config=[dict(**keys(s),weight=str(s['weight']),lower=str(s['lo']),upper=str(s['hi']),mask=s['mask'],
       path=[str(y)for y in s['where']],input=[[str(y)for y in pair]for pair in s['input']])for s in setups]
    return out,grid,config
def run():
    tasks=[(tag,ap,mode)for ap in ['mount','table']for mode in ['equal','D1','S1']for tag in ['all','focal']]
    trial='--pilot'in sys.argv
    if trial:
        tasks=tasks[:1]
        first=[job(tasks[0])]
    else:
        with ProcessPoolExecutor(jobs())as ex:first=list(ex.map(job,tasks))
    u,v,w=[sum([x[i]for x in first],[])for i in range(3)]
    if trial:
        b=pd.DataFrame(u)
        print(b.query('posterior=="ordinary" and kind=="heavy"')[['pattern','low','high',*labels]].to_string(index=False))
        return
    save('height_ranges',u);save('height_grid',v);saveproof('height_config',w)
if __name__=='__main__':run()

