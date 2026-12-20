"""Two independently located end bands. Lower proof uses a full tensor product.
The upper proof covers every permissible starting value with negative point examples.
Fractions are exact after formation of the stored elasticity operators.
"""
import numpy as np,pandas as pd
from pathlib import Path
import json,sys
from functools import lru_cache
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor
from math import comb,lcm
import junction as j
from bernstein import knots,poly,scale,LO,HI,S
from chain_test import frame,unit_work,proximal
def unpack(key):return key if isinstance(key,tuple)else (key,1)
@lru_cache(None)
def source(key,f):
    tag,n=unpack(key)
    if n==1:return j.endpoints(tag,'mount',f)
    L,R,ax,_,_,_,_,V=j.endpoints(tag,'mount',f)
    bars,C,axes=proximal(f,n)
    A,t=j.operator(j.task(L,n))
    S1=j.Body(A,t['nz'])
    q,posts=frame(tag,n);D1=posts[f][0]
    d2=j.Bar(**q['bars'][f][1])
    y,_=j.geometry(bars[1],bars[2],axes[1])
    z,_=j.geometry(R,d2,q['axes'][0])
    anchors=[]
    for post,d in [(S1,y),(D1,z)]:
        k,h=poly(post.nz,HI,HI)
        w,den=scale(d)
        anchors.append((np.kron(k[0],w),h*den))
    cond0,interaction=unit_work(tag,n,f)
    cfg=j.system(tag,f)
    points=[]
    for i in range(2):
        v,r=j.geometry(bars[i],bars[i+1],axes[i])
        diag=sum(j.bridge.work(B,v,v)for B in (C[2:,2:],C[:2,:2]))
        points.append((diag,r/cfg['V'][i],v))
    ac,r,x=points[0];b,h,y=points[1];b+=h
    u=-j.bridge.work(C[:2,2:],x,y)
    cond=dict(ordinary=b-u*u/(ac+r),tie=b-u*u/ac)
    return L,R,ax,S1,D1,anchors,cond,V
def modelbase(case,pattern):
    tag,n=unpack(case)
    q,b=frame(tag,n)
    d=next(a for a in j.force_cases(tag)if a['kind']=='heavy')
    g=j.Net(j.Two(q,b,d['load']),[[(HI,HI)]for _ in range(9)])
    v,w=j.fixed(g,9)
    weight=F(1077,1000)**2 if pattern=='plus'else F(1)
    return v[0]-weight*w[1],v[1]-weight*w[0],(HI,)*9,511
def top_control(case):
    tag,n=unpack(case)
    G=full(case,(HI,HI),(HI,HI))
    for f,h in enumerate(measure(G)):
        a,b=unit_work(tag,n,f)
        assert all(h[v][0]<=a[v]<=h[v][1]for v in ('tie','ordinary'))
        assert h['b'][0]<=b<=h['b'][1]
R=Path(__file__).resolve().parents[1]
N=8
D=lcm(*(comb(N,k)for k in range(N+1)))
B=np.array([[D*comb(i,k)//comb(N,k)if k<=i else 0 for k in range(N+1)]for i in range(N+1)],object)
def zero(n,m):return np.full((n,m),0,object)
def plus(*terms):
    z=zero(*np.max([a.shape for a in terms],0))
    for a in terms:z[:a.shape[0],:a.shape[1]]+=a
    return z
def prod(a,b):
    z=zero(a.shape[0]+b.shape[0]-1,a.shape[1]+b.shape[1]-1)
    if np.count_nonzero(a)>np.count_nonzero(b):a,b=b,a
    for i,k in zip(*np.nonzero(a)):z[i:i+b.shape[0],k:k+b.shape[1]]+=a[i,k]*b
    return z
def sq(a):return prod(a,a)
def next_term(bar,side,x,axis):
    p,q=[j.face(bar,1-2*side,r)for r in x]
    return [np.array([a-j.frac(t),b-a],object).reshape((1,2)if side else (2,1)) for a,b,t in zip(p,q,axis)]
def bform(X):
    assert max(X.shape)<=N+1
    return B[:,:X.shape[0]]@X@B[:,:X.shape[1]].T
@lru_cache(500)
def band(case,f,i,x):
    u=source(case,f)
    body=u[3+i];fixed,dd=u[5][i]
    c,d=poly(body.nz,*x)
    A=np.kron(c,np.eye(2,dtype=object))
    nz=np.any(A!=0,axis=0)
    Id=A[:,nz].copy()
    T=body.cross if i else body.cross.T
    F1=Id@(T[nz]@fixed)
    cross=np.array([F(int(r),dd*d*body.d)for r in F1],object).reshape(4,2)
    Q=Id@body.C[1-i][np.ix_(nz,nz)]@Id.T
    H=np.full((7,2,2),0,object)
    for q in range(4):
        for r in range(4):H[q+r]+=Q[q*2:q*2+2,r*2:r*2+2]
    def vec(v):return v.reshape((1,-1)if i else (-1,1))
    diag=[[vec(np.array([F(int(t),body.d*d*d)for t in H[:,h,k]],object))for k in range(2)]for h in range(2)]
    rel=[vec(cross[:,k])for k in range(2)]
    return diag,rel
def controls(case,f,x,y,member=False):
    a,b,ax,s,t,anc,piv,V=source(case,f)
    u=next_term(a,0,x,ax);v=next_term(b,1,y,ax)
    q=[plus(w,-z)for w,z in zip(v,u)]
    g=plus(prod(u[1],q[0]),-prod(u[0],q[1]))
    assert min(bform(g).flat)>0
    for post in (a,b):
        assert min(bform(plus(q[0],-j.frac(post.slope)*q[1])).flat)>0
    Q=sq(g)
    r=[sq(q[0]),prod(q[0],q[1]),sq(q[1])]
    chord=sq(plus(r[0],r[2]))/V
    value=[chord];cross=[]
    for i,m in enumerate([x,y]):
        W,U=band(case,f,i,m)
        value.extend([prod(r[0],W[0][0]),2*prod(r[1],W[0][1]),prod(r[2],W[1][1])])
        cross.append(plus(*[prod(h,b)for h,b in zip(q,U)]))
    opened=plus(*value)
    C=sq(cross[0])
    terms=[Q,opened]+[plus(opened,-C/piv[key])for key in ['ordinary','tie']]+[prod(-cross[1],g),prod(cross[0],g)]
    if member:terms.extend([chord,prod(Q,plus(r[0],r[2]))])
    prepared=np.array([bform(v)for v in terms],object)
    Y,_=scale(prepared.ravel())
    out=Y.reshape(prepared.shape)
    assert min(out[0].flat)>0 and min(out[3].flat)>0
    return out
def full(case,x,y):
    return np.concatenate([controls(case,f,x,y)for f in (0,1)])
@lru_cache(14)
def base(case,pattern):
    lo,hi,route,mask=modelbase(case,pattern)
    assert mask==511 and route==(HI,)*9
    return dict(lo=lo,hi=hi,input=j.loads(unpack(case)[0],'heavy'),post=('tie','ordinary'),
          weight=F(1077,1000)**2 if pattern=='plus' else F(1))
def measure(U):
    return j.meas(U.reshape(12,-1))
def params(G,t):
    return [j.params(measure(G),t,f,False)for f in (0,1)]
def positivity(G,t,margin):
    d=measure(G)
    lo=[j.params(d,t,f,False)for f in (0,1)]
    return j.signs(t['lo']-margin,lo,t['weight'])[2]>0
def bisect(G,d):
    a,b=j.cutmats(N)
    if d:
        return G@a,G@b
    return a.T@G,b.T@G
def cells(A,B,a,b):
    v=sorted({a,b}|{p for p in knots([A.nz,B.nz])if a<p<b})
    return list(zip(v,v[1:]))
def positive(G,u,t,margin,depth=0):
    if positivity(G,t,margin):return 1,depth
    assert depth<24,(u,depth)
    a,b=u[depth%2];mid=(a+b)/2
    left,right=bisect(G,depth%2)
    pair=[]
    for cell,interval in [(left,(a,mid)),(right,(mid,b))]:
        z=list(u);z[depth%2]=interval
        pair.append(positive(cell,z,t,margin,depth+1))
    return pair[0][0]+pair[1][0],max(v[1]for v in pair)
def region(case,key,d):
    pattern=d['pattern']
    low,a,b,w=map(F,[d['low'],d['a'],d['b'],d['wider']])
    assert low<=a<b<=HI and 0<w-(b-a)<=F(1,1000)
    rows=[];guard=F(1,100000)
    both=[source(case,f)for f in (0,1)]
    xs,ys=[cells(both[0][n],both[1][n],a,b)for n in [3,4]]
    worst=0;count=0;t=base(case,pattern)
    for x in xs:
        for y in ys:
            G=full(case,x,y)
            if x[0]==y[0] and unpack(case)[1]==1:
                ref=j.controls(unpack(case)[0],'mount','equal',x[0],x[0])
                assert measure(G[:,0,0])==j.meas(ref)
            n,h=positive(G,(x,y),t,guard)
            worst=max(worst,h);count+=n
    return dict(test=key,case=unpack(case)[0],level=unpack(case)[1],pattern=pattern,bound=float(low),a=float(a),b=float(b),
                width=float(b-a),strict_upper=float(w),margin=float(guard),cells=len(xs)*len(ys),leaves=count,depth=worst)
def negative(key,d):
    t=F(d['low']);w=F(d['wider'])
    if key.endswith('top'):t=HI-w
    out=[]
    for i,(p,q,case,k)in enumerate(d['exclude']):
        x,y=map(F,[p,q])
        assert max(x,y)-w<=t<=min(x,y) and x<=HI and y<=HI
        G=full(case,(x,x),(y,y))
        h=measure(G)
        z=base(case,d['pattern'])
        u=[j.params(h,z,f,True)for f in (0,1)]
        def delta(a,b,m):
            if k=='zero':return a*m*m+2*m*b
            assert k=='lock'
            return -min(F(),b)**2/a
        upper=z['hi']+delta(*u[0])-z['weight']*delta(*u[1])
        assert upper<0 and j.status(h,z)[int(k=='lock')]==-1
        out.append(dict(test=key,step=i,case=case,condition=k,S1=float(x),D1=float(y),left=float(max(x,y)-w),
            right=float(min(x,y)),exact_left=str(max(x,y)-w),exact_right=str(min(x,y)),upper=float(upper)))
        t=min(x,y)
    assert t>=HI-w
    return out
def trial(task):
    key,case,d=task
    top_control(case)
    out=negative(key,d)if case==('all',1)else[]
    r=region(case,key,d);print(r,flush=True)
    return r,out
def main():
    data=json.loads((R/'data/window_candidates.json').read_bytes())
    for pat,l,y in [('uniform','0.8891','0.8890'),('plus','0.89992','0.89985')]:
        data[pat+'_top']=dict(pattern=pat,low='4/5',a=l,b='9/10',wider=str(HI-F(y)),exclude=[[y,'9/10','all','zero']])
    work=[(k,(case,n),d)for n in (0,1,2)for k,d in data.items()for case in ('all','focal')]
    if '--pilot'in sys.argv:
        trial(work[0]);return
    with ProcessPoolExecutor(j.jobs())as ex:res=list(ex.map(trial,work))
    j.save('windows',[d for d,b in res]);j.save('outside_windows',sum((b for d,b in res),[]))
if __name__=='__main__':main()
