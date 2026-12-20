"""Block-diagonal control versus a shared post with the same one-face response.
For each admissible path the difference of works is affine separately in
the eight coupling fractions, matched across the two heights.
"""
from continuous_dp import *
from copy import copy
P=DIR.parent/'probe'
def dump(n,t):
    P.mkdir(exist_ok=True)
    (P/n).write_text(json.dumps(t,indent=2,allow_nan=False))
def coupling_body(posts,z):
    ans=[]
    for b in posts:
        q=b.copy()
        for j,k in enumerate(z,1):
            if k:
                assert k==1
                continue
            q[j]=copy(b[j]);q[j].cross=np.zeros_like(b[j].cross)
        ans.append(q)
    return ans
def split(g,cap=True):
    # Enclose continuous p for a model with all off-blocks suppressed.
    all0=coupling_body(g.b,[0]*8)
    t=Tiler(g.t,all0)
    b=t.root.copy()
    if cap:b[0]=[(HI,HI)]
    q=Net(t,b)
    assert all((v==0).all()for a in q.E for v in a)
    out={}
    for mode in (['cap','Ws','Wh']if cap else ['max','min','Ws','Wh']):
        out[mode]=certify(q,mode,F(1,10**6))
    return out
def free_upper(g,n,L):
    # Use the upper quantized costs at each site. A zero interaction is
    # another choice independently at every edge.
    N=[a+1+upper(b-1,-n,L)for a,b in zip(*g.N)]
    E=[np.maximum(0,a+u+upper(b-v,-n,L))for a,b,u,v in zip(*g.E,*g.err)]
    return update(N,E,True)
def free_witness(g):
    x=g.starts;N=[];E=[]
    for f in (0,1):
        N.append([n[i]for n,i in zip(g.N[f],x)])
        E.append([e[np.ix_(a,b)]for a,b,e in zip(x,x[1:],g.E[f])])
    y=1.
    for _ in range(50):
        c=[s-y*h for s,h in zip(*E)]
        path=trace([s-y*h for s,h in zip(*N)],[np.maximum(0.,v)for v in c])
        z=[int(e[a,b]>0)for e,a,b in zip(c,path,path[1:])]
        a,b=[calc(N[f],[e*v for e,v in zip(E[f],z)],path)for f in (0,1)]
        assert a>0 and b>0
        if abs(a/b-y)<1.e-12:break
        y=a/b
    p=[g.ranges[i][q//2][q%2]for i,q in enumerate(path)]
    w=case_point(g.tiles.t,coupling_body(g.tiles.b,z),p)
    assert min(u[0]for u in w)>0
    return F(w[0][0],w[1][1]),p,z,w
def free_ends(g,tol=F(1,10**6)):
    for a,e in zip(g.E,g.err):
        assert all(int(w.max())+r<0 for w,r in zip(a,e))
    den=g.low(1)
    assert den>0
    best=None;record=[]
    for i in range(12):
        proposal=free_witness(g)
        if best is None or proposal[0]>best:best,path,choice,work=proposal
        n=(best.numerator*LAMBDA)//best.denominator
        v,t=free_upper(g,n,LAMBDA)
        hi=max(best,F(n,LAMBDA)+F(max(0,v),den))
        record.append(dict(counts=g.counts,units=v,range=[float(best),float(hi)]))
        print('free coupling',float(best),float(hi),choice,flush=True)
        if hi-best<=tol:break
        g=g.finer(t)
    else:raise RuntimeError('free bound unresolved')
    return dict(lower=float(best),upper=float(hi),lower_exact=str(best),upper_exact=str(hi),
                witness=[float(q)for q in path],rational=list(map(str,path)),coupling=choice,
                W=[[v/S for v in row]for row in work],log=record)
def fixed(g,p,z):
    q=case_point(g.t,coupling_body(g.b,z),p)
    return [[x/S for x in w]for w in q]
def main():
    case,b=read()
    g=Tiler(case,b)
    z={}
    for cap in (True,False):
        name='capped'if cap else'open'
        z[name]=split(g,cap)
        dump('decoupled.json',z)
    u=json.loads((DIR/'bounds_0_1.json').read_bytes())['bounds']
    F0=[0]*8;F1=[1]*8
    y={}
    for key,p in [('upper',[HI]*9),*[(s,list(map(F,q['rational'])))for s,q in u.items()]]:
        y[key]=dict(p=list(map(str,p)),separate=fixed(g,p,F0),shared=fixed(g,p,F1))
    dump('same_pulls.json',y)
    for cap in (True,False):
        name='cap'if cap else'full'
        ranges=g.root.copy()
        if cap:ranges[0]=[(HI,HI)]
        q=Net(g,ranges)
        out=free_ends(q)
        dump('any_coupling_'+name+'.json',out)
        del q
if __name__=='__main__':main()

