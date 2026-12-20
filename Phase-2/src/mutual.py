"""Control of off-diagonal compliance without changing the response of either isolated face.
Covers independently varying coupling via vertex choice before maximizing the path cost.
"""
from remap import *
from continuous_dp import upper,update,trace
from bernstein import tile,coupling
from fractions import Fraction as F
from functools import lru_cache
RATIO=10**6
def build(cases,tag):
    q=spec(cases[tag],None,1)
    op=load_ops()
    b=[[Body(op[k],(len(op[k])//4-1)//2)for k in g]for g in q['keys']]
    t=Tiler(q,b)
    return Net(t,[[(HI,HI)],*t.root[1:]])
def include(g,full=1):
    # full = +1 encloses from above, full = -1 tests attained endpoints from below.
    N=[a-b+full for a,b in zip(*g.N)]
    E=[a-b+full*(u+v)for a,b,u,v in zip(*g.E,*g.err)]
    assert sum(array_bound(x)for x in [*N,*E])<1<<59
    if full<0:
        x=g.starts
        return [n[i]for n,i in zip(N,x)],[e[np.ix_(a,b)]for e,a,b in zip(E,x,x[1:])]
    return N,E
def path_coords(g,u):
    return [g.ranges[j][v//2][v%2]for j,v in enumerate(u)]
def upper_product(N,E,choice,h,flex=False):
    y=[upper(v,h,RATIO)if flag else np.zeros_like(v)for v,flag in zip(E,choice)]
    if flex:y=[np.maximum(0,v)for v in y]
    return update(N,y,True)
def ranges(g):
    # Complete segments of unit couplings. A zero between segments decouples the
    # two optimizations. There are only 45 different contiguous segments.
    def blocks(N,E):
        table={}
        for a in range(9):
            x=N[a]
            for b in range(a,9):
                table[a,b]=int(x.max())
                if b<8:x=N[b+1]+(x[:,None]+E[b]).max(0)
        return table
    def cost(m,t):
        a=0;v=0
        for b in range(8):
            if not (m>>b)&1:v+=t[a,b];a=b+1
        return v+t[a,8]
    u=blocks(*include(g));N,E=include(g,-1);l=blocks(N,E)
    rec=[]
    for m in range(256):
        a,b=cost(m,l),cost(m,u)
        assert a<=b
        choice=[int((m>>i)&1) for i in range(8)]
        e=[v*z for v,z in zip(E,choice)]
        p=trace(N,e)
        assert a==calc(N,e,p)
        obs=dict(mask=m,n=m.bit_count(),active=','.join(str(i+2)for i,z in enumerate(choice)if z),
            lower=a,upper=b,attained=p,verified=1 if a>0 else -1 if b<0 else 0)
        coords=path_coords(g,p)
        obs.update(positions=list(map(str,coords)))
        if obs['verified']==0:
            z=Net(g.tiles,g.ranges)
            pr=[];prev=None
            for step in range(8):
                n0,e0=include(z,-1);e0=[v*f for v,f in zip(e0,choice)]
                w=trace(n0,e0);att=calc(n0,e0,w)
                if att>a:a=att;obs.update(lower=a,positions=list(map(str,path_coords(z,w))),attained=w)
                v,q=upper_product(*include(z),choice,RATIO)
                pr.append([v,z.counts])
                if a>0:obs.update(verified=1);break
                if v<0:
                    obs.update(verified=-1,upper=max(v,prev)if prev is not None else v)
                    break
                for row in q:
                    t=row.reshape(-1,13).max(1);m0=t[t<0]
                    if len(m0):prev=max(prev,int(max(m0)))if prev is not None else int(max(m0))
                z=z.finer(q)
            obs['refinement']=pr
        rec.append(obs)
    return rec
def proposal(g,flex):
    # Exact lower costs on selected endpoints. Floating search is a proposal only.
    N,E=include(g,-1)
    if flex:E=[np.maximum(t,0)for t in E]
    c=1.
    prev=None;best=None
    for i in range(30):
        p=trace(N,[v*c for v in E])
        a=sum(int(y[j])for y,j in zip(N,p))
        b=sum(int(e[r,t])for e,r,t in zip(E,p,p[1:]))
        if b<=0:break
        assert a<0
        choice=[int((e[r,t]>0)or not flex) for e,r,t in zip(E,p,p[1:])]
        y=F(-a,b)
        if best is None or y<best[0]:best=(y,path_coords(g,p),choice)
        if prev==y:break
        c=float(y);prev=y
    return best
def explicit(g,p,choices,level):
    # Work intervals in exact joules for a single matched layout and coupling allocation.
    t=[tile(g.tiles.t,g.tiles.b,i,z,z)for i,z in enumerate(p)]
    ans=[]
    for f in [0,1]:
        a=F(sum(int(u[f][0][0])for u in t))
        left,right=a,a+9
        for j,(z,w)in enumerate(zip(t,t[1:])):
            e,r=coupling(z[f][2][:1],w[f][1][:1]);v=int(e.item())
            left+=level*choices[j]*(v-r)
            right+=level*choices[j]*(v+r)
        ans.append([left/S,right/S])
    return ans
def minimum_fraction(root,flex):
    g=root
    N,_=include(g)
    origin=sum(int(e.max())for e in N)
    assert origin<0
    earlier=[];hist=[];best=None
    for step in range(12):
        z=proposal(g,flex)
        if z is not None and (best is None or z[0]<best[0]):best=z
        assert best is not None
        trial,p,choice=best
        assert 0<trial<1
        lower=math.floor(trial*RATIO)-1
        high=math.ceil(trial*RATIO)+1
        assert high<=RATIO
        v,t=upper_product(*include(g),[1]*8,lower,flex)
        hist.append(dict(counts=g.counts,lower=lower,high=high,upper_units=v))
        print('minimum',flex,lower,high,v/S,flush=True)
        if v<0:break
        for row in t:
            w=row.reshape(-1,13).max(1)
            if min(w)<0:earlier.append(int(w[w<0].max()))
        g=g.finer(t)
    else:raise RuntimeError('upper unresolved')
    # At zero and at each subset's tested point the upper bound is negative.
    # An affine function between these values remains below their larger value.
    works=explicit(g,p,choice,F(high,RATIO))
    gap=works[0][0]-works[1][1];assert gap>0
    return dict(flexible=flex,zero_upper=origin/S,upper_J=max(v,origin,*earlier)/S,lower=lower,high=high,
                p=list(map(str,p)),choice=choice,W=[[float(k)for k in a]for a in works],gap=float(gap),history=hist)
def top(g):
    p=[HI]*9;z=[1]*8
    d=[]
    for c in (0,1):
        w=explicit(g,p,z,F(c))
        d.append([w[0][0]-w[1][1],w[0][1]-w[1][0]])
    assert d[0][1]<0<d[1][0]
    a=-d[0][1]/(d[1][1]-d[0][1]);b=-d[0][0]/(d[1][0]-d[0][0])
    return dict(all_upper_low=float(a),all_upper_high=float(b),exact=[str(a),str(b)])
def run(tag):
    cases={}
    # Restore exact inputs from the original extraction, avoiding a second CSV rounding.
    bars=mounting()[0]
    cases[tag]=[fit(bars,i)[0] if tag=='all' or i==1 else bars[i]for i in range(1,11)]
    g=build(cases,tag)
    x=ranges(g)
    print(tag,len([b for b in x if b['verified']>0]),min(b['n']for b in x if b['verified']>0),flush=True)
    return tag,dict(binary=x,uniform=minimum_fraction(g,False),varying=minimum_fraction(g,True),**top(g))
def main():
    with ProcessPoolExecutor(min(2,int(os.environ.get('TITAN_WORKERS','2'))))as pool:
        d=dict(pool.map(run,['focal','all']))
    write('cross_face.json',d)
    csv('cross_face_binary',[dict(case=k,mask=u['mask'],number=u['n'],posts=u['active'],admitted=u['verified'],low_J=u['lower']/S,high_J=u['upper']/S)
                            for k,v in d.items()for u in v['binary']])
if __name__=='__main__':main()

