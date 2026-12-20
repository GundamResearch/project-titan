"""Max-sum proof on rational control nets with safe elimination of interval boxes.

Upper functions use only integer additions and upward rounding. Continuous
witnesses use endpoints and are re-evaluated on degenerate intervals. No
local optimum or sign assumption about the first position enters a bound.
"""
from bernstein import *
from collections import OrderedDict
import gc
LAMBDA=10**8
DEG=Q+1
def array_bound(x):
    return max(abs(int(x.min())),abs(int(x.max())))
def upper(q,n,d):
    # ceil(q*n/d), avoiding the potentially overflowing product.
    assert 0<d<=10**9 and abs(n)<=7*d
    if n==d:return q
    if n==-d:return -q
    if n==0:return 0
    assert array_bound(q)<(1<<53)
    a=q//d
    return a*n-(((q-a*d)*(-n))//d)
def update(N,E,all_nodes=False):
    # Max over complete chains. prefix[j] includes local cost, suffix excludes it.
    assert len(N)==9 and len(E)==8
    assert sum(array_bound(v)for v in N+E)<(1<<61)
    before=[N[0]]
    for e,n in zip(E,N[1:]):
        before.append(n+(before[-1][:,None]+e).max(0))
    total=int(before[-1].max())
    if not all_nodes:return total
    after=[np.zeros_like(N[-1])]
    for e,n in zip(reversed(E),N[:0:-1]):
        after.append((e+(after[-1]+n)[None,:]).max(1))
    tables=[a+b for a,b in zip(before,after[::-1])]
    assert all(int(t.max())==total for t in tables)
    return total,tables
def trace(N,E):
    f=N[0];pre=[]
    for e,n in zip(E,N[1:]):
        u=f[:,None]+e
        pre.append(u.argmax(0));f=u.max(0)+n
    j=[int(f.argmax())]
    for s in reversed(pre):j.append(int(s[j[-1]]))
    return j[::-1]
def calc(N,E,ix):
    return sum(int(n[i])for i,n in zip(ix,N))+sum(int(a[i,j])for i,j,a in zip(ix,ix[1:],E))
class Tiler:
    def __init__(self,case,posts):
        self.t=case;self.b=posts
        self.cache={}
        self.root=[parts(posts,i)for i in range(9)]
    def get(self,i,iv):
        k=(i,*iv)
        if k not in self.cache:self.cache[k]=tile(self.t,self.b,i,*iv)
        return self.cache[k]
class Net:
    def __init__(self,tiler,ranges):
        self.tiles=tiler;self.ranges=ranges
        self.N=[];self.E=[];self.err=[]
        self.starts=[np.arange(len(v)*DEG,dtype=I).reshape(-1,DEG)[:,[0,Q]].ravel() for v in ranges]
        for f in (0,1):
            data=[]
            for i,iv in enumerate(ranges):
                cols=[tiler.get(i,k)[f]for k in iv]
                data.append([np.concatenate(col,axis=0) for col in zip(*cols)])
            self.N.append([r[0]for r in data]);E=[];err=[]
            for r,s in zip(data,data[1:]):
                w,e=coupling(r[2],s[1])
                E.append(w);err.append(e)
            self.E.append(E);self.err.append(err)
        self.radius=[9+sum(e)for e in self.err]
        self.counts=[len(v)for v in self.ranges]
        self.asserted=False
    def linear(self,n,d=1,sign=1,active=True,above=None):
        # sign=1 → upper bound for Wshort - (n/d) Whigh. Reverse for the minimum.
        assert sign in (-1,1)and 0<=n<=7*d
        def form(a,b,u,v):
            return sign*a+u+upper(b-sign*v,-sign*n,d)
        N=[form(a,b,1,1)for a,b in zip(*self.N)]
        E=[form(a,b,u,v)for a,b,u,v in zip(*self.E,*self.err)]
        if above is not None:
            # Throw away intervals unable to raise an already attained first
            # height. A finite sentinel remains far below any admissible path.
            assert sum(array_bound(v)for v in N+E)<(1<<56)
            N[0][np.repeat([r<=above for l,r in self.ranges[0]],DEG)]=-(1<<58)
        return update(N,E,active)
    def low(self,f):
        return -update([-n for n in self.N[f]],[-e+z for e,z in zip(self.E[f],self.err[f])])
    def endpoints(self,sign=1,peak=False):
        ix=self.starts
        N=[[n[t]for n,t in zip(row,ix)]for row in self.N]
        E=[[e[np.ix_(u,v)]for e,u,v in zip(row,ix,ix[1:])]for row in self.E]
        # Propose a ratio by Dinkelbach on actual endpoints, verify the returned
        # path with the stored integer radii. A poor proposal only costs speed.
        if not peak:
            y=1.
            for _ in range(15):
                path=trace(*[[sign*(a-b*y)for a,b in zip(*s)]for s in (N,E)])
                a,b=[calc(N[i],E[i],path)for i in (0,1)]
                assert b>0
                new=a/b
                if abs(new-y)<5.e-13:break
                y=new
        else:
            # Largest actual endpoint whose attained LOWER difference is positive.
            n=[a-b for a,b in zip(*N)];e=[a-b for a,b in zip(*E)]
            _,z=update(n,e,True)
            where=np.flatnonzero(z[0]>(sum(self.radius)))
            if not len(where):return None
            first=int(where[-1])
            path=trace([n[0][first:first+1],*n[1:]],[e[0][first:first+1],*e[1:]])
            path[0]=first
            a,b=[calc(N[i],E[i],path)for i in (0,1)]
        coords=[self.ranges[i][x//2][x%2] for i,x in enumerate(path)]
        r,s=self.radius
        assert b>s and a>r
        return (F(a-r,b+s) if sign==1 else F(a+r,b-s)),coords
    def diff_end(self):
        ix=self.starts
        n=[(b-a)[x]for a,b,x in zip(*self.N,ix)]
        e=[b[np.ix_(u,v)]-a[np.ix_(u,v)]for a,b,u,v in zip(*self.E,ix,ix[1:])]
        path=trace([-z for z in n],[-z for z in e])
        return -calc(n,e,path)-sum(self.radius),[self.ranges[i][x//2][x%2]for i,x in enumerate(path)]
    def low_end(self,f):
        ix=self.starts
        n=[z[t]for z,t in zip(self.N[f],ix)]
        e=[z[np.ix_(u,v)]for z,u,v in zip(self.E[f],ix,ix[1:])]
        path=trace([-z for z in n],[-z for z in e])
        return calc(n,e,path)+self.radius[f],[self.ranges[i][x//2][x%2]for i,x in enumerate(path)]
    def finer(self,marginal,first=None,n=3):
        ans=[]
        for j,ivs in enumerate(self.ranges):
            cuts=[]
            ok=marginal[j].reshape(-1,DEG).max(1)
            for (l,r),u in zip(ivs,ok):
                if u<0:continue
                if j==0 and first is not None:
                    if r<=first:continue
                    l=max(l,first)
                if l==r:cuts.append((l,r));continue
                # Near an exposed-height threshold the driving coordinate
                # changes linearly, but the secondary optima can be quadratic.
                m=(4 if j==0 else 2) if first is not None else n
                xx=[l+i*(r-l)/m for i in range(m+1)]
                cuts+=list(zip(xx,xx[1:]))
            if not cuts:raise AssertionError((j,self.counts,first))
            ans.append(cuts)
        return Net(self.tiles,ans)
def certify(g,mode,tol=F(1,10**6),maxpass=14):
    """Retain an attained lower value for maxima or upper for minima. Every
    discarded interval cannot improve on it. Directed roundoff must preserve
    this order. Rational arithmetic is used for checking the final comparison.
    """
    sign=-1 if mode=='min'else 1
    height=mode=='height'
    work=mode in ('Ws','Wh')
    if work:form=int(mode=='Wh')
    den=g.low(1)
    assert den>0
    best=path=None
    log=[]
    for step in range(maxpass):
        if mode=='delta':
            w,xx=g.diff_end()
            cand=F(w,S)
            if best is None or cand>best:best,path=cand,xx
            v,bnd=g.linear(1)
            rows=[x-int(best*S)for x in bnd]
            lo,hi=best,max(best,F(v,S))
        elif work:
            w,xx=g.low_end(form)
            cand=F(w,S)
            if best is None or cand<best:best,path=cand,xx
            v,bnd=update([-t for t in g.N[form]],[-t+e for t,e in zip(g.E[form],g.err[form])],True)
            # Any smaller work must exceed -best in the transformed objective.
            cut=int(best*S)
            rows=[x+cut for x in bnd]
            lo,hi=min(F(-v,S),best),best
        elif height:
            y=g.endpoints(1,True)
            if y is not None and (best is None or y[1][0]>best):best,path=y[1][0],y[1]
            if best is None:raise AssertionError('No positive attained endpoint on initial grid')
            v,rows=g.linear(1,above=best)
            possible=rows[0].reshape(-1,DEG).max(1)>=0
            lo=best;hi=max([r for (l,r),z in zip(g.ranges[0],possible)if z]+[best])
        else:
            cand,xx=g.endpoints(sign)
            if best is None or (cand-best)*sign>0:best,path=cand,xx
            n=(best.numerator*LAMBDA)//best.denominator if sign==1 else -((-best.numerator*LAMBDA)//best.denominator)
            v,rows=g.linear(n,LAMBDA,sign)
            d=F(max(0,v),den)
            if sign==1:lo,hi=best,max(F(n,LAMBDA)+d,best)
            else:lo,hi=min(F(n,LAMBDA)-d,best),best
        log.append(dict(round=step,intervals=g.counts,n_tiles=len(g.tiles.cache),bound=[float(lo),float(hi)],
                        residual_units=v,den_lower=den,radii=g.radius))
        print(mode,step,g.counts,round(float(lo),10),round(float(hi),10),flush=True)
        if hi-lo<=tol:break
        g=g.finer(rows,best if height else None)
    else:raise ValueError(('too many rounds',mode))
    z=case_point(g.tiles.t,g.tiles.b,path)
    if height:assert path[0]==best and z[0][0]>z[1][1]
    elif mode=='delta':assert F(z[0][0]-z[1][1],S)>=best
    elif work:assert F(z[form][1],S)<=best
    elif sign==1:assert F(z[0][0],z[1][1])>=best
    else:assert F(z[0][1],z[1][0])<=best
    return dict(mode=mode,lower=float(lo),upper=float(hi),lower_exact=str(lo),upper_exact=str(hi),
                witness=[float(x)for x in path],rational=[str(x)for x in path],
                W=[[v/S for v in row]for row in z],log=log)
def run(frame=0,level=1,modes=('cap','height','max','min','Ws','Wh'),tol=F(1,10**6)):
    t=time.time()
    case,b=read(frame,level);build=Tiler(case,b)
    print(frame,level,[len(j)for j in build.root],flush=True)
    result=dict(frame=frame,level=level,tol=str(tol),bounds={})
    for fixed in (True,False):
        keys=[m for m in modes if (m in ('cap','delta'))==fixed]
        if not keys:continue
        ranges=build.root.copy()
        if fixed:ranges[0]=[(HI,HI)]
        g=Net(build,ranges)
        print('net',round(time.time()-t,3),'max radius',max(g.radius),'units',S,flush=True)
        for mode in keys:
            out=certify(g,mode,F(1,10**8) if mode=='delta'else tol)
            result['bounds'][mode]=out
            dest=DIR/('bounds_%s_%s.json'%(frame,level))
            dest.write_text(json.dumps(result,indent=2,allow_nan=False))
        del g;gc.collect()
    poly.cache_clear()
    print('Done',round(time.time()-t,3),flush=True)
if __name__=='__main__':
    if len(sys.argv)>1:
        run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3:]or ('cap',))
    else:
        run(0,1,('cap','delta','height','max','min','Ws','Wh'))
        for j,n in [(0,0),(0,2),(22,1),(36,1),(30,1)]:
            run(j,n,('cap','height')if j==0 else ('cap',),F(1,100000))

