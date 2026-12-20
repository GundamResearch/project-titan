"""Continuous upper-attachment exclusion with two types of passive support.
The local search here proposes witnesses. It cannot exclude alternatives.
Exact control-net checks of both endpoints provide every exclusion.
"""
from var_support import *
from copy import copy
import csv
def rates():
    with (DIR.parent/'extension/entry_envelope.csv').open(encoding='utf-8')as f:
        rows=[g for g in csv.DictReader(f)if g['frame']=='0'and g['case']=='0'and g['drive']=='0']
    assert len(rows)==2
    return [(F(g['B']),F(g['D']))for g in sorted(rows,key=lambda r:float(r['scale']))]
def reduction(k):return [a*k/(b*(b+k))for a,b in rates()]
def change(g,k):
    if not k:return g
    d=reduction(k)
    w=copy(g)
    w.N=[[q[0]-floorF(t*S),*q[1:]]for q,t in zip(g.N,d)]
    w.adjusted=True
    return w
class Propose:
    def __init__(self,g):
        self.g=g
        self.knots=[np.array([float(l)for l,r in iv])for iv in g.ranges]
        self.E=[float(r)for l,r in g.ranges[0]]
        self.Z={}
        self.z12=np.arange(13);self.z11=np.arange(12)
        self.a=np.array([math.comb(12,j)for j in range(13)],float)
        self.b=np.array([math.comb(11,j)for j in range(12)],float)
        self.M=np.array(g.tiles.t['M'])
    def vec(self,j,p):
        i=max(0,int(self.knots[j].searchsorted(p,'right'))-1)
        l,r=self.g.ranges[j][i]
        ix=slice(i*13,i*13+13)
        if j==0:return ix,np.eye(13)[0],np.zeros(13)
        key=(j,i)
        if key not in self.Z:
            w=coords(self.g.tiles.t,j,l,r)[-1]
            self.Z[key]=np.array([float(F(v,w[0]))for v in w])
        w=self.Z[key]
        x=max(0.,min(1.,(p-float(l))/float(r-l)))
        a=w*self.a*x**self.z12*(1-x)**(12-self.z12)
        b=self.b*x**self.z11*(1-x)**(11-self.z11)
        t=w*12*(np.r_[0.,b]-np.r_[b,0.])/float(r-l)
        z=a/a.sum()
        return ix,z,(t-z*t.sum())/a.sum()
    def value(self,u,moments,k=0,ret=False):
        v=[self.vec(j,y)for j,y in enumerate([.9,*u])]
        q=point_matrix(self.g,[(a,b)for a,b,_ in v])
        if k:
            for h,x in zip(q,reduction(F(str(k)))):h[0,0]-=float(x)
        r=0.;der=np.zeros(9);states=[]
        for f,H in enumerate(q):
            share=np.linalg.solve(np.eye(9)+(moments/self.M**2)[:,None]*H,np.ones(9))
            assert min(share)>0.
            r+=(2*f-1)*(H@share).sum()
            for j,(a,z,d)in enumerate(v):
                t=d@self.g.N[f][j][a]*share[j]
                if j:
                    b,w,_=v[j-1]
                    t+=(w@self.g.E[f][j-1][b,a]@d)*share[j-1]
                if j<8:
                    b,w,_=v[j+1]
                    t+=(d@self.g.E[f][j][a,b]@w)*share[j+1]
                der[j]+=(2*f-1)*share[j]*t/S
            states.append(share)
        if ret:return r,q,states
        return r,der[1:]
    def fit(self,k,ends,lo,up,seed=initial):
        from scipy.optimize import minimize,brentq
        v=np.ones(9)
        if ends:v[1:-1]=0.
        self.last=np.array(seed[1:],dtype=float)
        def test(U):
            p=minimize(lambda x:self.value(x,U*v,k),self.last,method='L-BFGS-B',jac=True,
                bounds=[(.1,.9)]*8,options=dict(maxiter=200,gtol=1.e-10,ftol=2.e-15,maxls=50))
            self.last=p.x
            return p.fun
        x=brentq(test,lo,up,xtol=1.e-7)
        e=test(x)
        u,mat,sh=self.value(self.last,x*v,k,True)
        s,t=mat;y,z=sh
        ratio=(t@z)/(s@y)
        assert abs(u)<1.e-9
        return dict(k=k,ends=ends,U=x,p=[.90,*self.last.tolist()],short=y.tolist(),tall=z.tolist(),corr=ratio.tolist())
def propose(g):
    pr=Propose(g)
    data=[]
    for k in range(0,26000,5000):
        point=pr.fit(k,True,1.,22500)
        data.append(point)
        print(k,round(point['U'],6), np.round(point['p'],6),np.round(point['corr'],4),flush=True)
    q=pr.fit(0,False,28000.,81000.)
    print('uniform',q)
    return data+[q]
if __name__=='__main__' and '--plan'in sys.argv:
    g=get_net()
    y=propose(g)
    (DIR/'trial_fields.json').write_text(json.dumps(y,indent=2))
    sys.exit(0)


def monotone(g,k=28000,U=19000):
    # Force balance gives x=1-PHx. Nonpositive off-diagonals, SPD and
    # nonnegative RHS ensure positive force fractions for both forms.
    top=change(g,k); M=list(map(F,g.tiles.t['M']))
    piv=[positive(top,i)for i in (0,1)]
    assert all(int(e.max())+r<0 for H,w in zip(g.E,g.err)for e,r in zip(H,w))
    z=[]
    for i in range(9):
        t=g.N[0][i]+1
        for j,axis in [(i-1,0),(i,1)]:
            if 0<=j<8:t=t+(abs(g.E[0][j]).max(axis)+g.err[0][j]+1)//2
        z.append(F(int(t.max())*U,S)/M[i]**2)
    m=max(z);assert 0<m<1
    under=1/(1+F(int(g.N[1][0].max()+1)*U,S)/M[0]**2)
    above=1/(1-m)
    (u,p),(v,q)=rates()
    rate=v*under**2/(q+k)**2-u*above**2/p**2
    assert rate>0
    return dict(k=k,U=U,pivots=piv,short_upper=float(above),tall_first_lower=float(under),rate_lower=float(rate),exact=str(rate))
def digit(x,n=7):
    return F(round(float(x)*10**n),10**n)
def prepare_params(g,p,level,ref=None):
    # If ref is supplied use a constant feasible short tension at all
    # reciprocal stiffnesses. Otherwise use the diagonal contraction.
    M=list(map(F,g.tiles.t['M']))
    _,s,h,x,y,a=baseline(g,p,float(level),ref is None)
    x=[digit(t,8)for t in x]
    if ref is not None:
        a=[F(0)]*9
        y=list(map(F,ref))
        assert all(u>=0 for u in y)
    else:
        a=[digit(t,7)for t in a]
        y=[1+u*(v-1)for u,v in zip(a,x)]
    P=[m*m*(1-c*c)/level for m,c in zip(M,a)]
    assert min(a)>=0 and max(a)<1 and min(P)>0
    beta=[F(0)]
    for i in range(1,8):
        def t(j):return float(a[i]*y[j])*s[i,j]-float(x[j])*h[i,j]
        beta.append(digit((t(i+1)-t(i-1))/2,8))
    beta.append(F(0))
    bonus=[r*(1-z)**2 for r,z in zip(P,y)] if ref is not None else [F(0)]*9
    return a,x,y,P,beta,bonus
def ensure(g,k,level,point,ref=None,limit=9,parameters=None):
    par=prepare_params(change(g,k),point,level,ref) if parameters is None else parameters
    hist=[];past=[]
    for j in range(limit):
        value,t,m=variational(change(g,k),par)
        print('certificate',k,float(level),j,round(value/S,12),g.counts,flush=True)
        hist.append([g.counts,value,m])
        if value<0:
            return dict(k=k,U=str(level),upper_J=max([value,*past])/S,iterations=hist,constants=[list(map(str,x))for x in par])
        for vals in t:
            z=vals.reshape(-1,DEG).max(1);w=z[z<0]
            if len(w):past.append(int(w.max()))
        if sum(3*int(sum(row.reshape(-1,DEG).max(1)>=0)) for row in t)>800:
            print('loose bound',value/S,flush=True);return None
        g=g.finer(t)
    return None
def fixed_uniform(g,p,U):
    """Sandwich each work between two exact tridiagonal solves.
    For a fixed layout the entrywise bounds apply to nonnegative vectors.
    Both enclosing M-matrices must have an interior equilibrium.
    """
    c,b=g.tiles.t,g.tiles.b
    t=[tile(c,b,j,q,q)for j,q in enumerate(p)]
    tau=[F(m)**2/U for m in c['M']]
    out=[]
    for h in [0,1]:
        e=[coupling(a[h][2][:1],b0[h][1][:1])for a,b0 in zip(t,t[1:])]
        diag=[F(int(x[h][0][0]),S)for x in t]
        bounds=[]
        for op in [-1,1]:
            # Include every integer rounding direction by an enclosure.
            r=[x+F(op,S)+q for x,q in zip(diag,tau)]
            z=[F(int(v.item())+op*e0,2*S)for v,e0 in e]
            a=tau.copy()
            for j in range(1,9):
                y=z[j-1]/r[j-1]
                r[j]-=y*z[j-1];a[j]-=y*a[j-1]
            assert min(r)>0 and max(z)<0
            shares=[]
            for j in reversed(range(9)):
                shares.insert(0,(a[j]-(z[j]*shares[0]if j<8 else 0))/r[j])
            assert min(shares)>0
            bounds.append(sum(T*(1-x)for T,x in zip(tau,shares)))
        out.append(bounds)
    return out
def counter(g,k,U,p,uniform=False):
    point=[digit(x,8)for x in p]
    if uniform:q=fixed_uniform(g,point,U)
    else:q=summation(g,U,point,reduction(k))
    dif=q[0][0]-q[1][1]
    assert dif>0,(U,float(dif))
    return dict(k=k,U=str(U),p=list(map(str,point)),delta=float(dif),W=[[float(x)for x in z]for z in q])
def paired_pass(g,trial):
    z={'monotonicity':monotone(g),'boxes':[]}
    for a in trial[:-1]:
        k=int(a['k']);p=a['p'];s=F(int(a['U']*100),100);t=s+F(1,100)
        w=counter(g,k,t,p)
        proof=ensure(g,k,s,p)
        assert proof
        z['boxes'].append(dict(exclusion=proof,counter=w))
        (DIR/'joint_continuous.json').write_text(json.dumps(z,indent=2,allow_nan=False))
    print('boxes complete')
def split_upper(g,p,U,ref):
    # The same short field applies at both stiffness endpoints. The expansion
    # point in tall fractions need not be common across layouts or endpoints.
    a=prepare_params(g,p,U,ref)
    v,b,m,q=variational(g,a,True)
    assert v>0
    ranges=[[pair for pair,w in zip(z,r.reshape(-1,DEG).max(1))if w>=0]for z,r in zip(g.ranges,b)]
    excluded=[[int(x) for x in r.reshape(-1,DEG).max(1)if x<0]for r in b]
    # Partition the seventh gap. Including a boundary interval twice is safe.
    lo=ranges.copy();hi=ranges.copy()
    lo[6]=[t for t in ranges[6] if t[0]<=F(7,10)]
    hi[6]=[t for t in ranges[6] if t[1]>=F(7,10)]
    assert set(lo[6])|set(hi[6])==set(ranges[6])
    r=ensure(Net(g.tiles,lo),0,U,p,ref,parameters=a)
    u=ensure(Net(g.tiles,hi),0,U,q,ref,parameters=prepare_params(g,q,U,ref))
    assert r and u and r['constants'][2]==u['constants'][2]
    return dict(k=0,U=str(U),upper_J=max(r['upper_J'],u['upper_J'],max(max(z)for z in excluded if z)/S),
                initial=v,split=7,cut=0.7,low=r,high=u,constants=r['constants'])
def uniform_pass(g,trial):
    q=trial[-1];p=q['p']
    L=F('18500.72')
    t=F(int(q['U']*100),100)
    z=dict(baseline=str(L),counter=counter(g,0,t+F(1,100),p,True),intervals=[])
    last=L
    for s in list(map(F,[28000,38000,45000,50000]))+[t]:
        y=baseline(g,p,float(s),False)[4]
        z0=[digit(r,8)for r in y]
        high=ensure(g,0,s,p,z0)if s!=t else split_upper(g,p,s,z0)
        low=ensure(g,0,last,p,z0)
        if not (high and low):raise RuntimeError(('uniform',last,s,bool(high),bool(low)))
        assert low['constants'][2]==high['constants'][2] and max(low['upper_J'],high['upper_J'])<0
        z['intervals'].append(dict(lo=low,hi=high))
        (DIR/'uniform_continuous.json').write_text(json.dumps(z,indent=2,allow_nan=False))
        last=s
    print('uniform complete')
def main():
    g=get_net()
    if '--proposal'in sys.argv:
        trial=propose(g)
    else:
        trial=json.loads((R/'data'/'support_field_seeds.json').read_bytes())
    if '--uniform'not in sys.argv:paired_pass(g,trial)
    if '--boxes'not in sys.argv:uniform_pass(g,trial)
if __name__=='__main__':main()

