"""Checks and consequences of the continuous placement test.
The rational shape oracle uses literal Simpson integration on each intersected
element. Independent mechanical comparisons use new original-code H27 solves.
"""
from bernstein import F,S,Q,HI,LO,DIR,read,parts,tile,case_point,coupling
from itertools import product
import numpy as np,csv,math,os,sys,json,random
from pathlib import Path
def weights(n,p):
    # Simpson's rule is exact on a quadratic. No shared antiderivative or projection code.
    w=[F(0)]*(2*n+1)
    for i in range(n):
        a=max(F(i,n),p-LO);b=min(F(i+1,n),p+LO)
        if b<=a:continue
        for x,u in [(a,1),((a+b)/2,4),(b,1)]:
            t=2*(n*x-i)-1
            v=[t*(t-1)/2,1-t*t,t*(t+1)/2]
            for k in range(3):w[2*i+k]+=5*u*(b-a)*v[k]/6
    assert sum(w)==1
    return w
def raw_one(c,b,j,h,p):
    a,t=c['bars'][h][j:j+2]
    def point(bar,face):
        x,z,H,d,w=(F(bar[k])for k in ['x','z','h','slope','a'])
        return x+face*w/2+d*H*p,z+H*p
    x,z=point(a,1);x1,z1=point(t,-1)
    dx=x1-x;dz=z1-z
    Jx,Jz=map(F,c['axes'][j])
    beta=F(c['M'][j])/((z1-Jz)*dx-(x1-Jx)*dz)
    assert beta>0
    forces=[]
    W=beta**2*(dx**2+dz**2)**2/F(c['V'][j])
    for k,which in [(j,1),(j+1,0)]:
        body=b[h][k]
        v=np.array([y*w*beta for w in weights(body.nz,p)for y in [dx,dz]],object)
        ix=v!=0; y=v[ix]
        forces.append((ix,y))
        W+=y@body.C[which][np.ix_(ix,ix)]@y/body.d
    return W,forces
def raw_pair(body,f,g):
    i,a=f;j,b=g
    return -2*(a@body.cross[np.ix_(i,j)]@b)/body.d
def pointweights(w,r):
    y=[int(w[j])*math.comb(Q,j)*(r.numerator**j)*((r.denominator-r.numerator)**(Q-j))for j in range(Q+1)]
    return np.array(y,object)
def oracle(c,b,seed=5102026,reps=4):
    rng=random.Random(seed)
    total=crosses=dots=0
    for i in range(reps):
        for h in (0,1):
            prev=None
            for j in range(9):
                l,r=rng.choice(parts(b,j))
                y=F(rng.randint(1,36),37)
                k,w=tile(c,b,j,l,r,True)
                d,f,z=k[h]
                p=pointweights(w,y)
                expect,v=raw_one(c,b,j,h,l+(r-l)*y)
                val=F(int(p@d),int(p.sum())*S)
                assert val<=expect<val+F(1,S)
                total+=1
                if prev is not None:
                    z0,p0,g=prev;X,err=coupling(z0,f)
                    q=raw_pair(b[h][j],g,v[0])
                    q0=F(int(p0@X@p),int(p0.sum()*p.sum())*S)
                    assert abs(q-q0)<=F(err,S),(float(q-q0),float(F(err,S)))
                    exact=-(z0.astype(object)@f.astype(object).T)//(2**48)
                    assert np.array_equal(X,exact)
                    crosses+=1;dots+=X.size
                prev=z,p,v[1]
    return dict(simpson_node=total,simpson_pair=crosses,arbitrary_precision_dots=dots)
def brackets(d):
    return [F(d[k+'_exact'])for k in ('lower','upper')]
def entry(b):
    with open(DIR.parent/'extension'/'entry_envelope.csv',encoding='utf-8')as f:
        raw=[d for d in csv.DictReader(f)if d['case']=='0' and d['frame']=='0' and d['drive']=='0']
    assert len(raw)==2 and all(t['lo']=='0' and t['hi']=='inf' and t['position']=='0.9' for t in raw)
    (u,p),(v,q)=[(F(t['B']),F(t['D']))for t in sorted(raw,key=lambda row:float(row['scale']))]
    def gain(k):return v*k/(q*(q+k))-u*k/(p*(p+k))
    assert v>u>0 and 0<q<p
    lower,upper=brackets(b['delta'])
    def bracket(baseline):
        lo=0;hi=100000*1000
        assert baseline<0 and baseline+gain(F(hi,1000))>0
        while hi-lo>1:
            m=(lo+hi)//2
            if baseline+gain(F(m,1000))<0:lo=m
            else:hi=m
        return F(lo,1000),F(hi,1000)
    x=bracket(upper)[0];y=bracket(lower)[1]
    assert upper+gain(x)<0<lower+gain(y)
    return dict(k_lower=float(x),k_upper=float(y),delta_lo=float(upper+gain(x)),delta_hi=float(lower+gain(y)))
def permission(c,p,b):
    a,d=brackets(b['Ws']);e,g=brackets(b['Wh'])
    x,y=brackets(b['cap']); assert y<1
    # The explicit high design is feasible whenever first placement is allowed.
    pt=[F(11,20)]+[F(9,10)]*8
    z=case_point(c,p,pt);u=F(z[1][1],S)
    assert u<a
    return dict(height_first=.55,high_upper=float(u),short_lower=float(a),
                lower_with_first=float(a/u),upper_without_first=float(y),
                both_free_min_ratio=float(a/g),both_free_max_ratio=float(d/e))
def main():
    d=json.loads((DIR/'bounds_0_1.json').read_bytes())
    c,p=read()
    out=dict(exact=oracle(c,p),entry=entry(d['bounds']),subsets=permission(c,p,d['bounds']))
    v=brackets(d['bounds']['height'])
    out['down_mm']=[[float(1000*F(t['h'])*(HI-x))for x in reversed(v)] for t in c['bars'][1][:2]]
    print(out,flush=True)
    (DIR/'consequences.json').write_text(json.dumps(out,indent=2,allow_nan=False))
def full_equilibrium(path,frame,n,ks,loaded=None):
    from height_surface import task,structure,EA,Bar,evaluate_bar
    B,centers,M=structure()
    common=B[frame]
    ref=[EA*np.linalg.norm(a.at(.9,1)-b.at(.9,-1)) for a,b in zip(common,common[1:])]
    caudal=[.9]*3+list(path)
    out=[]
    for f in [.4,1.]:
        forms=[t.short(f)for t in common]
        V=np.zeros((12,12));R=np.zeros((12,10));d=[]
        for j,(a,b,x,J)in enumerate(zip(forms,forms[1:],caudal,centers)):
            p,q=a.at(x,1),b.at(x,-1)
            L=np.linalg.norm(p-q)
            e=(q-p)/L
            d.append(e)
            if j:V[j,j]=L**2/ref[j]
            if j>=2:R[j,j-2]=e[0]*(p[1]-J[1])-e[1]*(p[0]-J[0])
        for j,t in enumerate(forms):
            i=[v for v in (j-1,j)if 0<=v<12]
            h,a,w,s,_=task(t,n)
            z=evaluate_bar(Bar(0,0,h,a,w,s),n,len(i),[(caudal[u]-.1,caudal[u]+.1)for u in i])[0]
            load=np.zeros((len(z),12))
            for k,l in enumerate(i):
                if l==j:load[4*k+2:4*k+4,l]=-d[l]
                else:load[4*k:4*k+2,l]=d[l]
            V+=load.T@z@load
        y=np.r_[0.,M]
        rows=[]
        for ii,k in enumerate(ks):
            T=np.diag(np.r_[k,np.zeros(9)if loaded is None else loaded[ii]])
            sol=np.linalg.solve(np.block([[V,-R],[R.T,T]]),np.r_[np.zeros(12),y])
            force=sol[:12];theta=sol[12:]
            W=y@theta
            assert min(force[1:])>-1.e-7
            assert np.max(abs(V@force-R@theta))<1.e-10
            assert np.max(abs(R.T@force+T@theta-y))<1.e-7
            assert abs(W-force@V@force-theta@T@theta)<1.e-9
            rows.append(dict(k=k,work=W,angle=max(abs(theta))*180/np.pi,min_tension=float(min(force[1:]))))
        out.append(rows)
    return out
def solve(item):
    """Grid and off-grid witnesses, and the k at which a continuous reversal is allowed."""
    j,n,t,z,arg=item
    heights=z['witness']
    ks=[0.,arg]if arg else[0.]
    d=full_equilibrium(heights,j,n,ks)
    error=max(abs(d[i][0]['work']/np.mean(z['W'][i])-1)for i in (0,1))
    assert error<5.e-8
    if arg:
        assert abs(d[0][1]['work']-d[1][1]['work'])<5.e-8
    return dict(frame=j,level=n,test=t,witness=heights,rel=error,solutions=d)
def compare():
    from concurrent.futures import ProcessPoolExecutor
    a=json.loads((DIR/'consequences.json').read_bytes())['entry']
    k=.5*(a['k_lower']+a['k_upper'])
    items=[]
    for f in sorted(DIR.glob('bounds_*.json')):
        d=json.loads(f.read_bytes())
        for mode,z in d['bounds'].items():
            items.append((d['frame'],d['level'],mode,z,k if mode=='delta'else None))
    with ProcessPoolExecutor(min(4,int(os.getenv('TITAN_WORKERS','4'))))as pool:data=list(pool.map(solve,items))
    print(len(data),max(t['rel']for t in data))
    (DIR/'check_equilibrium.json').write_text(json.dumps(data,indent=2,allow_nan=False))
if __name__=='__main__':
    main()
    if '--oracle'not in sys.argv:compare()

