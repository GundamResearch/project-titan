"""Continuous design envelopes with two independently prescribed vectors of moments.
The required native body mass margin follows by homogeneity. A work ratio under
different loads does not, in general, compare directional stiffness.
"""
from mutual_load import Two,base,patterns
from continuous_dp import Net,HI,LO,update,F,S,LAMBDA,case_point,read
from aperture_mech import P,R,write,csv,OUT
import os,json,numpy as np
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
@lru_cache(None)
def unit(tag):
    if tag=='trace':return read()
    return base(tag)
@lru_cache(None)
def anatomy():
    with np.load(R/'data/source/mount_basis.npz',allow_pickle=False)as v:
        u=.02*9.80665*(v['dist'][:,:10,1,0]-v['joints'][None,:10,0]*v['dist'][:,:10,0,0])
        m=v['body'][:,0,0]
        M=np.array([m[0],m[0]+m[1],m[2]])
        W=np.array([u[0],u[0]+u[1],u[2]])
        w,z=patterns()
        # Take the identical binary64 moments as the preceding load screen.
        assert np.allclose(W[:,1:],.02*w)and np.allclose(M[1:]/M[0],z)
        W[:,1:]=.02*w
        assert np.all(W>0.)
        return M,W
def load(tag,kind):
    q,_=unit(tag)
    m,w=anatomy();j=['common','light','heavy'].index(kind)
    assert np.max(np.abs(w[0,1:]-q['M']))<1.e-9
    return [q['M'],w[j,1:].tolist()if j else q['M']],[w[0,0],w[j,0]],m[j]/m[0]
def evaluate(t,p):
    return [case_point(q,t.b,p)[f]for f,q in enumerate(t.duo)]
def bound(g,mode,tol):
    den=g.low(1);assert den>0
    best=None;proof=[]
    for it in range(15):
        if mode=='ratio':
            a,x=g.endpoints()
            if best is None or a>best:best,p=a,x
            u=int(best*LAMBDA);v,t=g.linear(u,LAMBDA)
            lo=best;hi=max(lo,F(u,LAMBDA)+F(max(0,v),den))
        elif mode=='delta':
            h,x=g.diff_end()
            if best is None or F(h,S)>best:best,p=F(h,S),x
            v,t=g.linear(1)
            t=[a-int(best*S)for a in t]
            lo,hi=best,max(best,F(v,S))
        else:
            f=int(mode=='Wh')
            h,x=g.low_end(f)
            if best is None or F(h,S)<best:best,p=F(h,S),x
            v,t=update([-a for a in g.N[f]],[-a+r for a,r in zip(g.E[f],g.err[f])],True)
            t=[a+int(best*S)for a in t]
            lo,hi=min(best,F(-v,S)),best
        proof.append(dict(counts=g.counts,lower=float(lo),upper=float(hi),v=v,den=den))
        if hi-lo<=tol:break
        g=g.finer(t)
    else:raise RuntimeError('widening relaxation')
    W=evaluate(g.tiles,p)
    a,b=W
    if mode=='ratio':assert F(a[0],b[1])>=lo
    elif mode=='delta':assert F(a[0]-b[1],S)>=lo
    else:assert F(W[f][1],S)<=hi
    return dict(lo=str(lo),hi=str(hi),points=list(map(str,p)),proof=proof,witness=W)
def fit(job):
    tag,kind=job
    q,b=unit(tag)
    m,entry,r=load(tag,kind)
    t=Two(q,b,m)
    d=dict(case=tag,kind=kind,ratio=r,drive=entry,load=m,upper=evaluate(t,[HI]*9))
    rows=[]
    for fixed in [True,False]:
        label='fixed' if fixed else'free'
        rg=t.root.copy()
        if fixed:rg[0]=[(HI,HI)]
        g=Net(t,rg)
        y={}
        for mode in ['ratio','Ws','Wh']+(['delta']if fixed else []):
            print(tag,kind,label,mode,flush=True)
            y[mode]=bound(g,mode,F(1,10**8)if mode=='delta'else F(1,10**6))
        def v(u,k):return F(y[u][k])
        h=[float(v('ratio',s))for s in ('lo','hi')]
        z=[float(v('Ws',s)/v('Wh',a))for s,a in [('lo','hi'),('hi','lo')]]
        rows.append(dict(case=tag,load=kind,layout=label,mass_ratio=r,paired_lo=h[0],paired_hi=h[1],
            margin_lo=r*np.sqrt(h[0])-1,margin_hi=r*np.sqrt(h[1])-1,
            equal_lo=r*r*h[0],equal_hi=r*r*h[1],independent_lo=z[0],independent_hi=z[1],
            margin_opt_lo=r*np.sqrt(z[0])-1,margin_opt_hi=r*np.sqrt(z[1])-1,
            delta_lo=float(v('delta','lo'))if fixed else None,delta_hi=float(v('delta','hi'))if fixed else None))
        print(rows[-1],flush=True)
        d[label]=y
        del g
    return d,rows
def main():
    jobs=[(t,l) for l in ('heavy','common','light')for t in ['focal','all','trace']]
    out=[];rows=[]
    with ProcessPoolExecutor(min(5,int(os.environ.get('TITAN_WORKERS','4'))))as pool:
        for d,r in pool.map(fit,jobs):
            out.append(d);rows.extend(r)
            write('mass_bounds.json',out);csv('mass_summary',rows)
    print('done',len(out))
if __name__=='__main__':main()

