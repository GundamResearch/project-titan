"""Direct equilibrium at all posterior threshold examples plus simultaneous stiffness and load.
The full system has up to 12 tensions and 10 active rotations. Unknowns are
solved in physical units with S1–S3 rotations fixed or omitted as specified.
"""
from pelvic_bound import *
from check_shared import chunk
from collections import defaultdict
import pandas as pd
from bernstein import S
def rows(h,form):
    q,b=unit(h['case'])
    return list(tail([.4,1.][form])[0])+[Bar(**r)for r in q['bars'][form]]
def variants(d):
    for label in ('fixed','free'):
        for mode,v in d[label].items():
            yield label,mode,np.array([.9]*3+[float(F(p))for p in v['points']])
def construction(data):
    keys=defaultdict(set)
    for h in data:
        for f in [0,1]:
            bars=rows(h,f)
            for _,_,p in variants(h):
                for j,b in enumerate(bars):
                    k=task(b,1)
                    if j:keys[k].add(p[j-1])
                    if j<12:keys[k].add(p[j])
    cp={};out=[]
    with ProcessPoolExecutor(min(5,int(os.environ.get('TITAN_WORKERS','4'))))as pool:
        for i,(k,c,y,g)in enumerate(pool.map(chunk,sorted(keys.items()))):
            cp[k]=c,{v:p for p,v in enumerate(y)}
            out.append(g)
            if i%10==0:print('direct',i,flush=True)
    csv('entry_operators',out)
    return cp
def build(d,f,cp,p):
    q,_=unit(d['case'])
    bars=rows(d,f);tall=rows(d,1)
    J=np.vstack([tail(1.)[2],q['axes']])
    r=[];dirs=[];w=[]
    for j,(a,b) in enumerate(zip(bars,bars[1:])):
        u=a.at(p[j],1);v=b.at(p[j],-1)
        L=np.linalg.norm(v-u);n=(v-u)/L
        V=EA*np.linalg.norm(tall[j].at(.9,1)-tall[j+1].at(.9,-1))
        r.append(n[0]*(u[1]-J[j,1])-n[1]*(u[0]-J[j,0]))
        dirs.append(n);w.append(L*L/V)
    assert len(r)==12 and min(r[2:])>0
    posts=[]
    for j,t in enumerate(bars):
        C,I=cp[task(t,1)];A=np.zeros((len(C),12))
        if j:
            a=4*I[p[j-1]];A[a:a+2,j-1]=dirs[j-1]
        if j<12:
            a=4*I[p[j]]+2;A[a:a+2,j]=-dirs[j]
        posts.append(A.T@C@A)
    return posts,w,np.array(r)
def matrix(saved,posterior):
    bars,w,r=saved
    h=np.diag(w)
    cut={'clamp':2,'open':2,'one':1,'ordinary':0,'tie':0}[posterior]
    if posterior=='tie':h[0,0]=0.
    for i,b in enumerate(bars):
        if posterior=='clamp'and i==2:continue
        h+=b
    h=h[cut:,cut:]
    R=np.diag(r)[cut:,2:]
    return h,R
def solve(d,f,A,k,ratio):
    h,r=A
    k0=0. if k=='locked'else k
    T=np.diag([k0]+[0.]*9)
    f0=int(k=='locked')
    B=np.block([[h,-r[:,f0:]],[r[:,f0:].T,T[f0:,f0:]]])
    force=np.tile(np.r_[0.,d['load'][f]][:,None],(1,len(ratio)))
    force[0]=np.array(ratio)*d['drive'][f]
    rhs=np.vstack([np.zeros((len(h),len(ratio))),force[f0:]])
    q=np.linalg.solve(B,rhs)
    links=q[:len(h)];theta=np.zeros_like(force);theta[f0:]=q[len(h):]
    W=(theta*force).sum(0)
    err=abs(B@q-rhs).max()
    balance=abs(W-(links*(h@links)).sum(0)-(theta*(T@theta)).sum(0)).max()
    assert err<1e-7 and balance<1e-8 and np.isfinite(W).all()
    assert links.min()>-1e-6
    return W,theta,links,err,balance
def shift(a,b,m,k):
    if k=='locked':return -b*b/a
    return (a*m*m+2*b*m-k*b*b)/(1+k*a)
def main():
    data=json.loads((P/'mass_bounds.json').read_bytes())
    tab=pd.read_csv(P/'pelvic_envelope.csv',converters={f+s:float for f in 'SH' for s in 'abm'})
    cp=construction(data);tested=[];check=[];sweep=[];threshold=[]
    for d in data:
        case=d['case'];kind=d['kind'];meta=dict(case=case,load=kind)
        for descriptor,key,p in variants(d):
            assemblies=[build(d,f,cp,p)for f in [0,1]]
            ref=np.array(d[descriptor][key]['witness']).mean(1)/S
            for f,u in enumerate(assemblies):
                W,theta,t,e,v=solve(d,f,matrix(u,'tie'),0.,[0.])
                rel=abs(W[0]/ref[f]-1)
                assert rel<1.e-8
                tested.append(dict(**meta,layout=descriptor,mode=key,form=f,work=W[0],relative=rel,
                                   max_abs_deg=np.degrees(abs(theta)).max(),peak_tension=t.max(),residual=e,energy=v))
            if key=='delta':saved=assemblies;baseline=ref
        for model in ('tie','ordinary','one','open','clamp'):
            g=tab[(tab.case==case)&(tab.load==kind)&(tab.posterior==model)].iloc[0]
            matrices=[matrix(u,model)for u in saved]
            for k in [0,25000,50000,100000,150000,200000,400000,800000,1600000,'locked']:
                scales=np.arange(101)/50
                results=[];tags=[]
                for f in [0,1]:
                    W,theta,t,e,v=solve(d,f,matrices[f],k,scales)
                    a,b,m=[g['SH'[f]+l]for l in 'abm']
                    y=baseline[f]+shift(a,b,m*scales,k)
                    rel=np.max(abs(W/y-1))
                    assert rel<1e-8,(model,case,kind,rel)
                    check.append(dict(**meta,posterior=model,k=k,form=f,n=len(W),relative=rel,residual=e,
                        energy=v,peak_deg=np.degrees(abs(theta)).max(),least=t.min(),peak=t.max()))
                    results.append(W)
                a,b=results
                for i,z in enumerate(scales):
                    sweep.append(dict(**meta,posterior=model,k=k,drive=z,short=a[i],tall=b[i],delta=a[i]-b[i],G=a[i]/b[i]))
            for type0 in ('k','d'):
                for n in range(int(g['n'+type0.upper()])):
                    lower,upper=[g[type0+str(n)+side]for side in ['L','U']]
                    pad=max(upper-lower,1. if type0=='k'else 1.e-5)
                    dif=[]
                    for q in [lower-pad,upper+pad]:
                        assert q>=0
                        k,drive=(q,0)if type0=='k'else(0,q)
                        v=[solve(d,f,matrices[f],k,[drive])[0][0]for f in (0,1)]
                        dif.append(v[0]-v[1])
                    assert min(dif)<0<max(dif),(case,kind,lower,upper,pad,dif)
                    threshold.append(dict(**meta,posterior=model,measure=type0,index=n,lo=lower,hi=upper,step=pad,left=dif[0],right=dif[1]))
    for name,z in [('mass_direct',tested),('entry_direct',check),('joint_sweep',sweep),('entry_brackets',threshold)]:csv(name,z)
    print('mass',len(tested),max(a['relative']for a in tested),'pelvis',sum(t['n']for t in check),max(t['relative']for t in check),'brackets',len(threshold))
if __name__=='__main__':main()

