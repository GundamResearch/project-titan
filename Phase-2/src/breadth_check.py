"""Independent finite thickness checks of the plate bounds with two 3D element assemblers."""
from breadth import *
from plate_trace import graph,diag,H
from trace_direct import assembly,equilibrium
from paired import ratio,energy
def spectral(k):
    h,a,w,s,lev=k
    A0,err0=plane(k,'strain');A1,err1=plane(k,'stress')
    Q,row=operator(k)
    # Omit the nominally clamped, zero-displacement line.
    free=np.ones(len(Q),bool);free[[0,1,len(Q)//2,len(Q)//2+1]]=False
    def sel(a):return a[free,:][:,free]
    lo=eigvalsh(sel(Q),sel(A0))
    hi=eigvalsh(sel(Q),sel(A1))
    assert lo.min()>1-2.e-7 and hi.max()<1+2.e-7,(k,lo.min(),hi.max())
    B=diag(Q,row['nz'])
    _,C,u=assembly(k)
    err=np.max(abs(C-B))/np.max(abs(B))
    assert err<2.e-8
    return k,dict(height=h,ap=a,width=w,slope=s,level=lev,dof=row['dof'],dof_other=u['ndof'],
                  residual_A0=err0,residual_A1=err1,residual_3D=row['residual'],
                  min_vs_strain=lo.min(),max_vs_strain=lo.max(),min_vs_stress=hi.min(),max_vs_stress=hi.max(),
                  relative=err),B,C
def designs():
    for tag,pos,ap,kind in tasks():
        for lev in [1,0,2]:
            if lev!=1 and ap!='table':continue
            for w in ([19.5,29.25,39.,48.75,78.,100.,115.,150.,205.,400.] if lev==1 else [39.]):
                _,q,_=replacement(tag,pos,ap,kind,w,lev)
                yield (tag,pos,ap,kind,w,lev),q
def line(x,a):
    # positive max lower certifies existence. Negative max upper certifies exclusion.
    return np.max(a[0].astype(float)+a[1].astype(float)/x)/S
def main():
    cases=list(designs())
    keys=sorted(set(k[pos-1] for (_,pos,_,_,_,_),q in cases for k in q['keys']))
    other={k for _,q in cases for row in q['keys'] for k in row}-set(keys)
    direct={};mech={};records=[]
    print(len(keys),len(other),'pairs of physical solves',flush=True)
    src=load_ops()
    with ProcessPoolExecutor(workers())as pool:
        for k,C,t in pool.map(assembly,sorted(other)):
            direct[k]=C
            mech[k]=diag(src[k],t['nz'])
        for i,(k,u,b,c)in enumerate(pool.map(spectral,keys)):
            records.append(u);direct[k]=c;mech[k]=b
            if i%25==0:print(i,'elastic checks',flush=True)
    csv('breadth_spectral',records)
    lines=np.load(D/'breadth_controls.npz',allow_pickle=False)
    rows=[]
    for job,q in cases:
        tag,pos,ap,kind,w,lev=job
        M=load(tag,kind)[0]
        cases2=[dict(q,M=y) for y in M]
        G=[graph(z,mech,f)for f,z in enumerate(cases2)]
        N=[a-b for a,b in [tuple(v[j]for v in G)for j in [0,1]]]
        N[0][0,:-1]=-1.e8
        ix=trace(*N)
        Z=[equilibrium(z,f,direct,ix)for f,z in enumerate(cases2)]
        rel=max(abs(a/energy(g,ix)-1)for a,g in zip(Z,G))
        assert rel<1e-8 and ix[0]==16
        cond=np.ones((9,len(H)),bool);cond[0,:-1]=False
        b,p,_,_,_,_=ratio(*G,-1,cond)
        upper=lower=None
        if lev==1:
            upper,lower=[line(w,lines['_'.join(map(str,[*job[:4],k]))])for k in ['over','under']]
            assert Z[0]-Z[1]<=upper+5e-9 and lower<=upper
        rows.append(dict(case=tag,position=pos,AP=ap,load=kind,width=w,level=lev,Wshort=Z[0],Wtall=Z[1],
                     delta=Z[0]-Z[1],G=Z[0]/Z[1],Gmax=b,relative=rel,
                     lower_continuous=lower,upper_continuous=upper,centers='/'.join(map(str,H[ix]))))
    csv('breadth_direct',rows)
    print(len(rows),'checks passed',max(x['relative']for x in rows))
if __name__=='__main__':main()
