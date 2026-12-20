"""S1 drive on a D1 substitute. Use the same extracted controls as the zero-drive bound.
Plane bounds apply to the complete D1 quadratic in both face loads before eliminating z.
"""
from path_drive import *
from chain_test import margin
import bridge_width as bw
from mass_bounds import load
import bridge_check as direct
from collections import defaultdict
from check_shared import chunk
from height_surface import task
from bernstein import case_point
from pelvic_direct import solve
from itertools import product
sides={'ordinary':('ordinary','ordinary'),'tie':('tie','tie'),'one':('one','one'),'open':('open','open'),
       'clamp':('clamp','clamp'),'near':None,'wide':None}
def names(mode,side):
    if sides[mode]is not None:return sides[mode]
    v=['tie','ordinary']if mode=='near'else['clamp','open']
    return v if side=='min'else v[::-1]
@lru_cache(128)
def raw(tag,ap,kind,side,width):
    return [bw.source(tag,ap,kind,x,side,width)for x in ('clamp','tie','ordinary','one','open')]
def one(tag,ap,kind,posterior,width,on,side):
    vals=raw(tag,ap,kind,side,width)
    a,b=names(posterior,side)
    A,o=vals[['clamp','tie','ordinary','one','open'].index(a)]
    B,u=vals[['clamp','tie','ordinary','one','open'].index(b)]
    assert A==B
    m=load(tag,kind)[1]
    return A,[(r,x,on*y,z,frac(t))for (r,x,y,z),t in zip([o[0],u[1]],m)]
def buildpoly(A,co):
    # Multiply the difference by w F_s F_h, F=w+k(r*w+a).
    base=bw.polynomials(A,*[p[:4]for p in co])
    for j,(r,a,b,c,m)in enumerate(co):
        sign=1-2*j
        t,d=co[1-j][:2]
        x=np.array([0,a*m*m+2*b*m,r*m*m],dtype=object)
        base[:,0]+=sign*np.convolve(x,[F(),F(1)])
        base[:,1]+=sign*np.convolve(x,[d,t])
    for w,k in [(F(39),F(0)),(F(201,5),F(231432)),(F(29),F(7834325))]:
        mm=[(r+a/w,b/w,m)for r,a,b,c,m in co]
        H=A+(co[0][3]-co[1][3])/w
        v=H+sum((1-2*j)*correction(*p,k)for j,p in enumerate(mm))
        v*=w*(1+k*mm[0][0])*(1+k*mm[1][0])*w*w
        assert v==sum(base[i,j]*(w**i)*(k**j)for i in range(4)for j in range(3))
    return base
def allpos(row):
    a,b,c=row
    return a>0 and c>0 and (b>=0 or b*b<4*a*c)
def prop(c):
    return all(map(allpos,c))
def trial(tag,ap,kind,post,w,on):
    rec=dict(case=tag,AP=ap,kind=kind,posterior=post,width=float(w or 0),coupled=on)
    cert={}
    for side in ('min','max'):
        A,q=one(tag,ap,kind,post,w,on,side)
        z=buildpoly(A,q)
        if w is None:
            c=bw.controls_w(z,F(117,4),F(195,4))
        else:
            c=np.array([[sum(row[j]*F(w)**i for i,row in enumerate(z))for j in range(3)]],object)
        sg=1 if side=='min'else -1
        rec[side+'_across']=int(prop(sg*c))
        rec[side+'_zero']=int(min(sg*c[:,0])>0)
        rec[side+'_lock']=int(min(sg*c[:,2])>0)
        cert[side]=dict(A=str(A),inputs=[[str(v) for v in b]for b in q],
                      coeff=[[str(v) for v in b]for b in c])
        if w is not None:
            H=A+(q[0][3]-q[1][3])/F(w)
            mm=[(r+a/F(w),b/F(w),m)for r,a,b,c,m in q]
            v0=H+sum((1-2*j)*correction(*p,0)for j,p in enumerate(mm))
            v1=H+sum((1-2*j)*correction(*p,'locked')for j,p in enumerate(mm))
            rec[side+'_at0']=float(v0);rec[side+'_atLock']=float(v1)
            rec[side+'_floor']=margin(H,mm,sg)
            roots=root_bounds(polynomial(H,mm))
            rec[side+'_roots']=len(roots)
            for i,t in enumerate(roots):rec[side+'_root'+str(i)]=float(sum(t)/2)
    return rec,cert
def framework():
    rows=[];proof=[]
    for tag,ap,kind in product(['focal','all'],['table','normal','angled'],['common','heavy']):
        for width in [None,29.25,39.,48.75]:
            for post,on in product(sides,[1,0]):
                rec,cert=trial(tag,ap,kind,post,width,on)
                proof.append(cert);rows.append(rec)
        print(tag,ap,kind,len(rows),flush=True)
    csvpath('projected_drive',rows);savepath('projected_proof',proof)
def direct_check():
    entries=direct.chosen()
    jobs=defaultdict(set)
    for _,_,q,loc in entries:
        p=[.90]*3+list(map(float,loc))
        for f in range(2):
            for j,z in enumerate(direct.chain(q,f)):
                if j:jobs[task(z,1)].add(p[j-1])
                if j<12:jobs[task(z,1)].add(p[j])
    cp={};audit=[]
    with ProcessPoolExecutor(min(4,int(os.environ.get('TITAN_WORKERS','4'))))as pool:
        for key,C,y,row in pool.map(chunk,sorted(jobs.items())):
            cp[key]=(C,{x:j for j,x in enumerate(y)})
            audit.append(row)
    csvpath('projected_operators',audit)
    rows=[]
    for rec,t,q,loc in entries:
        tag,ap,kind,width=rec.values()
        A=[direct.coupled(q,f,cp,loc)for f in (0,1)]
        cfg=dict(load=[u['M']for u in t.duo],drive=load(tag,kind)[1])
        base=np.array([np.mean(case_point(u,t.b,loc)[f])/S for f,u in enumerate(t.duo)])
        for post,on in product(sides,[1,0]):
            _,coeff=one(tag,ap,kind,post,width,on,'min')
            H,L=one(tag,ap,kind,post,width,on,'max')
            block=[direct.direct_system(r,v,on)for r,v in zip(A,names(post,'min'))]
            for k in [0,20000,100000,500000,2000000,'locked']:
                directdata=[solve(cfg,f,u,k,[1.])for f,u in enumerate(block)]
                v=np.array([s[0].item()for s in directdata])
                low=bw.intercept(tag,ap,kind,'min');high=H
                pred=base.copy()
                for j,(r,a,b,c,m)in enumerate(coeff):
                    sign=1-2*j;w=F(width)
                    y=correction(r+a/w,b/w,m,k)
                    pred[j]+=float(y)
                    low+=sign*(c/w+y)
                    r,a,b,c,m=L[j]
                    high+=sign*(c/w+correction(r+a/w,b/w,m,k))
                rel=float(max(abs(pred/v-1)))
                diff=v[0]-v[1]
                assert rel<1.e-8 and float(low)-1.e-7<=diff<=float(high)+1.e-7
                rows.append(dict(**rec,posterior=post,coupled=on,k=k,relative=rel,delta=diff,
                           Wshort=v[0],Wtall=v[1],G=v[0]/v[1],floor=float(low),upper=float(high),
                           peak=max(float(np.degrees(abs(z[1])).max())for z in directdata)))
    csvpath('projected_direct',rows)
    print('driven widths',len(rows),max(v['relative']for v in rows),max(v['peak']for v in rows))
if __name__=='__main__':
    framework()
    direct_check()
