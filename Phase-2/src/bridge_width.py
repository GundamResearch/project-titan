"""Interval certificate for restoring the D1 reaction with unknown transverse width.
Tensor-product bound on w and k. The only unknown breadth in this test belongs
to a substituted D1. It need not have the same section as the rest of the model.
"""
from breadth import *
from pelvic_bound import frac,work,face,upper_section,tail,geometry,EA,root_bounds,rounded
from height_surface import task
from fractions import Fraction
from math import comb
from functools import lru_cache
import math
def entry(q,f):
    limb,V0,axes,z=tail([.4,1.][f])
    ht=tail(1.)[0]
    d1,d2=[Bar(**u)for u in q['bars'][f][:2]]
    t=ht+[Bar(**q['bars'][1][0])]
    V=[frac(EA*np.linalg.norm(a.at(.9,1)-b.at(.9,-1)))for a,b in zip(t,t[1:])]
    bars0=limb+[d1]
    U=[];D=[];E=[]
    for i in range(3):
        e,c=geometry(bars0[i],bars0[i+1],axes[i])
        if i:E.append(-work(V0[:2,2:],U[-1],e))
        D.append([work(V0[2:,2:],e,e),work(V0[:2,:2],e,e)if i<2 else F(0),c/V[i]])
        U.append(e)
    m,n=E;a,b,c=[sum(row)for row in D]
    R=dict(clamp=D[2][2],tie=c-n*n/(b-m*m/(a-D[0][2])),ordinary=c-n*n/(b-m*m/a),one=c-n*n/b,open=c)
    vals=list(R.values());assert min(vals)>0 and vals==sorted(vals)
    g,_=geometry(d1,d2,q['axes'][0])
    return R,U[2],g
def post(C,w,e,g,M):
    # Positive resisting moment at the entry, prescribed moment M at gap 1.
    a=work(C[:2,:2],e,e)*w
    b=-work(C[:2,2:],e,g)*w*frac(M)
    c=work(C[2:,2:],g,g)*w*frac(M)**2
    assert a>0 and c>0 and b<0 and a*c>b*b
    return a,b,c
@lru_cache(1)
def axes():
    with np.load(D/'breadth_controls.npz',allow_pickle=False)as f:
        return {k:np.max(f[k][0]).item()for k in f.files}
def intercept(tag,ap,kind,side):
    k='_'.join([tag,'1',ap,kind,'over' if side=='max'else'under'])
    return F(axes()[k],S)
def width_work(A,w,k):
    # A=(R,alpha,beta,gamma) with units expressed at original mm.
    r,a,b,c=A
    if k=='locked':return (c-b*b/(w*r+a))/w
    return (c-k*b*b/(w+k*(w*r+a)))/w
@lru_cache(128)
def section_cached(key,mode):return upper_section(local(key,mode))
@lru_cache(128)
def build_cached(tag,ap,kind,w,level):return replacement(tag,1,ap,kind,w,level)
def source(tag,ap,kind,posture,side,thickness=None,level=1):
    fit,z,_=build_cached(tag,ap,kind,REF if thickness is None else thickness,level)
    modes=['stress','strain']if side=='max'else ['strain','stress']
    if thickness is not None:modes=['physical','physical']
    if posture=='bounds':
        labels=['open','clamp']if side=='max'else['clamp','open']
    elif posture=='opposite':labels=['clamp','open']
    else:labels=[posture]*2
    t=fit(modes)
    out=[]
    for f in range(2):
        R,e,g=entry(z,f)
        w=F(REF if thickness is None else thickness)
        C=section_cached(z["keys"][f][0],modes[f])
        out.append((R[labels[f]],*post(C,w,e,g,t.duo[f]['M'][0])))
    return intercept(tag,ap,kind,side),out
def polynomials(A,S0,H0):
    # w times the short-tall difference, multiplied by two positive factors.
    # Collect increasing k power. Each coefficient is a polynomial in w.
    (r,a,b,c),(t,d,e,f)=S0,H0
    X=np.array([F(0),F(1)],object)
    G=np.array([a,r],object);H=np.array([d,t],object);I=np.array([c-f,A],object)
    def times(*terms):
        x=terms[0]
        for y in terms[1:]:x=np.convolve(x,y)
        return x
    out=[times(I,X,X),times(I,X,G+H),times(I,G,H)]
    out[1][:2]+=(e*e-b*b)*X
    out[2][:2]+=e*e*G-b*b*H
    return np.stack(out,axis=1)
def check_poly(A,S0,H0,P):
    for w,k in [(F(159,4),F(0)),(F(20),F(454658)),(F(100),F(9998511))]:
        def z(t):return w+k*(w*t[0]+t[1])
        exact=(A+width_work(S0,w,k)-width_work(H0,w,k))*w*z(S0)*z(H0)
        assert exact==sum(P[i,j]*w**i*k**j for i in range(4)for j in range(3))
def controls_w(P,start,end):
    # Power in w maps directly onto the degree-three Bernstein coefficients.
    h=end-start
    m=np.zeros((4,4),object)
    for i in range(4):
        for j in range(4):
            m[i,j]=sum(F(comb(i,k)*comb(j,k),comb(3,k))*start**(j-k)*h**k for k in range(min(i,j)+1))
    return m@P
def threshold(A,sh,L,U):
    poly=polynomials(A,*sh)
    check_poly(A,*sh,poly)
    c=controls_w(poly,L,U)
    # Each control must start strictly negative. Find all positive roots.
    assert all(x[0]<0 for x in c)
    runs=[root_bounds(row)for row in c]
    assert all(len(a)<3 for a in runs)
    lo=min((r[0][0]for r in runs if r),default=None)
    hi=max((r[-1][1]for r in runs))if all(len(r)==1 and z[2]>0 for r,z in zip(runs,c))else None
    fixed=all(not r for r in runs)and all(z[2]<0 for z in c)
    return lo,hi,fixed,dict(coefficients=[[str(t)for t in y]for y in c],
      roots=[[[str(a),str(b)]for a,b in v]for v in runs])
def record(config,w,thickness=None,level=1):
    L,U=map(F,w)
    meta=dict(zip(['case','AP','load','posterior'],config));params=[]
    meta.update(width_min=float(L),width_max=float(U),true3d=bool(thickness is not None),level=level)
    for side in ['max','min']:
        A,p=source(*config,side,thickness,level)
        lo,hi,none,a=threshold(A,p,L,U)
        meta[side+'_constant_negative']=int(none)
        meta[side+'_first']=None if lo is None else math.floor(lo*1000)/1000
        meta[side+'_last']=None if hi is None else math.ceil(hi*1000)/1000
        meta[side+'_start_mid']=float(A+width_work(p[0],(L+U)/2,0)-width_work(p[1],(L+U)/2,0))
        meta[side+'_locked_mid']=float(A+width_work(p[0],(L+U)/2,'locked')-width_work(p[1],(L+U)/2,'locked'))
        params.append(dict(A=str(A),operands=[list(map(str,q))for q in p],**a))
    assert meta['max_first'] is None or meta['min_last']is None or meta['max_first']<meta['min_last']
    return meta,params
def main():
    data=[];results=[]
    for c in product(['focal','all'],spans(),['common','heavy'],['bounds','tie','ordinary','one','open','clamp','opposite']):
        v,w=record(c,[29.25,48.75]);data.append(v);results.append(dict(config=c,envelopes=w))
        for z in [29.25,39.,48.75]:
            p,_=record(c,[z,z],z)
            data.append(p)
    d=pd.DataFrame(data)
    csv('entry_width',data);dump('entry_width_proof',results)
    print(d.query('true3d==False and posterior=="bounds"')[['case','AP','load','max_first','min_last','max_locked_mid','min_locked_mid']].round(3).to_string(index=False))
    print(d.query('true3d and posterior=="ordinary" and width_min==39 and AP=="table"')[['case','AP','load','max_first','min_last','max_locked_mid','min_locked_mid']].round(3).to_string(index=False))
if __name__=='__main__':main()
