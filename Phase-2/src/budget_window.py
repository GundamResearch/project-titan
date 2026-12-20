"""Re-match the volume of the S1-D1 link to its tall length at each location.
Use exact outward bounds on the square root. Other tests vary the material
of this link on the same multiplier in both forms, independently of height.
"""
from window import source,base,positivity,bisect,cells,controls,unpack,R
import junction as j
from fractions import Fraction as F
import numpy as np,math,sys
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from bernstein import HI
@lru_cache(None)
def ref(case):
    a,b=source(case,1)[:2]
    return sum((x-y)**2 for x,y in zip(j.face(a,1,HI),j.face(b,-1,HI)))
def ratio(G,z):
    # The two tensor fields are scaled by the same integer.
    # The eighth slot of the tall form is squared length times H.
    A=1<<47
    a=G[8].ravel()*int(z.numerator)*(A*A)
    b=G[15].ravel()*int(z.denominator)
    assert min(b)>0
    x=a//b
    return F(math.isqrt(int(min(x))),A),F(math.isqrt(int(max(x)))+1,A)
def worst(G,band):
    v=[]
    for n,t in zip([0,8],band):
        C=G[n:n+6]*t.denominator
        assert min(G[n+6].flat)>0
        C[1:4]+=(t.numerator-t.denominator)*G[n+6]
        v.append(C)
    return np.concatenate(v)
def sufficient(G,case,u,t,policy,depth=0):
    w=ratio(G,ref(case)) if policy=='match' else u[2]
    guard=F(1,100000)
    if positivity(worst(G,w),t,guard):return (1,depth)
    assert depth<32,(u,depth,policy)
    # Vary the inverse material factor independently of the two coordinates.
    i=(0,1,0,1,2)[depth%5] if policy!='match'else depth%2
    a,b=u[i];m=(a+b)/2
    parts=(G,G)if i==2 else bisect(G,i)
    runs=[]
    for piece,pair in zip(parts,[(a,m),(m,b)]):
        cell=list(u);cell[i]=pair
        runs.append(sufficient(piece,case,cell,t,policy,depth+1))
    return (sum(x[0]for x in runs),max(x[1]for x in runs))
def verify(job):
    pat,tag,n,policy,hi=job
    case=(tag,n)
    occ=[source(case,f)for f in (0,1)]
    a,b=F(4,5),F(hi,10000)
    xs,ys=[cells(occ[0][i],occ[1][i],a,b)for i in [3,4]]
    count=dep=0;t=base(case,pat)
    for x in xs:
        for y in ys:
            G=np.concatenate([controls(case,f,x,y,True)for f in (0,1)])
            size,h=sufficient(G,case,(x,y,(F(20,21),F(20,19))),t,policy)
            count+=size;dep=max(dep,h)
    out=dict(pattern=pat,case=tag,level=n,policy=policy,lo=float(a),hi=float(b),margin=1.e-5,
             cells=len(xs)*len(ys),leaves=count,depth=dep)
    print(out,flush=True)
    return out
def main():
    items=[(pat,tag,n,q,v)for pat,q,v in [('plus','match',8240),('plus','range',8230),('uniform','match',8315),
              ('uniform','range',8300)]for n in (0,1,2)for tag in ('all','focal')]
    with ProcessPoolExecutor(j.jobs())as pool:b=list(pool.map(verify,items))
    j.save('budget_windows',b)
if __name__=='__main__':main()
