"""A rational Bernstein enclosure for continuous relative insertion heights.

Requires only the exported nodal compliances and geometric coefficients.  Treat
all input doubles as exact rationals. Work enclosures isolate the error of the
subsequent control-net computation from the uncertainty of the FE solution.
See paper/Continuous.md for the derivation. All powers of two below are explicit.
"""
import numpy as np,json,math,os,sys,itertools,time
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from dataclasses import dataclass
R=Path(__file__).resolve().parents[1]
DIR=Path(os.environ.get('TITAN_OUT',str(R)))/'continuous'
I=np.int64
LO=F(1,10);HI=F(9,10)
Q=12
SZ=42; S=1<<SZ
SF=36; SU=55; B=25
SHIFT=SF+SU-1-SZ
assert B<SHIFT<=2*B
# B[k,j] converts a power coefficient j to the k-th degree-12 control
# numerator. The common denominator cancels from both numerator and weight.
D=math.lcm(*(math.comb(Q,j)for j in range(Q+1)))
BB=np.array([[D*math.comb(k,j)//math.comb(Q,j) if j<=k else 0 for j in range(Q+1)] for k in range(Q+1)],dtype=object)
def bern(x):return BB[:,:len(x)]@np.asarray(x,object)
def mul(*v):
    h=v[0]
    for t in v[1:]:h=np.convolve(h,t)
    return h
def gcdv(a):
    g=0
    for x in a:
        g=math.gcd(g,x)
        if g==1:return 1
    return g
def scale(items):
    a=list(items); d=math.lcm(*(v.denominator for v in a))
    return np.array([v.numerator*(d//v.denominator) for v in a],object),d
def floor_scaled(y,g,top=1,bot=1):
    z=np.asarray(y,dtype=object)
    w=np.asarray(g,dtype=object).reshape((len(g),)+(1,)*(z.ndim-1))
    o=(z*int(top))//(w*int(bot))
    return np.array(o,dtype=I)
def knots(ns):
    return sorted(set([LO,HI]+[p for n in ns for j in range(n+1)for p in (F(j,n)-LO,F(j,n)+LO)if LO<p<HI]))
def cum(n,r):
    # Integrated vertical H27 basis from zero to r, multiplied by five.
    assert 0<=r<=1
    q=n*r;j=math.floor(q);u=q-j
    t=[F(0)]*(2*n+1)
    for i in range(j):
        t[2*i]+=1;t[2*i+1]+=4;t[2*i+2]+=1
    if j<n:
        t[2*j]+=4*u**3-9*u*u+6*u
        t[2*j+1]+=12*u*u-8*u**3
        t[2*j+2]+=4*u**3-3*u*u
    return [F(x)*5/(6*n)for x in t]
@lru_cache(32000)
def poly(n,l,r):
    # Interpolate the cubic integral at 0,1/3,2/3,1 in exact arithmetic.
    for q in (l-LO,l+LO):
        assert (q+r-l)*n<=math.floor(q*n)+1
    v=[]
    for k in range(4):
        a=l+(r-l)*k/3
        v.extend(x-y for x,y in zip(cum(n,a+LO),cum(n,a-LO)))
    vals,d=scale(v)
    mat=np.array([[2,0,0,0],[-11,18,-9,2],[18,-45,36,-9],[-9,27,-27,9]],object)
    t=mat@vals.reshape(4,-1)
    g=math.gcd(2*d,gcdv(t.flat))
    if g!=1:t=t//g
    d=2*d//g
    assert list(t.sum(1))==[d,0,0,0]
    means=t@np.arange(2*n+1,dtype=object)
    assert [F(v,2*n*d)for v in means]==[l,r-l,0,0]
    return t,d
class Body:
    def __init__(self,A,n):
        assert A.shape==(4*(2*n+1),)*2
        assert np.array_equal(A,A.T)
        self.nz=n
        self.num,self.d=scale(F(float(v))for v in A.flat)
        self.num=self.num.reshape(A.shape)
        self.h=len(A)//2
        self.C=(self.num[:self.h,:self.h],self.num[self.h:,self.h:])
        self.cross=self.num[:self.h,self.h:]
def quadratic(y,A):
    # Only occupied vertical levels need the exact product.
    m=np.any(y!=0,axis=0)
    r=y[:,m]
    z=r@A[np.ix_(m,m)]@r.T
    out=[0]*9
    for (i,j),v in np.ndenumerate(z):out[i+j]+=v
    return np.array(out,object)
def vec(d,g):
    a=np.zeros((5,2*g.shape[1]),dtype=object)
    for k in (0,1):
        for j in (0,1):a[k:k+4,j::2]+=int(d[j,k])*g
    return a
def project(y,fac,other,weights,scale_num,scale_den,side=False):
    # Exact Bernstein numerator of a vector times c_self * c_other^2.
    J=mul(fac,other)
    p=np.zeros((len(J)+len(y)-1,y.shape[1]),object)
    for k,x in enumerate(J):p[k:k+len(y)]+=y*x
    return floor_scaled(bern(p),weights,scale_num,scale_den)
def pos(bar,side,axis,t):
    x,z,h,s,a=[F(bar[i])for i in ('x','z','h','slope','a')]
    return (x+s*h*t+side*a/2-F(axis[0]),z+h*t-F(axis[1]))
def coords(case,j,l,r):
    p=[]
    for b in case['bars']:
        for t in [l,r]:
            u=pos(b[j],1,case['axes'][j],t)
            w=pos(b[j+1],-1,case['axes'][j],t)
            p.extend([*u,w[0]-u[0],w[1]-u[1]])
            assert min(w[0]-u[0]-F(b[z]['slope'])*(w[1]-u[1])for z in [j,j+1])>0
    q,sc=scale(p);q=q.reshape(2,2,4).transpose(0,2,1).copy()
    q[:,:,1]-=q[:,:,0]
    area=[mul(g[1],g[2])-mul(g[0],g[3]) for g in q]
    for c in area:assert min(bern(c))>0
    R=[mul(c,c)for c in area]
    w=bern(mul(*R))
    assert min(w)>0
    return q[:,2:,:],sc,area,R,w
def tile(case,posts,j,l,r,keepw=False):
    # Coordinates scaled by sc, area by sc^2. q has shape [2,2,2].
    q,sc,g,R,w=coords(case,j,l,r)
    m=F(case['M'][j]);V=F(case['V'][j]);data=[]
    for f in range(2):
        a,b=posts[f][j:j+2]
        A,ta=poly(a.nz,l,r);B0,tb=poly(b.nz,l,r)
        y=vec(q[f],A);z=vec(q[f],B0)
        sa=ta*ta*a.d;sb=tb*tb*b.d
        # One limit on total material per gap.
        v2=mul(q[f,0],q[f,0])+mul(q[f,1],q[f,1]);v4=mul(v2,v2)
        d=math.lcm(V.numerator,sa,sb)
        tot=(quadratic(y,a.C[1])*(d//sa)+quadratic(z,b.C[0])*(d//sb))*(sc*sc)
        tot[:5]+=v4*(V.denominator*(d//V.numerator))
        p=bern(mul(R[1-f],tot))
        base=floor_scaled(p,w,S*m.numerator**2,d*m.denominator**2)
        # At an internal post the previous link acts on its caudal face.
        # Project the displacement of the cranial face on the next link.
        mask=np.any(z!=0,axis=0)
        h=z[:,mask]@b.cross[mask,:]
        iz=m.numerator*sc;iv=m.denominator
        load=project(y,g[f],R[1-f],w,iz<<SF,iv*ta)
        disp=project(h,g[f],R[1-f],w,iz<<SU,iv*tb*b.d)
        assert np.max(abs(load))<1<<57 and np.max(abs(disp))<1<<58
        data.append((base,load,disp))
    if keepw:return data,w
    return data
def safe_prod(A,B):
    # Both operands are integer. Cubic products are never used in these dots.
    # A width times maxima bound guards every signed 64-bit accumulator.
    assert A.shape[1]==B.shape[1]
    assert A.shape[1]*int(np.max(abs(A)))*int(np.max(abs(B)))<2**60
    return A@B.T
def coupling(Z,Y):
    # Exact floor(-2 z.y S) for quantized components. Split dot products into two limbs.
    assert SHIFT==48 and B==25
    Y=-Y
    a=Z>>B;b=Z-(a<<B);c=Y>>B;d=Y-(c<<B)
    e=safe_prod(a,c);f=safe_prod(b,d);g=safe_prod(a,d)+safe_prod(b,c)
    assert int(abs(e).max())<2**57
    cross=(e<<(2*B-SHIFT))+((g+(f>>B))>>(SHIFT-B))
    assert max(Z.shape[1],Y.shape[1])<512 and max(abs(Z).max(),abs(Y).max())<2**60
    # Cumulative norms of load and displacement in their respective lattice units.
    zu=max(sum(map(abs,map(int,r)))for r in Z)
    yu=max(sum(map(abs,map(int,r)))for r in Y)
    err=((zu+yu+Z.shape[1]+(1<<SHIFT)-1)>>SHIFT)+1
    assert err<50000
    return cross,err
def read(frame=0,level=1):
    meta=json.loads((DIR/'independent.json').read_bytes())
    t=next(c for c in meta['cases']if c['frame']==frame and c['level']==level)
    with np.load(DIR/'vertical_response.npz',allow_pickle=False)as archive:
        y={tuple(b['key']):Body(archive['surface'+str(b['i'])],b['nz'])for b in meta['operators']if any(b['key']in k for k in t['keys'])}
    posts=[[y[tuple(z)]for z in r]for r in t['keys']]
    return t,posts
def parts(posts,j):
    axis={p.nz for a in posts for p in a[j:j+2]}
    x=knots(axis)
    return list(zip(x,x[1:]))
def case_point(t,b,heights):
    assert len(heights)==9
    vals=[tile(t,b,j,x,x)for j,x in enumerate(heights)]
    out=[]
    for f in range(2):
        w=sum(int(v[f][0][0])for v in vals)
        err=0
        for j in range(8):
            u,e=coupling(vals[j][f][2][:1],vals[j+1][f][1][:1])
            err+=e;w+=int(u.item())
        out.append((w-err,w+9+err))
    return out
if __name__=='__main__':
    t=time.time();case,b=read()
    print('interval counts',[len(parts(b,j))for j in range(9)],flush=True)
    for h in [[HI]*9,[F(v,20)for v in [18,15,12,12,10,10,9,8,2]]]:
        w=case_point(case,b,h);print(np.array(w)/S,w,w[0][0]/w[1][0])
    y=[tile(case,b,0,*x)for x in parts(b,0)]
    print('OK',time.time()-t)

