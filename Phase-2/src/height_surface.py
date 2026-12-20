"""Independent separable H27 operator on a complete set of vertical line loads.
The input geometry follows the paired study. No primal element code is called here
except as a cross-check at continuous placement values. Length SI, force N.
"""
import sys,os,json,time,math
from pathlib import Path
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor
from itertools import product
import numpy as np
from scipy.sparse import coo_matrix,kron,bmat
from scipy.linalg import cholesky_banded,cho_solve_banded
from two_levels import structure,task,EA,OUT,Bar
from prism import weights,evaluate_bar
DIR=OUT/'continuous'
def uni(n,L):
    h=L/n
    M=np.array([[4,2,-1],[2,16,2],[-1,2,4.]])*h/30
    K=np.array([[7,-8,1],[-8,16,-8],[1,-8,7.]])/(3*h)
    D=np.array([[-3,-4,1],[4,0,-4],[-1,4,3.]])/6
    ix=2*np.arange(n)[:,None]+np.arange(3)
    def mat(a):
        return coo_matrix((np.tile(a.ravel(),n),(ix.repeat(3,axis=1).ravel(),np.tile(ix,(1,3)).ravel())),shape=(2*n+1,2*n+1)).tocsr()
    return [mat(q) for q in (M,D,D.T,K)]
def tensor(x,y,z):
    return kron(z,kron(y,x,format='csr'),format='csr')
def sizes(key):
    h,a,w,s,l=key
    nx,ny,d,n0=[(3,2,.025,6),(5,3,.015,10),(6,4,.012,13)][l]
    return nx,ny,max(n0,math.ceil(h/d))
def operator(key):
    h,a,w,s,l=key
    nx,ny,nz=sizes(key)
    un=[uni(n,L)for n,L in zip((nx,ny,nz),(a,w,h))]
    raw={(i,j):tensor(*(un[k][int(i==k)+2*int(j==k)]for k in range(3)))for i,j in product(range(3),repeat=2)}
    def shear(i):
        return [(i,1.)]+([(0,-s)]if i==2 and s else [])
    Q={(i,j):sum((f*g)*raw[r,c]for r,f in shear(i)for c,g in shear(j))for i,j in raw}
    E=9.8e9;nu=.30
    mu=E/(2+2*nu);lam=2*mu*nu/(1-2*nu)
    vol=mu*sum(Q[i,i]for i in range(3))
    K=bmat([[lam*Q[i,j]+mu*Q[j,i]+(vol if i==j else 0)for j in range(3)]for i in range(3)],format='csr')
    m=K.shape[0]//3
    shape=(2*nz+1,2*ny+1,2*nx+1)
    idx=np.arange(m).reshape(shape)
    # Put displacement components next to each other, then fix the bottom.
    iy=np.arange(m*3).reshape(3,m).T.ravel()
    K=K[iy,:][:,iy].tocsc()
    # A vertical line load is a point in height and uniform over transverse breadth.
    # Its work projection is the matching transverse average of displacement.
    t=np.zeros((2*ny+1,))
    for j in range(ny):t[2*j:2*j+3]+=[1/(6*ny),4/(6*ny),1/(6*ny)]
    n=2*nz+1
    assert abs(t.sum()-1)<1.e-14
    W=np.zeros((3*m,4*n),order='F')
    for side,x in enumerate([0,-1]):
        for k in range(n):
            for comp,i in enumerate((0,2)):W[idx[k,:,x]*3+i,2*(n*side+k)+comp]=t
    off=3*idx[0].size
    D=K[off:,off:].tocoo()
    ix=D.row>=D.col; r=(D.row[ix]-D.col[ix]);c=D.col[ix]
    B=np.zeros((r.max()+1,D.shape[0]),order='F')
    B[r,c]=D.data[ix]
    L=cholesky_banded(B,lower=True,overwrite_ab=True,check_finite=False)
    U=np.zeros_like(W)
    U[off:]=cho_solve_banded((L,True),np.asfortranarray(W[off:]),overwrite_b=True,check_finite=False)
    C=W.T@U
    res=(K@U-W)
    err=abs(res[off:]).max()
    F=W.copy();F[:off]+=res[:off]
    r=F.reshape(m,3,-1).transpose(0,2,1)
    z,y,x=np.indices(shape).reshape(3,-1)
    X=np.column_stack([x*a/(2*nx)+s*z*h/(2*nz),y*w/(2*ny),z*h/(2*nz)])
    ferr=abs(r.sum(axis=0)).max()
    merr=abs(np.cross(X[:,None,:],r).sum(axis=0)).max()
    rec=abs(C-C.T).max()/abs(C).max()
    assert max(err,ferr,merr,rec)<2.e-6
    return .5*(C+C.T),dict(nx=nx,ny=ny,nz=nz,dof=K.shape[0],residual=err,force=ferr,moment=merr,reciprocal=rec)
def projection(nz,p):
    return np.kron(np.eye(2),np.kron(weights(nz,(p-.1,p+.1))[:,None],np.eye(2)))
def single(key):
    h,a,w,s,l=key
    C,row=operator(key)
    test=[.100,.1746522,.311736,.5388121,.84637499,.9]
    D,q=evaluate_bar(Bar(0.,0.,h,a,w,s),l,len(test),[(p-.1,p+.1)for p in test])
    assert q['nz']==row['nz']
    P=np.column_stack([projection(row['nz'],p)for p in test])
    E=P.T@C@P
    row.update(max_difference=abs(E-D).max(),patch_rel=abs(E-D).max()/abs(D).max(),
               diag_rel=np.max(abs(E.diagonal()/D.diagonal()-1)))
    assert row['patch_rel']<3.e-7 and row['diag_rel']<3.e-7,row
    return C,row
def inputs(frame,level):
    bars,axes,moment=structure()
    systems=[[t.short(f)for t in bars[frame][3:]]for f in (.4,1.)]
    ref=[float(EA*np.linalg.norm(b.at(.9,-1)-a.at(.9,1)))for a,b in zip(systems[1],systems[1][1:])]
    return systems,axes[3:],moment,ref
def metadata(frame,l):
    systems,axes,moment,ref=inputs(frame,l)
    return dict(frame=frame,level=l,bars=[[dict(vars(t))for t in b]for b in systems],axes=axes.tolist(),
                M=moment.tolist(),V=ref,keys=[[task(t,l)for t in b]for b in systems])
def build(sched,jobs=4):
    DIR.mkdir(exist_ok=True)
    meta=[metadata(*x)for x in sched]
    keys=sorted(set(tuple(k) for x in meta for b in x['keys']for k in b))
    info=[]
    C={}
    with ProcessPoolExecutor(jobs)as pool:
        for j,(k,(a,row))in enumerate(zip(keys,pool.map(single,keys))):
            C['surface'+str(j)]=a
            info.append(dict(key=k,i=j,**row))
            print(j,k,'resid',round(row['residual'],14),'diff',round(row['patch_rel'],14),flush=True)
    data=dict(cases=meta,operators=info)
    (DIR/'independent.json').write_text(json.dumps(data,indent=2,default=lambda x:x.item(),allow_nan=False))
    np.savez_compressed(DIR/'vertical_response.npz',**C)
    print('count',len(keys),'max discrepancy',max(t['patch_rel'] for t in info))
if __name__=='__main__':
    if '--test'in sys.argv:
        k=task(inputs(0,1)[0][1][0],1)
        a,row=single(k)
        print(k,row)
    else: build([(0,1),(0,0),(0,2),(22,1),(36,1),(30,1)],min(4,int(os.getenv('TITAN_WORKERS','4'))))

