"""Design a box using necessary tests at k=0 and lock. No grid optimum is a proof."""
import numpy as np
from fractions import Fraction as F
import junction as j
from bernstein import cum
from functools import lru_cache
def plain(s,unit):
    return np.array(s,float)/float(unit)
def shape(body,p):
    a=np.array([[float(x-y)for x,y in zip(cum(body.nz,q+F(1,10)),cum(body.nz,q-F(1,10)))]for q in p])
    return np.kron(a,np.eye(2))
@lru_cache(None)
def terms(case,f,p):
    a,b,u,s,t,c,y,V=j.endpoints(case,'mount',f)
    x,z=map(np.array,([list(map(float,j.face(v,i,q)))for q in p]for v,i in [(a,1),(b,-1)]))
    dx=z[None,:,0]-x[:,None,0];dz=z[None,:,1]-x[:,None,1]
    ar=(x[:,None,1]-u[1])*dx-(x[:,None,0]-u[0])*dz
    r=np.stack([dx,dz],axis=-1)/ar[:,:,None]
    A=(dx*dx+dz*dz)**2/float(V)/ar**2
    for k,B in enumerate([s,t]):
        G=shape(B,p)
        U=(G@plain(B.C[1-k],B.d)).reshape(len(p),2,-1)
        C=G.reshape(len(p),2,-1)
        H=U@C.transpose(0,2,1)
        d,h=c[k]
        T=plain((B.cross.T if k==0 else B.cross)@d,B.d*h)
        L=C@T
        if k==0:H=H[:,None];L=L[:,None]
        if k==1:H=H[None];L=L[None]
        A+=np.einsum('...i,...ij,...j->...',r,H,r)
        cross=(r*L).sum(2)
        if k==0:
            A-=np.maximum(cross,0.)**2/float(y['tie'if f==0 else'ordinary'])
        else:
            m,n=map(float,j.loads(case,'heavy')[f])
            B=-m*cross
    return A*n*n+2*B*n,-np.minimum(B,0)**2/A
def screen(total=2000):
    p=tuple(F(i,total)for i in range(int(total*.35),int(.90*total)+1))
    res={}
    for pattern in ['uniform','plus']:
        safety=[]
        for case in ['all','focal']:
            w=(1.077 if pattern=='plus'else 1.)**2
            short,tall=[terms(case,f,p)for f in range(2)]
            x=float(j.layout(case,'mount','heavy',pattern)[0])
            safety.extend([x+m-w*n for m,n in zip(short,tall)])
        H=np.minimum.reduce(safety)
        for low in [F(4,5),F(7,20)]:
            ix=p.index(low)
            Q=H[ix:,ix:]
            # Explicit expansion of [l,h]^2, increasing high boundary.
            safe=np.diag(Q)
            for gap in range(1,len(Q)):
                safe=np.minimum.reduce([safe[1:],safe[:-1],Q.diagonal(gap),Q.diagonal(-gap)])
                if safe.max()<=0:break
                ww=gap;best=ix+int(safe.argmax())
            # Find point obstructions covering the continuous location of a wider interval.
            trial=ww+2;i=ix;exclude=[]
            while i<=len(p)-1-trial:
                u=H[i:i+trial+1,i:i+trial+1]
                a,b=np.where(u<0)
                e=np.minimum(a,b).max()
                valid=np.minimum(a,b)==e
                k=np.where(valid)[0][u[a[valid],b[valid]].argmin()]
                x,y=i+a[k],i+b[k]
                m=int(np.argmin([h[x,y]for h in safety]))
                exclude.append([str(p[x]),str(p[y]),['all','focal'][m//2],['zero','lock'][m%2]])
                if i+e>=len(p)-1-trial:break
                assert e>0
                i+=e
            print(pattern,float(low),'width',ww/total,'lower',float(p[best]),'upper',float(p[best+ww]),'fails',len(exclude),flush=True)
            res[pattern+'_'+str(float(low))]=dict(pattern=pattern,low=str(low),a=str(p[best]),b=str(p[best+ww]),
                wider=str(F(trial,total)),exclude=exclude)
    return res
if __name__=='__main__':
    import sys,json
    z=screen()
    if '--write' in sys.argv:
        (j.J.parent/'data/window_candidates.json').write_text(json.dumps(z,indent=2)+'\n',encoding='utf-8')
