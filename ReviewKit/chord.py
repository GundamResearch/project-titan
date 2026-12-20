"""A static free-entry calculation in physical coordinates.

Each of twelve links has an unknown tension and absolute azimuth in its right
post frame. Each of ten unlocked joints has an unknown relative rotation.
This formulation does not call the local-energy gradient, tangent, root or
continuation functions. It does reuse the same linear post compliance.
"""
import numpy as np
from scipy.optimize import root
from numpy.linalg import norm
def solve(state):
    left,right,L,V,m,B=state
    A=B@B.T
    # Independent linear initial condition from compatibility and moment balance.
    s=right-left
    unit=s/L[:,None]
    phi=np.arctan2(s[:,1],s[:,0])
    arm=unit[:,0]*left[:,1]-unit[:,1]*left[:,0]
    G=np.zeros((48,12))
    for i,e in enumerate(unit):G[4*i:4*i+4,i]=[e[0],e[1],-e[0],-e[1]]
    D=G.T@A@G+np.diag(L**2/V)
    F=m/arm
    F[:2]=np.linalg.solve(D[:2,:2],-D[:2,2:]@F[2:])
    theta=(D@F)[2:]/arm[2:]
    assert min(arm)>0 and min(F)>0
    start=np.concatenate((F/1000,np.zeros(12),1000*theta))
    def residual(w,return_data=False):
        T=w[:12]*1000;ang=phi+w[12:24]/1000
        th=np.zeros(12);th[2:]=w[24:]/1000
        p=ang-th
        g=np.empty((12,4))
        g[:,0]=T*np.cos(p);g[:,1]=T*np.sin(p)
        g[:,2]=-T*np.cos(ang);g[:,3]=-T*np.sin(ang)
        u=(A@g.ravel()).reshape(12,4)
        X=left+u[:,:2];Y=right+u[:,2:]
        c=np.cos(th);si=np.sin(th)
        a,b=c*X[:,0]-si*X[:,1],si*X[:,0]+c*X[:,1]
        span=L+T*L**2/V
        # Chord closure and the applied moment plus the signed force moment.
        r=np.empty(34)
        r[:12]=1000*(Y[:,0]-a-span*np.cos(ang))
        r[12:24]=1000*(Y[:,1]-b-span*np.sin(ang))
        r[24:]=(m+X[:,0]*g[:,1]-X[:,1]*g[:,0])[2:]/1000
        if return_data:
            return dict(U2=(g*u).sum()+(T**2*L**2/V).sum(),end=th@m,
              minT=min(T),maxrad=max(abs(th)),maxeps=max(T*L/V),rad=th[2],
              max_gap=max(abs(r[:24]))/1000,max_moment=max(abs(r[24:]))*1000)
        return r
    res=root(residual,start,method='hybr',options={'xtol':2e-11,'eps':1.e-12})
    v=residual(res.x,True)
    assert v['minT']>0 and v['max_gap']<2e-10 and v['max_moment']<2e-6,(res.message,v)
    return v
