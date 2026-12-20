"""Saved response curves for inspection and paired placement displays.
The colored field is sampled at endpoints in stiffness. The black frames
are conditional statements from window.py, which also examines the interior.
"""
from window_screen import shape,plain
import junction as j,sys
import numpy as np
from fractions import Fraction as F
from functools import lru_cache
import pandas as pd
def resolve(tag,f,p):
    a,b,u,s,t,c,y,V=j.endpoints(tag,'mount',f)
    U={'case':tag,'form':'high'if f else'short','p':np.array(p,float),'V':float(V),
       'Ztie':float(y['tie']),'Zordinary':float(y['ordinary']),'Zone':float(y['one'])}
    for k,(B,bar,key)in enumerate([(s,a,'S'),(t,b,'D')]):
        pos=np.array([list(map(float,j.face(bar,1-2*k,q)))for q in p])-u
        U[key+'x'],U[key+'z']=pos.T
        G=shape(B,p)
        M=(G@plain(B.C[1-k],B.d)).reshape(len(p),2,-1)
        C=G.reshape(len(p),2,-1)
        H=M@C.transpose(0,2,1)
        d,h=c[k]
        T=plain((B.cross.T if k==0 else B.cross)@d,B.d*h)
        L=C@T
        U[key+'XX'],U[key+'XZ'],U[key+'ZZ']=H[:,0,0],(H[:,0,1]+H[:,1,0])/2,H[:,1,1]
        U[key+'X'],U[key+'Z']=L.T
    return pd.DataFrame(U)
def coef(d,post):
    v=lambda col:d[col].values
    L=lambda col:v('S'+col)[:,None]
    R=lambda col:v('D'+col)[None,:]
    x=R('x')-L('x');z=R('z')-L('z')
    h=L('z')*x-L('x')*z
    length=np.hypot(x,z)
    assert h.min()>0
    u=x/h;w=z/h
    def diag(Y):return Y("XX")*u**2+2*Y('XZ')*u*w+Y('ZZ')*w**2
    def cross(Y):return Y('X')*u+Y('Z')*w
    sol=diag(L)+diag(R)
    chord=length**4/(h**2*v('V')[0])
    if post=='clamp':sol-=diag(L)
    elif post!='open':sol-=np.maximum(0.,cross(L))**2/v('Z'+post)[0]
    return sol,chord,-cross(R),length
def delta(a,b,n):
    return [a*n**2+2*b*n,-np.minimum(b,0)**2/a]
def field(d,tag,pattern):
    x=1.077**2 if pattern=='plus' else 1.
    base=float(j.layout(tag,'mount','heavy',pattern)[0])
    data=[]
    for f,(name,posterior)in enumerate([('short','tie'),('high','ordinary')]):
        A,C,B,L=coef(d[d.form==name],posterior)
        m,n=map(float,j.loads(tag,'heavy')[f]);data.append((A,C,m*B,n))
    shift=L[-1,-1]/L
    def pair(q):
        s,t=[delta(a+c*q,b,n)for a,c,b,n in data]
        return np.minimum(*[base+i-x*z for i,z in zip(s,t)])
    out={k:pair(j0)for k,j0 in [('fixed',1.),('rematched',shift),('less',1/.95),('more',1/1.05)]}
    return out,shift
def main():
    p=tuple(F(i,1000)for i in range(350,901))
    U=pd.concat([resolve(tag,f,p)for tag in ['all','focal']for f in (0,1)],ignore_index=True)
    j.save('map_faces',U)
    W=pd.read_csv(j.J/'windows.csv')
    rows=[];graphics={}
    for pat in ['uniform','plus']:
        both={}
        for tag in ['all','focal']:
            maps,shift=field(U[U.case==tag],tag,pat)
            for name,Y in maps.items():
                both[name]=np.minimum(Y,both.get(name,Y))
                for t in W[(W['case']==tag)&(W.level==1)&(W.pattern==pat)].itertuples():
                    ok=(U.p.values[:len(p)]>=t.a)&(U.p.values[:len(p)]<=t.b)
                    ids=np.where(ok)[0]
                    Z=Y[np.ix_(ids,ids)];k,g=np.unravel_index(Z.argmin(),Z.shape)
                    i,jx=ids[k],ids[g]
                    rows.append(dict(test=t.test,case=tag,budget=name,count=Z.size,floor=Z.min(),
                        S1=float(p[i]),D1=float(p[jx]),relative_volume=1/shift[i,jx]))
        graphics[pat]=both['fixed'][::5,::5]
        safety=np.minimum.reduce(list(both.values()))
        for cond,Z in [('all',safety),('pair',np.minimum(both['fixed'],both['rematched']))]:
            sub=Z[450:,450:];g=np.diag(sub)
            for gap in range(1,len(g)):
                g=np.minimum.reduce([g[1:],g[:-1],sub.diagonal(gap),sub.diagonal(-gap)])
                if g.max()<=0:break
                best=gap;start=g.argmax()+800
            print(cond,pat,start,start+best,flush=True)
    j.save("budget_screen",rows)
    d=np.array(p[::5],float)
    j.save('placement_field',dict(S1=np.repeat(d,len(d)),D1=np.tile(d,len(d)),**{k:u.ravel()for k,u in graphics.items()}))
if __name__=='__main__':main()
