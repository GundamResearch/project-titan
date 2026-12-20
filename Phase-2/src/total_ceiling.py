"""Continuous sum-of-stiffness control. The budget is not tissue cost."""
from ceiling_curves import *
def pick(g):
    from scipy.optimize import minimize,brentq
    pr=Propose(g);v=np.r_[1.,np.zeros(8)]
    def fun(U):
        p=minimize(lambda x:pr.value(x,U*v),np.array(initial[1:]),method='L-BFGS-B',jac=True,
          bounds=[(.1,.9)]*8,options=dict(maxiter=200,gtol=1.e-10,ftol=2.e-15,maxls=50))
        return p
    x=brentq(lambda z:fun(z).fun,18000.,20000.,xtol=1.e-7)
    p=[.9,*fun(x).x.tolist()]
    print('first nominal',x,p,flush=True)
    return p,x
def input_par(g,U,p):
    s,t=point(g,p)
    M=np.array(g.tiles.t['M'])
    P=np.zeros(9);P[0]=float(U)/M[0]**2
    x,y=[np.linalg.solve(np.eye(9)+P[:,None]*a,np.ones(9))for a in [t,s]]
    a=digit((1-y[0])/(1-x[0]),8)
    z=digit(x[0],9)
    gamma=digit(np.sqrt(float(1-a*a))*(1-x[0])*M[0]/float(U),11)
    return a,z,gamma
def pilot(g):
    p,u=pick(g)
    a,x,h=input_par(g,F(str(u)),p)
    print(a,x,h,' gamma',float(h))
    for i,m in enumerate(g.tiles.t['M']):
        n=g.N[1][i]/S
        l=g.E[1][i-1]/(2*S)*(float(x)if i==1 else 1.)if i else np.zeros((1,len(n)))
        r=g.E[1][i]/(2*S)if i<8 else np.zeros((len(n),1))
        print(i,min(n),max(n),max(n+l.max(0)+r.max(1)),min(n+l.min(0)+r.min(1)),m*float(h))
    x=[q/S for q in g.N[1]]
    d=x[0]-float(a)**2*g.N[0][0]/S
    for i,q in enumerate(g.E[1]):
        print(i,'pivot',min(d))
        d=x[i+1]-(q*q.astype(float)/(4.*S*S)/d[:,None]).max(0)
    print(8,'pivot',min(d))
if __name__=='__main__'and '--pilot'in sys.argv:
    pilot(get_net());sys.exit(0)


def screen(g,U):
    # Every vector with a sum at most U is also feasible for the looser
    # componentwise cap U. Reject all negative cells of this majorant first.
    par=params(g,U)
    v,b,d=variational(g,par)
    assert v>0
    rem=[];keep=[]
    for row,r in zip(b,g.ranges):
        h=row.reshape(-1,DEG).max(1)
        keep.append([p for p,t in zip(r,h)if t>=0])
        if np.any(h<0):rem.append(int(max(h[h<0])))
    return Net(g.tiles,keep),max(rem),par
def curvature_first(g,a,d):
    # H_h - a^2 H_s11 e1 e1^T - d e1 e1^T remains positive definite
    # for every point on the retained boxes. Off-diagonals are half of E.
    z=1<<17
    top=g.N[1][0]-ceilF(a*a*(int(max(g.N[0][0]))+1))-ceilF(d*S)
    r=top//z
    piv=[int(min(r))]
    for i,u in enumerate(g.E[1]):
        v=(abs(u)+g.err[1][i]+2*z-1)//(2*z)
        assert int(v.max())<1<<30 and 0<min(r)<=max(r)<1<<40
        r=g.N[1][i+1]//z-((v*v+r[:,None]-1)//r[:,None]).max(0)
        piv.append(int(min(r)))
    assert min(piv)>0
    return piv
def first_sum(g,U,par):
    a,x,t=par
    y=1+a*(x-1)
    m=list(map(F,g.tiles.t['M']))
    # Round the first coefficient down to a rational number, preserving
    # the one-sided bound in -(1-x) for every x including x>1.
    R=(1-a*a)*m[0]*m[0]
    root=F(math.isqrt(floorF(R*10**24)),10**12)
    assert root**2<=R and t>0 and 0<a<1 and 0<x<1
    # Combine the sum inequality on half the cost with the bound k1<=U
    # on the other half. Preserve curvature at the first site and a finite
    # linear penalty against loading any other spring.
    gamma=t
    t=t/2
    B=R/(2*U)
    mu=F(12)
    piv=curvature_first(g,a,mu-B)
    margins=[]
    for i in range(1,9):
        v=g.N[1][i];lo=v.copy();hi=v+1
        for j,axis in [(i-1,0),(i,1)]:
            if not 0<=j<8:continue
            h=g.E[1][j]
            k,e=scale_value(h,x/2 if j==0 else F(1,2),g.err[1][j])
            lo+=k.min(axis)-e
            hi+=k.max(axis)+e
        slack=floorF(m[i]*t*S)-int(max(abs(lo).max(),abs(hi).max()))
        assert slack>=0,(i,slack)
        margins.append(slack)
    N=[];E=[]
    zero=gamma*t*U-2*t*root*(1-x)-B*(1-x)**2
    for j in range(9):
        v,r=combination(g,j,y*y if not j else F(1),-x*x if not j else F(-1),False,zero if not j else F(0))
        N.append(v+r)
    for j in range(8):
        v,r=combination(g,j,y if not j else F(1),-x if not j else F(-1),True)
        E.append(v+r)
    v,e=combination(g,0,a*y,-x,False,t*root+B*(1-x))
    w,r=combination(g,0,a/2,F(-1,2),True)
    E[0]+=error_bound(w+v[:,None],e+r,floorF(mu*2**14),1)
    hi,b=update(N,E,True)
    return hi,b,margins,piv
def lower(g,p,u):
    U=F(str(u));d,end,first=screen(g,U)
    par=input_par(g,U,p)
    past=[end];log=[]
    for j in range(9):
        h,rows,m,piv=first_sum(d,U,par)
        print('sum',j,h/S,d.counts,min(m)/S,flush=True)
        log.append(dict(v=h,count=d.counts,margins=m,pivots=piv))
        if h<0:
            past.append(h);break
        for row in rows:
            x=row.reshape(-1,DEG).max(1)
            if (x<0).any():past.append(int(x[x<0].max()))
        d=d.finer(rows)
    else:raise ValueError('unresolved')
    return dict(U=str(U),upper_J=max(past)/S,screen=[list(map(str,t))for t in first],constants=list(map(str,par)),iterations=log)
def example(g,p,u):
    U=F(str(u));p=[digit(x,8)for x in p]
    c,b=g.tiles.t,g.tiles.b
    q=[tile(c,b,i,x,x)for i,x in enumerate(p)]
    out=[]
    for f in range(2):
        D=[F(int(k[f][0][0]),S)for k in q]
        e=[coupling(k[f][2][:1],l[f][1][:1])for k,l in zip(q,q[1:])]
        C=[F(int(t.item()),2*S)for t,r in e];eps=[F(r,2*S)for t,r in e]
        s=sum(D)+2*sum(C);rw=F(9,S)+2*sum(eps)
        v=D[0]+C[0]
        assert v>eps[0] and C[0]+eps[0]<0
        t=U/F(c['M'][0])**2
        lo=t*(v-eps[0])**2/(1+t*(D[0]+F(1,S)))
        hi=t*(v+eps[0]+F(1,S))**2/(1+t*D[0])
        out.append((s-rw-hi,s+rw-lo))
    dif=out[0][0]-out[1][1]
    assert dif>0
    return dict(k=0,U=str(U),p=list(map(str,p)),delta=float(dif),W=[[float(x)for x in z]for z in out])
def solve_sum():
    g=get_net()
    p,x=pick(g)
    a=example(g,p,'18522.50')
    z=lower(g,p,'18522.49')
    (DIR/'total_continuous.json').write_text(json.dumps(dict(counter=a,upper=z),indent=2))
if __name__=='__main__':solve_sum()

