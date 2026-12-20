"""A continuous robust bound using a feasible comparison field, affine in the tall tensions."""
from continuous_dp import *
def get_net(build=None):
    if build is None:build=Tiler(*read())
    g=Net(build,[[(HI,HI)],*build.root[1:]])
    return g
def point(g,p):
    # A proposed interior point for exploration, then a separate rational check.
    vectors=[]
    for j,px in enumerate(p):
        z=next(i for i,(l,r) in enumerate(g.ranges[j]) if float(l)<=px<=float(r))
        l,r=g.ranges[j][z]
        a=0 if r==l else (px-float(l))/float(r-l)
        w=coords(g.tiles.t,j,l,r)[-1]
        w=np.array([float(F(v,w[0]))*math.comb(Q,i)*a**i*(1.-a)**(Q-i)for i,v in enumerate(w)])
        vectors.append((slice(z*DEG,(z+1)*DEG),w/w.sum()))
    return point_matrix(g,vectors)
def point_matrix(g,v):
    ans=[]
    for f in range(2):
        H=np.diag([w@g.N[f][j][a]/S for j,(a,w)in enumerate(v)])
        for j,((a,w),(b,q))in enumerate(zip(v,v[1:])):
            H[j,j+1]=H[j+1,j]=w@g.E[f][j][a,b]@q/(2*S)
        ans.append(H)
    return ans
def baseline(g,p,U,ends=True):
    s,t=point(g,p)
    M=np.array(g.tiles.t['M'])
    ks=np.full(9,float(U))
    if ends:ks[1:-1]=0.
    y,x=[np.linalg.solve(np.eye(9)+(ks/M**2)[:,None]*H,np.ones(9))for H in [s,t]]
    a=t@x/(s@y)
    if ends:a[[0,8]]=1/a[[0,8]]
    d=np.sum(s@y-t@x)
    return d,s,t,x,y,a
initial=[.9,.70879205,.57744337,.5995651,.5303628,.52481056,.46873698,.42846785,.1]
def trial(g,U=18500,p=initial,preset=None,minratio=False):
    d,s,t,x,y,a=baseline(g,p,U)
    if preset is not None:a=np.array(preset);y=1.+a*(x-1.)
    n=[np.asarray(v,dtype=float)/S for v in g.N[0]]
    m=[np.asarray(v,dtype=float)/S for v in g.N[1]]
    c=[np.asarray(v,dtype=float)/(2*S)for v in g.E[0]]
    h=[np.asarray(v,dtype=float)/(2*S)for v in g.E[1]]
    P=(1-a*a)*np.array(g.tiles.t['M'])**2/U
    q=[P[i]+m[i]-a[i]*a[i]*n[i]for i in range(9)]
    z=[abs(h[i]-a[i]*a[i+1]*c[i])for i in range(8)]
    D=[v-(z[i-1].max(0)if i else 0)-(z[i].max(1)if i<8 else 0)for i,v in enumerate(q)]
    assert min(min(v)for v in D)>0
    N=[n[i]*y[i]**2-m[i]*x[i]**2-P[i]*(1-x[i])**2 for i in range(9)]
    E=[2*(c[i]*y[i]*y[i+1]-h[i]*x[i]*x[i+1])for i in range(8)]
    for i in range(9):
        d0=a[i]*n[i]*y[i]-m[i]*x[i]+P[i]*(1-x[i])
        dL=a[i]*s[i,i-1]*y[i-1]-t[i,i-1]*x[i-1] if i else 0.
        dR=a[i]*s[i,i+1]*y[i+1]-t[i,i+1]*x[i+1] if i<8 else 0.
        if i:
            left=a[i]*c[i-1]*y[i-1]-h[i-1]*x[i-1]
            zz=left+(d0+dR-dL)/2 if i<8 else left+d0
            E[i-1]+=(2 if i<8 else 1)*zz**2/D[i]
        if i<8:
            right=a[i]*c[i]*y[i+1]-h[i]*x[i+1]
            zz=right+((d0+dL-dR)/2)[:,None] if i else right+d0[:,None]
            E[i]+=(2 if i else 1)*zz**2/D[i][:,None]
    path=trace(N,E)
    w=[float((Q-i%DEG)*g.ranges[j][i//DEG][0]/Q + (i%DEG)*g.ranges[j][i//DEG][1]/Q)for j,i in enumerate(path)]
    return dict(U=U,check=d,upper=float(sum(u[k]for u,k in zip(N,path))+sum(v[k,l]for v,k,l in zip(E,path,path[1:]))),
                path=np.round(w,5).tolist(),diag=np.round([min(k)for k in D],5).tolist(),alpha=np.round(a,5).tolist(),x=np.round(x,6).tolist())
if __name__=='__main__'and'--pilot'in sys.argv:
    g=get_net()
    print([w.max()/S for w in g.E[0]])
    for u in [18000.,18500.,18501.]:
        z=trial(g,u)
        print(z,flush=True)


def ceilF(x):return -((-x.numerator)//x.denominator)
def floorF(x):return x.numerator//x.denominator
def scale_value(A,f,r):
    # Exact floor(q*floor(f*S)/S), signed limbs avoiding signed 64-bit overflow.
    # A is a central value in 1/S joules, r is an absolute error in the same units.
    assert SZ==42 and abs(f)<4
    limit=array_bound(A)
    assert limit<2**54
    k=floorF(f*S);v=k>>21;w=k-(v<<21)
    a=A>>21;b=A-(a<<21)
    t=a*v+((a*w+b*v+((b*w)>>21))>>21)
    rho=1+ceilF(F(limit,S))+ceilF(r*abs(f))
    return t,rho
def combination(g,i,u,v,edge=False,base=F(0)):
    k=g.E if edge else g.N
    x,r=scale_value(k[0][i],u,g.err[0][i] if edge else 1+int(getattr(g,'adjusted',False)))
    y,s=scale_value(k[1][i],v,g.err[1][i] if edge else 1+int(getattr(g,'adjusted',False)))
    a=floorF(base*S)
    assert abs(a)<(1<<57)
    return x+y+a,r+s+1
def params(g,U):
    val,s,h,x,y,z=baseline(g,initial,float(U))
    a=[F(int(round(f*10**6)),10**6)for f in z]
    x=[F(int(round(f*10**7)),10**7)for f in x]
    y=[1+u*(v-1)for u,v in zip(a,x)]
    M=list(map(F,g.tiles.t['M']))
    P=[m*m*(1-c*c)/U for m,c in zip(M,a)]
    assert min(a)>=0 and max(a)<1 and min(P)>0
    beta=[F(0)]
    for i in range(1,8):
        def term(j):return float(a[i]*y[j])*s[i,j]-float(x[j])*h[i,j]
        beta.append(F(int(round((term(i+1)-term(i-1))*5.e6)),10**7))
    beta.append(F(0))
    return a,x,y,P,beta
def positive(g,f):
    # Independent rational lower bounds on all H pivots for all Bernstein
    # control paths, giving positivity also for continuous convex mixtures.
    step=1<<17   # directed rounding to 2^-25 J
    diag=[(x-2*int(getattr(g,'adjusted',False)))//step for x in g.N[f]]
    r=diag[0]
    low=int(min(r))
    for j,w in enumerate(g.E[f]):
        u=(abs(w)+g.err[f][j]+2*step-1)//(2*step)
        assert int(u.max())<1<<30 and int(max(r))<1<<40 and min(r)>0
        r=diag[j+1]-((u*u+r[:,None]-1)//r[:,None]).max(0)
        low=min(low,int(r.min()))
    assert low>0
    return low*step
def curvature(g,a,P):
    # Pointwise Gershgorin bound. We take the minimum across all row states
    # afterwards. This is a certified lower diagonal for every member.
    z=[]
    for i in range(8):
        v,r=combination(g,i,-a[i]*a[i+1]/2,F(1,2),True)
        z.append(abs(v)+r)
    out=[]
    for i in range(9):
        v,r=combination(g,i,-a[i]**2,F(1),False,P[i])
        lo=v-r-(z[i-1].max(0)if i else 0)-(z[i].max(1)if i<8 else 0)
        out.append(int(min(lo))>>28) # floor in 2^-14 J
    assert min(out)>0,out
    return out
def error_bound(z,r,d,w):
    # z is in 2^-42 J, d in 2^-14 J. Round residual upward in 2^-28 J.
    t=(abs(z)+int(r)+(1<<14)-1)>>14
    assert int(t.max())<1<<30 and 0<d<1<<42 and w in (1,2)
    return (w*t*t+d-1)//d
def variational(g,par,diagnostics=False):
    a,x,y,P,beta=par[:5]
    bonus=par[5]if len(par)>5 else [F(0)]*9
    m=curvature(g,a,P)
    N=[];E=[]
    for i in range(9):
        v,r=combination(g,i,y[i]**2,-x[i]**2,False,-P[i]*(1-x[i])**2+bonus[i])
        N.append(v+r)
    for i in range(8):
        v,r=combination(g,i,y[i]*y[i+1],-x[i]*x[i+1],True)
        E.append(v+r)
    # Split each squared residual into two local squares with opposite offsets.
    for i in range(9):
        n=1 if i in [0,8]else 2
        u,r=combination(g,i,a[i]*y[i]/n,-x[i]/n,False,P[i]*(1-x[i])/n)
        v=floorF(beta[i]*S)
        if i:
            t,w=combination(g,i-1,a[i]*y[i-1]/2,-x[i-1]/2,True)
            E[i-1]+=error_bound(t+u[None,:]+v,r+w+1,m[i],n)
        if i<8:
            t,w=combination(g,i,a[i]*y[i+1]/2,-x[i+1]/2,True)
            E[i]+=error_bound(t+u[:,None]-v,r+w+1,m[i],n)
    v,b=update(N,E,True)
    if diagnostics:
        cc=trace(N,E)
        path=[float((Q-j%DEG)*g.ranges[i][j//DEG][0]/Q+(j%DEG)*g.ranges[i][j//DEG][1]/Q)for i,j in enumerate(cc)]
        return v,b,m,path
    return v,b,m
def bound_support(g,U):
    U=F(str(U));par=params(g,U);hist=[]
    low=[positive(g,f)for f in (0,1)]
    prior=None
    for k in range(8):
        v,b,m=variational(g,par)
        print(float(U),k,g.counts,v/S,flush=True)
        hist.append(dict(upper=v/S,units=v,counts=g.counts,curvature=m))
        if v<0:
            prior=v if prior is None else max(v,prior)
            break
        removed=[int(x.max())for row in b if len(x:=(p:=row.reshape(-1,DEG).max(1))[p<0])]
        if removed:prior=max([prior,*removed]) if prior is not None else max(removed)
        if sum(g.counts)>950 and k>0:raise RuntimeError('bound too loose')
        g=g.finer(b)
    else:raise AssertionError('maximum inconclusive')
    return dict(U=str(U),alpha=list(map(str,par[0])),x=list(map(str,par[1])),beta=list(map(str,par[4])),
                pivot_units=low,iterations=hist,upper_units=prior,upper_J=prior/S)
def summation(g,U,p,entry_shift=(F(0),F(0))):
    # A complete explicit pair of end reactions; interval evaluation. Short
    # work is rounded down, tall work up for a counterexample.
    c,b=g.tiles.t,g.tiles.b
    q=[tile(c,b,i,x,x)for i,x in enumerate(p)]
    out=[]
    for f in [0,1]:
        D=[F(int(k[f][0][0]),S)for k in q]
        e=[coupling(k[f][2][:1],l[f][1][:1])for k,l in zip(q,q[1:])]
        C=[F(int(t.item()),2*S)for t,r in e]
        eps=[F(r,2*S)for t,r in e]
        D[0]-=entry_shift[f]
        s=sum(D)+2*sum(C);rw=F(9,S)+2*sum(eps)
        shift=[];forces=[]
        for i,j in [(0,0),(8,7)]:
            u=D[i]+C[j]
            assert u>eps[j] and C[j]+eps[j]<0
            t=U/F(c['M'][i])**2
            l=t*(u-eps[j])**2/(1+t*(D[i]+F(1,S)))
            h=t*(u+eps[j]+F(1,S))**2/(1+t*D[i])
            shift.append((l,h))
            forces.append((1-t*(C[j]+eps[j]))/(1+t*(D[i]+F(1,S))))
        out.append((s-rw-sum(t[1]for t in shift),s+rw-sum(t[0]for t in shift)))
        assert min(forces)>0
    return out
def witness_support(g,U):
    U=F(str(U));p=list(map(lambda x:F(str(x)),initial))
    y=summation(g,U,p)
    lo=y[0][0]-y[1][1]
    assert lo>0
    return dict(U=str(U),centers=list(map(str,p)),lower_J=float(lo),lo_exact=str(lo),
                works=[[float(t)for t in a]for a in y])
def do(test=False):
    g=get_net()
    a=witness_support(g,'18500.73')
    print('witness',a['lower_J'],flush=True)
    b=bound_support(g,'18500.72')
    print('excluded',b['upper_J'],flush=True)
    (DIR/'varying.json').write_text(json.dumps(dict(excluded=b,admitted=a),indent=2,allow_nan=False))
if __name__=='__main__'and '--pilot' not in sys.argv:do()

