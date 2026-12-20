"""Three-dimensional breadth uncertainty under a transversely uniform face load.

Plane strain gives a subspace of the trial displacements. Plane stress
bounds the energy from below after relaxing local transverse strains and
averaging. The 2D Q9 fields share the x,z degrees exactly with the H27
model. This is a bound for a prismatic post attached to the original
network. It changes no link arm or distribution of external moments.
"""
from view_profiles import *
from aperture_mech import fit,mounting,make,load_ops,Bar,margins
from height_surface import sizes,uni,operator
from mutual_load import Two,base
from mass_bounds import load
from continuous_dp import Body,Net,HI,LO,F,S,I,DEG,trace,calc,update,array_bound,case_point
from dataclasses import replace
from scipy.sparse import kron,bmat
from scipy.sparse.linalg import splu
from scipy.linalg import eigvalsh
from itertools import product
from concurrent.futures import ProcessPoolExecutor
SCALE=1277/1090
REF=39
@lru_cache(1)
def spans():
    p=json.loads((D/'plate_score.json').read_bytes())
    return dict(table=60.,normal=p['normal'],angled=p['angled'])
@lru_cache(256)
def bars(tag,pos,ap,breadth=REF):
    b,v,m=mounting()
    u=[b[0]]+[fit(b,i)[0]if tag=='all' or i==1 else b[i]for i in range(1,11)]
    u[pos]=replace(u[pos],a=spans()[ap]*.001*1277/1090,w=breadth*.001*1277/1090)
    t=margins(u,v)
    assert all(z['valid']for z in t)
    return u[1:],dict(min_sep=min(z['sep']for z in t),min_exit=min(z['outward']for z in t),
                      low_arm=min(z['arm_lower']for z in t))
@lru_cache(100)
def plane(key,mode):
    assert mode in ('strain','stress')
    h,a,w,s,l=key
    nx,_,nz=sizes(key)
    u=[uni(n,L)for n,L in [(nx,a),(nz,h)]]
    def tensor(x,z):return kron(z,x,format='csr')
    d={(i,j):tensor(*(u[k][int(i==k)+2*int(j==k)]for k in (0,1)))for i,j in product(range(2),repeat=2)}
    def chain(i):return [(i,1.)]+([(0,-s)]if i==1 else [])
    G={(i,j):sum((f*g*w)*d[p,q]for p,f in chain(i)for q,g in chain(j))for i,j in d}
    nu=.30;E=9.8e9;mu=E/(2+2*nu);lam=2*mu*nu/(1-2*nu)
    if mode=='stress':lam=2*mu*lam/(2*mu+lam)
    H=mu*(G[0,0]+G[1,1])
    K=bmat([[lam*G[i,j]+mu*G[j,i]+(H if i==j else 0.)for j in range(2)]for i in range(2)],format='csc')
    p=(2*nz+1)*(2*nx+1)
    ix=np.arange(p).reshape(2*nz+1,2*nx+1)
    F0=np.zeros((2*p,4*(2*nz+1)))
    for x,side in ((0,0),(-1,1)):
        for j in [0,1]:
            i=side*2*(2*nz+1)+j+2*np.arange(2*nz+1)
            F0[ix[:,x]+p*j,i]=1.
    keep=np.tile(np.arange(p)>=2*nx+1,2)
    K=K[keep,:][:,keep]
    U=splu(K,permc_spec='MMD_AT_PLUS_A').solve(F0[keep])
    C=F0[keep].T@U
    res=abs(K@U-F0[keep]).max()
    assert res<3.e-7 and abs(C-C.T).max()<abs(C).max()*1.e-8
    return (C+C.T)/2,res
@lru_cache(100)
def local(key,mode):
    _,_,n=sizes(key)
    if mode=='zero':u=np.zeros((4*(2*n+1),)*2)
    elif mode=='physical':u=operator(key)[0]
    else:u=plane(key,mode)[0]
    return Body(u,n)
def replacement(tag,pos,ap,kind,breadth=REF,level=1):
    u,audit=bars(tag,pos,ap,breadth)
    z=make(u);ref,templates=base(tag)
    M,_,_=load(tag,kind)
    pair=[list(t)for t in templates]
    assert ref['axes']==z['axes']
    for f in range(2):
        assert all(z['keys'][f][j]==ref['keys'][f][j]for j in range(10) if j!=pos-1)
        k=z['keys'][f][pos-1]
        z['keys'][f][pos-1]=(*k[:-1],level)
    def build(modes):
        pair2=[list(t)for t in pair]
        for i,mode in enumerate(modes):pair2[i][pos-1]=local(z['keys'][i][pos-1],mode)
        return Two(z,pair2,M)
    return build,z,audit
def parts(t,ranges,ref=None):
    # The first post affects gap 1. The next one also affects gap 2 and the term between them.
    if ref is not None:
        assert t.root==ref.root
        for k,v in ref.cache.items():
            if k[0]>=2:t.cache[k]=v
    return Net(t,ranges)
def diff(g):
    # Centers and absolute integer radii. Positive sign is short minus tall.
    N=[a-b for a,b in zip(*g.N)]
    E=[a-b for a,b in zip(*g.E)]
    radius=sum(g.radius)
    assert sum(array_bound(x)for x in N+E)<(1<<56)
    return N,E,radius
def cond(g,endpoints):
    N,E,err=diff(g)
    if endpoints:
        ix=g.starts
        N=[a[c]for a,c in zip(N,ix)]
        E=[a[np.ix_(i,j)]for a,i,j in zip(E,ix,ix[1:])]
    assert (N[0]==N[0][0]).all() and np.all(E[0]==E[0][:1])
    total,c=update(N,E,True)
    return c[1],err,N,E
def controls(g,mid,side):
    # A_i denotes the conditional optimum with post compliance zero.
    # B_i is 39 times the difference for the same control i with this
    # post alone restored.  All suffixes have exactly the same ordering.
    end=side<0
    A,er,N,E=cond(g,end)
    G,es,N1,E1=cond(mid,end)
    assert all(np.array_equal(v,w)for v,w in zip(N[2:]+E[1:],N1[2:]+E1[1:]))
    b=(N1[0][0]-N[0][0])+(N1[1]-N[1])+(E1[0][0]-E[0][0])
    assert np.array_equal(b,G-A)
    return A+side*er,REF*(b+side*(er+es))
def exclusion(a,b):
    # Exact intersection of A_i * w + B_i <= 0 for w >= 0.
    hi=None;lo=F(0);i=j=-1
    if np.any((a==0)&(b>0)):return dict(empty=True)
    for k,(u,v)in enumerate(zip(a.tolist(),b.tolist())):
        if u==0:continue
        w=F(-v,u)
        if u>0 and (hi is None or w<hi):hi=w;j=k
        if u<0 and w>lo:lo=w;i=k
    if hi is not None and (hi<lo or hi<=0):return dict(empty=True)
    return dict(empty=False,low=str(lo),high=str(hi)if hi is not None else None,i=i,j=j)
def line_witness(g,j):
    a,err,N,E=cond(g,True)
    assert j>=0
    N[1]=N[1][j:j+1];E[0]=E[0][:,j:j+1];E[1]=E[1][j:j+1]
    ids=trace(N,E)
    assert calc(N,E,ids)==a[j]
    ids[1]=j
    return [str(g.ranges[k][v//2][v%2])for k,v in enumerate(ids)]
def domain(job):
    tag,pos,ap,kind=job
    build,z,audit=replacement(*job)
    origin=build(['zero','zero'])
    r=[[(HI,HI)],*origin.root[1:]]
    g=parts(origin,r)
    values={};meta=[];record={}
    for side,key,modes in [(1,'exclude',['stress','strain']),(-1,'permit',['strain','stress'])]:
        t=build(modes)
        q=parts(t,r,origin)
        a,b=controls(g,q,side)
        bound=exclusion(a,b)
        # Upper control functions use every coefficient, lower ones actual endpoints.
        record[key]=bound
        if not bound['empty']:
            for edge in ['low','high']:
                w=bound[edge]
                if w is not None:values[key+'_'+edge]=float(F(w))
        values[key+'_empty']=int(bound['empty'])
        values[key+'_Amax']=float(max(a)/S);values[key+'_Bmax']=float(max(b)/S)
        values[key+'_Bmin']=float(min(b)/S)
        where=[int(np.argmax(a)),int(np.argmax(b))]
        for w in [10.,.75*39,39.,1.25*39,78.,150.]:
            i=int(np.argmax(np.asarray(a)*w+b));where.append(i)
            u=F(w)
            values[key+'_'+str(int(w*100))]=float(F(int(a[i])*u+int(b[i]),S)/u)
        if side==-1:where.extend(bound.get(e,-1)for e in ['i','j'])
        wset=sorted(set(i for i in where if i>=0))
        examples={str(j):line_witness(g,j)for j in wset}if side==-1 else {}
        if examples:
            for j,p in examples.items():
                ix=int(j)
                pr=list(map(F,p))
                def pair(T):
                    u=[case_point(v,T.b,pr)[f]for f,v in enumerate(T.duo)]
                    return u[0][0]-u[1][1],u[0][1]-u[1][0]
                l0,h0=pair(origin);l1,h1=pair(t)
                assert int(a[ix])<=h0 and int(b[ix])<=REF*(h1-l0)
        bound['examples']=examples
        meta.append([a,b])
        del q
    q=dict(case=tag,position=pos,AP=ap,load=kind,mm=spans()[ap],**audit,**values)
    return q,record,meta
def tasks():return list(product(['focal','all'],[1,2],['table','normal','angled'],['common','heavy']))
def workers():return min(int(os.environ.get('TITAN_WORKERS','3')),5)
def main():
    jobs=tasks()
    if '--pilot'in sys.argv:jobs=jobs[::6]
    table=[];reports=[];archive={}
    with ProcessPoolExecutor(workers())as pool:
        for job,(summary,detail,lines)in zip(jobs,pool.map(domain,jobs)):
            table.append(summary);reports.append(dict(job=job,bounds=detail))
            for name,(a,b)in zip(['over','under'],lines):archive['_'.join(map(str,[*job,name]))]=np.stack([a,b])
            print(job,[(k,summary.get(k))for k in ['exclude_low','exclude_high','permit_low','permit_high','permit_empty','exclude_empty']],flush=True)
    if '--pilot'in sys.argv:return
    csv('breadth_limits',table);dump('breadth_lines',reports)
    np.savez_compressed(D/'breadth_controls.npz',**archive)
if __name__=='__main__':main()
