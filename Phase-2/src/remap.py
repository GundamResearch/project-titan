"""Continuous response and simultaneous independent optimization on every permission mask.
All upper work bounds here use physical endpoints. The lower bounds allow
arbitrary choices of normalized Bernstein control indices.
"""
from aperture_mech import *
from continuous_dp import array_bound,calc
from bernstein import case_point
from itertools import product
@lru_cache(152)
def block(key):
    c=load_ops()[key]
    return Body(c,(len(c)//4-1)//2)
def permission_costs(N,E):
    # Last index is the right endpoint of the last interval, p = .90.
    # Work on a maximal consecutive run of free positions. End edges
    # are included here and can have either sign.
    assert len(N)==9 and len(E)==8
    assert sum(array_bound(z)for z in [*N,*E])<1<<60
    parts={}
    for a in range(9):
        v=N[a]+(E[a-1][-1,:]if a else 0)
        for b in range(a,9):
            if b<8:
                parts[a,b]=int((v+E[b][:,-1]).min())
                v=N[b+1]+(v[:,None]+E[b]).min(0)
            else:parts[a,b]=int(v.min())
    costs=[]
    for mask in range(512):
        free=[bool(mask&(1<<j))for j in range(9)]
        c=0;j=0
        while j<9:
            if not free[j]:
                c+=int(N[j][-1])
                if j and not free[j-1]:c+=int(E[j-1][-1,-1])
                j+=1
            else:
                a=j
                while j<9 and free[j]:j+=1
                c+=parts[a,j-1]
        costs.append(c)
    return np.array(costs,dtype='int64')
def masks_exact(g):
    # A lower envelope over all control paths and an upper value at real endpoints.
    x=g.starts
    lo=[];hi=[]
    for f in (0,1):
        a=g.N[f];b=g.E[f];z=g.err[f]
        w=permission_costs(a,[e-r for e,r in zip(b,z)])
        u=permission_costs([t[i]+1 for t,i in zip(a,x)],
            [e[np.ix_(i,j)]+r for e,i,j,r in zip(b,x,x[1:],z)])
        assert min(w)>0 and np.all(w<=u)
        lo.append(w);hi.append(u)
    rows=[];unresolved=[]
    for i in range(512):
        if lo[0][i]>hi[1][i]:win=1
        elif hi[0][i]<lo[1][i]:win=-1
        else:unresolved.append(i);win=0
        rows.append([i,win,int(lo[0][i]),int(hi[0][i]),int(lo[1][i]),int(hi[1][i])])
    return rows,unresolved
def small_test():
    rng=np.random.default_rng(122612)
    examples=0
    for repeats in range(4):
        N=rng.integers(-50,50,(9,2));E=rng.integers(-50,50,(8,2,2))
        got=permission_costs(N,E)
        for m in range(512):
            best=min(calc(N,E,p)for p in product(*[(0,1)if m&(1<<j)else(1,)for j in range(9)]))
            assert best==got[m]
            examples+=1
    return examples
def run(item):
    tag,q,c=item
    name,n,mode=tag
    b=[[block(k)for k in row]for row in q['keys']]
    if not c:b=coupling_body(b,[0]*8)
    t=Tiler(q,b);summ=dict(case=name,level=n,budget=mode,shared=c)
    primary=name in ('focal','all')and n==1
    tol=F(1,10**6)if primary and mode=='own'else F(1,10**5)
    for limited in (True,False):
        if not limited and not (primary or (name=='focal'and n!=1 and mode=='own')):continue
        pos=t.root.copy()
        if limited:pos[0]=[(HI,HI)]
        g=Net(t,pos)
        modes=['cap'if limited else'max']
        if primary or (name=='focal'and mode=='own'):
            modes+=['Ws','Wh','min']
        u={k:certify(g,k,tol)for k in modes}
        if c and primary and mode=='own':u['any_coupling']=free_ends(g,tol)
        if not limited:
            rows,miss=masks_exact(g)
            summ['masks']=rows;summ['unresolved']=miss
            print('count',tag,c,sum(r[1]>0 for r in rows),len(miss),flush=True)
        summ['fixed'if limited else 'any']=u
        del g
    ps=[[HI]*9,[F(11,20)]+[HI]*8]
    r=json.loads((DIR/'bounds_0_1.json').read_bytes())['bounds']
    ps+=[list(map(F,r[k]['rational']))for k in ('cap','height','Ws','Wh')]
    summ['cross_checks']={s:dict(p=list(map(str,p)),work=[[int(v)for v in row]for row in case_point(q,b,p)])for s,p in zip(('upper','first','cap','height','Ws','Wh'),ps)}
    return name+'_'+str(n)+'_'+mode+'_'+str(c),summ
def summarize(results):
    rows=[];ms=[];checks=[]
    for k,d in results.items():
        base={s:d[s]for s in ('case','level','budget','shared')}
        for col in ('any','fixed'):
            if col not in d:continue
            e=d[col]
            cap=e['cap'if col=='fixed'else'max']
            a=dict(**base,layout=col,low_max=cap['lower'],high_max=cap['upper'])
            if 'Ws'in e:
                a.update(low_opt=e['Ws']['lower']/e['Wh']['upper'],high_opt=e['Ws']['upper']/e['Wh']['lower'],
                        low_min=e['min']['lower'],high_min=e['min']['upper'])
            rows.append(a)
        for m,win,s0,s1,t0,t1 in d.get('masks',[]):
            ms.append(dict(**base,mask=m,sign=win,s0=s0,s1=s1,t0=t0,t1=t1,min_ratio=s0/t1,max_ratio=s1/t0))
        for test,report in d['cross_checks'].items():
            (s0,s1),(t0,t1)=report['work']
            checks.append(dict(**base,layout=test,low=s0/t1,high=s1/t0,short=s0/S,tall=t0/S))
    csv('remap_summary',rows);csv('remap_permissions',ms);csv('remap_cross',checks)
def main():
    print('small masks',small_test(),flush=True)
    cases=generate()
    items=list(schedule(cases))
    items.sort(key=lambda z:(z[0][0]not in ('focal','all'),z[0][1]!=1,z[0][2]!='own'))
    jobs=[(k,q,1)for k,q in items]+[(k,q,0)for k,q in items if k[0]in ('focal','all')and k[1]==1 and k[2]=='own']
    path=P/'remap.json'
    results=json.loads(path.read_bytes())if '--continue'in sys.argv and path.exists()else {}
    jobs=[(k,q,c)for k,q,c in jobs if '_'.join(map(str,(*k,c)))not in results]
    with ProcessPoolExecutor(min(5,int(os.environ.get('TITAN_WORKERS','4'))))as pool:
        for tag,s in pool.map(run,jobs):
            print('COMPLETE',tag,flush=True)
            results[tag]=s
            write('remap.part',results);(P/'remap.part').replace(path)
    summarize(results)
if __name__=='__main__':main()

