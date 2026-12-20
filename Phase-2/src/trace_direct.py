"""Second FE assembly and solver at all 17 physical bands, all archived shape variants."""
from plate_trace import *
def assembly(k):
    h,a,w,s,n=k
    b=Bar(0,0,h,a,w,s)
    D,j=evaluate_bar(b,n,len(H),[(x-.1,x+.1)for x in H])
    return k,D,j
def build(ops):
    records=[];D={}
    with ProcessPoolExecutor(min(5,int(os.environ.get('TITAN_WORKERS','4'))))as pool:
        for i,(k,d,row)in enumerate(pool.map(assembly,sorted(ops))):
            ref=diag(ops[k],row['nz'])
            rel=abs(d-ref).max()/abs(d).max()
            assert rel<1e-8
            records.append(dict(**row,absolute=abs(d-ref).max(),scaled=rel))
            D[k]=d
            if i%20==0:print(i,rel,flush=True)
    return D,records
def equilibrium(q,f,D,ix,mult=None,drop=False):
    G=q['bars'][f]
    A=[Bar(**r)for r in G]
    ax=q['axes'];V=np.array(q['V'])
    t=[];cost=[];r=[]
    directions=[]
    for j,(a,b,J,o)in enumerate(zip(A,A[1:],ax,ix)):
        y=H[o]
        p=a.at(y,1);z=b.at(y,-1)
        u=z-p;L=np.linalg.norm(u);u=u/L
        directions.append(u)
        r.append(u[0]*(z[1]-J[1])-u[1]*(z[0]-J[0]))
        cost.append(L*L/V[j])
    P=np.diag(cost)
    for j,e in enumerate(q['keys'][f]):
        F0=np.zeros((4*len(H),9))
        if j>0:
            u=4*ix[j-1]
            F0[u:u+2,j-1]=directions[j-1]
        if j<9:
            u=4*ix[j]+2
            F0[u:u+2,j]=-directions[j]
        W=F0.T@D[e]@F0
        P+=np.diag(np.diag(W))if drop else W
    T=np.zeros((9,9))if mult is None else np.diag(mult)
    y=np.array(q['M'])
    R=np.diag(r)
    sol=np.linalg.solve(np.block([[P,-R],[R,T]]),np.r_[np.zeros(9),y])
    t=sol[:9];theta=sol[9:]
    assert min(t)>0 and np.max(abs(R@t+T@theta-y))<1.e-7 and np.max(abs(P@t-R@theta))<1.e-9
    assert abs(y@theta-(t@P@t+theta@T@theta))<1.e-9
    return y@theta
def direct(cases,ops,grid_data,root,ref):
    D,checks=build(ops)
    rows=[]
    for data in grid_data.to_dict('records'):
        label=data['case'];mode=data['budget']
        q=make(cases[label],None if mode=='own'else ref)
        if 'level'in data:
            q['keys']=[[tuple([*k[:-1],int(data['level'])])for k in g]for g in q['keys']]
        ids=[int(round(20*float(s)))-2 for s in data['path'].split('/')]
        w=[equilibrium(q,f,D,ids)for f in (0,1)]
        residual=max(abs(x/data['W_'+s]-1)for x,s in zip(w,['short','tall']))
        assert residual<1e-8
        rows.append(dict(case=label,budget=mode,level=data.get('level',1),W_short=w[0],W_tall=w[1],G=w[0]/w[1],error=residual))
    csv(root+'_check',rows);csv(root+'_assembly',checks)
    print(len(rows),max(d['error']for d in rows),max(d['scaled']for d in checks))
if __name__=='__main__':
    cases={name:bars[1:]for name,_,_,_,_,bars in designs()}
    direct(cases,reload(),pd.read_csv(P/'fit_scores.csv'),'trace',cases['trace'])

