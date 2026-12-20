"""D2 intervention. A common relative path across all uncertain breadths and three AP readings.
Hold the link allowance fixed to original costs or to the refitted geometry as controls.
"""
from breadth import *
from copy import copy
from plate_trace import graph,diag,mounting,H
from share_bound import coupling_body
from continuous_dp import case_point
from functools import lru_cache
def construct(job):
    tag,ap,budget,kind=job
    create,q,_=replacement(tag,2,ap,kind)
    if budget=='mounted':q['V']=base(tag)[0]['V']
    elif budget=='clipped':q['V']=make(mounting()[0][1:])['V']
    else:assert budget=='own'
    return create,q
def switched(g,name):
    if name=='all':return g
    n=1 if name=='D2off'else 8
    h=copy(g)
    h.E=[[np.zeros_like(a)if i<n else a for i,a in enumerate(row)]for row in g.E]
    h.err=[[0 if i<n else a for i,a in enumerate(row)]for row in g.err]
    h.radius=[9+sum(e)for e in h.err]
    return h
def records(job):
    tag,ap,budget,kind=job
    create,q=construct(job)
    t=create(['zero']*2)
    r=[[(HI,HI)],*t.root[1:]]
    orig=parts(t,r)
    broad={'all':{},'D2off':{},'separate':{}}
    for side,lab,modes in [(1,'exclude',['stress','strain']),(-1,'permit',['strain','stress'])]:
        mid=parts(create(modes),r,t)
        for name,out in broad.items():
            a,b=controls(switched(orig,name),switched(mid,name),side)
            bound=exclusion(a,b)
            out[lab+'_empty']=int(bound['empty']);out[lab+'_Amax']=int(max(a))/S;out[lab+'_Bmax']=int(max(b))/S
            if not bound['empty']:
                for key in ['low','high']:
                    if bound[key]is not None:out[lab+'_'+key]=float(F(bound[key]))
            for x in [29.25,39.,48.75,96.]:
                out[lab+'_'+str(int(x*100))]=max(a+b/x)/S
        del mid
    return [dict(case=tag,AP=ap,budget=budget,load=kind,mode=k,**z)for k,z in broad.items()]
@lru_cache(None)
def response(key,k):
    a=(load_ops()[key]if k=='ref'else plane(key,k)[0])
    return diag(a,(len(a)//4-1)//2)
def grids(job):
    # For an existence test use lower short and upper tall compliance.
    create,q=construct(job)
    assert job[-1]=='common'
    m={k:response(k,'ref' if j!=1 else ['strain','stress'][i])for i,p in enumerate(q['keys'])for j,k in enumerate(p)}
    s,h=[graph(q,m,i)for i in range(2)]
    for k in q['keys']:m[k[1]]=np.zeros_like(m[k[1]])
    u,v=[graph(q,m,i)for i in range(2)]
    a=u[0]-v[0];b=u[1]-v[1]
    A=s[0]-h[0];B=s[1]-h[1]
    # Slope depends on p2 only. Every other position affects only the intercept.
    c=(A[0,-1]-a[0,-1])+(A[1]-a[1])+(B[0,-1]-b[0,-1])
    assert np.max(abs(A[2:]-a[2:]))==0. and np.max(abs(B[1:]-b[1:]))==0.
    return a,b,c
def candidates(jobs):
    g=[grids(job)for job in jobs]
    n=np.stack([r[0]for r in g]);e=np.stack([r[1]for r in g]);c=REF*np.stack([r[2]for r in g])
    # No population search. Generate 17 witnesses by maximizing the worst
    # individual terms on the first two gaps, then also pooled and single-frame paths.
    rows=[];paths={(16,)*9}
    for G in [(n.min(0),e.min(0)),(n.mean(0),e.mean(0)),*zip(n,e)]:
        N,B=G
        for second in range(17):
            b=N.copy()
            b[0,:-1]=-1.e8;b[1,np.arange(17)!=second]=-1.e8
            paths.add(tuple(trace(b,B)))
    for p in sorted(paths):
        a=n[:,np.arange(9),list(p)].sum(1)+e[:,np.arange(8),list(p[:-1]),list(p[1:])].sum(1)
        b=c[:,p[1]]
        rows.append([tuple(p),a,b])
    return rows
def assess(job,p,mode):
    cr,q=construct(job)
    point=[F(2+i,20)for i in p]
    def val(options):
        t=cr(options)
        if mode!='all':t.b=coupling_body(t.b,([0]*8 if mode=='separate'else [0]+[1]*7))
        u=case_point(q,t.b,point)
        return [int(u[0][0]-u[1][1]),int(u[0][1]-u[1][0])]
    lo,hi=val(['zero','zero'])
    l=val(['strain','stress'])[0]-hi
    u=val(['stress','strain'])[1]-lo
    assert hi>=lo and u>=l
    return dict(Alo=lo/S,Ahi=hi/S,Blo=REF*l/S,Bhi=REF*u/S,
        A_lower_units=lo,A_upper_units=hi,B_lower_units=l*REF,B_upper_units=u*REF,
        all_positive=int(lo>=0 and l>=0 and lo+l>0),all_negative=int(hi<=0 and u<=0 and hi+u<0),
        lower39=(lo+l)/S,upper39=(hi+u)/S)
def common():
    jobs=list(product(['focal','all'],spans(),['own','mounted','clipped'],['common']))
    rows=candidates(jobs)
    out={}
    for label in ['own','mounted','clipped','joint']:
        i=[k for k,r in enumerate(jobs)if label=='joint'or r[2]==label]
        def score(a):
            _,A,B=a
            return min(A[i].min(),B[i].min()/39)
        v=max(rows,key=score)
        print(label,round(score(v),6),v[0],flush=True)
        out[label]=v[0]
    alt=[(16,)*9,*out.values()]
    sel=[p for i,p in enumerate(alt)if p not in alt[:i]]
    items=[]
    for tag,ap,budget,kind in jobs:
        for p,mode in product(sel,['all','D2off','separate']):
            z=assess((tag,ap,budget,kind),p,mode)
            items.append(dict(case=tag,AP=ap,budget=budget,mode=mode,design=sel.index(p),path='/'.join('%.2f'%u for u in H[list(p)]),**z))
    csv('universal',items)
    dump('universal_set',dict(proposals=len(rows),selected={k:sel.index(p)for k,p in out.items()},paths=sel))
    a=pd.DataFrame(items)
    print(a.query('mode=="all"').groupby(['budget','design'])[['Alo','Blo','lower39','all_positive']].min().round(4))
def main():
    common()
    if '--trial'in sys.argv:return
    jobs=list(product(['focal','all'],spans(),['own','mounted','clipped'],['common']))
    out=[]
    with ProcessPoolExecutor(workers())as pool:
        for task,r in zip(jobs,pool.map(records,jobs)):
            print(task,[(t['mode'],t['permit_empty'],t.get('exclude_low'),t.get('exclude_high'))for t in r],flush=True)
            out.extend(r)
    csv('breadth_sharing',out)
if __name__=='__main__':main()
