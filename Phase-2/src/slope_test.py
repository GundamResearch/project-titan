"""Bound how many shared posts are needed when neighboring band heights may not jump.
Upper bounds allow an edge if ANY points on the two intervals meet the step condition.
Lower bounds use a single entire path of actual interval endpoints, compared as fractions.
"""
from chain_test import *
from bisect import bisect_left,bisect_right
from continuous_dp import DEG,array_bound
LOW=-(1<<60)
def edges(g,index,s,actual):
    a,b=g.ranges[index:index+2]
    if actual:
        a=[(x,x)for pair in a for x in pair]
        b=[(x,x)for pair in b for x in pair]
    h=1 if actual else DEG
    L=[z[0]for z in b];U=[z[1]for z in b]
    x=np.array([h*bisect_left(U,u-s)for u,v in a])
    y=np.array([h*bisect_right(L,v+s)for u,v in a])
    z=np.arange(h*len(b))
    lo=np.repeat(x,h);hi=np.repeat(y,h)
    return (z[None,:]>=lo[:,None])&(z[None,:]<hi[:,None])
def available(g,step,actual,prefix):
    N,E=include(g,-1 if actual else 1)
    # A finite sentinel is replaced after each stage. All real costs are much smaller.
    assert sum(array_bound(x)for x in [*N,*E])<1<<56
    best={0:N[0]}
    prev=[]
    for i,t in enumerate(E):
        ok=edges(g,i,step,actual)
        now={};dec={}
        assert ok.shape==t.shape
        for k,x in best.items():
            if i+2<=prefix:poss=[1]
            else:poss=[0,1]
            for on in poss:
                n=k+on
                if on:y=x[:,None]+t
                else:y=np.broadcast_to(x[:,None],t.shape)
                vals=np.where(ok&(x[:,None]!=LOW),y,LOW)
                u=vals.max(0)
                prices=np.where(u==LOW,LOW,u+N[i+1])
                if n not in now:
                    now[n]=np.full_like(u,LOW)
                    if actual:dec[n]=np.full_like(u,-1)
                use=prices>now[n]
                if actual and use.any():dec[n][use]=2*vals[:,use].argmax(0)+on
                now[n]=np.maximum(now[n],prices)
        best=now
        if actual:prev.append(dec)
    out={}
    for k,x in best.items():
        v=int(max(x));assert v!=LOW
        point=[];active=[]
        if actual:
            idx=[int(x.argmax())];j=k
            for d in prev[::-1]:
                r=int(d[j][idx[-1]])
                assert r>=0
                idx.append(r//2);active.append(r%2);j-=r%2
            active.reverse();idx.reverse()
            assert sum(active)==k and j==0
            point=path_coords(g,idx)
            assert v==calc(N,[c*a for c,a in zip(active,E)],idx)
            assert all(abs(a-b)<=step for a,b in zip(point,point[1:]))
        out[k]=(v,point,active)
    return out
def job2(tag):
    n=1;prefix=3 if tag=='focal'else 4
    d=next(y for y in force_cases(tag)if y['kind']=='heavy')
    q,b=frame(tag,n)
    t=Two(q,b,d['load'])
    g=Net(t,[[(HI,HI)],*t.root[1:]])
    p=parameters(d,n,1,'tie','ordinary')
    z=parameters(d,n,1,'ordinary','tie')
    # L4 excludes every vector with any prefix interaction exactly zero, for all layouts.
    prior=pd.read_csv(D/'critical_ranges.csv')
    assert prior.query('case==@tag and level==1 and test=="missing"').signed_floor.min()>0
    out=[]
    for step in map(F,['1/10','1/20','1/5','2/5','4/5']):
        lo=available(g,step,True,prefix);hi=available(g,step,False,prefix)
        for k,(v,positions,active) in lo.items():
            u=hi[k][0];assert u>=v
            l,w=F(v,S),F(u,S)
            out.append(dict(case=tag,step=float(step),count=k+1,mask=sum(c*(2<<j) for j,c in enumerate(active))+1,
              lo=float(l),hi=float(w),low_units=v,high_units=u,worst_floor=margin(l,p,1),worst_max=-margin(w,p,-1),
              best_floor=margin(l,z,1),best_max=-margin(w,z,-1),any_k=-margin(l,z,-1),one_adverse=margin(w,p,1),
              centers=','.join(map(str,positions))))
        print(tag,'step',step,'done',flush=True)
    return out
def main():
    with ProcessPoolExecutor(min(2,int(os.environ.get('TITAN_WORKERS','2'))))as p:
        data=sum(p.map(job2,['focal','all']),[])
    csvpath('height_steps',data)
if __name__=='__main__':main()
