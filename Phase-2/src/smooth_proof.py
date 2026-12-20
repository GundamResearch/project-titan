"""Rigorous height-step upper envelopes, plus a numerical LP used only to propose multipliers.
A path with descending coordinates p_i=1-i/10 is admissible on the closed step boundary.
"""
from slope_test import *
from bernstein import bern,coords,mul
from scipy.optimize import linprog
from math import ceil
step=F(1,10)
RAMP=[HI-j*step for j in range(9)]
def nodes(g):
    out=[]
    for j,ivs in enumerate(g.ranges):
        row=[]
        for a,b in ivs:
            *_,R,w=coords(g.tiles.t,j,a,b)
            y=bern(mul(*R,np.array([a,b-a],object)))
            v=[F(x)/int(d)for x,d in zip(y,w)]
            assert v[0]==a and v[-1]==b and min(v)>=a and max(v)<=b
            row+=v
        out.append(row)
    return out
def net(q,b,d):
    t=Two(q,b,d['load'])
    ranges=[[(HI,HI)]]
    for u,low in zip(t.root[1:],RAMP[1:]):
        ranges.append([(max(low,a),b0)for a,b0 in u if b0>low])
    return Net(t,ranges)
def graph(g):
    n,e=include(g)
    p=nodes(g)
    legal=[edges(g,j,step,False)for j in range(8)]
    return n,e,p,legal
def enabled(G,mask):
    n,e,p,l=G
    return n,[np.where(ok,t if mask&(2<<j)else 0,-(1<<56))
              for j,(t,ok)in enumerate(zip(e,l))]
def active(n,e,p):
    # Each feasible layout has nonnegative multipliers times slacks
    # 0.1 + p_(i+1) - p_i. Optimize a relaxation by adding these slacks.
    hs=[np.array(r,float)for r in p]
    N=[v/S for v in n];E=[v/S for v in e]
    lp=np.zeros(8);A=[];B=[];best=None
    for it in range(55):
        q=[v+t*(x-y)for v,t,x,y in zip(N,hs,[0,*lp],[*lp,0])]
        seq=trace(q,E)
        loc=np.array([a[i]for a,i in zip(hs,seq)])
        v=calc(n,e,seq)/S
        slack=float(step)+np.diff(loc)
        score=v+lp@slack
        if best is None or score<best[0]:best=(score,lp.copy())
        A.append([*slack,-1.]);B.append(-v)
        res=linprog([0.]*8+[1.],A_ub=A,b_ub=B,bounds=[(0.,35.)]*8+[(None,None)],method='highs')
        if not res.success or best[0]<res.fun+1.e-7:break
        lp=res.x[:8]
    return [F(round(v*10**7),10**7)for v in best[1]]
def proposal(n,e,p,dual):
    weights=[u-v for u,v in zip([F(),*dual],[*dual,F()])]
    adj=[np.array([ceil(S*a*x)for x in r],dtype=np.int64)for r,a in zip(p,weights)]
    N=[v+t for v,t in zip(n,adj)]
    assert sum(map(array_bound,N))<1<<54
    assert all(t.max()<1<<53 for t in e)
    cost=update(N,e)
    cap=ceil(S*sum(dual)*step)
    return cost+cap
def test(tag,level,g,mask,G):
    n,e=enabled(G,mask)
    # A numerical multiplier can only improve the bound if it passes the
    # subsequent exact rational and integer evaluation.
    path=R/'pathways'/'input'/'multipliers.csv'
    if '--search' in __import__('sys').argv or not path.is_file():z=active(n,e,G[2])
    else:
        a=pd.read_csv(path)
        key=(a['case']==tag)&(a['level']==level)&(a['mask']==mask)
        z=list(map(F,a.loc[key,'multiplier'].item().split(',')))
    assert len(z)==8 and all(0<=y<=35 for y in z)
    hi=proposal(n,e,G[2],z);h0=update(n,e)
    if h0<hi:hi,z=h0,[F()]*8
    a,b=include(g,-1)
    lo=sum(int(y[0])for y in a)+sum(int(t[0,0])for j,t in enumerate(b)if mask&(2<<j))
    assert all(q[0][0]==u for q,u in zip(g.ranges,RAMP))
    assert hi>=lo
    return dict(mask=mask,high=hi,low=lo,initial=h0,dual=list(map(str,z)))
def try_table(job):
    tag,level=job
    d=next(y for y in force_cases(tag)if y['kind']=='heavy')
    q,b=frame(tag,level);g=net(q,b,d)
    G=graph(g)
    out=[]
    for m in ([7,15,23,39,71,135,263]if tag=='focal'else [15,31,47,79,143,271,63]):
        r=test(tag,level,g,m,G)
        low,high=F(r['low'],S),F(r['high'],S)
        s=dict(case=tag,level=level,mask=m,count=m.bit_count(),lo=float(low),hi=float(high),init=r['initial']/S,
               multiplier=','.join(r['dual']),lo_units=r['low'],hi_units=r['high'])
        for name,z in [('best',['ordinary','tie']),('worst',['tie','ordinary']),('ordinary',['ordinary']*2),('tie',['tie']*2)]:
            p=parameters(d,level,1,*z)
            for flag,h in [('lo',low),('hi',high)]:
                pref=name+'_'+flag+'_'
                s[pref+'least']=margin(h,p,1)
                s[pref+'peak']=-margin(h,p,-1)
                s[pref+'zero']=float(polynomial(h,p)[0])
                s[pref+'lock']=float(polynomial(h,p)[2]/p[0][0]/p[1][0])
                rd=root_bounds(polynomial(h,p))
                s[pref+'n']=len(rd)
                for i,v in enumerate(rd):s[pref+'r'+str(i)]=float(sum(v)/2)
        print(tag,level,m,s['lo'],s['hi'],s['init'],s['best_hi_zero'],s['worst_lo_peak'],flush=True)
        out.append(s)
    return out
def main():
    with ProcessPoolExecutor(min(3,int(os.environ.get('TITAN_WORKERS','3'))))as p:
        y=sum(p.map(try_table,[(tag,n)for n in (1,0,2)for tag in ('focal','all')]),[])
    csvpath('slope_bounds',y)
if __name__=='__main__':main()
