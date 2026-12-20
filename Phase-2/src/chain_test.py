"""A binary equivalence test with graded transmission elsewhere.
Outward integer enclosures for the stored discrete-elasticity model only.
"""
from path_drive import *
from mutual import include,path_coords
from continuous_dp import calc,trace,update
from remap import block
from height_surface import operator,task
from pelvic_bound import tail,upper_section,geometry,work,Bar,EA,Body,system
from functools import lru_cache
# Reconstruct the posterior from end-link compliances on each of three meshes.
@lru_cache(None)
def proximal(f,n):
    post,C,axes,_=tail([.4,1.][f])
    if n!=1:
        a,row=operator(task(post[0],n));C=upper_section(Body(a,row['nz']))
    return post,C,axes
def frame(tag,n):
    q,_=unit(tag)
    key=[[(*k[:-1],n)for k in r]for r in q['keys']]
    return dict(q,keys=key),[[block(z)for z in r]for r in key]
@lru_cache(None)
def unit_work(tag,n,f):
    q,p=frame(tag,n);ext,H,axes=proximal(f,n)
    posts=ext+[Bar(**a)for a in q['bars'][f][:2]]
    maxposts=proximal(1,n)[0]+[Bar(**q['bars'][1][0])]
    Cs=[H]*3+[upper_section(p[f][0])]
    # Normalized force vectors, per unit moment. Keep binary64 budgets.
    vectors=[];left=[];right=[];cord=[]
    for j in range(3):
        v,g=geometry(posts[j],posts[j+1],axes[j])
        vol=frac(EA*np.linalg.norm(maxposts[j].at(.9,1)-maxposts[j+1].at(.9,-1)))
        vectors.append(v)
        left.append(work(Cs[j][2:,2:],v,v));right.append(work(Cs[j+1][:2,:2],v,v));cord.append(g/vol)
    vectors.append(geometry(posts[3],posts[4],q['axes'][0])[0])
    t=[left[j]+right[j]+cord[j]for j in range(3)]
    u=[-work(Cs[j+1][:2,2:],vectors[j],vectors[j+1])for j in range(3)]
    r={}
    for name,v in [('tie',t[0]-cord[0]),('ordinary',t[0])]:
        r[name]=t[2]-u[1]**2/(t[1]-u[0]**2/v)
    r.update(clamp=t[2]-left[2],one=t[2]-u[1]**2/t[1],open=t[2])
    assert 0<r['clamp']<r['tie']<r['ordinary']<r['one']<r['open']
    if n==1:
        s=system(tag,f)
        assert s['A']==r and s['per_moment']==u[2]
    return r,u[2]
def parameters(d,n,ac,as0,ah0):
    ans=[]
    for f,rule in enumerate([as0,ah0]):
        a,b=unit_work(d['case'],n,f)
        ans.append((a[rule],ac*b*frac(d['load'][f][0]),frac(d['drive'][f])))
    return ans
def tunep(p,dr):
    return [(a,b,m*dr)for a,b,m in p]
def sign_curve(h,p,sg,dr):
    return tuple(sg*v for v in compact(h,tunep(p,dr)))
def drive_range(h,p,sg,d0,d1):
    # A polynomial at most quadratic in drive and in compactified k.
    # Three Bernstein ordinates in drive, exact quadratic minima in k.
    a,b,c=[sign_curve(h,p,sg,y)for y in [d0,(d0+d1)/2,d1]]
    mid=[2*u-(v+w)/2 for u,v,w in zip(b,a,c)]
    return all(minpos(*k)for k in (a,mid,c))
def small_interval(h,p,sg):
    if not drive_range(h,p,sg,F(1),F(1)):return None,None
    def boundary(go):
        good=0;bad=1001
        while good+1<bad:
            i=(good+bad)//2
            if drive_range(h,p,sg,F(1),F(1000+go*i,1000)):good=i
            else:bad=i
        return 1000+go*good
    return boundary(-1),boundary(1)
def margin(h,p,sg,d=F(1)):
    # Lower bound on the signed difference for all k, at a single drive.
    # Numerator and denominator multiplied by (1-t)^2.
    x,y,z=sign_curve(h,p,sg,d)
    x1,y1,z1=[u-v for u,v in zip(compact(F(1),p),compact(F(0),p))]
    assert minpos(x1,y1,z1)
    def positive(m):
        j=F(m,10**8)
        return minpos(x-j*x1,y-j*y1,z-j*z1)
    lo=-10**11;hi=10**11
    assert positive(lo)and not positive(hi)
    while hi>lo+1:
        m=(hi+lo)//2
        if positive(m):lo=m
        else:hi=m
    return lo/1.e8
def ratio_limit(h,p,sg):
    # Maximum admitted uniform loss in D1 interaction with posterior fixed, k unrestricted.
    # Only used to assess the sign of the derivative for exclusion.
    (a,b,m),(u,v,l)=p
    return min(v*v-b*b,v*v*a-b*b*u)
def upper_for(g,mode,idx):
    # mode missing = arbitrary graded factors except one required missing
    # mode prefix = precise binary vector of the minimal prefix
    n,e=include(g)
    if mode=='missing':
        e=[np.maximum(t,0) if j+2!=idx else np.zeros_like(t)for j,t in enumerate(e)]
    else:
        e=[t if j+2<=idx else np.zeros_like(t)for j,t in enumerate(e)]
    return update(n,e)
def actual(g,L,grid=None):
    # A minimum over free factors at fixed physical coordinates.
    # Evaluate every entry from the exact p, without relying on snapped grid costs.
    if grid is None:
        a,b=include(g,-1)
        bits=[v if j+2<=L else np.minimum(v,0)for j,v in enumerate(b)]
        path=trace(a,bits);t=path_coords(g,path)
    else:t=grid
    y=Net(g.tiles,[[(x,x)]for x in t])
    n,e=include(y,-1)
    base=sum(int(u[0])for u in n)
    factors=[int(x[0,0])for x in e]
    v=base+sum(h if j+2<=L else min(0,h)for j,h in enumerate(factors))
    return F(v,S),t,factors
def fixed_layout(g):
    a,b=include(g,-1)
    v=trace(a,b)
    return path_coords(g,v)
def job(inp):
    tag,n=inp
    length=3 if tag=='focal'else 4
    d=next(y for y in force_cases(tag)if y['kind']=='heavy')
    q,b=frame(tag,n)
    t=Two(q,b,d['load'])
    g=Net(t,[[(HI,HI)],*t.root[1:]])
    conditions=[]
    def mark(test,sg,idx,c,h,post,t=None):
        p=parameters(d,n,c,*post)
        if test=='missing'and c==1:
            # Convexity in c at the most favorable posterior corner. The maximum
            # over c in [0,1] is attained at 0 or 1, even when k is infinite.
            assert ratio_limit(h,p,sg)>0
        m=margin(h,p,sg)
        lo,hi=small_interval(h,p,sg)
        conditions.append(dict(case=tag,level=n,prefix=length,test=test,dropped=idx,c=c,
          short=post[0],tall=post[1],sign=sg,difference=float(h),units=int(h*S),signed_floor=m,
          low_milli=lo,high_milli=hi,drive08=margin(h,p,sg,F(4,5)),drive12=margin(h,p,sg,F(6,5)),
          centers=''if t is None else ','.join(map(str,t)),
          coeff=[list(map(str,row))for row in p]))
    for idx in range(1,length+1):
        h=F(upper_for(g,'missing',idx),S)
        for c in ([0]if idx==1 else [0,1]):
            mark('missing',-1,idx,c,h,('ordinary','tie'))
    # The rounded layouts are fixed before any stiffness and drive comparisons.
    design=[16,13,9,0,0,0,1,1,0]if tag=='focal'else[16,14,13,13,0,0,1,1,0]
    pos=[F(i+2,20)for i in design]
    for case,v,L in [('simple',pos,length),('endpoint',None,length),('high',[HI]*9,9)]:
        h,w,_=actual(g,L,v)
        mark(case,1,0,1,h,('tie','ordinary'),w)
    # Same activated prefix, no other interactions. If h + correction is
    # negative at a stipulated d and k, there is no possible layout.
    u=F(upper_for(g,'prefix',length),S)
    mark('prefix_upper',-1,0,1,u,('tie','ordinary'))
    for k,dr in [('less',F(4,5)),('more',F(6,5))]:
        p=tunep(parameters(d,n,1,'tie','ordinary'),dr)
        offset=sum((1-2*i)*correction(a,b,m,0)for i,(a,b,m)in enumerate(p))
        conditions[-1]['zero_'+k]=float(u+offset)
    print(tag,n,[(v['test'],v['dropped'],v['c'],round(v['signed_floor'],5),v['low_milli'],v['high_milli'])for v in conditions],flush=True)
    return conditions
def main():
    with ProcessPoolExecutor(min(4,int(os.environ.get('TITAN_WORKERS','4'))))as p:
        rows=sum(p.map(job,[(tag,n)for n in (1,0,2)for tag in ('focal','all')]),[])
    savepath('critical_ranges',rows)
    csvpath('critical_ranges',[{k:v for k,v in row.items()if k!='coeff'}for row in rows])
if __name__=='__main__':main()
