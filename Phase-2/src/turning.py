"""Sufficient margins and the stationary stiffness for an imposed load ratio.
Model-conditional signs from rational support coefficients, against three meshes.
"""
from smooth_proof import *
from continuous_dp import upper
from itertools import product
from fractions import Fraction as F
from functools import lru_cache
# A change of total load by s multiplies the tall work by s squared.
def exact_peak(coeff,s=F(1)):
    (a,b,m),(u,v,n)=coeff
    A=abs(a*m+b);B=s*abs(u*n+v)
    if B*a>=A*u or B<=A:raise ValueError('No strict interior maximum')
    k=(B-A)/(A*u-B*a)
    assert k>0 and A/(1+k*a)==B/(1+k*u)
    def delta(k):return correction(a,b,m,k)-s*s*correction(u,v,n,k)
    h=delta(0);p=delta(k);j=delta('locked')
    assert p>max(h,j)and u>a and p-h==(B-A)**2/(u-a)
    curvature=2*(A*A*a/(1+a*k)**3-B*B*u/(1+u*k)**3)
    assert curvature<0
    return [h,p,j,k,A,B,curvature]
def author(tag,level,post):
    d=next(y for y in force_cases(tag)if y['kind']=='heavy')
    z=SUPPORTS[post]
    if isinstance(z,str):z=[z]*2
    return parameters(d,level,1,*z)
def layouts(q,b,d,hh):
    if not hh:pos=[HI]*9
    else:pos=[HI-i*hh for i in range(9)]
    t=Two(q,b,d['load'])
    g=Net(t,[[(p,p)]for p in pos])
    return pos,g
def fixed(g,L):
    ans=[]
    for j in range(2):
        v=sum(int(x[0])for x in g.N[j])+sum(int(y[0,0])for y in g.E[j][:L-1])
        r=9+sum(g.err[j][:L-1])
        ans.append((F(v-r,S),F(v+r,S)))
    return ans
def smallest_load(short,tall,p,ticks=10**6):
    # A single layout, all k. Return adjacent multiples of 1/ticks.
    def test(r):
        def sign(k):
            return short+correction(*p[0],k)-r*r*(tall+correction(*p[1],k))
        # After multiplying through, quadratic in k. Recover coefficients from 3 values.
        def v(k):return sign(k)*(1+p[0][0]*k)*(1+p[1][0]*k)
        x=v(0);c=v(1);z=(v(2)+x)/2-c;y=c-x-z
        return x>0 and z>0 and (y>=0 or y*y<4*x*z)
    a=0;b=ticks*4
    assert test(F(a))and not test(F(b,ticks))
    while b>a+1:
        m=(a+b)//2
        if test(F(m,ticks)):a=m
        else:b=m
    return [a,b]
def basic(job):
    tag,lev=job
    q,b=frame(tag,lev)
    d=next(y for y in force_cases(tag)if y['kind']=='heavy')
    fixed_high=fixed(layouts(q,b,d,F(0))[1],9)
    fixed_low=fixed(layouts(q,b,d,step)[1],4)
    f=[];proof=[]
    for post in SUPPORTS:
        p=author(tag,lev,post)
        h,x,j,k,A,B,g=exact_peak(p)
        point=x+fixed_low[0][0]-fixed_low[1][1]
        Wh=fixed_low[1][1]+correction(*p[1],k)
        assert Wh>0
        m,u=smallest_load(fixed_high[0][0],fixed_high[1][1],p)
        c,v=smallest_load(fixed_high[0][1],fixed_high[1][0],p)
        assert m<=c
        row=dict(case=tag,level=lev,posterior=post,k=float(k),theta0_short=float(A),theta0_tall=float(B),
          gain_zero=float(x-h),gain_lock=float(x-j),curvature=float(g),delta4=float(point),
          G4=float(1+point/Wh),high_pass_ppm=m,high_fail_ppm=v)
        f.append(row)
        proof.append(dict(**row,params=[[str(t)for t in pq]for pq in p],
                  high=[[str(t)for t in pq]for pq in fixed_high],ramp=[[str(t)for t in pq]for pq in fixed_low]))
    return f,proof
def make_table(t,s):
    assert F(0)<s<=step
    r=[[(HI,HI)]]
    for i,u in enumerate(t.root[1:],1):
        low=HI-i*s
        r.append([(max(low,a),b)for a,b in u if b>low])
    g=Net(t,r)
    return g,nodes(g),[edges(g,i,s,False)for i in range(8)]
def hi(g,x,l,h,dual,weight=F(1)):
    # Given a supported maximum length h of a change, the slack dual adds
    # a nonnegative quantity on every feasible path.
    def form(a,b,u,v):
        # 'weight' is a uniform moment multiplier. Apply twice, rounding
        # toward plus infinity at both stages, including for negative edges.
        m=weight.numerator;n=weight.denominator
        return a+u+upper(upper(b-v,-m,n),m,n)
    n=[form(a,b,1,1)for a,b in zip(*g.N)]
    e=[form(a,b,u,v)for a,b,u,v in zip(*g.E,*g.err)]
    w=[a-b for a,b in zip([F(),*dual],[*dual,F()])]
    adj=[np.array([ceil(S*a*y)for y in row],dtype=np.int64)for row,a in zip(x,w)]
    N=[a+b for a,b in zip(n,adj)]
    E=[q if i<3 else np.zeros_like(q)for i,q in enumerate(e)]
    assert sum(map(array_bound,N+E))<1<<54
    for i,flag in enumerate(l):E[i]=np.where(flag,E[i],-(1<<56))
    best=update(N,E)
    return F(best+ceil(S*h*sum(dual)),S)
def opt4(arg):
    lev=arg
    tag='all'
    q,b=frame(tag,lev)
    d=next(y for y in force_cases(tag)if y['kind']=='heavy')
    p={z:author(tag,lev,z)for z in ['ordinary','near_best','near_worst','tie']}
    t=Two(q,b,d['load'])
    old=pd.read_csv(D/'slope_bounds.csv')
    z=old.query('case=="all" and level==@lev and mask==15').iloc[0]
    dual=list(map(F,z.multiplier.split(',')))
    assert all(a>=0 for a in dual)
    rec=[];bounds=[]
    def try_step(ss):
        h=F(ss,10**6)
        g,x,l=make_table(t,h)
        val=fixed(g,4)
        down=val[0][0]-val[1][1]
        up=hi(g,x,l,h,dual)
        assert down<=up
        if h==step:assert up*S==int(z.hi_units)+9,(up*S,z.hi_units)  # node rounding radius two, rather than one
        return down,up,(g,x,l)
    values={}
    def record(key,h,m,L,H):
        co=p[key];s=F(m,10**6)
        peak,kstar=exact_peak(co,s)[1:4:2]
        assert L<=H
        rec.append(dict(level=lev,posterior=key,step_ppm=h,scale_ppm=m,lo=float(L),hi=float(H),
                        peak_lo=float(L+peak),peak_hi=float(H+peak),k=float(kstar)))
        return L+peak,H+peak
    low,up,(g,x,l)=try_step(100000)
    val=fixed(g,4)
    def try_mass(key,m):
        s=F(m,10**6)
        down=val[0][0]-s*s*val[1][1]
        up=hi(g,x,l,step,dual,s)
        return record(key,100000,m,down,up)
    def assess(key,H):
        if H not in values:
            a,b0,info=try_step(H)
            values[H]={k:record(k,H,1000000,a,b0)for k in p}
            print(lev,H,'ordinary',float(values[H]['ordinary'][0]),'width',float(b0-a),flush=True)
        return values[H][key]
    for key in p:
        def span(m):
            s=F(m,10**6)
            return val[0][0]-s*s*val[1][1]+exact_peak(p[key],s)[1]
        assert try_mass(key,1000000)[0]>0
        assert try_mass(key,1005000)[1]<0
        le,ri=1000000,1005000
        while ri-le>1:
            m=(le+ri)//2
            if span(m)>0:le=m
            else:ri=m
        yes=try_mass(key,le);no=try_mass(key,ri)
        assert yes[0]>0 and no[1]<0
        # Every feasible path at a smaller step remains feasible at a larger one.
        # Bracket the true threshold. Secants choose trials but cannot certify them.
        a=95000;z=100000
        flo=assess(key,a)[1];fhi=span(1000000)
        assert flo<0<fhi
        used=set()
        for j in range(13):
            if z-a<=2:break
            slope=(fhi-flo)/(z-a)
            guess=round(a-flo/slope)
            guess=max(a+1,min(z-1,guess))
            if guess in used:
                # A loose dual at precisely the threshold must not block nearby tests.
                trial=[u for u in range(a+1,z)if u not in used]
                if not trial:break
                guess=min(trial,key=lambda u:abs(u-guess))
            used.add(guess)
            pl,ph=assess(key,guess)
            if pl>0:z,fhi=guess,pl
            if ph<0:a,flo=guess,ph
        assert fhi>0>flo
        bounds.append(dict(level=lev,posterior=key,extra_pass_ppm=le-10**6,extra_fail_ppm=ri-10**6,
            load_yes=float(yes[0]),load_no=float(no[1]),step_fail_ppm=a,step_pass_ppm=z,
            step_no=float(flo),step_yes=float(fhi)))
        print('bounds',bounds[-1],flush=True)
    return rec,bounds
def main():
    if '--try' in __import__('sys').argv:
        print(pd.DataFrame(opt4(1)[0]).query('posterior=="ordinary" or posterior=="near_best"').to_string(index=False));return
    with ProcessPoolExecutor(min(4,int(os.environ.get('TITAN_WORKERS','3'))))as ex:
        first=list(ex.map(basic,product(['focal','all'],[1,0,2])))
        second=list(ex.map(opt4,[1,0,2]))
    csvpath('turning',sum((x[0]for x in first),[]));savepath('turning_proof',sum((x[1]for x in first),[]))
    csvpath('stress_perturb',sum((x[0]for x in second),[]))
    csvpath('survival',sum((x[1]for x in second),[]))
if __name__=='__main__':main()
