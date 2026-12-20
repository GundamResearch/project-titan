"""Checks from saved rational rows and equilibrium solutions, without importing the pipeline."""
from pathlib import Path
from fractions import Fraction as F
from math import comb
import sys,json
import pandas as pd
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
S=2**42
def close(x,y,r=5e-7,a=2e-9):np.testing.assert_allclose(x,y,rtol=r,atol=a)
def work(q,k):
    a,b,m=q
    z=(m-k*b)/(1+k*a)
    assert z>=0
    return a*z*z+2*b*z+(k*(a*z+b)**2)
def positive(u,v,w):
    # Positive throughout 0 <= k <= infinity after division by a positive quadratic.
    if min(u,w)<=0:return False
    return v>=0 or u-v*v/(4*w)>0
def test_width(row,proof):
    for name,sg in [('min',1),('max',-1)]:
        item=proof[name]
        A=F(item['A'])
        c=[list(map(F,z))for z in item['coeff']]
        ab=[list(map(F,z))for z in item['inputs']]
        assert len(c)==(1 if row.width else 4)and len(ab)==2
        assert int(all(positive(*(sg*y for y in x))for x in c))==row[name+'_across']
        assert int(all(sg*x[0]>0 for x in c))==row[name+'_zero']
        assert int(all(sg*x[2]>0 for x in c))==row[name+'_lock']
        if not row.coupled:assert all(p[2]==0 for p in ab)
        for t in ([F(0)] if row.width else [F(0),F(2,7),F(4,5),F(1)]):
            w=F(row.width) if row.width else F(117,4)+t*F(39,2)
            n=len(c)-1
            base=A+(ab[0][3]-ab[1][3])/w
            p=[(r+x/w,b/w,m)for r,x,b,y,m in ab]
            for k in (0,123456,1000000):
                u=sum(comb(n,i)*t**i*(1-t)**(n-i)*(x+k*y+k*k*z)for i,(x,y,z)in enumerate(c))
                v=(base+work(p[0],k)-work(p[1],k))*w**3*(1+k*p[0][0])*(1+k*p[1][0])
                assert u==v
def test_range(d):
    p=[list(map(F,z))for z in d['coeff']]
    a,u=p[0][0],p[1][0]
    h=F(d['units'],S);sg=d['sign']
    def values(drive,offset):
        cx=[]
        for k in (0,1,2):
            q=[(x,y,m*drive)for x,y,m in p]
            cx.append((sg*(h+work(q[0],k)-work(q[1],k))-offset)*(1+a*k)*(1+u*k))
        z=(cx[2]+cx[0])/2-cx[1]
        return [cx[0],cx[1]-cx[0]-z,z]
    lo=F(str(d['signed_floor']))
    assert positive(*values(1,lo)) and not positive(*values(1,lo+F(1,10**8)))
    if d['low_milli'] is not None:
        for edge in (d['low_milli'],d['high_milli']):
            x=F(edge,1000)
            A,B,C=map(lambda z:values(z,0),[1,(1+x)/2,x])
            assert positive(*A) and positive(*C)
            assert positive(*(2*y-(l+r)/2 for l,y,r in zip(A,B,C)))
    if d['test']=='missing'and d['c']:
        b,v=p[0][1],p[1][1]
        assert v*v>b*b and v*v*a>b*b*u
def check(root=ROOT):
    D=root/'pathways'
    tab=lambda name:pd.read_csv(D/(name+'.csv'))
    obj=lambda name:json.loads((D/(name+'.json')).read_bytes())
    a=tab('increments')
    close(a.heavy-a.core,a.neck_add_Nm+a.torso_add_Nm)
    close(a.extra_kg,a.neck_kg+a.torso_kg)
    close(a.loc[1,['neck_add_Nm','torso_add_Nm']],[49.753555,48.847741])
    x=tab('isolated')
    assert len(x)==4 and (x.g1>=x.g0).all() and (x.r1<1).all()
    assert x.query('case=="focal"').g0.min()>1 and x.query('case=="all"').g1.max()<1
    y=tab('driven_sets')
    assert len(y)==504 and y.unresolved.sum()==0 and (y.yes+y.no==512).all()
    with np.load(D/'driven_flags.npz')as allsets:
        assert len(allsets.files)==126
        for name in allsets.files:
            flags=allsets[name]
            assert flags.shape==(512,4) and np.abs(flags).min()==np.abs(flags).max()==1
            assert ((flags[:,2]<=flags[:,0])&(flags[:,2]<=flags[:,1])&(flags[:,3]>=flags[:,0])&(flags[:,3]>=flags[:,1])).all()
        for tag,prefix in [('focal',7),('all',15)]:
            for post in ['ordinary','tie','near_best','near_worst']:
                test=allsets[f'{tag}_heavy_{post}']
                expected=(np.arange(512)&prefix)==prefix
                assert (test==np.where(expected,1,-1)[:,None]).all()
            for post in ['clamp','tie','ordinary','one','open']:
                for kind in ['heavy','common']:
                    test=allsets[f'{tag}_{kind}_{post}']
                    assert (test[511]==1).all()and test[510,0]<0
                    if kind=='heavy':assert test[510,3]<0
    c=tab('critical_ranges');j=obj('critical_ranges')
    assert len(c)==len(j)==60
    for d in j:test_range(d)
    assert c.query('test!="prefix_upper"').signed_floor.min()>.001
    assert c.query('test=="prefix_upper"').zero_more.max()<-.27
    h=c.query('test=="high"')
    assert h.signed_floor.min()>.3657 and h.low_milli.max()<=130 and h.high_milli.min()>=1180
    b=tab('path_direct')
    assert len(b)==1418 and b.solves.sum()==70900 and b.rel.max()<1e-8 and b.angle_deg.max()<.26
    assert b.residual.max()<1e-7 and b.work_balance.max()<1e-8 and b.min_force.min()>-1e-6
    v=tab('projected_drive');pr=obj('projected_proof')
    assert len(v)==len(pr)==672
    for (_,r),d in zip(v.iterrows(),pr):test_width(r,d)
    near=v.query('width==0 and coupled==1 and posterior=="near"')
    assert len(near)==12 and near.min_across.min()==1
    assert v.query('width==0 and coupled==0 and posterior=="wide"').max_across.min()==1
    t=tab('projected_direct')
    assert len(t)==3024 and t.relative.max()<1e-8 and t.peak.max()<1.08
    assert ((t.delta+1e-7>=t.floor)&(t.delta<=t.upper+1e-7)).all()
    g=tab('slope_bounds')
    assert len(g)==42 and (g.hi_units>=g.lo_units).all()and (g.hi<=g.init+1e-12).all()
    for mult in g.multiplier:
        q=list(map(F,mult.split(',')))
        assert len(q)==8 and min(q)>=0 and max(q)<=35
    for level in [0,1,2]:
        f=g.query('level==@level and case=="focal"').set_index('mask')
        assert f.loc[15,'worst_lo_least']>0 and f.drop(15).best_hi_peak.max()<0
        y=g.query('level==@level and case=="all"').set_index('mask')
        assert y.loc[63,'worst_lo_least']>0
        assert y.loc[31,'lo_units']>y.drop([15,31,63]).hi_units.max()
        for name in ('ordinary','tie','best','worst'):
            for m in [15,31]:
                u=y.loc[m]
                assert u.hi_units-u.lo_units<200
                assert u[name+'_hi_n']==u[name+'_lo_n']==(2 if m==15 else 1)
                for r in range(int(u[name+'_hi_n'])):
                    assert abs(u[f'{name}_hi_r{r}']-u[f'{name}_lo_r{r}'])<.01
            assert y.loc[31,name+'_hi_zero']<0<y.loc[31,name+'_lo_lock']
            assert y.loc[15,name+'_hi_zero']<0 and y.loc[15,name+'_hi_lock']<0<y.loc[15,name+'_lo_peak']
            assert y.loc[31,name+'_lo_r0']<y.loc[15,name+'_hi_r0']<y.loc[15,name+'_hi_r1']
        if level==1:
            close([y.loc[31,'ordinary_lo_r0'],y.loc[15,'ordinary_lo_r0'],y.loc[15,'ordinary_lo_r1']],
                [13007.5114,339344.4591,826492.5318],a=.2)
    s=tab('slope_direct')
    assert len(s)==1200 and s.error.max()<1e-8 and s.peak_deg.max()<.10 and s.min_N.min()>-1e-6
    v=s.query('root>=0').groupby(['case','level','mask','posterior','root']).delta
    assert len(v)==96 and (v.min()<0).all()and (v.max()>0).all()
    tv=tab('turning');u=obj('turning_proof')
    assert len(tv)==len(u)==54
    for d in u:
        p=[list(map(F,r))for r in d['params']]
        (a,b,m),(g,h,n)=p
        A=abs(a*m+b);B=abs(g*n+h);assert A<B and B*a<A*g
        k=(B-A)/(g*A-a*B)
        assert A/(1+k*a)==B/(1+k*g)
        close(float(k),d['k'])
        close(float(sum((1-2*i)*(work(q,k)-work(q,0))for i,q in enumerate(p))),d['gain_zero'])
        assert g>a
        close(float((B-A)**2/(g-a)),d['gain_zero'])
        def valid(r,sg):
            zz=[[F(x) for x in y]for y in d['high']]
            def net(j):
                w=zz[0][sg]+work(p[0],j)-r*r*(zz[1][1-sg]+work(p[1],j))
                return w*(1+a*j)*(1+g*j)
            c,l,e=net(0),net(7),net(14)
            z=(e-2*l+c)/98
            return positive(c,(l-c)/7-7*z,z)
        assert valid(F(d['high_pass_ppm'],10**6),0)
        assert not valid(F(d['high_fail_ppm'],10**6),1)
    assert tv.query("posterior=='near_worst'").high_pass_ppm.min()>1077000
    assert tv.query("posterior=='open' and case=='all'").high_fail_ppm.max()<10**6
    d=tab('survival');x=tab('stress_perturb')
    assert len(d)==12 and (x.hi>=x.lo-1e-12).all()
    for r in d.itertuples():
        v=x[(x.level==r.level)&(x.posterior==r.posterior)]
        a=v[v.step_ppm==100000].set_index('scale_ppm')
        assert a.loc[1005000,'peak_hi']<0
        assert a.loc[1000000+r.extra_pass_ppm,'peak_lo']>0>a.loc[1000000+r.extra_fail_ppm,'peak_hi']
        assert 1000<=r.extra_pass_ppm<r.extra_fail_ppm<=2582
        assert r.extra_fail_ppm-r.extra_pass_ppm==1
        b=v[v.scale_ppm==1000000].set_index('step_ppm')
        assert b.loc[95000,'peak_hi']<0
        assert b.loc[r.step_pass_ppm,'peak_lo']>0>b.loc[r.step_fail_ppm,'peak_hi']
        assert 98420<=r.step_fail_ppm<r.step_pass_ppm<=99400
    z=tab('turn_direct')
    assert len(z)==216+len(x) and z.relative.max()<1e-6 and z.curvature_error.max()<1e-5
    assert (z.curvature<0).all()and z.min_force.min()>=-1e-6
    assert z.residual.max()<1e-7 and z.work_balance.max()<1e-8
    close(np.abs(z.theta_short),np.abs(z.theta_tall))
    peak=z[z.test=='peak']
    assert peak.groupby(['case','level','posterior']).k.apply(lambda x:x.max()/x.min()-1).max()<1.e-6
    print('PASS  |  crossing of entry rotations, load and step margins and direct stationary points')
    print('PASS  |  gravity, sharing, graded witnesses, entry width and changes in minimum support count')
if __name__=='__main__':check(Path(sys.argv[1])if len(sys.argv)>1 else ROOT)

