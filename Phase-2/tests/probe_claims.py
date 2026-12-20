"""Release checks of the adverse geometry, mass, shared support and passive boundary."""
from fractions import Fraction as F
from pathlib import Path
import json,sys,csv
import pandas as pd,numpy as np
ROOT=Path(__file__).resolve().parents[1]
S=1<<42
def close(x,y,tol=1e-6):
    np.testing.assert_allclose(x,y,rtol=tol,atol=1e-10)
def bounds(d):
    a,b=F(d['lower_exact']),F(d['upper_exact'])
    assert a<=b and float(a)==d['lower']and float(b)==d['upper']
    assert len(d['rational'])==9 and all(F(1,10)<=F(z)<=F(9,10)for z in d['rational'])
    assert d['log']and b-a<=F(1,50000)
def masks(rows):
    assert len(rows)==512 and [s[0]for s in rows]==list(range(512))
    for j,x,w,z,u,v in rows:
        assert min(w,u)>0 and w<=z and u<=v
        assert x==(1 if w>v else -1 if z<u else 0)
def elements(a,b):
    for i in range(1,11):
        u=a[a.guide==i]
        v=b[b.guide==i]
        assert len(u)==len(v)
        assert np.array_equal(u.left,v.original_left)and np.array_equal(u.right,v.original_right)
def check(root):
    root=Path(root);d=root/'probe'
    def r(n):return json.loads((d/(n+'.json')).read_bytes())
    def read(n):return pd.read_csv(d/(n+'.csv'))
    def one(n,q):
        z=read(n).query(q);assert len(z)==1,(n,q,len(z))
        return z.iloc[0]
    def data(n):return pd.read_csv(ROOT/'probe/input'/(n+'.csv'))
    trace=read('trace_summary');assert len(trace)==100
    assert (trace.G_cap<=trace.upper+1.e-9).all()
    assert read('fit_cases').valid.all()and len(read('fit_cases'))==50
    v=read('fit_checks');assert len(v)==1000 and (v[['sep','outward','arm_lower']]>0.).all().all()
    p=read('fit_cases').query("kind=='width'")['case']
    for name,a in trace.groupby('budget'):
        v=a[a.case.isin(p)]
        assert v.loc[v.lower>1,'case'].tolist()==['width1_plus']
        assert a.loc[a.case.str.startswith('tip'),'upper'].max()<1.
        z=a[a.case.str.startswith('omit')]
        assert all(z.lower>1)==False and (z.lower>1).sum()==int(name=='own')
    for e in r('trace_bounds').values():
        for j in e.values():bounds(j)
    for name,z,c in [('trace',256,100),('aperture',114,28),('photo',None,24)]:
        a=read(name+'_assembly')
        if z:assert len(a)==z
        assert max(a.scaled)<1.e-8 and min(a.strips)==17
        v=read(name+'_check')
        assert len(v)==c and v.error.max()<1e-8
    a=read('aperture_observations')
    elements(data('mount_pixels'),a)
    v=a.query('guide==1')
    assert (len(v),int(v.left_reaches.sum()),int(v.usable.sum()))==(50,48,30)
    assert a.query('guide!=1').left_reaches.sum()==0 and a.right_reaches.sum()==0
    assert v.query('usable').span.median()==16 and v.original_span.median()==14
    assert one('aperture_fits',"case=='hole2'").n2==18
    assert read('aperture_cases').query('not valid').case.tolist()==['hole2']
    for k,c in [('focal',1.14918),('all',1.10227),('span',1.12879),('line',.982)]:
        z=one('remap_summary',"level==1 and shared==1 and budget=='own' and layout=='fixed' and case=='"+k+"'")
        assert abs(z.high_max-c)<.005
    for k,g in r('remap').items():
        for name in ('fixed','any'):
            if name in g:
                for z in g[name].values():bounds(z)
        if 'masks'in g:
            masks(g['masks'])
            win=[j for j,x,*_ in g['masks']if x>0]
            assert not g['unresolved']and win==(list(range(512))if g['shared']else[511])
    for a in ('open','capped'):
        g=r('decoupled')[a]
        for v in g.values():bounds(v)
        if a=='open':assert g['max']['lower']>1.33 and 1.018<g['Ws']['lower']/g['Wh']['upper']<1.021
    for k in ('full','cap'):
        a=r('any_coupling_'+k);bounds(a);assert a['coupling']==[1]*8
        if k=='cap':assert a['upper']<.96615
    assert len(r('same_pulls'))==8
    for z in r('optical_bounds'):
        bounds(z['cap'])
        if 'masks'in z:
            masks(z['masks']);assert not z['unresolved']
    a=read('Raleigh_review')
    assert ((a.target>1.08)&(a.target<1.12)).all()
    study=one('Raleigh_ratios',"threshold==135 and method=='normal' and region=='central' and measure=='width'")
    assert study['count']==12 and study.high3<1.36
    z=r('photo_reading')
    assert z['central']['count']==11 and 1.094<z['central']['target']<1.096 and z['pitch']['count']==80
    a=read('optical_summary').query("budget=='own'").set_index('case')
    assert len(a)==12 and a.ambiguous.sum()==0
    above={'keep1_target','posterior2','sum_high1'}
    below={'keep2_target','sum_target','posterior1','pitch'}
    assert min(a.loc[list(above),'L'])>1 and max(a.loc[list(below),'U'])<1
    for label,number,sparse,need,x0 in [('focal',61,3,{2,3},.92815),('all',30,4,{2,3,4},.96974)]:
        z=r('cross_face')[label];v=z['binary']
        valid=[u for u in v if u['verified']>0]
        assert len(valid)==number and min(u['n']for u in valid)==sparse
        assert set.intersection(*(set(int(x)for x in u['active'].split(','))for u in valid))==need
        for k in ['uniform','varying']:
            x=z[k];assert 0<x['lower']<x['high']<10**6 and abs(x['lower']/1e6-x0)<5.e-6
            assert x['high']-x['lower']<=3 and x['upper_J']<0<x['gap']
            assert x['W'][0][0]>x['W'][1][1] and x['choice']==[1]*8
        assert .98<z['all_upper_low']<=z['all_upper_high']<1.
    assert len(read('sharing_trials'))==4032
    assert len(read('direct_sharing'))==70 and read('direct_sharing').relative.max()<1.e-8
    data=r('load_binary');assert len(data)==18
    for g in data:
        a=g['record'];v=g['results']
        assert len(v)==256 and a['unresolved']==0
        assert a['positive']==sum(u['verified']>0 for u in v)
        for i,u in enumerate(v):
            assert i==u['mask']and i.bit_count()==u['n']and u['lower']<=u['upper']
            assert u['verified']==(1 if u['lower']>0 else -1 if u['upper']<0 else 0)
        if a['gap']==1 and a['load']in ('reverse','native1','equal1'):
            assert a['positive']==dict(reverse=256,native1=0,equal1=128 if a['case']=='focal'else 64)[a['load']]
    a=read('mass_summary');assert len(a)==18
    close((1+a.margin_lo)**2,a.equal_lo)
    close(a.paired_lo*a.mass_ratio**2,a.equal_lo)
    assert max(a.paired_hi-a.paired_lo)<1.001e-6
    for q in r('mass_bounds'):
        for name in ['fixed','free']:
            for item in q[name].values():
                assert F(item['lo'])<=F(item['hi'])and len(item['points'])==9
    heavy=a.query("load=='heavy' and case!='trace'")
    assert heavy.query("layout=='fixed'").paired_hi.max()<1.
    assert heavy.query("layout=='free'").independent_lo.min()>1.13
    assert len(read('mass_direct'))==126 and read('mass_direct').relative.max()<1.e-8
    assert read('entry_direct').n.sum()==90900 and read('entry_direct').relative.max()<1.e-8
    b=read('entry_brackets')
    assert len(b)==95 and (b.left*b.right<0).all()
    hs=read('pelvic_envelope');assert len(hs)==72
    for label,k in [('focal',106261.19),('all',178214.76),('trace',361397.69)]:
        u=hs[(hs.case==label)&(hs.load=='heavy')].set_index('posterior')
        assert u.loc['tie','nK']==1 and u.loc['tie','nD']==2
        assert abs(u.loc['tie','k0U']-k)<.02
        assert u.loc['relaxed','k0U']<u.loc['favorable','k0L']<k<u.loc['adverse','k0L']
        assert 10*(u.loc['ordinary','k0U']-k)<u.loc['open','k0L']-k
        h=r('pelvic_operator')['models'][label]
        for f in [0,1]:
            z=h[f]
            v=[F(e)for e in z['A'].values()]
            assert min(v)>0 and v==sorted(v)and F(z['per_moment'])<0
    assert len(read('joint_sweep'))==45450
    print('PASS  |  projected widths, failed external prediction, material, coupling, alternate loads and terminal equilibrium')
if __name__=='__main__':check(sys.argv[1]if len(sys.argv)>1 else ROOT)

