"""Checks independent of the sign solver for a moving transition and its adverse boxes."""
from pathlib import Path
from fractions import Fraction as F
import json,sys
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
KEY=['case','AP','mode','kind','pattern','posterior']
FLAGS=['zero','lock','every','some']
def curve(row):
    # Positive stiffness extrema occur where |theta_s| = w |theta_h|
    # or at a change of the tensile set. Work is continuous at each cut.
    z=[(row[q+'a'],row[q+'b'],row[q+'m'])for q in 'SH']
    cand=[0.]
    for a,b,m in z:
        if b>0:cand.append(m/b)
    from itertools import product
    s=np.sqrt(row.weight)
    for on,off in product([True,False],repeat=2):
        (a,b,m),(d,e,n)=z
        if on:A,L,C=a*m+b,1.,a
        else:A,L,C=m,0.,1.
        if off:T,H,G=d*n+e,1.,d
        else:T,H,G=n,0.,1.
        for v in [-s,s]:
            u=A*G-v*T*C
            if u:
                k=(v*T*L-A*H)/u
                if k>0:cand.append(k)
    def corr(a,b,m):
        def val(k):
            if m<k*b:return m*m/k
            return (a*m*m+2*m*b-k*b*b)/(1+k*a)
        return np.array([val(x)for x in cand]+[-min(0.,b)**2/a])
    q=corr(*z[0])-row.weight*corr(*z[1])
    return np.array([q[0],q[-1],min(q),max(q)])
def check(root=ROOT):
    P=Path(root)/'junction'
    tab=lambda n:pd.read_csv(P/(n+'.csv'))
    cfg=json.loads((P/'height_config.json').read_bytes())
    g=tab('height_grid');u=tab('height_ranges')
    assert len(cfg)==156 and len(g)==len(cfg)*17
    assert not g.duplicated(KEY+['p']).any()
    gr=g.groupby(KEY)
    for k,z in u.groupby(KEY):
        assert F(z.left.iloc[0])==F(1,10)and F(z.right.iloc[-1])==F(9,10)
        assert list(z.left.iloc[1:])==list(z.right.iloc[:-1])
        assert all(F(a)<F(b)for a,b in zip(z.left,z.right))
        sub=gr.get_group(k)
        for _,r in sub.iterrows():
            m=(z.low-1e-13<=r.p)&(z.high+1e-13>=r.p)
            a=z.loc[m,FLAGS].values
            assert m.any()and np.all(a*r[FLAGS].to_numpy(float)>=0)
            q=curve(r)
            for ind,h in enumerate(FLAGS):
                if r[h]==1:assert q[ind]+r.low>=-1e-8
                if r[h]==-1:assert q[ind]+r.high<=1e-8
    assert len(gr)==len(cfg)==len(u.groupby(KEY))
    amb=u[(u[FLAGS]==0).any(axis=1)]
    assert amb.eval('high-low').max()<.001
    assert amb.query('AP=="mount"').eval('high-low').max()<.00004
    d=tab('entry_direct')
    assert len(d)==len(g) and d.samples.sum()==22220
    assert d.error.max()<1e-8 and d.moment.max()<1e-5
    assert d.equilibrium.max()<1e-7 and d.gap.max()<1e-11 and d.energy.max()<1e-8
    for p in 'SH':
        q=d[[p+'pull',p+'local',p+'slack']]
        assert (q.sum(axis=1)==d.samples).all()and q.sum().min()>100
    assert d.max_abs_deg.max()>800
    assert len(tab('entry_operators'))==38
    e=u.query('posterior in ["ordinary","tie"] and kind=="heavy" and mode=="equal"')
    z=e.query('AP=="mount" and pattern=="opt"')
    assert z.query('low<.4').lock.max()==-1 and z.query('high>.8').every.min()==1
    assert (z.some==1).all()
    for label,t in [('all',.47564),('focal',.44763)]:
        h=z.query('posterior=="ordinary" and case==@label and every==0')
        assert len(h)==1 and abs(h.low.iloc[0]-t)<2e-5 and abs(h.high.iloc[0]-t)<2e-5
    for p in ('plus','uniform'):
        h=e.query('AP=="mount" and pattern==@p and case=="all" and low<=.35 and high>=.35')
        assert len(h)==2 and h.every.max()==-1
    four=u.query('pattern=="four" and mode=="equal"')
    assert (four.lock==-1).all()and (four.some==1).all()
    d4=d.query('pattern=="four" and mode=="equal" and posterior=="ordinary"').set_index('p')
    assert d4.loc[.9,'delta0']<0<d4.loc[.85,'delta0']and .255<d4.loc[.85,'delta0']<.257
    assert d4.loc[.85,'delta_lock']<0<d4.loc[.9,'high']
    assert abs(d4.loc[.9,'high']-.008663)<1e-5
    print('PASS  |  moving entry, independent stationary signs, transition coverage, slack branches and failed E2')
    v=tab('windows');out=tab('outside_windows');a=tab('window_direct')
    assert len(v)==36 and len(out)==105 and len(a)==3201
    for tag,s in v.groupby('test'):
        assert set(zip(s.case,s.level))=={(c,n)for c in ('all','focal')for n in range(3)}
        assert s.groupby(['a','b','strict_upper']).ngroups==1
        r=s.iloc[0];w=F(str(r.strict_upper))
        top=tag.endswith('_top')
        low=F(9,10)-w if top else F(str(r.bound))
        assert r.a>=r.bound and r.b<=.9 and 0<r.strict_upper-r.width<=.0010000001
        assert abs(r.b-r.a-r.width)<1.e-10 and r.margin>=1.e-5
        if top:assert r.b==.90
        m=out[out.test==tag].sort_values('step')
        for pt in m.itertuples():
            assert F(pt.exact_left)<=low<=F(pt.exact_right)
            assert abs(float(F(pt.exact_left)+w)-max(pt.S1,pt.D1))<1.e-12
            assert abs(float(F(pt.exact_right))-min(pt.S1,pt.D1))<1.e-12
            assert pt.upper<0
            low=F(pt.exact_right)
        assert low>=F(9,10)-w
    for label,l,h in [('uniform_0.8',.0315,.0325),('plus_0.8',.024,.025),
            ('plus_0.35',.045,.046),('uniform_0.35',.0645,.0655),
            ('uniform_top',.0109,.011),('plus_top',.00008,.00015)]:
        s=v[v.test==label]
        assert len(s)==6 and (s.width==l).all()and (s.strict_upper==h).all()
    pos=a[a.expected=='inside'];neg=a[a.expected=='outside']
    assert len(pos)==3096 and pos.delta.min()>5.e-4 and pos.G.min()>1
    assert pos.max_deg.max()<.264 and pos.link_strain.max()<.0114
    assert len(neg)==105 and neg.delta.max()<-3.e-4
    assert len(tab('window_operators'))==108
    assert (v.leaves>=v.cells).all()and v.depth.max()<24
    assert a.equilibrium.max()<1e-7 and a.balance.max()<1e-8 and a.gap.max()<1e-11
    print('PASS  |  width lower certificates and gap-free upper witness covers, direct inside and outside tests')
    b=tab('budget_windows')
    assert len(b)==24 and len(tab('map_faces'))==4*551
    for pattern,policy,h in [('uniform','match',.8315),('uniform','range',.83),('plus','match',.824),('plus','range',.823)]:
        c=b.query('pattern==@pattern and policy==@policy')
        assert len(c)==6 and (c.hi==h).all() and (c.lo==.8).all()
        assert (c.cells<=c.leaves).all() and c.depth.max()<32
    v=tab('budget_direct')
    assert len(v)==648 and v.identity.count()==216 and v.identity.max()<1e-10
    assert v.balance.max()<1e-8 and v.equilibrium.max()<1e-7
    w=v.query('case=="all" and level==1')
    g=w[(w.S1==.8)&(w.D1==.824)&(w.k=='0')].set_index('policy').delta
    assert g['match']>g['fixed']>0>g['less']
    g=w[(w.S1==.754)&(w.D1==.71)&(w.k=='locked')].set_index('policy').delta
    assert g['match']<0<g['fixed']
    assert v.query('test=="inside" and (policy in ["match","fixed"] or (S1<=.823 and D1<=.823))').delta.min()>1e-5
    field=tab('placement_field')
    assert len(field)==12321
    assert (field.plus<field.uniform).all()
    for key,a in pos[pos.level==1].groupby('test'):
        z=a[(a.k=='0')|(a.k=='locked')].groupby(['S1','D1']).delta.min().reset_index()
        y=field.merge(z,on=['S1','D1'])
        if len(y):assert np.allclose(y[key.split('_')[0]],y.delta,rtol=1e-6,atol=1e-7)
    print('PASS  |  rematched budgets, inner variable-volume windows and saved face coefficients')
if __name__=='__main__':check(Path(sys.argv[1])if len(sys.argv)>1 else ROOT)
