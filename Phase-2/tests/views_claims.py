"""Independent tests for paired source readings, width limits, exchange and entry polynomials."""
from fractions import Fraction as F
from pathlib import Path
import json,sys
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
def close(a,b,rtol=2e-7):np.testing.assert_allclose(a,b,rtol=rtol,atol=2e-10)
def point(q):
    f=list(map(F,q.split(',')))
    assert len(f)==9 and f[0]==F(9,10) and all(F(1,10)<=a<=F(9,10)for a in f)
def interval(a,b):
    # Independent intersection over all affine inequalities.
    if np.any((a==0)&(b>0)):return None
    l=[F(0)]+[F(-int(q),int(p))for p,q in zip(a,b)if p<0]
    r=[F(-int(q),int(p))for p,q in zip(a,b)if p>0]
    if r and (min(r)<max(l)or min(r)<=0):return None
    return max(l),min(r)if r else None
def ktest(item,reported):
    # Check all four width controls independently. Evaluate the polynomial
    # and the unfactored moment expression at internal rational arguments.
    L,H=F(117,4),F(195,4)
    for name,q in zip(['max','min'],item['envelopes']):
        coeff=[list(map(F,row))for row in q['coefficients']]
        assert len(coeff)==4 and all(len(r)==3 and r[0]<0 for r in coeff)
        k0=reported[name+'_first'];kn=reported[name+'_last']
        for (a,b,c),r in zip(coeff,q['roots']):
            p=lambda k:a+k*(b+k*c)
            for z in r:
                x,y=map(F,z)
                assert y>=x>=0 and y-x<F(1,10**14)and p(x)*p(y)<=0
            if np.isfinite(k0):
                k=F(str(k0));assert p(k)<=0
                if c<0 and 0<-b/(2*c)<k:assert p(-b/(2*c))<0
            if np.isfinite(kn):
                k=F(str(kn));assert c>0 and p(k)>=0 and b+2*c*k>0
        for t in [F(0),F(17,43),F(1)]:
            w=(1-t)*L+t*H
            k=F(13277091,22)
            vals=[p+k*(z+k*j)for p,z,j in coeff]
            v=sum(r*u for r,u in zip(vals,[(1-t)**3,3*t*(1-t)**2,3*t*t*(1-t),t**3]))
            X=F(q['A']);mul=w
            for s,abc in zip([1,-1],q['operands']):
                r,a,b,c=map(F,abc)
                factor=w+k*(w*r+a)
                X+=s*(c-k*b*b/factor)/w
                mul*=factor
            assert mul*X==v
def check(root=ROOT):
    d=Path(root)/'views'
    tab=lambda name:pd.read_csv(d/(name+'.csv'))
    obj=lambda name:json.loads((d/(name+'.json')).read_bytes())
    y=obj('plate_score');assert y['O1']and not y['O2']
    close(y['normal'],47.239819);close(y['angled'],53.184565)
    assert len(tab('calibrations'))==12 and len(tab('projected'))==195
    c=tab('piece_checks');w=tab('piece_work');pr=tab('piece_response')
    assert len(c)==len(w)==len(pr)==98 and c.jac_min.min()>0 and c.residual.max()<1.e-6
    assert w.Q_balanced.max()<.05 and min(w.shift_factor.min(),w.imbalance_factor.min())>5.
    for r in pr.itertuples():
        mat=np.array([[getattr(r,'c%02d%02d'%(min(i,j),max(i,j)))for i in range(12)]for j in range(12)])
        assert np.linalg.eigvalsh(mat)[0]>0
        for k,i,j,f in [('balanced',0,3,1.),('shift_right',0,9,1.),('shift_left',6,3,1.),('imbalance_right',0,3,2.),('imbalance_left',0,3,.5)]:
            a=mat[i,i]+mat[j,j]*f*f
            close((a-2*f*mat[i,j])/a,w.loc[r.Index,'Q_'+k])
    t=tab('piece_total').query('height=="high" and test=="both"')
    assert len(t)==12 and t.Wratio.min()>1.14 and t.Wratio.max()<1.39
    u=tab('piece_pulls');close(u.volume_vs_volume,1.)
    z=tab('breadth_spectral');assert len(z)==192 and z.min_vs_strain.min()>1.-1e-7 and z.max_vs_stress.max()<1+1e-7
    assert z.relative.max()<1.e-8 and (z.dof==z.dof_other).all()
    h=tab('breadth_direct');assert len(h)==256 and h.relative.max()<1.e-8
    curves=obj('breadth_lines');assert len(curves)==24
    with np.load(d/'breadth_controls.npz',allow_pickle=False)as data:
        assert len(data.files)==48
        for q in curves:
            for sense,tag in [('exclude','over'),('permit','under')]:
                ans=q['bounds'][sense]
                a,b=data['_'.join(map(str,q['job']+[tag]))]
                test=interval(a,b)
                if ans['empty']:assert test is None
                else:assert str(test[0])==ans['low']and str(test[1])==str(ans['high'])
    v=tab('breadth_limits')
    assert v.query('position==1 and load=="common"').exclude_high.min()>96
    assert v.query('position==2 and load=="common"').permit_empty.sum()==6
    u=tab('universal').query('design==0 and mode=="all"')
    assert len(u)==18 and u.A_lower_units.min()>0 and u.B_lower_units.min()>0
    g=tab('breadth_sharing').query('mode=="D2off"')
    assert len(g)==18 and g.exclude_high.min()>118 and g.exclude_low.max()==0
    t=tab('exchange_match');v=tab('exchange')
    assert len(t)==288 and len(v)==864 and not (v.sign==0).any()and (v.delta_hi>=v.delta_lo).all()
    assert ((v.delta_lo>0)==(v.sign>0)).all()and ((v.delta_hi<0)==(v.sign<0)).all()
    assert v.valid.all()and (v.min_space>0).all()
    close(v.query('adjust=="volume"')[['A_ratio','B_ratio']],1.)
    yes=t.query('paired==1');no=t.query('paired==0')
    assert (yes.sign_base==-1).all()and ((yes.sign_volume==1)==(yes.partner=='wide')).all()
    assert (yes.sign_raw>0).sum()==46 and ((yes.partner=='wide')&(yes.sign_volume==1)).sum()==36
    assert (no[['sign_base','sign_volume','sign_raw']].to_numpy()==-1).all()
    e=tab('exchange_check')
    assert len(e)==864 and e.err_ratio.max()<1.e-8
    assert np.all(e.delta<=v.delta_hi+1.e-7)
    r=tab('exchange_refined')
    assert len(r)==2 and (r.ratio_grid<1).all()and (r.continuous_point>1).all()and r.relative.max()<1e-8
    for a in r.witness:point(a)
    x=tab('exchange_mesh')
    assert len(x)==48 and x.groupby(['case','partner','order']).sign.nunique().max()==1
    d0=tab('entry_width')
    q=d0[~d0.true3d].set_index(['case','AP','load','posterior'])
    p=obj('entry_width_proof')
    assert len(p)==len(q)==84
    for a in p:ktest(a,q.loc[tuple(a['config'])])
    k=d0.query('posterior=="bounds" and load=="common" and true3d==False')
    assert len(k)==6 and k.max_first.min()>157000. and k.min_last.max()<442000. and k.min_last.notna().all()
    v=d0.query('posterior=="opposite" and load=="heavy" and case=="all" and AP=="normal" and true3d and width_min==39')
    assert len(v)==1 and v.max_constant_negative.item()==1
    t=tab('bridge_direct')
    assert len(t)==4708 and t.relative.max()<1.e-8
    assert t.equilibrium.max()<1e-7 and t.work_balance.max()<1.e-8
    assert ((t.delta*t.bound_sign)>=0.).all()
    s=t[~t.coupled]
    assert (s.G<1.).all()and s[['reaction_short','reaction_tall']].abs().max().max()<1e-9
    assert t.max_angle_deg.max()<.83
    for a in tab('bridge_paths').positions:point(a)
    print('PASS  |  orthogonal profiles, width limits, volume-matched exchange, direct witnesses and restrained entry')
if __name__=='__main__':check(Path(sys.argv[1])if len(sys.argv)>1 else ROOT)
