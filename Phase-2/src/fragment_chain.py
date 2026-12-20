"""Terminal input substitution. Same nominal S1-to-block horizontal port in every run."""
from identified import *
def main():
 ps=list(map(prep,new_chain()))
 d=pd.concat([pd.read_csv(O/f'{key}.csv').assign(solver=l) for key,l in [('K_fragment','Q1'),('K_quadratic','Q2')]],ignore_index=True)
 d=d[d.bond.isin([0.,1.])]
 key=['solver','level','root','width_mm','seam','scale','band','side','bond']
 kk=np.r_[0.,10**np.linspace(3,10,141),INF]
 rows=[];curves=[]
 for ix,u in d.groupby(key):
  if len(u)!=2:continue
  s=dict(zip(key,ix));x=u.set_index('vertical')
  for condition in ['fixed','floating','release_z','only_vertical','rotfree']:
   for factor in ([1.,.1,10.]if condition=='fixed'else[1.]):
    # Linear modulus factor on fragment only, with E held the same across height states.
    input_pair=x.loc[[.4,1.],condition].to_numpy()/factor
    a,b=[coeff(p,limit='two',attached=h)for p,h in zip(ps,input_pair)]
    roots=crossing(a,b)
    gg=np.array([wval(a,k)/wval(b,k)for k in kk])
    assert np.isclose(gg[-1],assess(ps,INF,pair=input_pair)['gain'],atol=1.e-12)
    rows.append(dict(**s,condition=condition,E_factor=factor,compliance_short=input_pair[0],compliance_high=input_pair[1],k_cross=roots[0]if roots else np.nan,g_locked=gg[-1],g_free=gg[0],g_200k=wval(a,2e5)/wval(b,2e5)))
    curves.append(gg)
 a=pd.DataFrame(rows)
 cols=list(a.columns[:a.columns.get_loc('compliance_short')]);cols.remove('bond')
 b=a[a.bond==0].copy()
 joined=a[a.bond==1].merge(b,on=cols,suffixes=('','_slit'),validate='one_to_one')
 joined['delta_k']=joined.k_cross-joined.k_cross_slit
 joined['delta_gain_locked']=joined.g_locked-joined.g_locked_slit
 f=np.vstack(curves)
 lookup=a.reset_index()[cols+['bond','index']].pivot(index=cols,columns='bond',values='index').reset_index()
 diff=f[lookup[1.]]-f[lookup[0.]]
 lookup['max_abs_delta']=abs(diff).max(axis=1)
 lookup['peak_k']=kk[abs(diff).argmax(axis=1)]
 joined=joined.merge(lookup[cols+['max_abs_delta','peak_k']],on=cols,validate='one_to_one')
 save(a,'K_input');save(joined,'K_transmission')
 print(joined.query("solver=='Q2' and level==2 and band=='middle' and condition=='fixed' and E_factor==1")[['side','g_locked','g_locked_slit','k_cross','delta_k','max_abs_delta']].round(7).to_string(index=False))
if __name__=='__main__':main()
