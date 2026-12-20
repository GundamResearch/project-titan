"""Exploratory test of a mobile or locked proximal gap extending the visible fit.
The sacral margin visible in the source is substituted with a vertical bar of
the fragment-proxy AP section. Width, effective stiffness and terminal
boundary conditions are unmeasured. The output is a family of counterfactuals.
"""
from force_landscape import *
from scipy.optimize import brentq
def assembly(v,i,x,bar,p):
 name='high'if i else 'low'
 df,z=data();r=df.query('case=="outline" and route==@name').sort_values('guide')
 bs=[replace(bar,x=x)]+[Bar(b.x,b.z,b.h,b.a,.04,b.slope) for b in r.itertuples()]
 W=np.tile(np.eye(4),(1,16))/16.
 c=[p]+[W@z[str(j)]@W.T for j in r.job]
 y=checks(bs,v)
 R,L,M,valid=build_matrix(bs,v,c,1)
 assert np.allclose(R.diagonal(),y.arm_m)
 U=bs[1].at(.9,-1)-bs[0].at(.9,1);u=U/np.linalg.norm(U)
 return R,L,M,u@p[-2:,-2:]@u,y
def stiffness(s,EA,k,mode,multiple):
 R,L,M,cp,_=s
 S=np.diag(L/EA)+M
 S[0,0]+=(1/multiple-1.)*cp
 K=R.T@np.linalg.solve(S,R)+k*np.eye(len(L))
 if mode=='fixed':return K[1:,1:]
 if mode=='open':return K[1:,1:]-np.outer(K[1:,0],K[0,1:])/K[0,0]
 if mode=='extended':return K
 raise KeyError(mode)
def primary():
 b=dict(np.load(DATA/'mount_basis.npz'));t=weights(b,slice(0,10));t9=weights(b,slice(1,10))
 m=pd.read_csv(DATA/'mount_route.csv').iloc[:11];r=m.iloc[0]
 v=m[['x','z']].to_numpy();p=Bar(r.x,r.z_arch_proxy,.9*(r.z_tip-r.z_arch_proxy),AP,WW,0.)
 bases=[p.short(),p];pairs=[evaluate_bar(a,1,1)for a in bases]
 shifted=[];pack=[];cc=[];qc=[z[1]for z in pairs]
 for dx in [-.040,-.020,0.,.020,.040]:
  blocks=[assembly(v,i,p.x+dx,bar,pairs[i][0]) for i,bar in enumerate(bases)]
  valid=True
  for i,(_,_,_,_,y)in enumerate(blocks):
   shifted.append(dict(shift_m=dx,route=i,**y.iloc[0].to_dict()))
   if not y.valid.all():valid=False
  if not valid:continue
  for rule,ea0 in [('area',540e3),('volume',540e3),('soft',120e3),('stiff',1800e3)]:
   ea=[ea0,ea0*blocks[0][1].sum()/blocks[1][1].sum() if rule=='volume'else ea0]
   for k in [0.,1.2e5,1.2e6,12e6]:
    for mode in ['extended','open','fixed']:
     w=t if mode=='extended' else t9
     def pair(mul):
      return [stiffness(z,e,k,mode,mul)for z,e in zip(blocks,ea)]
     for mul in [1.,2.,5.,10.,np.inf]:
      l,h=pair(mul)
      low,high,a=spectrum(l,h,0.)
      if mode=='open'and k==0. and rule=='area':
       for j,g in zip((low,high),outline()):
        assert np.linalg.norm(j@ g-np.eye(9))<1e-8
      for name,z in w.items():
       y=field(low,high,z)
       pack.append(dict(shift_m=dx,rule=rule,k_Nm_rad=k,condition=mode,sacral_multiplier=mul if np.isfinite(mul) else 0.,rigid=not np.isfinite(mul),load=name,**y,imposed=(z@h@z)/(z@l@z),n_higher=(a>1).sum()))
     if k==0. and mode=='extended':
      for name,z in w.items():
       l,h=pair(np.inf)
       cl=z@np.linalg.solve(l,z);ch=z@np.linalg.solve(h,z)
       l,h=pair(1.);fl=z@np.linalg.solve(l,z)-cl;fh=z@np.linalg.solve(h,z)-ch
       root=-(fl-fh)/(cl-ch)if cl!=ch else np.nan
       cc.append(dict(shift_m=dx,rule=rule,load=name,gain_one=(cl+fl)/(ch+fh),gain_rigid=cl/ch,multiplier_at_equality=root if root>0 else np.nan))
 for a,fn in [(pack,'bridge'),(shifted,'bridge_geometry'),(cc,'bridge_thresholds'),(qc,'bridge_audit')]:csvout(pd.DataFrame(a),RES/(fn+'.csv'))
 df=pd.DataFrame(pack)
 print(pd.DataFrame(shifted)[['shift_m','route','valid','dx_m','length_m','arm_m']].round(4).to_string(index=False))
 print(df.query('shift_m==0 and rule=="area" and k_Nm_rad==0 and load=="gravity"')[['condition','sacral_multiplier','rigid','force_gain','imposed','n_higher']].round(5).to_string(index=False))
 print(pd.DataFrame(cc).query('rule=="area" and load=="gravity"').round(5).to_string(index=False))
if __name__=='__main__':primary()