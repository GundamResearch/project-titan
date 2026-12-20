"""Incremental work under the same small vertical acceleration at the pelvis.
Two architectures (9 gaps, extended 10 gaps), masses and common substrate.
These work values are strain energy for a quasi-static perturbation. They are
NOT the net positive work per stride or the weight of a complete animal.
"""
from bridge import *
def full_matrix(geom,EA,fac):
 R,L,F,z,_=geom;S=F+np.diag(L/EA)
 S[0,0]+=(1./fac-1.)*z
 T=np.linalg.solve(S,R)
 return R.T@T,T
def gravity_load(b,gap,fill,flag,method='native'):
 q,d=mix(b,flag,fill,method)
 return force_moment(b,d)[1][gap,1]*.01,q[0,0]
def ratio_roots(fmat,y0,y1,ref):
 d=y1-y0
 u=np.roots([d@fmat@d,2*y0@fmat@d,y0@fmat@y0-ref])
 return sorted(u.real[np.isreal(u)&(u.real>=0.)&(u.real<=1.)])
def solve_all():
 b=dict(np.load(DATA/'mount_basis.npz'));m=pd.read_csv(DATA/'mount_route.csv').iloc[:11]
 v=m[['x','z']].to_numpy();r=m.iloc[0]
 p=Bar(r.x,r.z_arch_proxy,.90*(r.z_tip-r.z_arch_proxy),AP,WW,0.)
 bs=[p.short(),p];ss=[evaluate_bar(q,1,1)[0]for q in bs]
 output=[];breaks=[];curves=[];profiles=[]
 for shift in [0.,-.02,.02]:
  geom=[assembly(v,i,p.x+shift,bar,ss[i]) for i,bar in enumerate(bs)]
  for condition in ['extended','outline','fixed']:
   if condition=='outline' and shift!=0:continue
   gap=slice(0,10) if condition=='extended' else slice(1,10)
   for rule,ea in [('area',540000.),('volume',540000.),('soft',120000.),('stiff',1.8e6)]:
    e=[ea,ea]
    work=geom if condition!='outline'else [(R,L,M,0.,None)for R,L,M,e0 in inputs()]
    if rule=='volume':e[1]*=work[0][1].sum()/work[1][1].sum()
    for mult in ([1.,2.,5.,np.inf] if condition!='outline'else [1.]):
     mats=[full_matrix(q,ee,mult)for q,ee in zip(work,e)]
     if condition=='fixed':mats=[(m1[1:,1:],m2[:,1:])for m1,m2 in mats]
     for k in [0.,1.2e5,1.2e6,12e6]:
      tag=dict(span=condition,dx=shift,rule=rule,multiplier=mult if np.isfinite(mult)else 0.,rigid=bool(not np.isfinite(mult)),k=k)
      l,h=[np.linalg.inv(M+k*np.eye(len(M)))for M,t in mats]
      low,kg0=gravity_load(b,gap,0.,0.)
      thin,kg1=gravity_load(b,gap,0.,1.)
      thick,kg2=gravity_load(b,gap,1.,1.)
      U0=low@l@low
      roots=ratio_roots(h,thin,thick,U0)
      breaks.append(tag|dict(n_crossings=len(roots),first=roots[0]if len(roots)else np.nan,gain_common=U0/(low@h@low),soft_kg=kg1,deep_kg=kg2,
         kg_at_first=kg1+roots[0]*(kg2-kg1)if len(roots)else np.nan))
      # Same common small vertical acceleration. Each moment vector uses
      # its own anterior mass and moment arms, without unit normalization.
      qs=l@low;t0=mats[0][1]@qs
      for name,fill in [('thin',0.),('ligament',.1),('mixed',.55),('deep',1.)]:
       for method in ['native','fixed','ballast']:
        high,kg=gravity_load(b,gap,fill,1.,method)
        load0,kg0=gravity_load(b,gap,0.,0.,method)
        assert np.allclose(low,load0)
        qh=h@high;t1=mats[1][1]@qh
        Us=high@qh
        y=np.linalg.norm(high)/np.linalg.norm(low)
        ratio=Us/U0
        entry=tag|dict(mass=name,fill=fill,method=method,kg_low=kg0,kg_high=kg,
             moments_ratio=y,eff_stiffness_ratio=y*y/ratio,work_ratio=ratio,low_J=.5*U0,high_J=.5*Us,
             peak_angle_ratio=abs(qh).max()/abs(qs).max(),max_deg_low=np.degrees(abs(qs).max()),max_deg_high=np.degrees(abs(qh).max()),
             min_link_increment_N=min(t0.min(),t1.min()),max_strain_increment=max(t0.max()/e[0],t1.max()/e[1]))
        output.append(entry)
        if method=='native' and shift==0. and rule in ('area','volume') and mult==1.:
         for i,(x,y)in enumerate(zip(qs,qh)):
          profiles.append(tag|dict(mass=name,gap=i if condition=='extended'else i+1,low_deg=np.degrees(x),high_deg=np.degrees(y)))
      if shift==0. and k==0. and rule in ['area','volume']:
       for a in np.linspace(0.,1.,101):
        hi=(1.-a)*thin+a*thick
        curves.append(tag|dict(fill=a,kg=kg1+a*(kg2-kg1),work_ratio=hi@h@hi/U0))
        v0,_=gravity_load(b,gap,a,1.)
        assert np.max(abs(v0-hi))<1.e-8
 for a,n in [(profiles,'incremental_profiles'),(output,'incremental_work'),(breaks,'incremental_roots'),(curves,'incremental_curves')]:csvout(pd.DataFrame(a),RES/(n+'.csv'))
 d=pd.DataFrame(output)
 t=d.query('method=="native" and rule=="area" and dx==0 and k==0')
 print(t.pivot(index=['span','multiplier'],columns='mass',values='work_ratio').round(5).to_string())
 print(pd.DataFrame(breaks).query('rule=="area" and dx==0 and k==0').round(5).to_string(index=False))
 print(d.query('method=="native" and dx==0 and k==0 and multiplier==1 and mass=="ligament"')[['span','rule','work_ratio','min_link_increment_N','max_strain_increment']].round(5).to_string(index=False))
if __name__=='__main__':solve_all()
