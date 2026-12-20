"""Refit individual slopes from published force/deflection steps, Trial 1.
g is retained in the final dimensionless comparison, not in the 0.1 cut.
"""
from sections import *
from scipy.stats import linregress
D=R/'data'
def read():
 m=pd.read_csv(D/'JEB_Table4.csv').set_index('animal')
 q=pd.read_csv(D/'JEB_S5_steps.csv').join(m,on='animal')
 q['beta']=q.moment_Nm/(q.kg*q.TL_m)
 a=pd.read_csv(D/'JEB_S6_dimensions.csv')
 assert a.groupby('animal').size().eq(16).all()
 return q,a
def dimensions(a,i,j):
 a=a[a.animal==i].set_index('vertebra').drop(columns='animal')
 codes=['T'+str(k)for k in range(1,11)]+['L'+str(k)for k in range(1,6)]+['S1']
 u,v=codes[2*j-2:2*j]
 if i==7 and j==3:u,v='T4','T5'
 row=a.loc[[u,v]]
 return dict(segment=u+'-'+v,**row.mean().to_dict())
def slopes(q,a):
 out=[]
 scenarios=[('primary',.10,1),('ambiguous',.10,1),('inclusive',.10,1),('start',.10,0),('narrow',.075,1),('wide',.15,1),('omit4',.10,1),('omitfirst2',.1,2),('allpoints',.10,1)]
 for (i,mode,j),g in q.groupby(['animal','direction','joint']):
  f=g.iloc[0]
  args=dict(animal=i,direction=mode,joint=j,kg=f.kg,TL_m=f.TL_m,**dimensions(a,i,j))
  for v,b,n in scenarios:
   h=g[(g.increment>n)&(g.beta<b)].dropna(subset=['angle_deg','beta'])
   reason=''
   if i==8 and v!='inclusive':reason='source_excluded_range'
   elif i==2 and j==5 and v!='inclusive':reason='source_malformation'
   elif i==4 and v=='omit4':reason='schedule'
   elif i==1 and mode=='ventral' and v not in ['ambiguous','inclusive']:reason='missing_column'
   elif len(h)<3 or h.angle_deg.max()==h.angle_deg.min():reason='too_few'
   sl=stif=np.nan;pars={}
   if len(h)>=3 and h.angle_deg.max()>h.angle_deg.min():
    l=linregress(h.angle_deg,h.beta)
    sl=l.slope
    pars.update(slope=sl,intercept=l.intercept,p=l.pvalue,r2=l.rvalue**2,se=l.stderr)
    if not reason:
     if sl<=0:reason='nonpositive'
     elif (l.pvalue>.05 or l.rvalue**2<.75) and v!='allpoints':reason='fit'
    stif=sl*f.kg*f.TL_m*180/np.pi
   out.append(dict(**args,variant=v,n=len(h),reason=reason or 'used',valid=not bool(reason),k_Nm_rad=stif,eta=sl*180/(np.pi*9.80665),**pars))
 return pd.DataFrame(out)
def reference():
 from transfer import prep,new_chain,root
 p=list(map(prep,new_chain()))
 b=np.load(D/'source/mount_basis.npz')
 mass=b['body'][0,0,0]
 length=np.linalg.norm(np.diff(b['nodes'][:14],axis=0),axis=1).sum()
 weight_length=mass*length*9.80665
 cut=root(p)
 q=dict(mass_kg=mass,tl_m=length,weight_length_Nm=weight_length,threshold_Nm_rad=cut,eta_cut=cut/weight_length)
 for x,side in zip(p,['short','high']):
  val=x['r'][2]**2/x['S'][2,2]
  q[side+'_joint_isolated']=val
  q[side+'_joint_eta']=val/weight_length
  q[side+'_total_cut_eta']=(val+cut)/weight_length
 return q
def compare(d,ref):
 paired=[];out=[];meta=[]
 for (v,mode),g in d.groupby(['variant','direction']):
  valid=g[g.valid]
  y=valid[valid.joint==8].copy()
  scores=[]
  for m in y.itertuples():
   u=valid[(valid.animal==m.animal)&(valid.joint.between(5,7))]
   r=m.eta/u.eta.median() if len(u)>=2 else np.nan
   if np.isfinite(r):scores.append(np.log(r))
   paired.append(dict(variant=v,direction=mode,animal=m.animal,nref=len(u),j8=m.eta,j567=u.eta.median(),ratio=r,k_j8=m.k_Nm_rad))
   meta.append(dict(variant=v,direction=mode,animal=m.animal,k_j8=m.k_Nm_rad,eta=m.eta,mass_length=m.eta*ref['weight_length_Nm'],mass=m.k_Nm_rad*ref['mass_kg']/m.kg,length3=m.k_Nm_rad*(ref['tl_m']/m.TL_m)**3))
  ratio=np.exp(np.median(scores))if scores else np.nan
  out.append(dict(variant=v,direction=mode,n=len(y),nmatched=len(scores),nabove=(np.array(scores)>0).sum(),paired_ratio=ratio,eta_median=y.eta.median(),eta_min=y.eta.min(),eta_max=y.eta.max(),eta_cut=ref['eta_cut'],H1=bool(ratio>1)if len(scores)>=3 else None,H2=bool(y.eta.median()<ref['eta_cut'])if len(y)>=3 else None))
 a=pd.DataFrame(out);b=pd.DataFrame(paired);m=pd.DataFrame(meta)
 save(a,'H_summary');save(b,'H_pairs');save(m,'H_scales')
 print(a.query("direction=='ventral'")[['variant','n','nmatched','paired_ratio','eta_median','eta_max','H1','H2']].round(3).to_string(index=False))
 print(b.query("direction=='ventral' and variant=='primary'").round(4).to_string(index=False))
def main():
 q,a=read();d=slopes(q,a)
 save(d,'H_slopes')
 ref=reference();write('H_reference',ref);print(ref)
 compare(d,ref)
if __name__=='__main__':main()
