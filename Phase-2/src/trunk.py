"""Joint-to-trunk transport check using two independent experimental protocols.
Table 5 coefficient convention for Molnar et al. 2015, see history/16_trunk.md."""
from sections import R,O,save,write
from itertools import product
import numpy as np,pandas as pd
def line(a,c,x):
 # a = apex, c = last pin, x positions of hinges with the first pin at 0.
 return np.where(x<a,x/a,(c-x)/(c-a))
def forward(eta,m,L,scenario='primary'):
 a,c=10.,18.
 n=np.arange(18)+.5
 s=np.arange(1.5,16.,2)
 if scenario=='center':a=9.
 if scenario=='pin1':a,c=9.,16.;n=n[1:-1]-1;s-=1
 if scenario=='span125':L*=1.25
 if scenario=='span075':L*=.75
 et=np.interp(n,s,eta)
 if scenario=='flat':et[:]=np.median(eta)
 v=line(a,c,n)
 # normalized axial abscissa. d[pin displacement]/d[applied force]
 C=1/(m*9.80665*L*et)
 if scenario!='mobile':C[n==s[-1]+1]=0
 arms=a*(c-a)/c**2*L*v
 delta_1N=np.sum(arms**2*C)
 apex=delta_1N/(a*(c-a)/c**2*L)
 end=(C*arms).sum()
 # Independent direct rigid segment reconstruction.
 knots=np.unique(np.r_[0,n,a,c])
 slopes=np.sum((knots[:-1,None]>=n)*(C*arms),axis=1)
 y=np.r_[0,np.cumsum(np.diff(knots)*L/c*slopes)]
 y-=knots/c*y[-1]
 x=y[knots==a].item()
 assert np.isclose(-x,delta_1N,rtol=1.e-12,atol=1.e-15)
 angle=end if scenario=='end_angle' else apex
 moment=L/2
 if scenario=='half_M':moment/=2.
 k=moment/angle
 return dict(apex_per_N_rad=apex,ends_per_N_rad=end,k_Nm_rad=k,pred_Nm_deg=k*np.pi/180.,m=m,L=L)
def predict():
 h=pd.read_csv(O/'H_slopes.csv')
 g=h.query("variant=='primary' and valid and animal!=2 and animal!=3")
 rows=[]
 for md,w in g.groupby('direction'):
  z=w.groupby('joint').eta.median()
  assert list(z.index)==list(range(1,9))
  for (a,m,L),scenario in product([(1,1.6,.132),(2,2.2,.149)],['primary','mobile','flat','center','pin1','half_M','end_angle','span075','span125']):
   rows.append(dict(direction=md,assignment=a,scenario=scenario,**forward(z.values,m,L,scenario)))
 df=pd.DataFrame(rows)
 save(df,'M_predict')
 print(df.query("scenario=='primary'")[['direction','m','pred_Nm_deg']].to_string(index=False))
 return df
def score(d):
 from scipy.stats import linregress
 lines=pd.read_csv(R/'data/RSOS_fig6_lines.csv')
 pts=pd.read_csv(R/'data/RSOS_fig6_points.csv')
 tab=pd.read_csv(R/'data/RSOS_table5.csv')
 groups=['specimen','direction','stage']
 z=[]
 for key,g in pts.groupby(groups):
  for subset,mask in [('all',g.moment_Nm>=0.),('high',g.moment_Nm>.30),('low',g.moment_Nm<=.30)]:
   v=g[mask]
   if len(v)<3:continue
   f=linregress(v.deflection_deg,v.moment_Nm)
   z.append(dict(zip(groups,key),subset=subset,n=len(v),angle_min=v.angle_deg.min(),angle_max=v.angle_deg.max(),M_min=v.moment_Nm.min(),M_max=v.moment_Nm.max(),fitted_Nm_deg=f.slope,intercept_Nm=f.intercept,r2=f.rvalue**2))
 fits=pd.DataFrame(z).merge(lines,on=groups).merge(tab,on=['direction','stage'],how='left')
 fits['rel_fit_vs_line']=fits.fitted_Nm_deg/fits.plotted_Nm_deg-1.
 save(fits,'M_refit')
 b=d.merge(fits,how='inner',on='direction')
 assert (b.pred_Nm_deg>0.).all()
 b['under_factor']=b.plotted_Nm_deg/b.pred_Nm_deg
 b['fit_factor']=b.fitted_Nm_deg/b.pred_Nm_deg
 # Convert reported moment into a simple-supported straight-beam *apex* moment.
 # This is a method-consistent scale diagnostic at the first and last fitted point.
 b['beta_min_center']=b.M_min*2*(10/18)*(1-10/18)/(b.m*b.L)
 b['beta_max_center']=b.M_max*2*(10/18)*(1-10/18)/(b.m*b.L)
 save(b,'M_trunk')
 c=b.query("stage=='epaxial' and direction=='ventral' and subset=='high'")
 h=c.query("scenario=='primary'")
 assert len(h)==4
 s=h.groupby('specimen').agg(pred_min=('pred_Nm_deg','min'),pred_max=('pred_Nm_deg','max'),n=('n','min'),plot=('plotted_Nm_deg','mean'),fit=('fitted_Nm_deg','mean'),fit_min_Nm=('M_min','min'),fit_max_Nm=('M_max','max'),beta_min=('beta_min_center','min'),beta_max=('beta_max_center','max'),factor_min=('under_factor','min'),factor_max=('under_factor','max')).reset_index()
 save(s,'M_decision')
 print(s.round(5).to_string(index=False))
 q=tab.query("stage=='epaxial' and direction=='ventral'").quoted_Nm_deg.item()
 e=q/h.pred_Nm_deg.values
 changes=lines.query("direction=='ventral'").pivot(index='specimen',columns='stage',values='plotted_Nm_deg')
 y=dict(table_factor_min=e.min(),table_factor_max=e.max(),M_table_all=bool(((e<=2.)&(e>=.5)).all()),M_by_lines_all=bool(h.under_factor.between(.5,2).all()),any_sensitivity_2x=bool(c.under_factor.between(.5,2).any()),ventral_percent_change=(100*(changes.epaxial/changes.whole-1.)).to_list(),fit_line_max_relative=abs(h.rel_fit_vs_line).max())
 write('M_score',y)
 print(y)
if __name__=='__main__':
 import sys
 df=predict()
 if '--predict' not in sys.argv:score(df)
