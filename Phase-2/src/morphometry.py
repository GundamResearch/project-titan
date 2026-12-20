"""Small, grouped out-of-sample comparisons with observed *whole joint* tangents."""
from survey import get,save,write
import numpy as np,pandas as pd
from scipy.stats import spearmanr
def logfeat(d):
 a=d.spine_height_mm*.001;w=d.centrum_width_mm*.001;c=d.centrum_mm*.001
 length=d.TL_m
 return dict(constant=pd.Series(1.,index=d.index),body=d.kg*length,mass=d.kg,lever=a*a/c,area_lever=w*w*a*a/c,no_spine=w**4/c,local=w*w*c,body_lever=d.kg*a*a/c)
def predict(d):
 # One common robust log intercept. No refitting the exponents.
 out=[]
 for (v,mode),g in d[d.valid].groupby(['variant','direction']):
  if v not in ['primary','wide','start','allpoints']:continue
  for i,t in g.iterrows():
   for method in ['animal','both','J8','within']:
    pool=g[g.animal!=t.animal]if method in ['animal','both']else (g[g.animal==t.animal] if method=='within' else g)
    if method!='animal':
     if t.joint!=8:continue
     pool=pool[pool.joint!=8]
    if len(pool)<2:continue
    x=logfeat(pd.concat([pool,g.loc[[i]]]))
    values=dict(x)
    for k,z in values.items():
     shared=pool[['animal','k_Nm_rad']].copy()
     shared['offset']=np.log(shared.k_Nm_rad/z.loc[pool.index])
     constant=shared.groupby('animal').offset.median().median()
     pred=np.exp(constant)*z.loc[i]
     out.append(dict(variant=v,direction=mode,holdout=method,animal=t.animal,joint=t.joint,n_train=len(pool),n_animals=pool.animal.nunique(),model=k,observed=t.k_Nm_rad,pred=pred,error=np.log(pred/t.k_Nm_rad),abslog=abs(np.log(pred/t.k_Nm_rad))))
    if method=='animal':
     q=pool[pool.joint==t.joint]
     if q.animal.nunique()<2:continue
     pred=(q.k_Nm_rad/q.kg/q.TL_m).median()*t.kg*t.TL_m
     error=np.log(pred/t.k_Nm_rad)
     out.append(dict(variant=v,direction=mode,holdout=method,animal=t.animal,joint=t.joint,n_train=len(q),n_animals=q.animal.nunique(),model='regional',observed=t.k_Nm_rad,pred=pred,error=error,abslog=abs(error)))
 a=pd.DataFrame(out)
 save(a,'H_predictions')
 cols=['variant','direction','holdout','model']
 s=a.groupby(cols+['animal']).agg(n=('joint','size'),md_abs_log=('abslog','median'),md_signed=('error','median')).reset_index()
 u=s.groupby(cols).agg(targets=('n','sum'),animals=('animal','size'),md_abs_log=('md_abs_log','median'),max_animal_med=('md_abs_log','max'),md_signed=('md_signed','median')).reset_index()
 u['factor']=np.exp(u.md_abs_log)
 save(u,'H_model_error')
 print(u.query("variant=='primary' and direction=='ventral'").pivot(index='model',columns='holdout',values='factor').round(3).to_string())
if __name__=='__main__':predict(get('H_slopes'))
