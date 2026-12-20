"""W. Force and direction audit with fixed port patches. No cross-species dimensional transplant."""
import numpy as np,pandas as pd
from increment import sample
from itertools import product
from sweep import GEOS,weights,raw
from sections import O,save,write
def reference():
 w,m=weights();load=[]
 for j in GEOS:
  for (d,c,M),where in zip(raw(j),['short','high']):
   for key,t in [('common',w[0]),('native0',w[1]),('native1',w[2]),('equal0',w[1]/m[0]),('equal1',w[2]/m[1])]:
    if key!='common'and where=='short':continue
    f=t/d['r'][3:]
    theta=np.rad2deg(np.arctan2(*d['u'][3:,::-1].T))
    assert np.allclose(t,f*d['r'][3:])and min(f)>0
    assert np.allclose(d['u'][3:,0],np.cos(np.radians(theta)))
    for i in range(8):
     load.append(dict(frame=j,height=where,pattern=key,interior=i+1,first_N=f[i],second_N=f[i+1],ratio=f[i+1]/f[i],angle1=theta[i],angle2=theta[i+1]))
 return pd.DataFrame(load)
def array(d):
 # In positive work coordinates outward vectors are (-cos,-sin) on left and (+cos,+sin) on right.
 # Reflection through z reverses the order of ports and changes the sign of the angles.
 blocks=[]
 for mag,slp,rev in product([False,True],repeat=3):
  p=d.copy()
  p['test']=[['AP','direction'],['force','both']][int(mag)][int(slp)]
  p['mirror']=rev
  t=np.column_stack([p.first_N,p.second_N])
  q=np.radians(np.column_stack([p.angle1,p.angle2]))
  if not mag:t=np.tile(np.sqrt(np.mean(t**2,axis=1))[:,None],(1,2))
  if not slp:q[:,:]=0.
  if rev:t=t[:,::-1];q=-q[:,::-1]
  # Normalize by total squared load. Ratios remain unchanged.
  t/=np.linalg.norm(t,axis=1)[:,None]
  a=np.stack((t*np.cos(q),t*np.sin(q)),axis=2).reshape(-1,4)
  p[['x1','z1','x2','z2']]=a
  blocks.append(p.drop(columns=['first_N','second_N','ratio','angle1','angle2']))
 return pd.concat(blocks,ignore_index=True)
def compute(row,x,y,g):
 v=g[['x1','z1','x2','z2']].to_numpy()
 def data(t):
  f=v@t[:4,:4]
  return np.sum(v*f,axis=1),np.einsum('ni,ij,nj->n',v[:,:2],t[:2,:2],v[:,:2]),np.einsum('ni,ij,nj->n',v[:,2:],t[2:4,2:4],v[:,2:])
 p,u,w=data(x);q,r,z=data(y)
 a,b=r-u,z-w
 c=np.einsum('ni,ij,nj->n',v[:,:2],(y-x)[:2,2:4],v[:,2:])
 assert np.all((a>0)&(b>0))and np.allclose(a+b+2*c,q-p)
 rho=-c/np.sqrt(a*b)
 first=(np.sqrt(a)-np.sqrt(b))**2/(a+b);second=2*(np.sqrt(a*b)+c)/(a+b)
 rel=q/p;diag=(r+z)/(u+w)
 q0,q1=p/(u+w),q/(r+z)
 loss=(q-p)/(a+b)
 assert np.max(abs(loss-first-second))<1.e-10
 h=g[['frame','height','pattern','interior','test','mirror']].copy()
 for k in ['group','id','m3']:h[k]=row[k]
 for k,x in dict(Q0=q0,Q1=q1,rho=rho,leak=loss,imbalance=first,rest=second,rel_abs=rel,rel_iso=diag,V1=(q0-q1>=.10),V2=((rel<1.5)&(diag>2.)),V3=(rho>.97),Q1_over1=(q1>1.)).items():h[k]=x
 return h
def summary(a,items):
 return a.groupby(items).agg(n=('V1','size'),n1=('V1','sum'),n2=('V2','sum'),n3=('V3','sum'),higher=('Q1_over1','sum'),median_rel=('rel_abs','median'),max_rel=('rel_abs','max'),median_iso=('rel_iso','median'),q0=('Q0','median'),q1=('Q1','median'),leak=('leak','median'),imbalance=('imbalance','median'),rest=('rest','median')).reset_index()
def run():
 f=reference();save(f,'W_patterns')
 g=array(f)
 cases=[x for x in sample() if x[0]['n']==76 and x[0]['phase']==0 and x[0]['low'] in [0.,.64]]
 assert len(cases)==21
 a=pd.concat([compute(*x,g)for x in cases],ignore_index=True)
 keys=['frame','height','test','mirror','id','interior']
 u=a.query("height=='high'").pivot(index=keys,columns='pattern',values='rel_abs')
 for i in ['0','1']:assert np.allclose(u['equal'+i],u['native'+i])
 # Store one row per distinct calculation. Matching the mass by uniform rescaling leaves the direction and force ratio unchanged.
 keep=a[(a['test'].isin(['force','both'])|a.pattern.eq('common')) & ~a.pattern.str.startswith('equal')].copy()
 save(keep,'W_cases')
 p=summary(a,['frame','height','pattern','test'])
 b=summary(a.query("pattern=='common' and test=='both'"),['frame','height','group','interior'])
 v=summary(a.query("pattern=='common'"),['frame','height','test','group','m3'])
 save(p,'W_summary');save(b,'W_by_pair');save(v,'W_by_specimen')
 m=p.query("frame==0 and pattern=='common'")
 print(m[['height','test','n','n1','n2','higher','median_rel','max_rel','q0','q1','leak','imbalance','rest']].round(4).to_string(index=False))
 assert (m.query("test=='AP'").n2==20*16).all()
 if 1:
  same=summary(a.query("pattern=='common' and test=='both' and frame==0"),['height','interior'])
  print(same.query("height=='high'")[['interior','n','n2','higher','median_rel','q1']].round(3).to_string(index=False))
if __name__=='__main__':run()
