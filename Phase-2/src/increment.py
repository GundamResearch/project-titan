"""V outcomes and the mechanism of the changed normalization.
C matrices refer to outward pulls. Entries have been multiplied by E times full height.
"""
from sections import O,save,write
import numpy as np,pandas as pd
from numpy.polynomial import Polynomial as P
from itertools import product
def toC(g,out=False):
 v=np.array([[g['c'+str(min(i,j))+str(max(i,j))]for j in range(8)]for i in range(8)])
 if not out:
  d=np.repeat([-1.,1.,-1.,1.],2);v*=np.outer(d,d)
 assert np.linalg.eigvalsh(v)[0]>0
 return v
def sample():
 for stage in ['O','P','V']:
  for suffix,phase in [('',0.),('_shift',.3),('_fine',0.)]:
   if stage=='V'and suffix or stage=='P'and suffix=='_fine':continue
   a=pd.read_csv(O/(stage+'_matrices'+suffix+'.csv'))
   if stage=='V':a['m3']=1082;a['id']=1082
   else:a['phase']=phase;a['low']=0.;a['high']=0.
   for meta,b in a.groupby(['n','m3','id','phase','low','high']):
    n,m,i,s,l,h=meta;b=b.set_index('bc')
    x,y=[toC(b.loc[k],stage=='V')for k in ['window','ventral']]
    assert np.linalg.eigvalsh(y-x).min()>-1.e-7*np.linalg.norm(y)
    yield dict(group=stage,n=n,m3=m,id=i,phase=s,low=l,high=h),x,y
def project(band,angles):
 i,j=dict(upper=(0,1),stagger=(0,3),reverse=(2,1),lower=(2,3))[band]
 u=np.radians(angles)
 A=np.zeros((8,2))
 for n,k in enumerate([i,j]):A[2*k:2*k+2,n]=[np.cos(u[n]),np.sin(u[n])]
 return A
def poly(C):
 return P([C[0,0],0.,C[1,1]]),P([C[0,0],2*C[0,1],C[1,1]])
def intervals(x,y):
 # Simultaneous V1 V2 under a tension ratio b/a > 0. Three signs, including a quartic.
 d0,w0=poly(x);d1,w1=poly(y)
 polys=[w0*d1-w1*d0-.10*d0*d1,1.5*w0-w1,d1-2.*d0]
 roots=[z.real for p in polys for z in p.roots() if z.real>0 and abs(z.imag)<1.e-8]
 roots=np.unique([0.,*roots,np.inf]);valid=[]
 for a,b in zip(roots,roots[1:]):
  u=(a+b)/2 if np.isfinite(b)else max(a*2.,1.)
  if all(k(u)>0. for k in polys):valid.append((a,b))
 return dict(n_interval=len(valid),low1=valid[0][0]if valid else np.nan,high1=valid[0][1]if valid else np.nan,low2=valid[1][0]if len(valid)>1 else np.nan,high2=valid[1][1]if len(valid)>1 else np.nan)
def stats(x,y):
 d=y-x
 D0=np.trace(x);D1=np.trace(y);W0=x.sum();W1=y.sum()
 assert min(D0,D1,W0,W1,*d.diagonal())>0.
 a,b=d.diagonal();r=np.sqrt(a*b)
 rho=-d[0,1]/r
 lower=(np.sqrt(a)-np.sqrt(b))**2
 extra=W1-W0
 assert np.isclose(extra,lower+2*r*(1.-rho))
 assert np.isclose(1+2*d[0,1]/(a+b),extra/(D1-D0))
 return dict(Q0=W0/D0,Q1=W1/D1,reduction=W0/D0-W1/D1,rel_abs=W1/W0,rel_iso=D1/D0,D0=D0,D1=D1,W0=W0,W1=W1,
   addL=a,addR=b,addLR=d[0,1],rho=rho,leak=extra/(D1-D0),imbalance=lower/(D1-D0),rest=2*r*(1.-rho)/(D1-D0),min_relative=(W0+lower)/W0,
   underestimate=1-(W0+lower)/W1,needed_ratio=np.sqrt(a/b),best_ratio=-d[0,1]/b,V1=W0/D0-W1/D1>=.10,V2=(W1/W0<1.5 and D1/D0>2.),V3=rho>.97,**intervals(x,y))
def main():
 a=[];cases=[]
 for desc,X,Y in sample():
  for band in ['upper','reverse','stagger','lower']:
   for deg in [(0,0),(10,10),(10,-10),(-10,10)]:
    A=project(band,deg)
    x=A.T@X@A;y=A.T@Y@A
    p=stats(x,y)
    a.append(dict(**desc,band=band,L=deg[0],R=deg[1],**p))
    if desc['n']==76 and desc['phase']==0 and band=='upper'and deg==(0,0):
     for t in [.5,.8,.9,.95,1.,1.05,1.1,1.25,2.]:
      d=np.diag([1.,t]);b=stats(d@x@d,d@y@d)
      cases.append(dict(**desc,force_ratio=t,**{k:b[k]for k in ['Q0','Q1','rel_abs','rel_iso','V1','V2','V3']}))
 a=pd.DataFrame(a);b=pd.DataFrame(cases)
 save(a,'V_increment');save(b,'V_balance')
 p=a.query("L==0 and R==0 and band=='upper'")
 v=p.query("group=='V'")
 q=p.query("n==76 and phase==0 and (group!='V' or low==.64)")
 print(v[['n','phase','low','Q0','Q1','reduction','rel_abs','rel_iso','rho','underestimate','low1','high1','V1','V2','V3']].round(5).to_string(index=False))
 print(q.groupby('group')[['reduction','rel_abs','rel_iso','rho','leak','underestimate']].agg(['min','median','max']).round(4).to_string())
 assert len(q)==21
 r=q[q.group=='V'].iloc[0].to_dict()
 for stage in ['O','P']:
  o=pd.read_csv(O/(stage+'_whole.csv')).query("n==76 and bc=='ventral'").sort_values('id')
  t=q[q.group==stage].sort_values('id')
  assert np.allclose(t.Q1,o.paired)and np.allclose(t.rel_abs,o.relative_both)
 r={k:i for k,i in r.items()if not pd.isna(i)and (isinstance(i,str)or np.isfinite(i))}
 r['all_variants']={k:int(v[k].sum())for k in ['V1','V2','V3']}
 r['n_variants']=len(v)
 write('V_score',r)
if __name__=='__main__':main()
