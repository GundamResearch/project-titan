"""Interactive-time, offline replication of selected solves and crossover roots.
Use only project tables, no original CT/STL archives, no accelerators and no network.
"""
import sys,os,json,numpy as np,pandas as pd
from pathlib import Path
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'src'))
from prism import mounting,evaluate_bar
from transfer import prep,new_chain,assess,INF,EA,root
from terminal import assemble
from pathways import M0
from scipy.linalg import block_diag
from scipy.optimize import brentq
from trunk import forward
from cadaver import read,slopes
O=R/'results'
def tab(k):return pd.read_csv(O/(k+'.csv'))
def data(k):return json.loads((O/(k+'.json')).read_bytes())
def close(a,b,rtol=2.e-8,atol=1.e-13):np.testing.assert_allclose(a,b,rtol=rtol,atol=atol)
def independent(raw,k,entry):
 d,c,w=raw
 r=d['r']
 S=np.diag(d['L']/EA);S[0,0]=0.
 # Assemble contributions without forming a global dense block.
 for i,a in enumerate(c):
  h=d['A'][:,4*i:4*i+4]
  S+=h@a@h.T
 C=S/np.outer(r,r)
 K=np.linalg.inv(C)
 u=M0().copy();u[2]*=entry
 keep=np.arange(12)>=(3 if np.isinf(k)else 2)
 if not np.isinf(k):K[2,2]+=k
 theta=np.zeros(12);theta[keep]=np.linalg.solve(K[keep,:][:,keep],u[keep])
 ten=np.linalg.solve(S,r*theta)
 assert np.min(ten[1:])>-1.e-6
 return u@theta
def main():
 assert __debug__
 bars,_,_=mounting()
 with np.load(O/'post_response.npz')as expected:
  for i in (0,1,4):
   c,q=evaluate_bar(bars[i],1,1)
   close(c,expected['1_high_'+str(i)],1.e-7,1.e-16)
   assert q['force_error_N']<1.e-6
 chain=new_chain()
 def f(k,drive):
  a,b=[independent(d,k,drive)for d in chain]
  return a/b
 close([f(0.,0.),f(INF,0.)],[.81485601094,1.49514325])
 k=brentq(lambda v:f(v,0)-1.,1.,1.e8)
 close(k,data('F_score')['fused'])
 roots=[brentq(lambda v:f(0.,v)-1.,a,b)for a,b in [(0.,.5),(1.,1.6)]]
 u=tab('R_bands').query("frame==0 and bound=='bridge' and kd==0").iloc[0]
 close(roots,[u.low,u.high])
 print(f'Independent stiffness assembly | entry {k/1000:.3f} kN m/rad | load multipliers {roots[0]:.6f}, {roots[1]:.6f}')
 a=tab('O_matrices').query("n==76")
 rel=[]
 for r in a.itertuples():
  c=np.array([[getattr(r,'c'+str(min(i,j))+str(max(i,j)))for j in range(8)]for i in range(8)])
  v=np.array([-1,0,1,0,0,0,0,0])
  assert np.linalg.eigvalsh(c)[0]>0
  y=tab('O_whole')
  got=y[(y.id==r.id)&(y.n==76)&(y.bc==r.bc)].iloc[0]
  close(v@c@v,got.both,1.e-7)
  rel.append(v@c@v/(c[0,0]+c[2,2]))
 print(f'Recovered {len(rel)} paired metrics from independent face responses')
 z=slopes(*read());q=z.query("variant=='primary' and valid and direction=='ventral'")
 close(q[q.joint==8].eta.median(),.255885286966)
 h=q[~q.animal.isin([2,3])].groupby('joint').eta.median().values
 for m,L in [(1.6,.132),(2.2,.149)]:
  p=forward(h,m,L)
  u=tab('M_predict').query("scenario=='primary' and m==@m and direction=='ventral'").iloc[0]
  close(p['pred_Nm_deg'],u.pred_Nm_deg)
 print('Isolated-joint slopes refitted and two whole-trunk predictions recomputed')
 from scipy.stats import linregress
 d=pd.read_csv(R/'data/RSOS_fig6_points.csv').query("direction=='ventral' and stage=='epaxial' and moment_Nm>.3")
 for s,v in d.groupby('specimen'):
  close(linregress(v.deflection_deg,v.moment_Nm).slope,tab('M_decision').query('specimen==@s').iloc[0]['fit'])
 print('Two whole-trunk observed slopes refitted. The large held-out discrepancy remains.')
if __name__=='__main__':main()
