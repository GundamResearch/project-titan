"""Analytic unilateral entry contact law for zero moment at the mobile entry.
The scalar normal travel is referred to a taut tensile cord. Free rotations can be nonunique.
"""
from flexpads import *
from numpy.polynomial import Polynomial as P
def reduced(t,rigid=False):
 v,H,r=t;H=H.copy()
 if rigid:H[-1,:]=H[:,-1]=0.
 T=np.zeros(13);T[2]=r[-1]/r[2];T[-1]=-1
 z=np.zeros(13);z[3:12]=scale*M0()[3:]/r[3:12]
 assert np.max(abs((H@z)[:2]))<1.e-15
 free=z@H@z
 # At contact magnitude λ, all three terminal-link forces are homogeneous of degree 1 in λ.
 T[:2]=np.linalg.solve(H[:2,:2],-H[:2]@T)
 if T[1]<0.:
  T[:2]=0.
  T[0]=-H[0]@T/H[0,0]
 assert H[1]@T>=-1.e-15
 a=T@H@T
 assert a>0.
 travel=-z@H@T
 return dict(W=free,delta=travel,a=a,arm=r[-1],length=v['gap_mm']/1000.,rear=T[1],cord=T[2])
def result(z,k,g):
 h=z['delta']-g
 force=max(0.,h)/(z['a']+z['arm']**2/k)if k else 0.
 return z['W']-force*z['delta'],force
def coeff(z,g):
 # W = W0 - b k/(a k + r²)
 return z['W'],max(0.,z['delta']-g)*z['delta'],P([z['arm']**2,z['a']])
def crossover(t,g):
 (a,b,C),(d,e,F)=[coeff(z,g)for z in t]
 p=(a-d)*C*F-b*F*P([0.,1.])+e*C*P([0.,1.])
 roots=sorted(x.real for x in p.roots()if x.real>=0 and abs(x.imag)<1.e-7)
 for k in roots:assert abs(gain(t,k,g)-1)<1.e-9
 return roots
def gain(t,k,g):
 s,h=[result(z,k,g)[0]for z in t]
 return s/h
def clearance(t,k):
 cuts=sorted(set([0.]+[z['delta']for z in t if z['delta']>0]))
 def diff(g):return np.subtract(*[result(z,k,g)[0]for z in t])
 roots=[]
 for a,b in zip(cuts,cuts[1:]):
  A=diff(a);B=diff(b)
  if A*B<0:
   x=a-A*(b-a)/(B-A);roots.append(x)
   assert abs(diff(x))<1.e-9
 return roots
def main():
 laws=[];checks=[];zeros=[]
 for j,l in [(0,0),(0,1),(0,2),(22,1),(36,1),(30,1)]:
  pair,_=plans(j,l)
  for g in zip(*pair):
   for rigid in [False,True]:
    meta=dict(frame=j,level=l,contact=g[0][0]['contact'],body=rigid)
    t=[reduced(p,rigid)for p in g]
    for p,h in zip(t,['short','high']):
     laws.append(dict(**meta,height=h,**p,max_span_mm=max(0.,p['delta'])*1000.,fraction=max(0.,p['delta'])/p['length']))
    lim=crossover(t,0.);zero=gain(t,INF,0.)
    assert len(lim)<=2
    for k in [2.e5,1.2e6,INF]:
     z=clearance(t,k)
     zeros.append(dict(**meta,K=k,at0=gain(t,k,0.),maximal=zero,roots=len(lim),cross=lim[0]if lim else np.nan,cross2=lim[1]if len(lim)>1 else np.nan,
       n_gap=len(z),gap_mm=z[0]*1000 if z else np.nan,gap2_mm=z[1]*1000 if len(z)>1 else np.nan))
     for h,r in zip(g,t):
      for d in [0.,.055,.37,h[0]['gap_mm']]:
       x=solve(h,0.,'body'if rigid else'elastic',k,d,True)
       W,N=result(r,k,d*.001)
       checks.append(dict(**meta,height=h[0]['height'],K=k,gap_mm=d,error_W=abs(x['work']-W)/W,error_N=abs(x['contact_N']-N)/max(1.,abs(N))))
 a=pd.DataFrame(laws);c=pd.DataFrame(zeros);q=pd.DataFrame(checks)
 print(q.filter(like='error').max(),len(q))
 assert q.error_W.max()<1.e-8 and q.error_N.max()<1.e-8
 save(a,'Y_law');save(c,'Y_boundary')
 save(q.groupby(['frame','level','body']).agg(n=('error_W','size'),max_error_W=('error_W','max'),max_error_N=('error_N','max')).reset_index(),'Y_check')
 print(c.query("frame==0 and level==1 and not body and K>1.e10")[['contact','maximal','cross','gap_mm']].round(6).to_string(index=False))
 print(a.query('not body').fraction.max())
if __name__=='__main__':main()
