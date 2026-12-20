"""Checks that test the continuous extension, including failures in altered frames."""
from pathlib import Path
import numpy as np,os,sys,json
from fractions import Fraction as F
R=Path(__file__).resolve().parents[1]
def check(parent):
 d=Path(parent)/'continuous'
 load=lambda k:json.loads((d/(k+'.json')).read_bytes())
 a=load('independent')
 assert len(a['operators'])==94 and len(a['cases'])==6
 for z in a['operators']:
  assert max(z['patch_rel'],z['diag_rel'],z['force'],z['moment'],z['residual'],z['reciprocal'])<5.e-8
 with np.load(d/'vertical_response.npz',allow_pickle=False)as f:
  for z in a['operators']:
   C=f['surface'+str(z['i'])]
   assert np.array_equal(C,C.T)
   assert len(C)==4*(2*z['nz']+1)and np.isfinite(C).all()
   free=np.tile(np.r_[[False,False],np.ones(len(C)//2-2,dtype=bool)],2).astype(bool)
   assert not C[~free].any()
   np.linalg.cholesky(C[free][:,free])
 a=load('bounds_0_1')['bounds']
 assert set(a)==set('cap delta height max min Ws Wh'.split())
 for j,n,mx in [(0,1,.966144),(0,0,.96604),(0,2,.96614),(22,1,1.44746),(36,1,1.056925),(30,1,.63158)]:
  t=load('bounds_%s_%s'%(j,n))
  assert abs(t['bounds']['cap']['upper']-mx)<2.e-5
  for k,z in t['bounds'].items():
   x,y=[F(z[a+'_exact'])for a in ('lower','upper')]
   assert 0<=y-x<=F(1,10**6 if (j,n)==(0,1) else 10**5)
   assert list(map(float,(x,y)))==[z['lower'],z['upper']]
   assert len(z['log'])>=1 and all(v['den_lower']>0 for v in z['log'])
   assert all(F('0.1')<=F(q)<=F('0.9')for q in z['rational'])
   if k in ('cap','delta'):assert z['witness'][0]==.9
   if k=='height':assert z['W'][0][0]>z['W'][1][1]
 assert .87259<a['height']['lower']<=a['height']['upper']<.87260
 assert a['delta']['upper']<0 and .47412<a['min']['lower']<.47414 and 1.8877<a['max']['upper']<1.8878
 t=load('consequences')
 assert t['subsets']['lower_with_first']>1.094 and t['subsets']['upper_without_first']<.967
 assert t['entry']['delta_lo']<0<t['entry']['delta_hi']
 assert 27355<t['entry']['k_lower']<t['entry']['k_upper']<27357
 assert t['exact']['arbitrary_precision_dots']==10816
 c=load('check_equilibrium')
 assert len(c)==14 and max(v['rel']for v in c)<1.e-8
 b=load('joint_continuous')
 assert b['monotonicity']['rate_lower']>2.e-6 and len(b['boxes'])==6
 for i,item in enumerate(b['boxes']):
  pr=item['exclusion'];w=item['counter']
  assert pr['k']==w['k']==5000*i and pr['upper_J']<0<w['delta']
  assert F(w['U'])-F(pr['U'])==F(1,100)
  assert min(min(z[-1])for z in pr['iterations'])>0
  assert all(0<=F(x)<1 for x in pr['constants'][0])
  assert abs(float(F(w['U']))-[18500.73,14991.90,11540.08,8144.88,4806.87,1526.13][i])<.02
 base=load('varying')
 assert base['excluded']['upper_J']<0<base['admitted']['lower_J']
 u=load('uniform_continuous')
 lo=F(u['baseline'])
 assert lo==F(b['boxes'][0]['exclusion']['U'])
 for pair in u['intervals']:
  a1,b1=pair['lo'],pair['hi']
  assert F(a1['U'])==lo and F(b1['U'])>lo
  assert a1['upper_J']<0 and b1['upper_J']<0
  assert a1['constants'][2]==b1['constants'][2]
  assert all(F(v)==0 for v in b1['constants'][0]+a1['constants'][0])
  lo=F(b1['U'])
 assert F(u['counter']['U'])-lo==F('.01')and u['counter']['delta']>0 and lo==F('53241.2')
 t=load('total_continuous')
 assert t['upper']['upper_J']<0<t['counter']['delta']
 assert F(t['counter']['U'])==F('18522.5') and F(t['upper']['U'])==F('18522.49')
 assert all(min(z['margins'])>0 and min(z['pivots'])>0 for z in t['upper']['iterations'])
 p=load('support_equilibrium')
 assert len(p)==8 and all(z['relative']<1.e-8 and z['delta'][0]>0>z['delta'][1] for z in p)
 assert p[0]['delta'][2]<0<p[0]['delta'][3]and p[0]['delta'][4]<0
 print('PASS  |  independent H27, real-valued relative routes, passive support bounds and adverse controls')
if __name__=='__main__':check(Path(sys.argv[1])if len(sys.argv)>1 else R)

