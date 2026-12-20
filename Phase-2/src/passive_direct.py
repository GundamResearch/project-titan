"""Independent mixed equilibrium for the full 12 paths and all body rotations.
No exact arithmetic claim for this solver. Rebuilds all face forces from geometry.
"""
from parallel import *
from two_levels import structure,task,EA
from prism import evaluate_bar
from allocation import assemble
from iso3 import batch
def make(m=17):
 shapes,centers,M=structure();ref=shapes[0]
 b=[t.short(f)for f in (.4,1.) for t in ref[3:]]
 tasks=[task(t,1)+(m,)for t in b]
 tab=batch(assemble,tasks,'distributed')
 Cs=[np.asarray(a['C'])for a in tab]
 spans=[np.linalg.norm(r.at(.9,-1)-l.at(.9,1)) for l,r in zip(ref,ref[1:])]
 def assemble_all(ix):
  for ishigh,scale in enumerate((.4,1.)):
   beams=[t.short(scale)for t in ref]
   c=[cap[ishigh]]*3+Cs[10*ishigh:10*ishigh+10]
   S=np.zeros((12,12));J=np.zeros((12,10));r=[];V=np.zeros(12)
   pulls=[np.zeros((len(B),12))for B in c]
   for i,(a,b,j)in enumerate(zip(beams,beams[1:],centers)):
    h=1 if i<3 else ix[i-3]
    p=.90 if i<3 else .1+.8*h/(m-1)
    x,y=a.at(p,1),b.at(p,-1);L=np.linalg.norm(y-x);e=(y-x)/L
    if i>0:S[i,i]=L*L/(EA*spans[i])
    r.append(np.dot(e,[y[1]-j[1],j[0]-y[0]]))
    if i>=2:J[i,i-2]=r[-1]
    ia=2 if i<3 else 4*h+2
    ib=0 if i<2 else 4*(m-1) if i==2 else 4*h
    pulls[i][ia:ia+2,i]=-e
    pulls[i+1][ib:ib+2,i]=e
    V[i]=EA*spans[i]
   for T,A in zip(pulls,c):S+=T.T@A@T
   assert np.linalg.eigvalsh(S).min()>0
   yield S,J,np.r_[0.,M],V
 cap=[evaluate_bar(ref[0].short(f),1,1)[0]for f in (.4,1.)]
 return assemble_all
def full(o,k,ks):
 S,J,m,V=o
 a=np.diag(np.r_[k,ks])
 B=np.block([[S,-J],[J.T,a]])
 x=np.linalg.solve(B,np.r_[np.zeros(12),m])
 t=x[:12];theta=x[12:]
 w=m@theta
 abserr=max(abs(S@t-J@theta))
 balance=max(abs(J.T@t+a@theta-m))
 assert min(t[1:])>-1.e-7
 assert abs(t@S@t+theta@a@theta-w)<1.e-8
 return dict(work=w,balance=balance,compatibility=abserr,min_tension=float(min(t[1:])),max_angle_deg=float(np.degrees(max(abs(theta)))),entry_force=t[2],actives=int(sum(t[1:]>1.e-7)))
def run():
 rng=np.random.default_rng(2026121807)
 exact=json.loads((POST/'frontier_exact.json').read_bytes())
 log=[]
 for m in (17,33):
  pairs=make(m)
  settings=[(p['k'],p['counter'],p['choices'])for p in exact['rectangles']]if m==17 else []
  l=next(q for q in json.loads((POST/'certificate.json').read_bytes())if q['grid']==m)
  settings+=[(0.,float(l['reversal_at']),l['witness_choices']),(0.,20000.,l['witness_choices'])]
  for k in [0.,10000.,25000.,27745.5942,100000.,1200000.]:
   for j in range(22):settings.append((k,float(rng.uniform(100.,100000.)),[m-1]+list(rng.integers(0,m,8))))
  pool={}
  for i,(k,u,path)in enumerate(settings):
   if k not in pool:pool[k]=add_entry(k,m=m)
   z=pool[k];ix=[0]+path[1:]
   g=list(pairs(path))
   for label,ks in [('ends',np.r_[u,np.zeros(7),u]),('flat',np.full(9,u)),('mixed',rng.uniform(0.,u,9))]:
    d=z['exact'](ix,ks,True)
    for mode in (0,1):
     a=full(g[mode],k,ks)
     w=d[mode][0]
     a.update(case=i,grid=m,scale=[.4,1.][mode],k=k,U=u,rule=label,condensed=w,rel=abs(a['work']/w-1.),layout=seq(path,m),springs=series(ks))
     log.append(a)
 save('direct',log)
 mx={x:max(abs(a[x])for a in log)for x in ['rel','balance','compatibility','max_angle_deg']}
 mx.update(n=len(log),min_tension=min(a['min_tension']for a in log))
 print(mx)
 assert mx['rel']<1.e-9 and mx['balance']<1.e-7 and mx['compatibility']<1.e-8
 (POST/'direct_check.json').write_text(json.dumps(mx,indent=2),encoding='utf-8')
if __name__=='__main__':run()

