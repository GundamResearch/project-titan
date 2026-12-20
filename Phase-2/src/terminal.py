"""Ordered post chain. Work-conjugate fixed traction patterns and small rotations.
For force control with no background stiffness, t = M / r is exact by equilibrium.
The posted moments specify a pattern. No absolute physiological rotation is claimed.
"""
from prism import *
from scipy.linalg import eigvalsh
EA=540000.
def lay(bars,v,verify=True):
 q=checks(bars,v)
 if verify:assert q.valid.all(),q.loc[~q.valid]
 u=q[['dx_m','dz_m']].to_numpy()/q.length_m.to_numpy()[:,None]
 A=np.zeros((len(q),4*len(bars)))
 for i,a in enumerate(u):
  A[i,i*4+2:i*4+6]=np.r_[-a,a]
 return dict(r=q.arm_m.to_numpy(),L=q.length_m.to_numpy(),A=A,u=u,q=q)
def assemble(d,cs,ea=EA,kbg=0.):
 a=d['A'];r=d['r']
 B=a@block_diag(*cs)@a.T
 S=np.diag(d['L']/ea)+B
 K=r[:,None]*np.linalg.inv(S)*r[None,:]+np.eye(len(r))*kbg
 assert np.linalg.eigvalsh(S)[0]>0
 assert np.linalg.eigvalsh(K)[0]>0
 return K,S,B
def metrics(kl,kh,load):
 w=np.asarray(load)/np.linalg.norm(load)
 a=np.linalg.solve(kl,w);b=np.linalg.solve(kh,w)
 x=float(w@a);y=float(w@b)
 ev=eigvalsh(kh,kl)
 return dict(gain=x/y,imposed=float(w@kh@w)/(w@kl@w),peak_ratio=abs(b).max()/abs(a).max(),peak_low=abs(a).argmax()+1,peak_high=abs(b).argmax()+1,c_short=x,c_high=y,emin=ev.min(),emax=ev.max(),n_above=int((ev>1).sum()))
def restrict(k,kind):
 if kind=='locked':return k[1:,1:]
 if kind=='free':return k[1:,1:]-np.outer(k[1:,0],k[0,1:])/k[0,0]
 if kind=='extra':return k
 raise ValueError(kind)
def work(d,cs,w,ea=EA):
 # twice the elastic energy per squared norm of the moment vector
 w=w/np.linalg.norm(w)
 t=w/d['r']
 f=(d['A'].T@t).reshape(-1,4)
 link=t**2*d['L']/ea
 post=np.einsum('ni,nij,nj->n',f,cs,f)
 solo=np.array([j[:2]@c[:2,:2]@j[:2]+j[2:]@c[2:,2:]@j[2:] for j,c in zip(f,cs)])
 return link,post,solo
def stiffen(c,direction,series):
 # Elimination of a single cranio-caudal constraint.
 y=c@direction
 p=float(direction@y)
 return c-np.outer(y,y)/(p+series)
def post_control(cs,variant):
 c=cs[0];d=np.eye(4)[0]
 if variant=='open':return cs
 if variant=='ideal':return [np.zeros((4,4))]+cs[1:]
 if variant=='ground':j=0.
 else:j=c[2,2]/float(variant)
 return [stiffen(c,d,j)]+cs[1:]
def offaxis(k):
 return np.linalg.norm(k-k.T)/np.linalg.norm(k)
def dataset(level=1,include=False):
 out=[]
 for tag in ['short','high']:
  b,c,v,w=problem(tag,level,include)
  d=lay(b,v)
  out.append((d,c,w))
 return out
def compare(level=1):
 data=dataset(level);ext=dataset(level,True)
 records=[];per=[];origin=[];local=[]
 for state,(d,c,w)in zip(['short','high'],data):
  l,p,s=work(d,c,w)
  t=l.sum()+p.sum();u=w/np.linalg.norm(w)
  assert np.isclose(t,u@np.linalg.solve(assemble(d,c)[0],u),rtol=1e-9,atol=1e-19)
  origin.append((t,p[0]));x=d['u'][0];X=np.r_[0,0,x]
  for i,a in enumerate(p):
   per.append(dict(level=level,state=state,guide=i+1,post=a,solo=s[i],cross=a-s[i],paired=a/s[i],fraction=a/t,ligament=l[i]if i<len(l)else np.nan,total=t))
  for v in ['open',.10,.25,.50,1.,2.,4.,10.,'ground','ideal']:
   z=post_control(c,v)[0]
   local.append(dict(level=level,state=state,pair=v,ratio=X@z@X/(X@c[0]@X),work=X@z@X,terminal_fraction=p[0]/t))
 for variant in ['open',.10,.25,.50,1.,2.,4.,10.,'ground','ideal']:
  K=[assemble(d,post_control(c,variant))[0]for d,c,w in data]
  ans=metrics(*K,data[0][2]);record=dict(level=level,kind='local',pair=variant,**ans)
  records.append(record)
 for case in ['locked','free','extra']:
  k=[restrict(assemble(d,c)[0],case)for d,c,w in ext]
  records.append(dict(level=level,kind=case,pair='open',**metrics(*k,ext[0][2]if case=='extra'else data[0][2])))
 a,b=origin
 bounds=dict(level=level,short=a[0],high=b[0],end_short=a[1],end_high=b[1],short_frac=a[1]/a[0],high_frac=b[1]/b[0],min_possible=(a[0]-a[1])/b[0],max_possible=a[0]/(b[0]-b[1]),necessary_fraction=(b[0]-a[0])/b[1])
 return records,per,local,bounds
def main():
 rows=[];per=[];loc=[];bb=[]
 for l in [1,0,2]:
  r,p,h,q=compare(l);rows+=r;per+=p;loc+=h;bb.append(q)
 for x,n in [(rows,'terminal'),(per,'work_partition'),(loc,'face'),(bb,'terminal_bounds')]:save(pd.DataFrame(x),n)
 d=pd.DataFrame(rows);a=d[d.level==1];s=pd.DataFrame(loc)
 print(a[['kind','pair','gain','imposed','peak_ratio']].to_string(index=False))
 print(bb[0])
 ref=[.8148560109405,1.291435364525,.8148560109405,1.098336442765]
 assert np.allclose(a.gain.iloc[[0,10,11,12]],ref,rtol=1e-8,atol=0)
 r=s[(s.pair==1.)&(s.level==1)].ratio
 e=a[(a.pair==1.)&(a.kind=='local')].iloc[0]
 ans=dict(C1=bool((r<1).all()),C2=bool(e.gain>1.),compliance_fraction=r.to_list(),gain=e.gain,imposed=e.imposed,peak_ratio=e.peak_ratio)
 write('C_score',ans);print(ans)
if __name__=='__main__':main()
