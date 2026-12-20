"""Geometric stress test. Change no load positions, spine heights or mass properties."""
from identified import *
from scipy.optimize import minimize,LinearConstraint
from iso3 import batch
from dataclasses import asdict
def margins(b,v,s,clearance):
 # In a sagittal projection all constraints are affine in slopes after clearing L>0.
 s=np.r_[0.,s]
 out=[]
 for f in [1.,.4]:
  for j,(a,b1)in enumerate(zip(b,b[1:])):
   i=j+1;h=a.h*f;g=b1.h*f
   for z in [max(a.z,b1.z),min(a.z+h,b1.z+g)]:
    out.append(b1.x+(z-b1.z)*s[i]-b1.a*.5-(a.x+(z-a.z)*s[j]+a.a*.5)-clearance)
   x,z=(v[j]+v[i])/2
   p=a.x+.9*h*s[j]+.5*a.a
   q=b1.x+.9*g*s[i]-.5*b1.a
   dz=b1.z+.9*g-a.z-.9*h
   out.extend([q-p-dz*s[j]-.001,q-p-dz*s[i]-.001,(q-p)*(b1.z+.9*g-z)-(q-x)*dz-.0001])
 return np.array(out)
def fit(b,v,angles,clearance):
 s0=np.array([a.slope for a in b[1:]])
 mask=np.array([i in angles for i in range(1,11)])
 s=np.array([np.tan(np.deg2rad(angles[i])) if i in angles else x for i,x in enumerate(s0,1)])
 def posts(u):return [b[0]]+[replace(a,slope=w) for a,w in zip(b[1:],u)]
 m0=margins(b,v,s,clearance)
 raw=checks(posts(s),v)
 info=dict(raw_min_mm=raw.minimum_spacing_m.min()*1000,raw_n_bad=int((~raw.valid).sum()),raw_ok=bool(m0.min()>-1.e-10))
 if m0.min()>=-1.e-10:return posts(s),info
 free=np.where(~mask)[0]
 if not len(free):return None,info
 A=np.stack([margins(b,v,s+np.eye(len(s))[i],clearance)-m0 for i in free],axis=1)
 bds=[(-.8-s[i],1.-s[i])for i in free]
 opt=minimize(lambda x:.5*(x@x),np.zeros(len(free)),method='SLSQP',jac=lambda x:x,bounds=bds,constraints=[LinearConstraint(A,-m0,np.inf)],options={'ftol':1.e-11,'maxiter':300})
 if not opt.success:return None,info
 t=s.copy();t[free]+=opt.x
 a=margins(b,v,t,clearance)
 assert np.min(a)>-1.e-8 and np.allclose(a,A@opt.x+m0)
 return posts(t),info
def plans():
 yield 'trace',0.,[],0,0.
 for style,angle,mm in product(['last','previous','pair','all'],[13.,23.,33.],[0,1,2]):
  anchors={'last':[1],'previous':[2],'pair':[1,2],'all':list(range(1,11))}[style]
  if mm==2 and style not in ['last','previous','pair']:continue
  yield style,angle,anchors,mm,.005
 for gap in [.001,.010,.020]:
  yield 'pair',23.,[1,2],0,gap
def fitted():
 bars,v,w=mounting()
 for j,(ty,angle,anchors,narrow,clearance)in enumerate(plans()):
  b=bars.copy()
  if narrow:
   updates=[1]if narrow==1 else[2]
   for i in updates:b[i]=replace(b[i],a=.060*1277/1090)
  fitb,info=fit(b,v,dict.fromkeys(anchors,angle),clearance)
  yield dict(id=j,placement=ty,tilt=angle,AP_replaced=narrow,min_gap=clearance,feasible=fitb is not None,**info),fitb
def task(b,level):
 return (round(b.h,10),round(b.a,10),round(b.w,10),round(b.slope,10),level)
def recur(c):
 h,a,w,s,l=c;b=Bar(0,0,h,a,w,s)
 Y,u=evaluate_bar(b,l,1)
 return dict(C=Y.tolist(),**u)
def inputs(b,C):
 _,v,w=mounting()
 vv=np.vstack([v[0]-[2*PITCH,0.],v[0]-[PITCH,0.],v])
 xs=[]
 for i,f in enumerate([.4,1.]):
  ps=[a.short(f)for a in b]
  cs=[C[task(a,1)]for a in ps]
  bs=[replace(ps[0],x=ps[0].x-j*PITCH) for j in [2,1]]+ps
  cs=[cs[0]]*2+cs
  xs.append((lay(bs,vv),cs,w[1:]))
 return xs
def result(data):
 p=list(map(prep,data))
 oy=assess(p,0.);s=assess(p,INF)
 pairSYS=[]
 for d,c,w in data:
  # Only the original nine loaded gaps.
  S=d['A'][3:,12:];r=d['r'][3:]
  B=S@block_diag(*post_control(c[3:],1.))@S.T
  K=np.outer(r,r)*np.linalg.inv(B+np.diag(d['L'][3:]/EA))
  pairSYS.append(K)
  assert np.isclose((S@block_diag(*c[3:])@S.T)[0,0],d['A'][3]@block_diag(*c)@d['A'][3])
 pair=metrics(*pairSYS,data[0][-1])
 a,b=[coeff(m)for m in p];r=crossing(a,b)
 u,t=[coeff(m,limit='ordinary')for m in p]
 kk=np.r_[0.,10**np.linspace(2,10,401),INF]
 g=np.array([wval(a,k)/wval(b,k)for k in kk])
 h=np.array([wval(u,k)/wval(t,k)for k in kk])
 out=dict(open=oy['gain'],pair_gain=pair['gain'],pair_peak=pair['peak_ratio'],locked=s['gain'],open_peak=oy['peak_ratio'],locked_peak=s['peak_ratio'],gain_min=g.min(),gain_max=g.max(),max_delta=abs(g-h).max(),k_cross=r[0]if r else np.nan,n_root=len(r),nearest_t=s['nearest_high'],arm_short=p[0]['r'][2],arm_high=p[1]['r'][2])
 return out
def main():
 jobs=list(fitted())
 plan=[];geo=[]
 for d,b in jobs:
  if not b:continue
  bars,v,w=mounting()
  delta=[]
  for j,(f,g)in enumerate(zip(b,bars)):
   tip=(f.slope-g.slope)*f.h
   geo.append(dict(id=d['id'],guide=j,tip_movement_m=tip,angle=np.rad2deg(np.arctan(f.slope)),**asdict(f)))
   if j:delta.append(tip)
  d['max_tip_mm']=np.max(abs(np.array(delta)))*1000
  d['rms_tip_mm']=np.sqrt(np.mean(np.square(delta)))*1000
  d['moved_gt25mm']=sum(abs(x)>.025 for x in delta)
  d['smallest_spacing_mm']=1000*checks(b,v).minimum_spacing_m.min()
  plan.extend([task(a.short(f),1)for f in (1.,.4)for a in b])
 save(pd.DataFrame(geo),'tilt_geometry')
 save(pd.DataFrame([d for d,b in jobs]),'tilt_placement')
 print('fit',len(geo)//11,'of',len(jobs),'cases',len(set(plan)),flush=True)
 if '--inspect'in sys.argv:return
 plan=list(dict.fromkeys(plan));a=batch(recur,plan,'tilt',5)
 C={k:np.array(q['C'])for k,q in zip(plan,a)}
 save(pd.DataFrame([{k:v for k,v in row.items()if k!='C'}for row in a]),'tilt_FE')
 rows=[]
 for d,b in jobs:
  if b is None:continue
  state=inputs(b,C)
  rows.append(dict(**d,**result(state)))
 a=pd.DataFrame(rows);save(a,'tilt')
 assert np.isclose(a.iloc[0].pair_gain,1.12897061035)
 print(a.query('AP_replaced==0 and min_gap<=.005')[['placement','tilt','min_gap','raw_min_mm','max_tip_mm','open','pair_gain','locked','k_cross','max_delta']].round(4).to_string(index=False))
if __name__=='__main__':main()
