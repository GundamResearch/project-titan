"""Uncertainty propagation for a linear, force-controlled reference pattern.
All outputs are elastic work ratios or diagnostic limits in an assumed model.
"""
import os,time,sys
from pathlib import Path
import json,numpy as np,pandas as pd
from scipy.stats import qmc
from iso3 import R,O,OUT,save,write
from tilt import task,inputs,fitted,recur
from transfer import *
from scipy.linalg import block_diag
from functools import lru_cache
GEOS=[0,22,36,30]
PLUS=['common','native','equal','peak_ratio','ordinary','strain','rotation','terminal_relief']
NAMES=['log_gain','log_native','log_equal','delta','log_peak']
@lru_cache(None)
def raw(j):
 b=next(v for d,v in fitted() if d['id']==j)
 cache=OUT/'work/stages_tilt'
 matrices={}
 for f in (1.,.4):
  for p in b:
   a=task(p.short(f),1)
   path=cache/('_'.join(map(str,a))+'.json')
   row=json.loads(path.read_text('utf8'))if path.is_file()else recur(a)
   matrices[a]=np.array(row['C'])
 d=inputs(b,matrices)
 return d
def weights():
 b=np.load(R/'data/source/mount_basis.npz')
 u=9.80665*(b['dist'][:,1:10,1,0]-b['joints'][None,1:10,0]*b['dist'][:,1:10,0,0])
 w=np.stack([u[0],u[0]+u[1],u[2]])
 m=b['body'][:,0,0]
 return w,np.r_[1+m[1]/m[0],m[2]/m[0]]
@lru_cache(None)
def geometry(j):
 mat=raw(j)
 w,m=weights()
 g=np.zeros((2,12,12))
 for z,(d,c,t) in enumerate(mat):
  assert np.allclose(w[0],t)
  A=d['A']
  a=g[z]
  a[:,0]=d['L'];a[:,1]=d['r']
  for i in range(12):
   l=A[i];u=l[4*i:4*i+4];v=l[4*i+4:4*i+8]
   a[i,2]=u@c[i]@u
   a[i,3]=v@c[i+1]@v
   if i<11:a[i,4]=v@c[i+1]@A[i+1,4*i+4:4*i+8]
  assert max(a[:3,4])<=0
  a[3:,5:8]=w.T
  a[0,8]=g[0,3:,0].sum()/a[3:,0].sum()
  a[3:,9:]=w.mean(axis=1)
 return np.ascontiguousarray(np.r_[g.ravel(),m])
def factors():return pd.read_csv(R/'data/factors.csv')
def transform(q):
 f=factors()
 lo,hi=f.lower.to_numpy()[:,None],f.upper.to_numpy()[:,None]
 x=lo+q*(hi-lo);idx=(f['transform']=='log').to_numpy()
 x[idx]=lo[idx]*np.exp(q[idx]*np.log(hi[idx]/lo[idx]))
 return np.ascontiguousarray(x,'f8')
def points(seed,power):
 x=qmc.Sobol(32,scramble=True,seed=seed).random_base2(power).T
 return transform(x[:16]),transform(x[16:])
def portable(x,geom):
 # Vectorized recursion over the 3 extra, unloaded links. No vendor library required.
 x=np.asarray(x);n=x.shape[1]
 gi,gt,ea0,e1,e2,kd,ks,cs,ct,ripple,first,flat,fill,blend,cd,gs=x
 G=geom[:288].reshape(2,12,12);ans=np.empty((8,n))
 for z,g in enumerate(G):
  ea=ea0*(1+blend*(g[0,8]-1))
  d=[];q=[];T=[];Y=[]
  for j,y in enumerate(g):
   l,r,cl,cr,off=y[:5]
   f=cs if j<3 else cd if j==3 else ct
   h=cs if j<2 else cd if j==2 else ct
   q.append(off*h*(gs if j<2 else gt if j==2 else gi))
   a=cl*f+cr*h
   if j<3:
    e=e2 if j<2 else e1
    a=a+r*r/(ks if j<2 else kd)
    soft=a+l/(e*ea)
    if j==0:ordn=soft
    else:
     ordn=soft-q[j-1]**2/ordn
     a=soft-q[j-1]**2/d[j-1]
   else:
    a=a+l/ea
    mod=(1+(1 if j%2 else -1)*ripple)*(1+first if j==3 else 1)/r
    T.append(mod*((1-flat)*y[5]+flat*y[9]))
    Y.append(mod*((1-fill)*((1-flat)*y[6]+flat*y[10])+fill*((1-flat)*y[7]+flat*y[11])))
   d.append(a)
  cut=q[2]**2/d[2]
  d[3]=d[3]-cut
  t2=-q[2]*T[0]/d[2]
  t1=-q[1]*t2/d[1]
  ext=np.maximum(t2/(ea*e1),t1/(ea*e2))
  vals=0.;native=0.;peak=0.
  for i in range(9):
   j=i+3
   u=d[j]*T[i];v=d[j]*Y[i]
   if i:u+=q[j-1]*T[i-1];v+=q[j-1]*Y[i-1]
   if i<8:u+=q[j]*T[i+1];v+=q[j]*Y[i+1]
   vals+=u*T[i];native+=v*Y[i]
   peak=np.maximum(peak,abs(u)/g[j,1]);ext=np.maximum(ext,T[i]/ea)
  ordinary=vals+T[0]**2*(cut-q[2]**2/ordn)
  if z==0:low,ordinary_l,peak_l=vals,ordinary,peak
  else:
   mass=(1-fill)*geom[-2]+fill*geom[-1]
   ans[:]=[low/vals,low/native,low/native*mass**2,peak/peak_l,ordinary_l/ordinary,ext,peak,cut*T[0]**2/vals]
 return ans
def full_reference(v,j):
 # Direct primal rotations, no scalar recurrence or shared port arithmetic.
 gi,gt,ea0,e1,e2,kd,ks,cs,ct,ripple,first,flat,fill,blend,cd,gs=v
 mat=raw(j)
 w,m=weights();data=[]
 for z,(d,c,t)in enumerate(mat):
  r=d['r'];A=d['A'];L=d['L']
  ea=ea0*(1+blend*(mat[0][0]['L'][3:].sum()/L[3:].sum()-1.))
  u=np.r_[e2,e2,e1,np.ones(9)]*ea
  cols=[]
  for i,p in enumerate(c):
   sc=cs if i<3 else cd if i==3 else ct
   q=gs if i<3 else gt if i==3 else gi
   y=p*sc;y[:2,2:]*=q;y[2:,:2]*=q
   cols.append(y)
  rate=np.ones(9);rate[0]+=first
  wp=(w*(1-flat)+w.mean(axis=1)[:,None]*flat)*(1+(-1.)**np.arange(9)*ripple)*rate
  moments=np.zeros((12,2));moments[3:,0]=wp[0];moments[3:,1]=wp[1]*(1-fill)+wp[2]*fill
  T=A@block_diag(*cols)@A.T
  out=[]
  for rigid in [True,False]:
   S=T+np.diag(L/u)
   if rigid:S[0,0]-=L[0]/u[0]
   F=np.linalg.solve(S,np.diag(r))
   K=r[:,None]*F
   K[:3,:3]+=np.diag([ks,ks,kd])
   rot=np.linalg.solve(K,moments);ten=F@rot[:,0]
   assert min(ten[1:])>=-1.e-7
   strain=np.max(ten[1:]/u[1:])
   work=np.diag(moments.T@rot)
   peak=abs(rot[3:,0]).max()
   openwork=ten[3:]@S[3:,3:]@ten[3:]
   out.append((work[0],work[1],peak,strain,openwork/work[0]-1.))
  data.append(out)
 a,b=data[0][0],data[1][0];mass=m[0]*(1-fill)+m[1]*fill
 return np.array([a[0]/b[0],a[0]/b[1],a[0]/b[1]*mass**2,b[2]/a[2],data[0][1][0]/data[1][1][0],b[3],b[2],b[4]])
def default():
 x=np.ones(16);x[2]=540000;x[5]=1.2e6;x[6]=1e22;x[9:14]=0
 return x
def check():
 x,y=points(154237,7)
 x[:,0]=default()
 for j in GEOS:
  a=portable(x,geometry(j));b=np.column_stack([full_reference(t,j)for t in x.T])
  err=np.max(abs(a-b)/np.maximum(1.e-8,abs(a)),axis=1)
  print(j,a[:,0].round(4),err.round(10),flush=True)
  assert np.allclose(a,b,rtol=1.e-7,atol=1.e-10)
if __name__=='__main__'and '--check'in sys.argv:check()

def estimands(Q):
 return np.vstack([np.log(Q[:3]),Q[0]-Q[4],np.log(Q[3])])
def timing(dev,pool):
 from hardware import GPU,smi,cpu_id
 n=2**18
 a,b=points(90321,18)
 geo=geometry(0)
 x=portable(a,geo);audit=[];times=[]
 def verify(name,Y):
  err=np.max(abs(Y-x)/np.maximum(abs(x),1.e-12),axis=1)
  for i,e in enumerate(err):
   audit.append(dict(path=name,metric=PLUS[i],max_scaled=e,max_abs=abs(Y[i]-x[i]).max(),n=n,difference_in_sign=int(np.sum((x[i]>1.)!=(Y[i]>1.)))))
  assert err.max()<(5e-5 if name=='CUDA32' else 1e-9)
 for th in [1,16]:
  for k in range(6):
   y,t=pool.run(a,threads=th)
   if k:times.append(dict(path='AVX512_'+str(th),n=n,trial=k,host_ms=t*1000,kernel_ms=np.nan))
  verify('AVX512_'+str(th),y)
 for one in [False,True]:
  z=GPU(dev,geo,n,single=one)
  try:
   y,t,c=z.run(a,4)
   code='CUDA32' if one else 'CUDA64'
   for k in range(5):
    y,t,c=z.run(a)
    times.append(dict(path=code,n=n,trial=k+1,host_ms=t*1000,kernel_ms=c*1000))
   verify(code,y)
  finally:z.close()
 save(pd.DataFrame(audit),'device_precision')
 tt=pd.DataFrame(times);save(tt,'device_timing')
 print(tt.groupby('path')[['host_ms','kernel_ms']].median(),flush=True)
 return dict(cpu=cpu_id(),gpu_before=smi(),graphics=dev.name,sm=dev.sm,nvrtc=dev.rtver,compile=dev.stats,zmm=pool.n512,cpu_binary_sha256=pool.sha)
def detail(j,seed,x,F):
 out=[]
 for i,name in enumerate(PLUS+['delta','small_scale']):
  t=F[i] if i<8 else (F[0]-F[4] if i==8 else np.minimum(.01/F[5],np.deg2rad(2)/F[6]))
  r=np.quantile(t,[0.,.025,.5,.975,1.])
  out.append(dict(geometry=j,seed=seed,metric=name,n=len(t),lo=r[0],q025=r[1],median=r[2],q975=r[3],hi=r[4],mean=np.mean(t),sd=np.std(t)))
 flags={'gain':F[0]>1,'native':F[1]>1,'equal':F[2]>1,'fused_flips':(F[0]>1)!=(F[4]>1),'mass_flips':(F[0]>1)!=(F[1]>1),'local_worse':(F[0]>1)&(F[3]>1),'joint_win':(F[0]>1)&(F[3]<1),'over_005':abs(F[0]-F[4])>.05,'ge_1pct':(F[5]<=1)&(F[6]<=np.deg2rad(2)*100)}
 samples=[]
 for idx in [np.argmax(F[0]-F[4]),np.argmin(F[0]-F[4]),np.argmax(F[0]),np.argmin(F[0])]:
  sample=dict(geometry=j,seed=seed,idx=int(idx))
  sample.update({k:v for k,v in zip(factors().name,x[:,idx])})
  sample.update({'out_'+k:v for k,v in zip(PLUS,F[:,idx])})
  samples.append(sample)
 return out,dict(geometry=j,seed=seed,n=x.shape[1],**{k:int(v.sum())for k,v in flags.items()}),samples
def main():
 import argparse
 parser=argparse.ArgumentParser()
 parser.add_argument('--accelerate',action='store_true')
 parser.add_argument('--power',type=int,default=16)
 parser.add_argument('--reps',type=int,default=4)
 parser.add_argument('--tag',type=str,default='')
 args=parser.parse_args();fast=args.accelerate
 n=2**args.power;seeds=[31811+3001*j for j in range(args.reps)]
 headers=factors().name.tolist()
 meta=dict(N=n,seeds=seeds,frames=GEOS,accelerated=fast,evaluations=n*18*len(seeds)*len(GEOS))
 if fast:
  from hardware import SIMD,Device,GPU,smi
  dev=Device();pool=SIMD(geometry(0),16)
  info=timing(dev,pool)
 rows=[];dists=[];counts=[];ex=[];err=[];audit=[]
 try:
  for j in GEOS:
   g=geometry(j);native_err=0.;t0=time.perf_counter()
   if fast:
    gpu=GPU(dev,g,n);pool.geom=g
   try:
    def predict(x):
     nonlocal native_err
     if fast:
      y,ht,kt=gpu.run(x)
      u,ct=pool.run(x)
      native_err=max(native_err,np.max(abs(u-y)/np.maximum(abs(y),1.e-13)))
      return y
     return portable(x,g)
    for seed in seeds:
     a,b=points(seed,args.power)
     ya=predict(a);yb=predict(b)
     # Independent dense rotation solve for 64 A rows of each replicate.
     z=np.column_stack([full_reference(t,j)for t in a[:,:64].T])
     diff=np.max(abs(z-ya[:,:64])/np.maximum(abs(z),1.e-7),axis=1)
     for i,x in enumerate(diff):audit.append(dict(geometry=j,seed=seed,n=64,metric=PLUS[i],max_scaled=x,max_abs=abs(z[i]-ya[i,:64]).max()))
     assert np.allclose(z,ya[:,:64],rtol=1.e-7,atol=2.e-10)
     d,c,u=detail(j,seed,a,ya);dists.extend(d);counts.append(c);ex.extend(u)
     A=estimands(ya);B=estimands(yb)
     var=np.hstack([A,B]).var(axis=1,ddof=1)
     for k,key in enumerate(headers):
      xx=a.copy();xx[k]=b[k]
      v=estimands(predict(xx))
      total=((A-v)**2).mean(axis=1)/(2*var)
      first=1-((B-v)**2).mean(axis=1)/(2*var)
      for y,f,t,yvar in zip(NAMES,first,total,var):
       rows.append(dict(geometry=j,seed=seed,metric=y,factor=key,first=f,total=t,variance=yvar))
     print('block',j,seed,'n',n,'above 1',c['gain'],'mass flips',c['mass_flips'],'delta >.05',c['over_005'],'seconds',round(time.perf_counter()-t0,2),flush=True)
    assert native_err<1.e-9
    err.append(dict(geometry=j,n=n*18*len(seeds),max_device_gap=native_err if fast else np.nan,elapsed=time.perf_counter()-t0,gpu_host_s=gpu.t if fast else np.nan,gpu_kernel_s=gpu.kernel if fast else np.nan))
   finally:
    if fast:gpu.close()
 finally:
  if fast:
   info.update(threads_seen=len(pool.used),vector_blocks=pool.blocks,smi_after=smi())
   pool.close();dev.close()
   write('devices'+args.tag,info)
 de=pd.DataFrame(rows)
 s=de.groupby(['geometry','metric','factor']).agg(first=('first','mean'),total=('total','mean'),sd_first=('first','std'),sd_total=('total','std'),min_total=('total','min'),max_total=('total','max')).reset_index()
 for a,name in [(de,'sobol_blocks'),(s,'sobol'),(dists,'sweep_quantiles'),(counts,'sweep_counts'),(ex,'sweep_witness'),(err,'sweep_time'),(audit,'dense_check')]:
  save(pd.DataFrame(a),name+args.tag)
 write('sweep_info'+args.tag,meta)
if __name__=='__main__'and '--check'not in sys.argv:main()
