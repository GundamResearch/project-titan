"""Scrambled Sobol sampling, Jansen variance estimators and hardware acceptance.
Design fractions are not probabilities for the extinct animal.
"""
from __future__ import annotations
import os,time,json,sys,subprocess,threading,platform
import numpy as np,pandas as pd
from scipy.stats import qmc
from mechanics import *
from paths import *
# Independent design ranges, no posterior interpretation.
BOUNDS16=dict(capture=(0.,.85),fill=(0.,1.),basal=(.5,.85),axis_shift_m=(-.04,.04),gradient=(-.8,.8),head_scale=(.65,1.35),
 down_N=(0.,7000.),forward_N=(-4000.,4000.),up_accel=(-1.5,2.5),excursion_deg=(.5,8.),fiber_length_ratio=(.35,.85),strain=(.15,.35),root_offset=(.15,.46),base_AP_m=(AP*.75,AP*1.25),width_m=(.02,.07),ridge_factor=(.7,1.3))
OUTS=['force_ratio','muscle_ratio','joint_B_ratio','root_stress_MPa','root_moment_Nm','high_force_N','muscle_saved_kg']
def pack_geom(b):
 m=b['dist'];x=b['nodes'][:,0];z=b['nodes'][:,2];h=b['h0'];dh=b['h1']-h;g=1-2*(x-x.min())/np.ptp(x)
 def w(d):return d[:,1,0]-b['joints'][:,0]*d[:,0,0]
 mat=np.zeros((21,20),dtype=np.float64)
 mat[:,:14]=np.column_stack([np.diff(x),np.diff(z),h[:-1],h[1:],dh[:-1],dh[1:],g[:-1],g[1:],w(m[0]),w(b['bygroup'][0,0]),w(m[1]),w(m[2]-m[0]-m[1]),b['skull'][2]-b['joints'][:,2],b['skull'][0]-b['joints'][:,0]])
 return mat
def reference(b,vals):
 """Use the separate 3D path and cross-product integrator. No flattened kernels."""
 eta,fill,frac,shift,tilt,head,down,fx,up,ang,lf,strain,base,ap,width,ridge=vals
 g=b|dict(nodes=b['nodes']+[0.,0.,shift],joints=b['joints']+[0.,0.,shift],h0=b['h0']-shift,h1=b['h1']-shift)
 x=g['nodes'][:,0];er=np.minimum(1.,eta*(1.+tilt*(1.-2.*(x-x.min())/np.ptp(x))))
 d=b['dist'];core=d[0]+(head-1.)*b['bygroup'][0,0]
 def solve(dis,level):
  F,M=force_moment(g,dis,(fx,0,-down),(0.,0.,up))
  l=path(g,frac,level);T=np.maximum(0,M[:,1])/l['r']
  F,B=tension_reactions(l,T,g['nodes'],base*g['h0'])
  _,J=tension_reactions(l,T,g['nodes'],0.)
  L=np.maximum(np.diff(x)*lf,l['r']*np.deg2rad(ang)/strain);kg=(T*L).sum()*1060/300000
  stress=(abs(B[:,1])/(.7*ap**2*width/6)+abs(F[:,2])/(.7*ap*width))*1e-6
  return T.max(),kg,abs(J[1:-1,1]).max(),stress[1:-1].max(),abs(B[1:-1,1]).max()
 lo=solve(core,0.);hi=solve(core+ridge*d[1]+fill*(d[2]-d[0]-d[1]),er)
 return [hi[0]/lo[0],hi[1]/lo[1],hi[2]/lo[2],hi[3],hi[4],hi[0],lo[1]-hi[1]]
def sample(exp,seed):
 limits=np.array(list(BOUNDS16.values()))
 f=qmc.Sobol(32,scramble=True,seed=seed).random_base2(exp)
 ll=np.tile(limits,(2,1));f=qmc.scale(f,ll[:,0],ll[:,1])
 return np.ascontiguousarray(f[:,:16].T),np.ascontiguousarray(f[:,16:].T)
def compare(name,pred,true):
 assert np.isfinite(pred).all() and np.isfinite(true).all()
 out=[]
 for label,a,t in zip(OUTS,pred,true):
  err=abs(a-t)
  out.append(dict(pair=name,metric=label,N=len(a),max_abs=err.max(),median_abs=np.median(err),rms=np.sqrt(np.mean(err**2)),max_abs_div_max_true=err.max()/max(abs(t).max(),1e-18),threshold_mismatches=int(np.sum((a>1)!=(t>1))) if label.endswith('_ratio') else int(np.sum((a>100)!=(t>100)))if label=='root_stress_MPa' else int(np.sum((a>0)!=(t>0)))))
 return out
def timed_run(b,dev,cpu,geom,gpu,small,x):
 from accelerators import smi,cpu_id
 stats=[];baseline=smi()
 # warm-up
 for f in [cpu,gpu,small]:f.run(x)
 for repeat in range(7):
  for n in [1,16]:
   a,dt=cpu.run(x,threads=n)
   stats.append(dict(mode='AVX512_'+str(n),repetition=repeat,N=x.shape[1],wall_s=dt,kernel_s=None))
  for mode,driver in [('CUDA_FP64',gpu),('CUDA_FP32',small)]:
   ans,dt,k=driver.run(x)
   stats.append(dict(mode=mode,repetition=repeat,N=x.shape[1],wall_s=dt,kernel_s=k))
   if driver is gpu:dp=ans
   else:fp=ans
  if repeat==0:np.testing.assert_allclose(a,dp,rtol=1e-11,atol=1e-8)
 refs=np.array([reference(b,v)for v in x[:,:256].T]).T
 err=compare('cuda64_vs_simd64',dp,a)+compare('cuda32_vs_simd64',fp,a)+compare('cuda64_vs_reference',dp[:,:256],refs)
 for row in err:assert row['max_abs_div_max_true']<(1e-4 if '32' in row['pair']else 1e-10),row
 # Long enough batch for utilization sampling, with small launches to return control to WDDM.
 traces=[]
 def readstat():traces.append((time.perf_counter(),smi()))
 from concurrent.futures import ThreadPoolExecutor
 with ThreadPoolExecutor(1)as pool:
  t0=time.perf_counter()
  for i in range(12):
   if i%3==0:pool.submit(readstat)
   q,elapsed,k=gpu.run(x,repeats=64)
  t1=time.perf_counter()
 info=dict(utc=utc(),model=dev.name,sm=dev.sm,nvrtc=dev.rtver,kernel=dev.stats,smi_idle=baseline,smi_gpu_load=[[t-t0,msg] for t,msg in traces],smi_probe_s=t1-t0,cpu=cpu_id(),logical=os.cpu_count(),threads_configured=16,threads_seen_total=len(cpu.used),packed_vector_blocks=cpu.blocks,simd_binary_sha=cpu.sha,simd_source_sha=digest(ROOT/'src/scan_kernel.h'),zmm_instructions_body=cpu.n512,python=sys.version,numpy=np.__version__,os=platform.platform(),bench_N=x.shape[1],n_repeats=7)
 csvout(pd.DataFrame(err),RES/'hardware_error.csv')
 df=pd.DataFrame(stats);csvout(df,RES/'hardware_benchmark.csv')
 info['median_s']=df.groupby('mode').wall_s.median().to_dict()
 info['device_only_median_s']=df.dropna().groupby('mode').kernel_s.median().to_dict()
 save_json(RES/'hardware.json',info)
 print(info['median_s'],info['device_only_median_s'],info['smi_gpu_load'])
 print(pd.DataFrame(err).groupby('pair').max_abs_div_max_true.max())
def sensitivity(b,gpu,exponent,reps):
 S=[];quant=[];events=[]
 # paired blocks evaluated with the exact same function and physical row order
 for rep in range(reps):
  seed=177502+rep*127
  x,z=sample(exponent,seed)
  a=gpu.run(x)[0];bb=gpu.run(z)[0]
  assert np.isfinite(a).all() and np.isfinite(bb).all()
  var=np.var(np.hstack([a,bb]),axis=1,ddof=1)
  for j,name in enumerate(BOUNDS16):
   comb=x.copy();comb[j]=z[j]
   c=gpu.run(comb)[0];assert np.isfinite(c).all()
   # hybrid A_Bi replaces only A_i by B_i
   fst=1.-np.mean((bb-c)**2,axis=1)/(2*var);tot=np.mean((a-c)**2,axis=1)/(2*var)
   for metric,s,t in zip(OUTS,fst,tot):
    S.append(dict(replicate=rep,seed=seed,metric=metric,factor=name,S1=s,ST=t))
  for metric,arr in zip(OUTS,a):
   q=np.quantile(arr,[.01,.05,.50,.95,.99])
   quant.append(dict(replicate=rep,metric=metric,p01=q[0],p05=q[1],median=q[2],p95=q[3],p99=q[4]))
  if rep==0:
   # compact full-resolution subset and high-impact counterexamples
   ii=np.unique(np.r_[np.arange(4096),*[np.argmin(j)for j in a],*[np.argmax(j)for j in a]])
   record=pd.DataFrame(np.vstack([x,a])[:,ii].T,columns=list(BOUNDS16)+OUTS)
   record.insert(0,'row',ii);csvout(record,RES/'uncertainty_examples.csv')
  for idx in [exponent-4,exponent-2,exponent]:
   u=a[:,:2**idx]
   events.append(dict(replicate=rep,base2=idx,N=2**idx,less_force=(u[0]<1).mean(),less_mass=(u[1]<1).mean(),more_guide=(u[2]>1).mean(),below100=(u[3]<100).mean(),force_better_mass_worse=((u[0]<1)&(u[1]>1)).mean(),force_better_guide_worse=((u[0]<1)&(u[2]>1)).mean(),force_and_mass_and_screen=((u[0]<1)&(u[1]<1)&(u[3]<100)).mean()))
  print('scramble',rep+1,events[-1],flush=True)
 df=pd.DataFrame(S);csvout(df,RES/'sobol_all.csv')
 agg=df.groupby(['metric','factor'],as_index=False).agg(S1=('S1','mean'),ST=('ST','mean'),S1_sd=('S1','std'),ST_sd=('ST','std'))
 agg=agg.sort_values(['metric','ST'],ascending=[True,False]);csvout(agg,RES/'sobol.csv')
 csvout(pd.DataFrame(events),RES/'design_events.csv');csvout(pd.DataFrame(quant),RES/'design_quantiles.csv')
 save_json(RES/'global_design.json',dict(independent_uniform_design=BOUNDS16,base_exponent=exponent,replicates=reps,seed_rule='177502 + 127 * replicate',calls=2**exponent*reps*(len(BOUNDS16)+2),output_names=OUTS))
 print(agg.groupby('metric').head(3).round(4).to_string(index=False))
def main(exp=17,reps=8):
 from accelerators import Device,GPU,SIMD
 b=read_basis();geom=pack_geom(b)
 cpu=SIMD(geom);dev=Device();m=max(19,exp);gpu=GPU(dev,geom,2**m);fp=GPU(dev,geom,2**m,True)
 try:
  x,z=sample(19,284328)
  timed_run(b,dev,cpu,geom,gpu,fp,x)
  n0=gpu.samples;dt=gpu.t;k0=gpu.kernel;t0=time.perf_counter()
  sensitivity(b,gpu,exp,reps)
  summary=dict(sample_evaluations=gpu.samples-n0,CUDA_wall_s=gpu.t-dt,CUDA_event_s=gpu.kernel-k0,total_s=time.perf_counter()-t0)
  save_json(RES/'scan_speed.json',summary);print(summary)
 finally:fp.close();gpu.close();dev.close();cpu.close()
if __name__=='__main__':main()