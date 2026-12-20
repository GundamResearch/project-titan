"""Minimal CUDA Driver + NVRTC binding and native SIMD loader.
No administrator changes. Compiled files stay in the ephemeral work directory.
"""
from pathlib import Path
from sections import R as ROOT,OUT,O as RES
import os,hashlib
def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
for key,leaf in [('ZIG_GLOBAL_CACHE_DIR','global'),('ZIG_LOCAL_CACHE_DIR','local')]:
 os.environ[key]=str(OUT/'work'/'zig'/leaf)

import sys,subprocess,ctypes as C,time,threading,numpy as np
from concurrent.futures import ThreadPoolExecutor
P=C.c_void_p;I=C.c_int;U=C.c_size_t
SRC=ROOT/'src/tangent.h';W=OUT/'work';W.mkdir(exist_ok=True,parents=True)
def smi():
 cmd=['nvidia-smi','--query-gpu=name,driver_version,memory.total,memory.used,utilization.gpu,power.draw,temperature.gpu,clocks.sm','--format=csv,noheader']
 return subprocess.run(cmd,capture_output=True,text=True,check=True).stdout.strip()
def cpu_id():
 return subprocess.run(['powershell.exe','-NoProfile','-NonInteractive','-Command','(Get-CimInstance Win32_Processor).Name'],capture_output=True,text=True,check=True).stdout.strip()
def check(ret,s):
 if ret:raise RuntimeError(f'{s} failed ({ret})')
class SIMD:
 def __init__(self,geom,threads=16):
  import capstone as cs
  self.threads=threads
  self.geom=np.ascontiguousarray(geom,dtype='float64')
  p=W/'tangent.dll'
  self.command=[sys.executable,'-m','ziglang','cc','-std=c17','-x','c','-shared','-O3','-march=znver5','-ffp-contract=off','-fno-math-errno',str(SRC),'-o',str(p)]
  subprocess.run(self.command,cwd=ROOT,check=True)
  self.lib=C.CDLL(str(p));f=self.lib.scan512;f.argtypes=[P,P,P,I,I,I];f.restype=I
  a=cs.Cs(cs.CS_ARCH_X86,cs.CS_MODE_64);s=[]
  for i in a.disasm(C.string_at(C.cast(f,P).value,32768),0):
   s.append(i.mnemonic+' '+i.op_str)
   if i.mnemonic=='ret' and len(s)>16:break
  self.n512=sum('zmm' in line for line in s)
  if not any('vdivpd' in line and 'zmm' in line for line in s):raise RuntimeError('Vector division missing')
  (RES/'avx512_listing.txt').write_text('\n'.join(s),encoding='utf8')
  self.pool=ThreadPoolExecutor(threads);self.used=set();self.blocks=0;self.sha=digest(p)
 def run(self,x,threads=None):
  assert x.flags.c_contiguous and x.dtype==np.float64 and x.shape[0]==16
  n=x.shape[1];j=threads or self.threads
  assert n%(8*j)==0
  out=np.empty((8,n))
  barrier=threading.Barrier(j) if j>1 else None
  def worker(i):
   if barrier is not None:barrier.wait(timeout=30)
   k=self.lib.scan512(x.ctypes.data,self.geom.ctypes.data,out.ctypes.data,n,i*(n//j),(i+1)*(n//j))
   assert k==n//j//8
   return (threading.get_native_id(),k)
  t=time.perf_counter()
  resp=list(self.pool.map(worker,range(j))) if j>1 else [worker(0)]
  dt=time.perf_counter()-t
  if j>1:self.used|={x[0]for x in resp}
  self.blocks+=sum(x[1]for x in resp)
  return out,dt
 def close(self):self.pool.shutdown()
class Device:
 def __init__(self):
  self.driver=C.WinDLL('nvcuda.dll')
  self.call('cuInit',0);self.device=I();self.call('cuDeviceGet',C.byref(self.device),0)
  name=C.create_string_buffer(200);self.call('cuDeviceGetName',name,200,self.device)
  self.name=name.value.decode()
  a=I();b=I();self.call('cuDeviceComputeCapability',C.byref(a),C.byref(b),self.device)
  self.sm=str(a.value)+str(b.value)
  self.context=P();self.call('cuDevicePrimaryCtxRetain',C.byref(self.context),self.device);self.call('cuCtxSetCurrent',self.context)
  rt=next(Path(sys.prefix).glob('Lib/site-packages/nvidia/cu*/bin/**/nvrtc64*.dll'))
  self.dlldir=os.add_dll_directory(str(rt.parent))
  # NVRTC delay-loads builtins by base name. Bind the wheel's DLL explicitly,
  # so a clean process can compile without an inherited CUDA Toolkit PATH.
  self.builtins=C.WinDLL(str(next(rt.parent.glob('nvrtc-builtins64_*.dll'))))
  self.rtc=C.WinDLL(str(rt))
  check(self.rtc.nvrtcVersion(C.byref(a),C.byref(b)),'nvrtcVersion')
  self.rtver=f'{a.value}.{b.value}'
  self.code={};self.stats={}
 def call(self,f,*args):
  v=getattr(self.driver,f)(*args)
  if v:
   msg=C.c_char_p();self.driver.cuGetErrorString(v,C.byref(msg))
   raise RuntimeError(str((f,v,msg.value)))
 def compile(self,single=False):
  if single in self.code:return self.code[single]
  prog=P();src=SRC.read_bytes()
  check(self.rtc.nvrtcCreateProgram(C.byref(prog),src,b'scan_kernel.cu',0,None,None),'nvrtcCreateProgram')
  opts=[b'--std=c++17',('--gpu-architecture=sm_'+self.sm).encode(),b'--fmad=false']
  if single:opts.append(b'-DSINGLE')
  status=self.rtc.nvrtcCompileProgram(prog,len(opts),(C.c_char_p*len(opts))(*opts))
  n=U();self.rtc.nvrtcGetProgramLogSize(prog,C.byref(n))
  msg=C.create_string_buffer(n.value);self.rtc.nvrtcGetProgramLog(prog,msg)
  if status:raise RuntimeError(msg.value.decode(errors='replace'))
  check(self.rtc.nvrtcGetCUBINSize(prog,C.byref(n)),'nvrtcGetCUBINSize')
  cubin=C.create_string_buffer(n.value)
  check(self.rtc.nvrtcGetCUBIN(prog,cubin),'nvrtcGetCUBIN')
  check(self.rtc.nvrtcDestroyProgram(C.byref(prog)),'destroy program')
  mod=P();function=P();self.call('cuModuleLoadData',C.byref(mod),cubin);self.call('cuModuleGetFunction',C.byref(function),mod,b'scan')
  reg=I();self.call('cuFuncGetAttribute',C.byref(reg),4,function)
  self.stats['float' if single else 'double']=dict(options=[s.decode() for s in opts],bytes=n.value,sha256=hashlib.sha256(cubin.raw).hexdigest(),registers=reg.value)
  self.code[single]=(mod,function)
  return mod,function
 def malloc(self,n):
  p=P();self.call('cuMemAlloc_v2',C.byref(p),U(n));return p
 def free(self,p):self.call('cuMemFree_v2',p)
 def upload(self,addr,arr):self.call('cuMemcpyHtoD_v2',addr,P(arr.ctypes.data),U(arr.nbytes))
 def close(self):
  for module,func in self.code.values():self.call('cuModuleUnload',module)
  self.call('cuDevicePrimaryCtxRelease_v2',self.device);self.dlldir.close()
class GPU:
 def __init__(self,dev,geom,nmax,single=False):
  self.dev=dev;self.single=single
  self.module,self.f=dev.compile(single)
  self.dtype=np.float32 if single else np.float64
  self.geom=np.ascontiguousarray(geom,dtype=self.dtype)
  self.capacity=nmax;item=self.geom.itemsize
  self.g=dev.malloc(self.geom.nbytes);dev.upload(self.g,self.geom)
  self.x=dev.malloc(nmax*16*item);self.y=dev.malloc(nmax*8*item)
  self.e1=P();self.e2=P()
  for e in (self.e1,self.e2):dev.call('cuEventCreate',C.byref(e),0)
  self.samples=0;self.t=0.;self.kernel=0.
 def run(self,x,repeats=1):
  n=x.shape[1];assert n<=self.capacity and x.shape[0]==16
  inp=np.ascontiguousarray(x,dtype=self.dtype);y=np.empty((8,n),dtype=self.dtype)
  dev=self.dev;N=I(n);params=(P*4)(*[C.addressof(i)for i in [self.x,self.g,self.y,N]])
  t=time.perf_counter();dev.upload(self.x,inp)
  dev.call('cuEventRecord',self.e1,None)
  for _ in range(repeats):
   dev.call('cuLaunchKernel',self.f,(n+127)//128,1,1,128,1,1,0,None,params,None)
  dev.call('cuEventRecord',self.e2,None);dev.call('cuEventSynchronize',self.e2)
  ms=C.c_float();dev.call('cuEventElapsedTime',C.byref(ms),self.e1,self.e2)
  dev.call('cuMemcpyDtoH_v2',P(y.ctypes.data),self.y,U(y.nbytes))
  sec=time.perf_counter()-t;self.samples+=n*repeats;self.kernel+=ms.value*.001;self.t+=sec
  return y,sec,ms.value*.001/repeats
 def close(self):
  for a in [self.g,self.x,self.y]:self.dev.free(a)
  for e in (self.e1,self.e2):self.dev.call('cuEventDestroy_v2',e)
