"""Aggregate, read-only resource counters for portable replay. Values in MiB."""
import sys
import psutil
def sample():
 v=psutil.virtual_memory()
 z=dict(available_MiB=int(v.available//2**20),total_MiB=int(v.total//2**20))
 if sys.platform=='win32':
  import ctypes as c
  class Perf(c.Structure):
   _fields_=[('cb',c.c_uint32)]+[(s,c.c_size_t)for s in 'CommitTotal CommitLimit CommitPeak PhysicalTotal PhysicalAvailable SystemCache KernelTotal KernelPaged KernelNonpaged PageSize'.split()]+[(s,c.c_uint32)for s in 'HandleCount ProcessCount ThreadCount'.split()]
  p=Perf()
  if c.windll.psapi.GetPerformanceInfo(c.byref(p),c.sizeof(p)):
   z.update(commit_free_MiB=int((p.CommitLimit-p.CommitTotal)*p.PageSize//2**20),nonpaged_pool_MiB=int(p.KernelNonpaged*p.PageSize//2**20))
 return z
# The largest observed sparse LU worker reserved about 4.3 GiB of commit,
# despite less than 1 GiB resident. Protect both physical and commit headroom.
def workers(stage,state,requested=12):
 cap=max(1,min(int(requested),12))
 ram=state['available_MiB']
 commit=state.get('commit_free_MiB',ram)
 if stage in {'faces','alignment','silhouette','bilateral','solid','budget'}:
  return max(1,min(cap,(commit-5632)//4900,(ram-3800)//1200))
 if stage in {'bilateral_tet','rest_tet'}:
  return max(1,min(cap,(commit-5120)//2600,(ram-3600)//1300))
 return max(1,min(cap,(commit-4400)//780,(ram-3500)//520))
if __name__=='__main__':print(sample())