"""Write the unsimplified elastic work matrices used by the independent DP."""
from allocation import *
if __name__=='__main__':
 mat=build(schedules())
 inputs={}
 for j,n,m in schedules():
  a,b=[system(j,n,f,m,mat)for f in (.4,1.)]
  for suffix,t in zip(('short','high'),(a,b)):
   z=fixed(t,t['grid'],EA*b['L'][:,-1])
   inputs[f'f{j}_n{n}_m{m}_{suffix}']=z['Q']
 np.savez_compressed(PROD/'layout_costs.npz',**inputs)
