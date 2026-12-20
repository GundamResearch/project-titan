"""Curvilinear H27 comparison. Variable Jacobian. No cell-averaged stiffness."""
from fragment import *
from prism import shape_data
def quadratic(xyz,cells,nu):
 la=nu/((1+nu)*(1-2*nu));mu=.5/(1+nu)
 Q,W,D=shape_data()
 volume=0.;low=np.inf;high=0.
 d=(cells[:,:,None]*3+np.arange(3)).reshape(-1,81).astype('i')
 data=np.zeros((len(cells),81,81))
 for start in range(0,len(cells),120):
  sl=slice(start,start+120);x=xyz[cells[sl]]
  # natural rows, global columns
  J=D@x[:,None,:,:]
  det=np.linalg.det(J);assert np.all(det>0)
  low=min(low,det.min());high=max(high,det.max())
  weights=det*W
  volume+=weights.sum()
  A=(np.linalg.inv(J)@D).transpose(0,1,3,2).reshape(len(x),27,81)
  t=((A.transpose(0,2,1)*weights[:,None,:])@A).reshape(len(x),27,3,27,3)
  b=la*t+mu*t.transpose(0,1,4,3,2)
  m=mu*np.einsum('niaja->nij',t)
  for k in range(3):b[:,:,k,:,k]+=m
  data[sl]=b.reshape(-1,81,81)
 K=coo_matrix((data.ravel(),(np.repeat(d,81,axis=1).ravel(),np.tile(d,(1,81)).ravel())),shape=(xyz.size,xyz.size)).tocsr()
 return K,dict(volume_m3=volume,jac_min=low,jac_ratio=high/low)
def quad(case):return process(case,order=2,assembler=quadratic)
def main():
 tasks=[(n,720,40.,v,bond,0.,214.)for n,v,bond in product([0,1,2,3],[1.,.4],[0.,1.]) if v==1 or n<3]
 if '--pilot'in sys.argv:tasks=tasks[:2]
 records=batch(quad,tasks,'quad',2)
 d=pd.DataFrame([r for row in records for r in row]);q=compare(d)
 sel=q.query('vertical==1 and band=="middle"')
 print(sel[['level','side','cells','dof','fixed_fraction','floating_fraction','release_z_fraction','only_vertical_fraction','far_shear','far_moment','couple']].round(5).to_string(index=False))
 if '--pilot'in sys.argv:return
 save(d,'K_quadratic');save(q,'K_Q2_ratio')
if __name__=='__main__':main()
