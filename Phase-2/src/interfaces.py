"""X. Coincident grids can join completely separate parts. No tissue diagnosis.
Test graph and 3-D elasticity on a deliberately tied single grid, UFSM 0035.
"""
from south import *
from scipy.spatial import cKDTree
from scipy.ndimage import label
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import cg
import os,time
def contact(vals):
 # count face-sharing between labels in the same 6-connected material island.
 t=vals
 pairs=np.zeros((4,4),dtype='i8')
 for ax in range(3):
  a=np.moveaxis(t,ax,0)
  x=a[:-1];y=a[1:]
  hit=(x!=y)&(x*y>0)
  np.add.at(pairs,(x[hit],y[hit]),1)
 return pairs+pairs.T
def make(t,parts,n,phase):
 p,kept,grid=cast(t,n,phase)
 sub=np.stack([cast(u,n,phase,domain=t)[2] for u in parts])
 assert np.array_equal(sub.sum(0)%2==1,grid)
 nall=sub.sum(0)
 assert nall.max()<=2
 r=1+sub.argmax(0)
 count=dict(n=n,phase=phase,pitch=p['pitch'],all_volume=p['all_fraction'],kept=p['retained'],cells=p['cells'],overlap_cells=int((nall>1).sum()),volume_union=(nall>0).sum()*p['pitch']**3/t.volume)
 tops=np.array([(s&kept).sum()/s.sum()for s in sub])
 p=contact(r*kept)
 crossing=0
 for i,j in [(0,1),(1,2),(0,2)]:
  count[f'faces{i+1}{j+1}']=int(p[i+1,j+1])
  count[f'double{i+1}{j+1}']=int(np.sum(sub[i]&sub[j]))
  if j==2:crossing+=p[i+1,j+1]
 count.update(min_retained=tops.min(),term_area=crossing*count['pitch']**2,has_faces=bool(crossing>0))
 k=np.arange(kept.shape[1])[None,:,None]+.5
 a=kept&(r==1)&(k<=kept.shape[1]*.20)
 b=kept&(r==3)&(k>=kept.shape[1]*.90)
 assert np.any(a)and np.any(b)
 # With unique material ownership, neither the fixed cells nor the loaded cells straddle a label.
 assert not ((nall>1)&(a|b)).any()
 return count,kept,r*kept,a,b
def graph(mask,src,dst,n):
 import pyamg
 np.random.seed(6105)
 ids=np.full(mask.shape,-1,int);ids[mask]=np.arange(mask.sum())
 ij=[]
 for ax in range(3):
  k=np.moveaxis(ids,ax,0);u=k[1:];v=k[:-1];t=(u>=0)&(v>=0)
  ij.append(np.stack([u[t],v[t]]))
 u,v=np.hstack(ij)
 degree=np.bincount(np.r_[u,v],minlength=mask.sum())
 m=np.arange(mask.sum())
 k=coo_matrix((np.r_[degree,-np.ones(2*len(u))],(np.r_[m,u,v],np.r_[m,v,u]))).tocsr()
 a=src[mask];b=dst[mask]
 free=~(a|b)
 q=np.zeros(len(m));q[b]=1.
 L=k[free,:][:,free].tocsr()
 B=-(k@q)[free]
 pre=pyamg.smoothed_aggregation_solver(L,max_coarse=50).aspreconditioner()
 x,r=cg(L,B,M=pre,rtol=2.e-11,maxiter=300)
 assert r==0
 q[free]=x
 force=k@q
 excess=max(0.,q.max()-1.,-q.min())
 err=abs(force[a].sum()+force[b].sum())/force[b].sum()
 assert excess<1.e-9 and err<1.e-7
 return dict(graph_conductance=force[b].sum()/n,graph_error=err,graph_balance=abs(q@force-force[b].sum())/force[b].sum(),free_cells=int(free.sum()))
def elasticity(mask,labels,a,b,n,c):
 from support3d import connect,assemble,solve
 np.random.seed(6105)
 dx=np.ones(3)/n
 elem,x,e=connect(mask,dx)
 fixed=np.zeros(len(x),bool);fixed[e[a[mask]].ravel()]=True
 src=e[b[mask]].ravel()
 assert not fixed[src].any()
 K=assemble(e,x,dx)
 F=np.zeros((len(x),3,3));p=np.bincount(src,minlength=len(x))/len(src)
 F[:,0,0]=p;F[:,1,1]=p;F[:,2,2]=p
 T=F.reshape(-1,3)
 A,z=solve(K,x,T,'chol'if (~fixed).sum()*3<110000 else True,fix=fixed)
 # Topology-preserving counterfactual: duplicate all interlabel nodes, so the third component
 # has no prescribed displacements. Rigid translations are explicit null-vectors.
 body=mask&(labels==3)
 a3,y3,c3=connect(body,dx)
 K3=assemble(c3,y3,dx)
 Q=np.tile(np.eye(3),(len(y3),1))
 assert np.max(abs(K3@Q))<1.e-11 and not np.any(body&a)
 top=c3[b[body]].ravel()
 force3=np.repeat(np.bincount(top,minlength=len(y3))/len(top),3)[:,None]*Q
 assert np.allclose(Q.T@force3,np.eye(3))
 # Discrete virtual work against a unit translation gives 1 for the applied load but 0 for internal forces.
 return dict(n=n,phase=c['phase'],pitch=c['pitch'],shared_DOF_nodes=len(np.intersect1d(e[(labels[mask]==3)].ravel(),e[(labels[mask]!=3)].ravel())),
  null_error=np.max(abs(K3@Q)),unopposed_force=np.min(np.diag(Q.T@force3)),ml=A[0,0],ap=A[1,1],dv=A[2,2],**z)
def main():
 t=read(705)
 parts=sorted(t.split(only_watertight=False,repair=False),key=lambda u:u.bounds.mean(0)[1])
 desc=[];adj=[];fe=[]
 for i,u in enumerate(parts):
  assert u.is_volume
  tree=cKDTree(u.vertices)
  for j,v in enumerate(parts[i+1:],i+1):
   d=tree.query(v.vertices)[0]
   desc.append(dict(first=i+1,second=j+1,vertex_upper_distance=d.min(),vol_first=u.volume,vol_second=v.volume))
 for n,ph in [(40,0.),(56,0.),(76,0.),(96,0.),(76,.30),(128,0.),(160,0.)]:
  count,m,l,a,b=make(t,parts,n,ph)
  print(n,ph,'double cells',count['overlap_cells'],'connected faces',count['faces13'],count['faces23'],'min held',count['min_retained'],flush=True)
  if n<=96:count.update(**graph(m,a,b,n))
  if n<=76:
   val=elasticity(m,l,a,b,n,count)
   fe.append(val)
   print('tied',n,val['dof'],round(val['dv'],3),'released force',val['unopposed_force'],flush=True)
  adj.append(count)
 save(pd.DataFrame(desc),'X_pairs')
 save(pd.DataFrame(adj),'X_grid')
 save(pd.DataFrame(fe),'X_fe')
if __name__=='__main__':main()
