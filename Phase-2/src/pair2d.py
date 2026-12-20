"""Independent 2D quadratic triangular benchmark on the two measured silhouettes.
No solid stiffness matrix or face loads reused. Plane stress or plane strain.
"""
from fragment import *
from scipy.sparse.linalg import splu
from skfem import MeshTri,Basis,ElementVector,ElementTriP2,asm
from skfem.models.elasticity import linear_elasticity
def plane(n,bond,v,mode,flip=False):
 xyz,cells,F,foot=geometry(n=n,vertical=v,bond=bond)
 ids=np.where(np.isclose(xyz[:,1],-.020))[0]
 pts=xyz[ids][:,[0,2]];index=np.full(len(xyz),-1)
 index[ids]=np.arange(len(ids))
 q=index[cells[:,[0,4,5,1]]];q=q[q.min(axis=1)>=0]
 if flip:q=np.roll(q,1,axis=1)
 t=np.vstack([q[:,[0,1,2]],q[:,[2,3,0]]])
 mesh=MeshTri(pts.T.copy(),t.T.copy())
 basis=Basis(mesh,ElementVector(ElementTriP2()))
 mu=1/2.6;la=.3/.91 if mode=='stress' else .3/(1.3*.4)
 K=asm(linear_elasticity(la,mu),basis)
 z=pts[:,1];x=pts[:,0]
 dof=basis.get_dofs(lambda p: np.abs(p[1])<1.e-9).all()
 free=np.setdiff1d(np.arange(K.shape[0]),dof)
 L=np.zeros((K.shape[0],6))
 edges=mesh.boundary_facets()
 for i,j in enumerate(edges):
  a,b=mesh.facets[:,j]
  for k,(u,w)in enumerate(BANDS.values()):
   top=(720-u)*.1/214*v;bot=(720-w)*.1/214*v
   if np.min(z[[a,b]])+1e-9<bot or np.max(z[[a,b]])-1e-9>top:continue
   if max(x[a],x[b])<-.105:side=0
   elif min(x[a],x[b])>.087:side=1
   else:continue
   f=abs(z[b]-z[a])/(top-bot)*(2*side-1)
   mid=basis.facet_dofs[0,j]
   L[[basis.nodal_dofs[0,a],mid,basis.nodal_dofs[0,b]],2*k+side]+=f*np.array([1,4,1])/6.
 assert np.allclose(L.sum(0),[-1,1]*3),L.sum(0)
 A=K[free][:,free].tocsc()
 U=np.zeros_like(L)
 U[free]=splu(A,permc_spec='COLAMD').solve(L[free])
 C=L.T@U/(E*.04)
 Rr=K@U-L
 err=abs(Rr[free]).max()
 assert err<1e-7
 out=[]
 for j in range(6):
  d=np.arange(j//2*2,j//2*2+2);other=1-j%2
  roots=dof[(basis.doflocs[0,dof]>0)==other]
  rx=Rr[roots[roots%2==0],j].sum()
  out.append(dict(level=n,side='R'if j%2 else'L',band=list(BANDS)[j//2],vertical=v,mode=mode,slant=int(flip),bond=bond,dof=K.shape[0],cells=mesh.nelements,resid=err,fixed=C[j,j],far_shear=-rx/(2*(j%2)-1),energy_pair=C[d][:,d].sum()/C.diagonal()[d].sum()))
 return out
def main():
 if '--single'in sys.argv:
  print(plane(1,1.,1.,'stress')[0]);return
 base=[(n,b,v,m,f)for n,b,v,m,f in product([1,2,3],[0.,1.],[1.,.4],['stress','strain'],[False,True])]
 out=[r for args in base for r in plane(*args)]
 df=pd.DataFrame(out);ix=['level','side','band','vertical','mode','slant']
 a=df[df.bond==0].set_index(ix)
 u=df[df.bond==1].join(a.fixed.rename('slit'),on=ix)
 u['fixed_fraction']=u.fixed/u.slit
 save(df,'K_P2');save(u,'K_P2_ratio')
 print(u.query('level==3 and vertical==1 and band=="middle"')[['mode','slant','side','fixed_fraction','far_shear']].round(5).to_string(index=False))
if __name__=='__main__':main()
