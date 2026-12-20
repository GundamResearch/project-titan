"""Independent multiple-tetrahedron solves of the oblique solid outline case.
Construct the mapped mesh in Cartesian space, integrate physical traction
on individual facets and couple ALL interior dofs with rank-one ties. Use
positions and deflections assembled by work. No silhouette solver imports.
"""
from tetra_chain import *
from scipy.sparse import vstack
from scipy.spatial.transform import Rotation
def assemble(row,lev):
 nx,ny,dz=[(3,2,.023),(4,3,.016),(6,3,.012)][lev]
 nz=max(10,int(5*np.ceil(row.h/(5*dz))))
 grid=MeshTet.init_tensor(np.linspace(-row.a/2,row.a/2,nx+1),np.linspace(-.020,.020,ny+1),np.linspace(0,row.h,nz+1))
 grid.p[0]+=grid.p[2]*row.slope
 ed=ElementVector(ElementTetP2());basis=Basis(grid,ed,intorder=3)
 C=asm(linear_elasticity(*lame_parameters(9.8e9,.3)),basis)
 bot=basis.get_dofs(lambda x:np.isclose(x[2],0.)).all()
 free=basis.complement_dofs(bot)
 pos=[];W=[]
 for end in [-1.,1.]:
  faces=grid.facets_satisfying(lambda x: (x[2]>.8*row.h)&np.isclose(x[0]-row.slope*x[2],end*row.a/2),boundaries_only=True)
  fb=FacetBasis(grid,ed,facets=faces,intorder=3);area=fb.dx.sum()
  assert np.isclose(area,row.h*.008*np.hypot(1,row.slope),atol=1e-12,rtol=1e-9)
  xyz=np.sum(fb.global_coordinates()*fb.dx,axis=(1,2))/area
  pos.append(xyz+[row.x,0.,row.z])
  for i in (0,2):
   e=np.zeros((3,)+fb.dx.shape);e[i]=1./area
   w=asm(traction,fb,e=e);assert abs(w.sum()-1.)<1e-10
   W.append(w[free])
 return C[free][:,free],csc_matrix(np.column_stack(W)),np.stack(pos)
def chain(group,centers,lev):
 mat=[];B=[];vec=[]
 for row in group.itertuples():
  C,w,p=assemble(row,lev)
  mat.append(C);B.append(w);vec.append(p)
 A=block_diag(mat,format='csc');W=block_diag(B,format='csc')
 U=[];arms=[];factors=[]
 for i,center in enumerate(centers):
  a,b=vec[i][1],vec[i+1][0]
  # Central length derivative using exact finite rotations of the distal material point
  def gap(e):
   return np.linalg.norm(Rotation.from_rotvec([0,e,0]).apply(b-center)+center-a)
  e=2e-6
  arms.append((gap(e)-gap(-e))/(2*e));factors.append(540e3/gap(0))
  u=(b-a)/gap(0)
  v=np.zeros(4*len(vec));v[i*4+2:i*4+6]=np.r_[-u[::2],u[::2]];U.append(v)
 D=csc_matrix(U)@W.T;R=np.diag(arms);T=diags(factors)
 G=A+D.T@T@D;F=-(D.T@T@R)
 lu=splu(G.tocsc(),permc_spec='MMD_AT_PLUS_A');disp=lu.solve(F)
 resid=abs(G@disp-F).max()/abs(F).max();ext=R+D@disp
 energy=disp.T@(A@disp)+ext.T@(T@ext)
 torque=R.T@(T@ext)
 err=np.linalg.norm(energy-torque)/np.linalg.norm(torque)
 assert err<2e-6 and resid<2e-6
 return energy,dict(unknowns=len(disp),energy_rel=err,residual=resid)
def run():
 p=pd.read_csv(DATA/'outline_jobs.csv').query('case=="outline" and level==1')
 m=pd.read_csv(DATA/'mount_route.csv').query('1<=guide<=10')[['x','z']].to_numpy()
 j=(m[1:]+m[:-1])/2
 refs=pd.read_csv(RES/'outline_patterns.csv').query('case=="outline" and level==1 and strips==1 and rule=="area"').sort_values('pattern')
 centers=np.insert(j,1,0.,axis=1)
 rec=[];checks=[]
 S=np.sin(np.pi*np.outer(np.arange(1.,10.),np.arange(1.,10.))/10.)/np.sqrt(5)
 for le in range(3):
  vec=[]
  for h,key in enumerate(('low','high')):
   q,info=chain(p.query('route==@key').sort_values('guide'),centers,le)
   a=np.diag(S.T@q@S);vec.append(a)
   checks.append(dict(refinement=le,route=key,**info,max_relative=float(abs(a/refs['k_'+key+'_Nm_rad']-1).max())))
   print(checks[-1],flush=True)
  for i,w in enumerate(vec[1]/vec[0]):
   ref=refs.gain.to_numpy()[i]
   rec.append(dict(refinement=le,pattern=i+1,ratio_tet=w,ratio_h27=ref,error_relative=abs(w/ref-1)))
 csvout(pd.DataFrame(rec),RES/'outline_independent.csv');csvout(pd.DataFrame(checks),RES/'outline_solver_audit.csv')
if __name__=='__main__':run()