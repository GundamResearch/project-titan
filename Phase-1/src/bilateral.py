"""J. Bilateral forces with all displacement components on fitted oblique solids.
Build H27 solids with physical Cartesian gradients and a 3-D constitutive
matrix. Report a true 3-rotation tangent, with empty directions intact.
"""
from silhouette import *
from scipy.linalg import eigvalsh
from scipy.sparse import csc_matrix
import os
# Non-dimensional y limits in the unit parent face, from animal right to left
bands=[(0.,1.),(.05,.25),(.75,.95),(.15,.35),(.65,.85),(.28,.48),(.52,.72)]
placements={'central':(0,),'outer':(1,2),'middle':(3,4),'inner':(5,6)}
def lock_j():
 p=ROOT/'history/freeze_v8/LOCK.json'
 assert digest(p)=='e817b4e2389897050d063b1651fbdbb128a019ac462c7b77df15552036b93553'
 for k,v in read_json(p)['files'].items():assert digest(p.parent/k)==v
def solve_3d(job):
 i,bar,level=job
 nx,ny,dz,m=[(3,2,.026,6),(5,4,.015,10),(6,5,.012,13)][level]
 nz=max(m,int(np.ceil(bar.h/dz)))
 idx=np.arange((2*nz+1)*(2*ny+1)*(2*nx+1)).reshape(2*nz+1,2*ny+1,2*nx+1)
 coords=np.stack(np.unravel_index(idx.ravel(),idx.shape),axis=1)[:,::-1]*np.array([bar.a/nx,bar.w/ny,bar.h/nz])/2
 coords[:,0]+=coords[:,2]*bar.slope-bar.a/2;coords[:,1]-=bar.w/2
 conn=idx[:-1:2,:-1:2,:-1:2].reshape(-1,1)+idx[:3,:3,:3].ravel()
 dof=(3*conn[:,:,None]+np.arange(3)).reshape(-1,81).astype('int32')
 off=idx[0].size*3;sz=idx.size*3
 _,qw,dN=shape_data()
 # Element-level isoparametric map. Validate its determinant against the analytical volume.
 J=dN@coords[conn[0]];det=np.linalg.det(J)
 assert np.isclose(qw@det,bar.h*bar.a*bar.w/len(conn),rtol=1e-11,atol=1e-18)
 grad=np.linalg.solve(J,dN)
 B=np.zeros((27,6,81))
 for k in range(3):B[:,k,k::3]=grad[:,k,:]
 for k,(x,y)in enumerate([(0,1),(1,2),(2,0)],3):
  B[:,k,x::3]=grad[:,y,:];B[:,k,y::3]=grad[:,x,:]
 mu=E/(2*(1+NU));la=2*mu*NU/(1-2*NU)
 C=np.diag([2*mu]*3+[mu]*3);C[:3,:3]+=la
 Ke=B.reshape(-1,81).T@((C@B)*(det*qw)[:,None,None]).reshape(-1,81)
 Ke=(Ke+Ke.T)/2
 K=coo_matrix((np.tile(Ke.ravel(),len(dof)),(np.repeat(dof,81,axis=1).ravel(),np.tile(dof,(1,81)).ravel())),shape=(sz,sz)).tocsc()
 W=np.zeros((idx.size,3,len(bands)*6))
 wz=weights(nz,(.8,1.))
 for ib,band in enumerate(bands):
  wy=weights(ny,band)
  for s,x in enumerate([0,-1]):
   for k in range(3):
    W[idx[:,:,x],k,ib*6+3*s+k]=np.outer(wz,wy)
 F=W.reshape(sz,-1);U=np.zeros_like(F)
 U[off:]=splu(K[off:,off:],permc_spec='NATURAL').solve(F[off:])
 X=F.T@U;r=K@U-F;err=abs(r[off:]).max()
 residual=F.copy();residual[:off]+=r[:off]
 t=residual.reshape(-1,3,len(X)).transpose(0,2,1)
 ferr=abs(t.sum(0)).max();merr=abs(np.cross(coords[:,None,:],t).sum(0)).max()
 rec=abs(X-X.T).max()/abs(X).max()
 assert max(err,ferr,merr)<5.e-6 and rec<1.e-6
 return (X+X.T)/2,dict(guide=i%10+1,high=bool(i//10),height_m=bar.h,level=level,nx=nx,ny=ny,nz=nz,ndof=sz,
  node_N=err,force_error_N=ferr,moment_error_Nm=merr,reciprocity=rec)
def geometry():
 a,v,r=refit();j=np.insert((v[1:]+v[:-1])/2,1,0.,axis=1)
 return [[b.short()for b in a],a],j
def all_solids():
 sets,_=geometry()
 jobs=[(i,a,k)for k in (0,1,2)for i,a in enumerate(sets[0]+sets[1])]
 X=[];meta=[]
 with ProcessPoolExecutor(max_workers=min(5,int(os.getenv('TITAN_WORKERS','5'))))as pool:
  for index,(mat,audit)in enumerate(pool.map(solve_3d,jobs)):
   X.append(mat);meta.append(audit)
   if (index+1)%10==0:print('Fitted 3-D solids',index+1,'/',len(jobs),flush=True)
 z=np.stack(X).reshape(3,2,10,len(bands)*6,len(bands)*6)
 np.savez_compressed(DATA/'bilateral.npz',C=z,bands=bands)
 csvout(pd.DataFrame(meta),RES/'bilateral_solids.csv')
 return z
def point(a,s,strip):
 x,z=a.at(.9,s)
 return np.array([x,(np.mean(bands[strip])-.5)*a.w,z])
def lines(anchors,j,C,hands='outer',cross=False):
 sel=placements[hands];m=len(sel)
 iy=np.concatenate([np.arange(i*6,i*6+6)for i in sel])
 cc=block_diag(*[x[np.ix_(iy,iy)]for x in C])
 n=len(anchors)-1
 D=np.zeros((m*n,6*m*(n+1)));R=np.zeros((m*n,3*n));le=[];foot=[];checks=[];pairs=[]
 for i,(a,b)in enumerate(zip(anchors,anchors[1:])):
  for k,s in enumerate(sel):
   v=m-k-1 if cross else k
   p=point(a,1,s);q=point(b,-1,sel[v])
   t=q-p;L=np.linalg.norm(t);u=t/L
   le.append(L);area_factor=bands[s][1]-bands[s][0]
   foot.append(min(x.w*.2*area_factor*x.h*np.hypot(1,x.slope)for x in (a,b)))
   idx=i*m+k
   R[idx,3*i:3*i+3]=np.cross(q-j[i],u)
   lo=6*(i*m+k)+3;hi=6*((i+1)*m+v)
   D[idx,lo:lo+3]=-u;D[idx,hi:hi+3]=u
   checks.extend((t[0]-a.slope*t[2],t[0]-b.slope*t[2],R[idx,3*i+1]))
   pairs.append(dict(gap=i+1,side=k,from_x=p[0],from_y=p[1],from_z=p[2],to_x=q[0],to_y=q[1],to_z=q[2],L=L,
    rx=R[idx,3*i],ry=R[idx,3*i+1],rz=R[idx,3*i+2],foot_mm2=foot[-1]*1e6))
 assert min(checks)>0
 return dict(DCD=D@cc@D.T,R=R,L=np.array(le),foot=np.array(foot),pairs=pairs,m=m)
def evaluate(g,rigidity):
 R=g['R'];S=g['DCD']+np.diag(g['L']/rigidity)
 K=R.T@np.linalg.solve(S,R)
 assert np.max(abs(K-K.T))<1.e-6
 e=np.linalg.eigvalsh(K)
 assert min(e)>-1.e-6
 return K,int(sum(e>e.max()*1.e-9))
def end(K,back):
 n=len(K)//3;B=np.diag(np.tile([.45,1.,.55],n))*back
 U=np.tile(np.eye(3),(n,1));com=U.T@np.linalg.solve(K+B,U)
 assert abs(com[0,1])+abs(com[2,1])<1e-12
 return 1./np.diag(com),com[2,0]/com[0,0],1./np.sum(np.linalg.inv((K+B)[::3,::3]))
def report(C):
 sets,j=geometry()
 compare=pd.read_csv(RES/'outline_patterns.csv').query('case=="outline" and strips==1 and rule=="area"')
 metrics=[];modes_out=[];details=[];X=[];res=[];coords=[]
 for lev in [0,1,2]:
  for layout in placements:
   for cr in ([False] if layout=='central'else [False,True]):
    mode='central'if layout=='central'else 'crossed'if cr else 'parallel'
    g=[lines(v,j,C[lev,i],layout,cr) for i,v in enumerate(sets)]
    a,b=g;m=a['m']
    if lev==1:
     for u,gs in enumerate(g):coords.extend([dict(layout=layout,mode=mode,high=u,**p) for p in gs['pairs']])
    # Equal volume between heights. Additional strict condition uses one
    # common volume across layouts, based on the central low straight links.
    L0=lines(sets[0],j,C[lev,0],'central',False)['L'].sum()
    cap=min(z['foot'].min() for z in g)
    ea0=540e3/m
    for scheme,eas in [('equal_EA',(ea0,ea0)),('equal_volume',(ea0,ea0*a['L'].sum()/b['L'].sum())),
        ('all_volume',[540e3*L0/z['L'].sum()for z in g]),('footprint',[120.e6*cap]*2)]:
     k0,r0=evaluate(a,eas[0]);k1,r1=evaluate(b,eas[1])
     f=dict(level=lev,layout=layout,mode=mode,scheme=scheme)
     if lev==1 and scheme=='equal_EA' and layout in ['central','outer']:X.append(np.stack((k0,k1)))
     pitch=np.vstack([energies(k[1::3,1::3])for k in (k0,k1)])
     ratio=pitch[1]/pitch[0]
     modes_out.extend([dict(**f,pattern=i+1,low=z[0],high=z[1],ratio=z[1]/z[0])for i,z in enumerate(pitch.T)])
     if mode=='central' and scheme=='equal_EA':
      ref=compare.query('level==@lev').sort_values('pattern').gain.to_numpy()
      res.append(dict(level=lev,max_diff=np.max(abs(ref/ratio-1))))
     for bk in [1.2e4,1.2e5,1.2e6,1.2e7]:
      low,c0,straight0=end(k0,bk);hi,c1,straight1=end(k1,bk)
      metrics.append(dict(**f,K_joint=bk,min_area_mm2=cap*1e6,EA_low_total=m*eas[0],EA_high_total=m*eas[1],
        rank_low=r0,rank_high=r1,pitch_first=ratio[0],pitch_last=ratio[-1],
        twist_low=low[0],twist_high=hi[0],twist_ratio=hi[0]/low[0],twist_relative_to_background=hi[0]*9/(.45*bk),
        twist_block_yaw_low=straight0,twist_block_yaw_high=straight1,twist_yaw_low=c0,twist_yaw_high=c1,
        pitch_low=low[1],pitch_high=hi[1],yaw_low=low[2],yaw_high=hi[2]))
 z=pd.DataFrame(metrics)
 csvout(z,RES/'bilateral_tangent.csv');csvout(pd.DataFrame(coords),RES/'bilateral_locations.csv')
 csvout(pd.DataFrame(modes_out),RES/'bilateral_pitch.csv')
 csvout(pd.DataFrame(res),RES/'bilateral_reference.csv')
 np.savez_compressed(DATA/'bilateral_K.npz',K=X,labels=['central','parallel','crossed'])
 y=z.query("level==1 and scheme=='equal_EA' and K_joint==1200000 and layout in ['central','outer']").set_index('mode')
 print(y[['twist_low','twist_high','twist_ratio','pitch_first','pitch_last','rank_low','rank_high','min_area_mm2']].round(6).to_string())
 c,p,a=y.loc['central'],y.loc['parallel'],y.loc['crossed']
 print('G versus J',res)
 save_json(RES/'bilateral_forecast.json',dict(J1=bool(a.twist_high>p.twist_high),J2=bool(a.twist_high>a.twist_low),
  J3=bool(p.pitch_first>1>p.pitch_last),J4=bool(c.rank_low==c.rank_high==9 and max(a.rank_low,a.rank_high,p.rank_low,p.rank_high)<=18)))
if __name__=='__main__':
 lock_j()
 report(np.load(DATA/'bilateral.npz')['C']if '--reuse'in sys.argv else all_solids())
