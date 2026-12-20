"""Follow-up G. Mount outline challenge and multiple longitudinal strips.
Coordinates are projections of a reconstruction, not in situ anatomy.
"""
from __future__ import annotations
from network import *
from faces import weights
from solid import shape_data,E,NU
from mount import source
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.linalg import block_diag
from scipy.stats import theilslopes
from concurrent.futures import ProcessPoolExecutor
from PIL import ImageDraw,ImageFont
from dataclasses import dataclass,replace
from functools import lru_cache
import os,sys

def lock():
 p=ROOT/'history/freeze_v7/LOCK.json'
 assert digest(p)=='40070db5d1a274225eb41a1b0f2c40bab592d5b973c7a40a7b8972648af9901f'
 for k,v in read_json(p)['files'].items():assert digest(p.parent/k)==v

@dataclass(frozen=True)
class Bar:
 x:float
 z:float
 h:float
 a:float
 w:float
 slope:float
 def at(self,t,side=0):
  # side = -1 caudal, +1 cranial
  return np.array([self.x+self.slope*t*self.h+side*self.a/2,self.z+t*self.h])
 def short(self,frac=.40):
  return replace(self,h=self.h*frac)

def refit(blue=225,colour=10,bounds=(.10,.70),paint=False):
 im=source()
 rgb=np.asarray(im,dtype=float);f=(rgb[:,:,2]<blue)&(rgb[:,:,0]-rgb[:,:,2]>colour)
 m=pd.read_csv(DATA/'mount_route.csv').iloc[1:11]
 cal=read_json(DATA/'mount_calibration.json');px=cal['scale_px_per_m']
 top=8;left=965;zoom=6
 if paint:
  pic=im.crop((left,top,1235,190)).resize(((1235-left)*zoom,(190-top)*zoom),3)
  pen=ImageDraw.Draw(pic,'RGBA')
  def drawat(p):
   return ((p[0]*px+cal['x_origin']-left+.5)*zoom,(cal['y_origin_crop']-p[1]*px-top+.5)*zoom)
 r=[];sub=[];posts=[]
 for p in m.itertuples():
  T=p.tip_y;B=p.approx_arch_y
  hit=[]
  for y in range(T,B+1):
   frac=(y-T)/(B-T)
   if not bounds[0]<=frac<=bounds[1]:continue
   xs=np.where(f[y,p.window_left:p.window_right])[0]+p.window_left
   if len(xs)<4:continue
   hit.append([y,xs[0],xs[-1],xs[-1]-xs[0]+1,len(xs)])
  assert len(hit)>=6
  tab=np.array(hit);ym=tab[:,0];mid=.5*(tab[:,1]+tab[:,2])
  slope,origin,la,ha=theilslopes(mid,ym,method='joint')
  med=np.median(tab[:,3]);ix=origin+B*slope
  bar=Bar((ix-cal['x_origin'])/px,p.z_arch_proxy,.90*(B-T)/px,med/px,WW,-slope)
  posts.append(bar)
  r.append(dict(guide=p.guide,blue=blue,colour=colour,frames=len(hit),scale_px_m=px,
      tip_pixel_y=T,base_pixel_y=B,root_pixel_x=ix,root_x_m=bar.x,root_z_m=bar.z,free_m=bar.h,
      width_px=med,width_m=bar.a,wq25_px=np.percentile(tab[:,3],25),wq75_px=np.percentile(tab[:,3],75),
      observed_foreground=np.median(tab[:,4]/tab[:,3]),dx_dz=-slope,
      tilt_cranial_deg=np.degrees(np.arctan(-slope)),median_abs_x_resid_px=np.median(abs(mid-ym*slope-origin))))
  for y,l,h,w,n in tab:
   sub.append(dict(guide=p.guide,y=y,left=l,right=h,width=w,foreground=n))
   if paint:
    for xx in [l,h]:
     x1=(xx-left+.5)*zoom;y1=(y-top+.5)*zoom
     pen.ellipse((x1-1.5,y1-1.5,x1+1.5,y1+1.5),fill=(173,67,24,215))
  if paint:
   pen.line([drawat(bar.at(t,s))for t,s in [(0,-1),(1,-1),(1,1),(0,1),(0,-1)]],fill='#194764',width=3,joint='curve')
   for side in [-1,1]:
    pen.line([drawat(bar.at(t,side))for t in [.8,1.]],fill='#008573',width=6)
   x,y=drawat(bar.at(1.));pen.text((x,y-32),str(p.guide),font=ImageFont.load_default(22),fill='#164964',anchor='mm')
   x,y=drawat([p.x,p.z]);pen.ellipse((x-7,y-7,x+7,y+7),fill='#164964',outline='white',width=2)
 if paint:
  for a,b in zip(posts,posts[1:]):
   pen.line([drawat(a.at(.9,1)),drawat(b.at(.9,-1))],fill='#9b441d',width=4)
  pen.rectangle((0,900,pic.width,pic.height),fill=(255,255,255,232))
  for j,s in enumerate(['Dempsey et al. (2025), supplementary Fig. S1C, crop of the cast-based reconstruction (CC BY 4.0).',
    'TITAN overlay: outer pixels (orange), fitted parallelograms (blue), test patches (green), gap lines and estimated axes.',
    'G1 to G3 use nine gaps. The fit omits the sacral margin and the transition. Apparent widths depend on pixel threshold.']):
   pen.text((30,936+43*j),s,font=ImageFont.load_default(25),fill='#15334a')
  pic.save(FIG/'silhouette_fit.png')
  csvout(pd.DataFrame(sub),DATA/'mount_pixels.csv')
  csvout(pd.DataFrame(r),DATA/'mount_sections.csv')
 return posts,np.column_stack((m.x,m.z)),pd.DataFrame(r)

def checks(posts,v):
 out=[]
 for i,(a,b)in enumerate(zip(posts,posts[1:])):
  zs=[max(a.z,b.z),min(a.z+a.h,b.z+b.h)]
  sep=min((b.at((z-b.z)/b.h,-1)-a.at((z-a.z)/a.h,+1))[0] for z in zs) if zs[1]>=zs[0] else np.inf
  p=a.at(.9,1);q=b.at(.9,-1);t=q-p;u=t/np.linalg.norm(t)
  J=(v[i]+v[i+1])/2;r=(q[1]-J[1])*u[0]-(q[0]-J[0])*u[1]
  good=min(sep,t[0]-a.slope*t[1],t[0]-b.slope*t[1],r)>0
  out.append(dict(gap=i+1,minimum_spacing_m=sep,exit_component_a_m=t[0]-a.slope*t[1],exit_component_b_m=t[0]-b.slope*t[1],
    joint_x_m=J[0],joint_z_m=J[1],dx_m=t[0],dz_m=t[1],angle_deg=np.degrees(np.arctan2(t[1],t[0])),length_m=np.linalg.norm(t),arm_m=r,valid=bool(good)))
 return pd.DataFrame(out)
def inspect():
 posts,v,df=refit(paint=True);print(df[['guide','width_px','width_m','dx_dz','tilt_cranial_deg']].round(4).to_string(index=False))
 for role,bs in [('high',posts),('short',[p.short()for p in posts])]:
  rr=checks(bs,v);print(role,rr.valid.sum(),rr.drop(columns="valid").min(numeric_only=True).round(5).to_dict())
 return posts,v
if __name__=='__main__' and '--inspect' in sys.argv:
 lock();inspect();sys.exit()


def evaluate_bar(bar,level,nstrip):
 """Quadratic isoparametric mesh of a slanted solid with an affine Jacobian.
 Use the inverse transpose of the full Jacobian, without a beam rotation.
 Strip weights measure work on the actual inclined area. The constant
 inclined surface metric cancels in each normalized uniform traction.
 """
 nx,ny,dz,m=[(3,2,.025,6),(5,3,.015,10),(6,4,.012,13)][level];nz=max(m,int(np.ceil(bar.h/dz)))
 J=np.diag([bar.a/nx,bar.w/ny,bar.h/nz])/2
 J[0,2]=bar.slope*J[2,2]
 _,w,D=shape_data()
 A=(np.linalg.inv(J).T @ D).transpose(0,2,1).reshape(27,81)
 T=(A.T*(w*np.linalg.det(J)))@A;T=T.reshape(27,3,27,3)
 mu=E/(2*(1+NU));la=2*mu*NU/(1-2*NU)
 B=la*T+mu*T.transpose(0,3,2,1)
 for i in range(3):B[:,i,:,i]+=mu*np.einsum('iaja->ij',T)
 idx=np.arange((2*nz+1)*(2*ny+1)*(2*nx+1)).reshape(2*nz+1,2*ny+1,2*nx+1)
 conn=idx[:-1:2,:-1:2,:-1:2].reshape(-1,1)+idx[:3,:3,:3].ravel()
 dof=(3*conn[:,:,None]+np.arange(3)).reshape(-1,81).astype('int32')
 off=idx[0].size*3;sz=idx.size*3
 K=coo_matrix((np.tile(B.ravel(),len(dof)),(np.repeat(dof,81,axis=1).ravel(),np.tile(dof,(1,81)).ravel())),shape=(sz,sz)).tocsc()
 wy=weights(ny,(0.,1.))
 block=np.zeros((idx.size,3,4*nstrip))
 for j in range(nstrip):
  wz=weights(nz,(.8+j*.2/nstrip,.8+(j+1)*.2/nstrip))
  for k,x in enumerate([0,-1]):
   for h,i in enumerate([0,2]):block[idx[:,:,x],i,4*j+2*k+h]=np.outer(wz,wy)
 F=block.reshape(sz,-1)
 U=np.zeros_like(F)
 U[off:]=splu(K[off:,off:],permc_spec='NATURAL').solve(F[off:])
 C=F.T@U;r=K@U-F;err=abs(r[off:]).max()
 # Check reaction forces and moments in the displaced coordinate grid.
 xyz=np.stack(np.unravel_index(idx.ravel(),idx.shape),axis=1)[:,::-1]@J.T
 residual=F.copy();residual[:off]+=r[:off]
 t=residual.reshape(-1,3,len(C)).transpose(0,2,1)
 ferr=abs(t.sum(0)).max();merr=abs(np.cross(xyz[:,None,:],t).sum(0)).max()
 rec=abs(C-C.T).max()/abs(C).max()
 assert abs(err)<1e-6 and ferr<2e-6 and merr<1e-6 and rec<2e-7
 return (C+C.T)/2,dict(height_m=bar.h,AP_m=bar.a,width_m=bar.w,slope=bar.slope,level=level,nx=nx,ny=ny,nz=nz,ndof=sz,strips=nstrip,
   node_N=err,force_error_N=ferr,moment_error_Nm=merr,reciprocity=rec)
def solve_job(args):return evaluate_bar(*args)
def build_matrix(bs,v,blocks,g,opposite=False):
 """Return extension compatibility and compliance for a single mesh set.
 Multiple strips work as independent tensile fibres in a common solid.
 """
 m=len(blocks[0])//4;assert m%g==0
 S=np.kron(np.eye(g),np.ones((1,m//g))/(m//g))
 scale=np.kron(S,np.eye(4));n=len(bs)-1
 D=np.zeros((g*n,4*g*(n+1)));R=np.zeros((g*n,n));L=np.zeros(g*n)
 test=[]
 for i,(a,b)in enumerate(zip(bs,bs[1:])):
  for j in range(g):
   k=g-j-1 if opposite else j;ix=i*g+j
   J=(v[i]+v[i+1])/2
   p=a.at(.8+(j+.5)*.2/g,1);q=b.at(.8+(k+.5)*.2/g,-1)
   t=q-p;L[ix]=np.linalg.norm(t);u=t/L[ix]
   R[ix,i]=(q[1]-J[1])*u[0]-(q[0]-J[0])*u[1]
   test.append(min(t[0]-a.slope*t[1],t[0]-b.slope*t[1],R[ix,i]))
   D[ix,ix*4+2:ix*4+4]=-u
   end=((i+1)*g+k)*4;D[ix,end:end+2]=u
 C=block_diag(*[scale@c@scale.T for c in blocks])
 return R,L,D@C@D.T,min(test)
def compute(setup,EA,g):
 R,L,M,valid=setup
 flex=M+np.diag(L*g/EA);K=R.T@np.linalg.solve(flex,R)
 return K
def variants():
 ref,v,_=refit()
 yield 'outline',ref,v,.40
 for name,rel in [('short_025',.25),('short_055',.55),('short_070',.7)]:
  yield name,ref,v,rel
 for blue,col in [(208,15),(215,12),(235,8),(245,5)]:
  s,vt,_=refit(blue,col);yield 'mask_'+str(blue),s,vt,.4
 for tag,z in [('central',(.2,.6)),('extended',(.075,.79))]:
  s,vt,_=refit(bounds=z);yield 'strip_'+tag,s,vt,.4
 yield 'uniform_AP',[replace(b,a=AP)for b in ref],v,.40
 yield 'vertical',[replace(b,slope=0,x=b.x+.5*b.h*b.slope)for b in ref],v,.40
 yield 'vertical_AP',[replace(b,a=AP,slope=0,x=b.x+.5*b.h*b.slope)for b in ref],v,.40
 for w in [.025,.06]:yield 'width_'+str(int(w*1000)),[replace(b,w=w)for b in ref],v,.4
 # Shift each fitted free span downward while retaining absolute tip and the same low/high ratio
 for dl in [.05,.10,.15]:
  yield 'root_down_'+str(int(dl*1000)),[replace(b,x=b.x-dl*b.slope,z=b.z-dl,h=b.h+dl)for b in ref],v,.4
def main():
 lock();inspect()
 pairs={};out=[];jobs={};extra=[]
 for name,bs,v,frac in variants():
  for level in ([0,1,2]if name=='outline'else[1]):
   keys=[]
   for label,ps in [('low',[b.short(frac) for b in bs]),('high',bs)]:
    df=checks(ps,v)
    if level==1:out.extend([dict(case=name,route=label,**r)for r in df.to_dict('records')])
    nstrip=16 if name=='outline' and level==1 else (4 if name=='outline' else 1)
    group=[]
    for i,b in enumerate(ps):
     k=b,level,nstrip
     if k not in jobs:jobs[k]=len(jobs)
     group.append(jobs[k])
     extra.append(dict(case=name,level=level,route=label,guide=i+1,job=jobs[k],x=b.x,z=b.z,a=b.a,h=b.h,slope=b.slope))
    keys.append((ps,group,df.valid.all()))
   pairs[name,level]=(keys,v,nstrip)
 csvout(pd.DataFrame(out),RES/'outline_gaps.csv');csvout(pd.DataFrame(extra),DATA/'outline_jobs.csv')
 rr=[];audit=[]
 with ProcessPoolExecutor(max_workers=min(7,int(os.getenv('TITAN_WORKERS','7'))))as pool:
  for i,(C,meta) in enumerate(pool.map(solve_job,jobs.keys())):
   rr.append(C);audit.append(dict(job=i,**meta))
   if (i+1)%25==0:print('affine solids',i+1,'/',len(jobs),flush=True)
 csvout(pd.DataFrame(audit),RES/'outline_audit.csv')
 np.savez_compressed(DATA/'outline_condensed.npz',**{str(i):b for i,b in enumerate(rr)})
 rows=[];patterns=[]
 for (name,level),(keys,v,m)in pairs.items():
  for g in [a for a in [1,2,4,8,16] if a<=m]:
   for crossed in ([False,True]if g>1 else [False]):
    nodes=[build_matrix(ps,v,[rr[j]for j in inds],g,crossed) for ps,inds,ok in keys]
    valid=all(k[2]for k in keys)and min(s[-1]for s in nodes)>0
    for label,ea in [('area',540e3),('volume',540e3),('lower_EA',120e3),('upper_EA',1800e3)]:
     fix=nodes[0][1].sum()/nodes[1][1].sum() if label=='volume' else 1.
     K=[compute(s,q,g)for s,q in zip(nodes,[ea,ea*fix])]
     l,h=map(energies,K);ratio=h/l;ev=eigh(K[1],K[0],eigvals_only=True)
     info=dict(case=name,level=level,strips=g,crossed=crossed,rule=label,valid=bool(valid))
     idx=np.flatnonzero(ratio<1.)
     rows.append(dict(**info,first=ratio[0],last=ratio[-1],first_below=idx[0]+1 if len(idx) else np.nan,minimum=ev[0],maximum=ev[-1],
       high_rigidity_ratio=fix,gain_at_uniform_rotations=np.nan if not valid else float(np.sum(K[1])/np.sum(K[0]))))
     patterns.extend([dict(**info,pattern=h1+1,k_low_Nm_rad=a,k_high_Nm_rad=b,gain=b/a) for h1,(a,b) in enumerate(zip(l,h))])
 df=pd.DataFrame(rows);csvout(df,RES/'outline_sensitivity.csv');csvout(pd.DataFrame(patterns),RES/'outline_patterns.csv')
 mask=df.query('level==1 and strips==1 and rule=="area"')
 print(mask[['case','valid','first','last','minimum','maximum','first_below']].round(4).to_string(index=False))
 a=mask.query('case=="outline"').iloc[0]
 print(df.query('case=="outline" and rule=="area"')[['level','strips','crossed','valid','first','last']].round(6).to_string(index=False))
 score=dict(scorable=bool(a.valid),G1=bool(a['first']>1)if a.valid else None,G2=bool(a['last']<1)if a.valid else None,
  G3=bool(a['first']>1 and a.first_below<=5) if a.valid else None,first=a['first'],last=a['last'])
 save_json(RES/'outline_forecast.json',score);print(score)
if __name__=='__main__':main()
