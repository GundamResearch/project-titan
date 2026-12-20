"""TITAN | Inertial geometry in metres. OBJ in ZIP -> repaired oriented shells -> mass moments.
Coordinates x cranial, y animal left, z dorsal, origin per deposited hip frame.
No blind calls to convex_hull: several labelled parts are unions of disconnected meshes.
"""
from __future__ import annotations
from dataclasses import dataclass
import zipfile,io,os
from functools import lru_cache
import numpy as np, pandas as pd, trimesh
from openpyxl import load_workbook
from paths import ROOT,OUT,RAW,DATA,RES,csvout,save_json

FILES={'sail':'Acrocanthosaurus (sailbacked)','hump':'Acrocanthosaurus (humpbacked)','allo':'Allosaurus','rex':'Tyrannosaurus'}
GROUPS=['Head','Neck','Torso','Tail','UpperArm','Forearm','Hand','Thigh','Shank','MT','PD']
PAIRED=set(GROUPS[4:])
MIRROR=np.diag([1.,-1.,1.])
def transform_xyz(v):
 return np.column_stack([v[:,0],-v[:,2],v[:,1]])
def groupof(k,n):
 if k=='hump' and n=='Torso':return 'Neck'
 if k=='hump' and n=='Torso.001':return 'Torso'
 if n.endswith('Sail'):return 'Sail'
 if n in ['Wrist','MD']:return 'Hand'
 return n.rstrip('1234')
def load_meshes(k):
 with zipfile.ZipFile(RAW/'Theropods.zip')as z:b=z.read(FILES[k]+'.obj').decode('utf8')
 v=transform_xyz(np.array([x[2:].split()for x in b.splitlines() if x.startswith('v ')],float))
 for sec in b.split('\no ')[1:]:
  lab,*lines=sec.splitlines()
  f=[[int(l.split('/')[0])-1 for l in x.split()[1:]] for x in lines if x.startswith('f ')]
  # Fan triangulation preserves the oriented planar polygons of the deposit.
  tr=np.array([[l[0],l[i-1],l[i]]for l in f for i in range(2,len(l))])
  m=trimesh.Trimesh(v.copy(),tr,process=False);m.remove_unreferenced_vertices()
  old_winding=m.is_winding_consistent;old_volume=m.volume
  assert m.is_watertight,(k,lab)
  m.fix_normals(multibody=True)
  assert m.is_volume,(k,lab)
  if k=='hump' and lab=='Torso':assert m.center_mass[0]>2.4
  yield lab,m,old_winding,old_volume

def rawmom(T,origin=None):
 """Oriented tetrahedron sum. Homogeneous raw moments [m, mx; mx, mxx].
 No cap needed when all cap triangles lie in a plane through the origin.
 """
 if len(T)==0:return np.zeros((4,4))
 if origin is None:origin=np.mean(T.reshape(-1,3),axis=0)
 a=T-origin
 vol=np.einsum('ij,ij->i',a[:,0],np.cross(a[:,1],a[:,2]))/6.
 u=a.sum(1);Q=np.zeros((4,4))
 Q[0,0]=vol.sum();Q[0,1:]=Q[1:,0]=vol@u/4
 Q[1:,1:]=((u.T*vol)@u+np.einsum('tki,tkj,t->ij',a,a,vol,optimize=True))/20
 return affine(Q,np.eye(3),origin)
def affine(Q,A,shift=None):
 H=np.eye(4);H[1:,1:]=A
 if shift is not None:H[1:,0]=shift
 return H@Q@H.T
def inert(Q,about=None):
 """Second moments -> inertia about given point, default centre of mass."""
 if about is None:about=Q[1:,0]/Q[0,0]
 D=affine(Q,np.eye(3),-np.array(about))[1:,1:]
 return np.trace(D)*np.eye(3)-D
def describe(Q):
 m=Q[0,0];c=Q[1:,0]/m;I=inert(Q);I0=inert(Q,[0]*3)
 return dict(kg=m,x=c[0],y=c[1],z=c[2],Iroll=I[0,0],Ipitch=I[1,1],Iyaw=I[2,2],Ixz=I[0,2],Iroll_hip=I0[0,0],Ipitch_hip=I0[1,1],Iyaw_hip=I0[2,2])
def right(T,x):
 """Clip at x using intersections. Integrate material with coordinate > x."""
 d=T[:,:,0]-x;n=(d>0).sum(1)
 if np.all(n==0):return np.zeros((4,4))
 if np.all(n==3):return rawmom(T)
 keep=[T[n==3]]
 for howmany in (1,2):
  U=T[n==howmany]
  if not len(U):continue
  r=(U[:,:,0]>x) if howmany==1 else (U[:,:,0]<=x)
  j=np.argmax(r,axis=1);idx=np.arange(len(j))
  a,b,c=[U[idx,(j+l)%3]for l in [0,1,2]]
  def hit(p):return a+((x-a[:,0])/(p[:,0]-a[:,0]))[:,None]*(p-a)
  ab,ac=hit(b),hit(c)
  if howmany==1:keep.append(np.stack([a,ab,ac],axis=1))
  else:keep.extend([np.stack([ab,b,c],axis=1),np.stack([ab,c,ac],axis=1)])
 return rawmom(np.vstack(keep),np.array([x,0.,0.]))
@lru_cache(None)
def published():
 """Read source spreadsheets. Factors selected by the source formula in row 79.
 The bird metatarsal factor below 1 was replaced by 1 in that formula.
 """
 w=load_workbook(RAW/'BRV-100-1829-s006.xlsx',data_only=True,read_only=True)
 alt=load_workbook(RAW/'BRV-100-1829-s004.xlsx',data_only=True,read_only=True)
 rows=lambda sheet:[None]+[[None]+list(r)for r in sheet.values]
 exp=rows(w['Macaulay et al. 2023 exp. info']);iso=rows(w['Hull volumes & expansions iso'])
 ap=rows(w['Iso Anteroposterior COMs']);dv=rows(w['Iso Dorsoventral COMs']);altS=rows(alt['Acro_sailback hull dimensions'])
 src={};checks=[]
 for k,j in [('sail',9),('hump',9),('allo',8),('rex',11)]:
  d={}
  for i,g in enumerate(GROUPS,2):
   v=iso[i][j];x,z=ap[i][j],dv[i][j]
   if k=='sail' and g in ['Neck','Torso','Tail']:v,x,z=altS[i-1][2:5]
   f=exp[i][13 if g in ['Neck','Shank','MT','PD']else 12]
   if g=='MT':f=1.
   rho={'Neck':800.,'Torso':850.}.get(g,1000.)
   d[g]=dict(taxon=k,group=g,hull_m3=v,expand=f,density=rho,kg_side=v*f*rho,x=x,z=z,copies=2 if g in PAIRED else 1)
  if k=='sail':
   v,x,z=altS[5][2:5];d['Sail']=dict(taxon=k,group='Sail',hull_m3=v,expand=1.,density=1000.,kg_side=v*1000,x=x,z=z,copies=1)
  if k=='sail':
   ref=[alt['Alt Model Masses']['B5'].value,alt['APCoM (Alt Iso models)']['B2'].value,alt['DVCoM (Alt Iso models)']['B2'].value]
  else:ref=[iso[79][j],ap[19][j],dv[19][j]]
  m=np.array([p['kg_side']*p['copies']for p in d.values()])
  out=[m.sum()]+[np.average([p[a]for p in d.values()],weights=m)for a in ['x','z']]
  checks.append({ 'endpoint':k,**{n+t:v for n,group in zip(['source_','recalc_','error_'],[ref,out,np.subtract(out,ref)])for t,v in zip(['kg','x','z'],group)}})
  src[k]=d
 return src,checks

@dataclass
class Part:
 name:str
 group:str
 T:np.ndarray
 rho:float
 Q:np.ndarray
 def sliced(self,x):
  if x>=self.T[:,:,0].max():return np.zeros((4,4))
  if x<=self.T[:,:,0].min():return self.Q
  return self.rho*right(self.T,x)
 def mapped(self,A,shift=None,weight=1.):
  t=self.T@A.T
  if shift is not None:t+=shift
  if np.linalg.det(A)<0:t=t[:,::-1]
  return Part(self.name,self.group,t,self.rho*weight/abs(np.linalg.det(A)),affine(self.Q,A,shift)*weight)

def build(k,volume='published',inflate=True,audit=None):
 """Mass-preserving radial inflation about each grouped centroid. Bilateral limbs.
 Density multiplier adjusts residual mismatch between mesh and published volume.
 """
 src=published()[0][k];buckets={g:[]for g in src}
 for lab,m,old,ov in load_meshes(k):
  g=groupof(k,lab);T=m.triangles.copy();Q=rawmom(T)
  Ierr=np.linalg.norm(m.moment_inertia-inert(Q))/np.linalg.norm(m.moment_inertia)
  verr=abs(m.volume-Q[0,0])/m.volume;cerr=np.linalg.norm(m.center_mass-Q[0,1:]/Q[0,0])
  assert max(Ierr,verr,cerr)<1e-6,(k,lab,Ierr,verr,cerr)
  if audit is not None:audit.append(dict(endpoint=k,name=lab,group=g,components=m.body_count,faces=len(T),winding_consistent_before=old,signed_m3_before=ov,oriented_m3=m.volume,rel_err_volume=verr,abs_err_com_m=cerr,rel_err_inertia=Ierr))
  buckets[g].append(Part(lab,g,T,1.,Q))
 parts=[];qa=[]
 for g,d in src.items():
  ref=d['hull_m3'];f=d['expand'];a=buckets[g]
  Q=sum(p.Q for p in a);V=Q[0,0];c=Q[0,1:]/V
  target=np.array([d['x'],c[1] if g in PAIRED else 0.,d['z']])
  qa.append(dict(**d,mesh_m3=V,mesh_relative_to_table=V/ref-1,mesh_x=c[0],mesh_z=c[2],offset_m=np.linalg.norm((target-c)[[0,2]])))
  if volume=='mesh':
   target=c.copy()
   if g not in PAIRED:target[1]=0.
   ref=V
  # axial hulls use x as the long axis. Appendages are nearly vertical in this deposit.
  fgeom=f if inflate else 1.
  A=np.diag([fgeom**.5,fgeom**.5,1.]if g in PAIRED else [1.,fgeom**.5,fgeom**.5])
  for part in a:
   p=part.mapped(A,target-A@c,ref*f*d['density']/V)
   parts.append(p)
   if g in PAIRED:
    mirror=p.mapped(MIRROR);mirror.name+='_L';parts.append(mirror)
 return parts,qa
def summarize():
 src,checks=published();aud=[];rows=[];massrows=[];segs=[]
 for k in FILES:
  for variant,inflate in [('published',True),('mesh',True),('published',False)]:
   main=(variant=='published' and inflate)
   parts,qa=build(k,variant,inflate,aud if main else None)
   q=sum(p.Q for p in parts)
   if main:
    rows+=qa
    for p in parts:segs.append(dict(endpoint=k,name=p.name,group=p.group,**describe(p.Q)))
   massrows.append(dict(endpoint=k,normalization=variant,inflate=inflate,**describe(q)))
 for rs,n in [(checks,'source_reconstruction'),(aud,'oriented_shells'),(rows,'volume_audit'),(massrows,'endpoint_inertia'),(segs,'parts')]:csvout(pd.DataFrame(rs),DATA/(n+'.csv'))
 print(pd.DataFrame(checks).round(8).to_string(index=False))
 print(pd.DataFrame(massrows).round(4)[['endpoint','normalization','inflate','kg','x','z','Iroll','Ipitch','Iyaw']].to_string(index=False))
 print('Max |volume discrepancy|',max(abs(r['mesh_relative_to_table'])for r in rows),'Max |offset|',max(r['offset_m']for r in rows))
 print('Trimesh errors',pd.DataFrame(aud).iloc[:,-3:].max().to_dict())
if __name__=='__main__':summarize()