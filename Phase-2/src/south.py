"""Preflight for the Brazilian independent material. Inspection images stay local."""
from sections import R,OUT,save,write
from archive_m3 import M
from pathlib import Path
from PIL import Image,ImageDraw
import numpy as np,pandas as pd
from functools import lru_cache
import zipfile,hashlib,json,sys
import trimesh as tm
ids=[705,706,1082]
def read(n):
 with zipfile.ZipFile(M/f'M3_{n}.zip')as z:
  assert len(z.namelist())==1
  with z.open(z.namelist()[0])as f:
   hd=b''
   while True:
    a=f.readline();hd+=a
    if a.strip()==b'end_header':break
    assert len(hd)<5000 and a
   nn,nf=[int(x.split()[2])for x in hd.splitlines() if x.startswith(b'element')]
   assert b'format ascii' in hd
   v=np.loadtxt(f,dtype=float,max_rows=nn,usecols=(0,1,2))
   q=np.loadtxt(f,dtype=np.int64)
   assert q.shape==(nf,4)and(q[:,0]==3).all()
 return tm.Trimesh(vertices=v,faces=q[:,1:],process=False)
def render(v,f,tag,w=380):
 m=tm.Trimesh(v,f,process=False)
 ns=m.vertex_normals;gray=130+120*(ns@[.57,-.125,.81])
 im=Image.new('RGB',(3*w,2*w),'#233246')
 d=ImageDraw.Draw(im)
 for k,(a,b,c) in enumerate([(0,1,2),(0,2,1),(1,2,0)]):
  x=v[:,[a,b]].copy()
  x[:,1]*=-1
  x-=.5*(x.min(0)+x.max(0))
  x*=.90*w/max(np.ptp(x,axis=0))
  q=(x+w/2.).astype(int)
  for j,ix in enumerate([1,-1]):
   z=ix*v[:,c]
   by=np.argsort(z)
   p=q[by]
   pic=np.full((w,w,3),[29,39,48],dtype=np.uint8)
   col=np.clip(gray[by,None]*[1.,.95,.86],20,250).astype(np.uint8)
   pic[p[:,1],p[:,0]]=col
   im.paste(Image.fromarray(pic),(k*w,j*w))
   d.text((k*w+5,j*w+2),f'{tag}  {a} to right, {b} up, {c} x {ix} to viewer',fill='#f5ba79')
 im.save(OUT/'work/qa'/('local_'+tag+'.png'))
def pilot(n):
 t=read(n)
 a=t.body_count
 print(n,len(t.vertices),len(t.faces),'closed',t.is_watertight,'regular',t.is_volume,'body_count',a,'Euler',t.euler_number,'volume',round(t.volume,3),'center',t.centroid.round(2),'range',t.extents.round(2),'box',t.bounding_box_oriented.primitive.extents.round(2),flush=True)
 render(t.vertices,t.faces,str(n))
if __name__=='__main__'and '--inspect'in sys.argv:
 for n in [706,705,1082]:pilot(n)

def counts(t):
 f=t.faces;n=len(t.vertices)
 edges=np.concatenate([f[:,[i,(i+1)%3]]for i in range(3)])
 edges.sort(1)
 key,rev=np.unique(edges[:,0]*n+edges[:,1],return_counts=True)
 k=key[rev!=2]
 u,v=np.divmod(k,n)
 lengths=np.linalg.norm(t.vertices[u]-t.vertices[v],axis=1)
 return dict(points=n,triangles=len(f),bodies=t.body_count,edges=len(key),odd_edges=int((rev%2).sum()),defect_edges=len(k),max_defect_length=float(lengths.max())if len(k)else 0.,consistent=t.is_winding_consistent,closed=t.is_watertight,positive=t.volume>0,volume_mesh=t.volume)
def cast(t,n,shift=0.,ax=2,blocksize=111111,domain=None):
 # Full parity sweep. Keep even nonmanifold contacts under the preannounced V rule.
 # Axis changes do not alter the lattice. Report disagreements on the identical lattice.
 from scipy.ndimage import label
 ref=t if domain is None else domain
 h=ref.extents[2]/n
 dim=np.ceil(ref.extents/h-1.e-9).astype(int);dim[:2]+=3
 org=ref.bounds.mean(axis=0)-dim*h*.5
 org[:2]+=h*(shift+np.array([.039252,-.071336]))
 perm=[(ax+1)%3,(ax+2)%3,ax]
 nend=dim[ax]
 v=((t.vertices-org)/h-.5)[:,perm]
 mat=np.zeros((*dim[perm[:2]],nend+1),dtype=np.int16)
 for k in range(0,len(t.faces),blocksize):
  abc=v[t.faces[k:k+blocksize]]
  a=abc[:,0];b=abc[:,1]-a;c=abc[:,2]-a
  det=b[:,0]*c[:,1]-b[:,1]*c[:,0]
  lo=np.ceil(abc[:,:,:2].min(axis=1)).astype(int)
  count=np.maximum(0,np.floor(abc[:,:,:2].max(axis=1)).astype(int)-lo+1)
  size=count.prod(axis=1)*(abs(det)>1.e-11)
  face=np.repeat(np.arange(len(det)),size)
  j=np.arange(len(face))-np.repeat(np.cumsum(size)-size,size)
  x=lo[face,0]+j//count[face,1];y=lo[face,1]+j%count[face,1]
  dx=x-a[face,0];dy=y-a[face,1]
  u=(dx*c[face,1]-dy*c[face,0])/det[face]
  w=(dy*b[face,0]-dx*b[face,1])/det[face]
  ok=(u>=0)&(w>=0)&(u+w<1.)
  z=(a[face,2]+u*b[face,2]+w*c[face,2])[ok]
  zi=np.clip(np.ceil(z).astype(int),0,nend)
  np.add.at(mat,(x[ok],y[ok],zi),1)
 odd=int((mat.sum(axis=-1)%2).sum())
 mask=(mat.cumsum(2)[:,:,:-1]%2==1).transpose(np.argsort(perm)).copy()
 lab,m=label(mask)
 parts=np.bincount(lab.ravel())[1:]
 keep=lab==(parts.argmax()+1)
 ratio=keep.sum()*h**3/t.volume
 share=keep.sum()/mask.sum()
 diag=dict(n=n,phase=shift,pitch=h,axis=ax,rays_odd=odd,volume_fraction=ratio,all_fraction=mask.sum()*h**3/t.volume,
    retained=share,bodies_cells=m,large_parts=int((parts>parts.sum()*.01).sum()),cells=int(keep.sum()),
    eligible=(.97<=ratio<=1.03 and share>=.99 and odd==0))
 return diag,keep,mask
def rotate(t,i):
 # Use z for the dorsal or image vertical coordinate.
 m=t.copy()
 if i==706:m.vertices=np.column_stack([t.vertices[:,0],t.vertices[:,2],-t.vertices[:,1]])
 if i==1082:m.vertices=np.column_stack([-t.vertices[:,1],t.vertices[:,0],t.vertices[:,2]])
 return m
def sets():
 rows=[];states=[];jobs=[]
 for i in [705,706,1082,'PT_V15-S_caudal','PT_V15-S_cranial']:
  if isinstance(i,int):t=read(i)
  else:
   from m3_cut import raw
   t=raw(i)
  g=counts(t)
  rows.append(dict(source=str(i),**g))
  print(i,g['odd_edges'],g['defect_edges'],g['bodies'],flush=True)
  if g['odd_edges']:continue
  t=rotate(t,i)
  for n,phase in [(40,0.),(56,0.),(76,0.),(96,0.),(76,.30)]:
   ref,mesh,grid=cast(t,n,phase)
   for ax in [0,1,2]:
    r,q,b=cast(t,n,phase,ax)if ax!=2 else (ref,mesh,grid)
    r.update(source=str(i),different_cells=int((b!=grid).sum()))
    states.append(r)
   if i==1082 and ref['eligible']:
    jobs.append((mesh,n,phase,.64,.96))
    if n==76 and phase==0.:
     jobs.extend([(mesh,n,phase,.60,.92),(mesh,n,phase,.68,.98)])
  del t
 a=pd.DataFrame(rows);b=pd.DataFrame(states)
 save(a,'V_surface');save(b,'V_voxel')
 print(b.query("axis==2 and n==76 and phase==0")[['source','volume_fraction','all_fraction','retained','large_parts','eligible']].round(5).to_string(index=False),flush=True)
 return jobs
def fe(job):
 from support3d import connect,faces,assemble,solve
 np.random.seed(15705)
 mask,n,phase,low,high=job
 dx=np.ones(3)/n
 elem,x,conn=connect(mask,dx)
 zones=low+(high-low)*np.array([[.7,.9],[.35,.55]])
 P=faces(mask,elem,conn,x,dx,.15,zones).reshape(len(x),3,4)[:,1,:]
 F=np.zeros((len(x),3,8))
 F[:,1,::2]=P
 F[:,2,1::2]=P
 K=assemble(conn,x,dx)
 out=[]
 for key,h in [('window',low),('ventral',.25)]:
  fix=x[:,2]<h+1.e-10
  assert np.max(abs(F[fix]))<1.e-12
  it='chol'if (~fix).sum()*3<110000 else True
  C,z=solve(K,x,F.reshape(-1,8),it,fix)
  record={f'c{i}{j}':C[i,j]for i in range(8)for j in range(i,8)}
  out.append(dict(n=n,phase=phase,low=low,high=high,bc=key,**z,**record))
 print('UFSM11602a',n,phase,low,len(elem),'completed',flush=True)
 return out
if __name__=='__main__'and '--inspect'not in sys.argv:
 from concurrent.futures import ProcessPoolExecutor
 import os
 jobs=sets()
 if jobs:
  with ProcessPoolExecutor(min(int(os.environ.get('TITAN_JOBS',4)),5))as pool:rows=list(pool.map(fe,jobs))
  save(pd.DataFrame([u for row in rows for u in row]),'V_matrices')

