"""DICOM to display surfaces and measured section coordinates. No hole filling.
Physical coordinates preserved in the reversible rigid frame file. All meshes in metres.
"""
import os,sys,json,numpy as np
from pathlib import Path
from volume import load,OUT,R
from skimage.measure import marching_cubes
from functools import lru_cache
import trimesh as tm
import hashlib
M=Path(os.environ['TITAN_MODEL_DIR'])
S=M/'Source';X=M/'Exports'
for a in [S,S/'Recorded',S/'Experiments',X,M/'Scenes',M/'Previews']:a.mkdir(parents=True,exist_ok=True)
def dump(path,info):
 path.write_text(json.dumps(info,indent=2,default=lambda x:x.tolist()if isinstance(x,np.ndarray)else x.item(),allow_nan=False),encoding='utf8')
def metrics(m):
 ids=m.faces.astype('int64');n=len(m.vertices)
 lo=[];vol=0.;area=0.
 for k in range(0,len(ids),100000):
  y=m.vertices[ids[k:k+100000]]
  det=np.einsum('ij,ij->i',np.cross(y[:,0],y[:,1]),y[:,2])
  vol+=det.sum()/6
  area+=np.linalg.norm(np.cross(y[:,1]-y[:,0],y[:,2]-y[:,0]),axis=1).sum()/2
 edges=[]
 for i in range(3):
  a=ids[:,i];b=ids[:,(i+1)%3]
  edges.append(np.minimum(a,b)*n+np.maximum(a,b))
 e=np.concatenate(edges);e.sort()
 j=np.where(np.diff(e))[0];r=np.diff(np.r_[-1,j,len(e)-1])
 return dict(vertices=n,triangles=len(ids),dimensions_mm=m.extents*1000,boundary_edges=(r==1).sum(),multi_edges=(r>2).sum(),signed_ml=vol*1.e6,area_mm2=area*1.e6)
def export(name,mesh):
 info=metrics(mesh)
 if info['signed_ml']<0:
  mesh.faces=np.asarray(mesh.faces)[:,::-1]
  info['signed_ml']*=-1
 dest=X/(name+'.ply')
 mesh.export(dest,file_type='ply',encoding='binary')
 with dest.open('rb')as f:info['sha256']=hashlib.file_digest(f,'sha256').hexdigest()
 return info
@lru_cache(None)
def engine():
 if os.name!='nt':
  import pymeshlab as p
  return p
 # Restrict the plugin loader to the decimator and use its relative path to avoid
 # UTF-8 conversion of ANSI error text when some unrelated Qt plugin is unavailable.
 import importlib.util
 root=Path(importlib.util.find_spec('pymeshlab').origin).parent.absolute()
 old=Path.cwd()
 os.environ['QT_PLUGIN_PATH']=str(root)
 os.environ['PATH']=str(root)+os.pathsep+os.environ['PATH']
 with os.add_dll_directory(str(root)):
  try:
   os.chdir(root);sys.path.insert(0,str(root))
   import pmeshlab as p
   p.load_plugin('lib/plugins/filter_meshing.dll')
  finally:os.chdir(old);sys.path.pop(0)
 return p
def compact(m,n):
 p=engine()
 ms=p.MeshSet()
 ms.add_mesh(p.Mesh(vertex_matrix=np.ascontiguousarray(m.vertices*1000.),face_matrix=np.ascontiguousarray(m.faces,dtype='i4')))
 ms.apply_filter('meshing_decimation_quadric_edge_collapse',targetfacenum=n,preservetopology=True,preservenormal=True,qualitythr=.35,optimalplacement=True,autoclean=True)
 u=ms.current_mesh()
 return tm.Trimesh(vertices=u.vertex_matrix()/1000.,faces=u.face_matrix(),process=False)
def build(part):
 name='YPM57100_P'if part.startswith('D') else 'YPM57100_Q'
 v,d=load(part)
 hdr=json.loads((OUT/'results'/('dicom_'+part+'.json')).read_bytes())
 F=np.asarray(hdr['direction_zyx'])
 # Rows map raw [stack,row,column] millimetres to oriented world axes.
 w=np.array([[1.,0.,0.],[0.,-1.,0.],[0.,0.,1.]])if name.endswith('P')else np.array([[1.,0.,0.],[0.,0.,-1.],[0.,-1.,0.]])
 rot=F.T@w
 assert np.allclose(rot.T@rot,np.eye(3)) and np.isclose(np.linalg.det(rot),1.)
 coords,idx,_,_=marching_cubes(v,level=700.5,spacing=tuple(d),allow_degenerate=False,gradient_direction='descent')
 x=np.array(coords,dtype=float)@w
 center=(x.min(0)+x.max(0))/2
 m=tm.Trimesh(vertices=(x-center)/1000,faces=idx,process=False)
 print(part,'constructed',len(idx),flush=True)
 a=export(name+'_raw',m)
 print('raw',a,flush=True)
 volume=float((v>700).sum()*np.prod(d)/1000.)
 lm=compact(m,230000)
 b=export(name+'_view',lm)
 print('view',b,flush=True)
 web=compact(lm,63000)
 c=export(name+'_lite',web)
 assert abs(a['signed_ml']/volume-1.)<.08
 z=np.load(OUT/'results'/('profiles_'+part+'.npz'))
 overlays={}
 for f in z.files:
  if not f.endswith('_center_mm'):continue
  key=f.split('_center')[0]
  def get(col):return z[key+'_'+col]
  def change(p,origin=True):
   q=p if name.endswith('P')else p[..., [0,2,1]]
   return (q@w-center*origin)/1000
  C=change(get('center_mm'))
  ix=change(get('ap'),False)*1000;iy=change(get('ml'),False)*1000
  overlays[key]=dict(center_m=C,direction_AP=ix,direction_ML=iy,u_mm=get('u_mm'),outer_a_mm=get('left_mm'),outer_b_mm=get('right_mm'))
 dump(S/'Recorded'/(name+'_section_frames.json'),overlays)
 entry=dict(part=part,source=hdr,units='m',threshold=700.5,raw_axis_to_oriented_mm=w,origin_oriented_mm=center,dicom_to_oriented=rot,voxel_ml=volume,raw=a,display=b,lite=c)
 dump(S/'Recorded'/(name+'.json'),entry)
 return entry
if __name__=='__main__':
 for k in sys.argv[1:]or ['D9-D12_S1','sacrum']:build(k)
