"""Verify the reopened scene and one animated glTF against the solved fields."""
from pathlib import Path
import bpy,bmesh,sys,os,numpy as np,json,math,struct
sys.path.insert(0,str(Path(__file__).parent))
import flex_blend as fb
from mathutils import Vector
m=fb.m
def models():return [o for o in bpy.context.scene.objects if o.type=='MESH' and 'route' in o]
def check(origin):
 from mathutils.kdtree import KDTree
 s=bpy.context.scene
 obs=models()
 assert len(obs)==42,len(obs)
 problems=[];area=1e15;deg=0
 for o in obs:
  if not o.data.color_attributes:problems.append(o.name+' no colour')
  if not o.data.shape_keys or len(o.data.shape_keys.key_blocks)!=7:problems.append(o.name+' shape keys')
  bm=bmesh.new();bm.from_mesh(o.data)
  if origin==1 and not all(e.is_manifold and e.is_contiguous for e in bm.edges):problems.append(o.name+' mesh')
  if bm.calc_volume(signed=True)<0:problems.append(o.name+' orientation')
  area=min(area,min(x.calc_area()for x in bm.faces))
  deg+=sum(x.calc_area()<1.e-13 for x in bm.faces)
  bm.free()
 assert not problems and deg==0,(problems,deg)
 by_frame=[]
 for i,f in enumerate(fb.T):
  sf=f-1+origin;s.frame_set(sf);deps=bpy.context.evaluated_depsgraph_get()
  delta=0.;peak=0.
  for o in obs:
   route=o['route']
   if 'guide'in o:
    coords=fb.body(route,int(o['guide']))[0][i]
   else:
    index=int(o.name.split()[-1])-1
    coords=fb.rod(fb.a[route+'_anchors'][:,index])[0][i]
   p=o.evaluated_get(deps)
   x=np.zeros(len(p.data.vertices)*3,np.float32);p.data.vertices.foreach_get('co',x);x=x.reshape(-1,3)
   w=np.asarray(p.matrix_world)
   x=x@w[:3,:3].T+w[:3,3]-np.array([0.,0.,fb.off[route]])
   if len(x)==len(coords) and abs(x-coords).max()<.000001:err=np.max(np.linalg.norm(x-coords,axis=1))
   else:
    tree=KDTree(len(coords))
    for k,v in enumerate(coords):tree.insert(v,k)
    tree.balance()
    nearest=np.array([tree.find(v)[1]for v in x])
    assert len(np.unique(nearest))==len(coords)
    err=np.linalg.norm(x-coords[nearest],axis=1).max()
    if err>=3e-6:print(o.name,'err',err,'frame',sf)
   delta=max(delta,err)
  by_frame.append(dict(frame=sf,shortening_pc=round(.5*i,2),max_node_error_m=float(delta)))
  print(by_frame[-1],flush=True)
  assert delta<3e-6
 return dict(mesh_count=len(obs),min_area_m2=area,degenerate=deg,problems=problems,frame_checks=by_frame)
def main():
 native=check(1)
 bpy.context.scene.frame_set(1)
 bpy.ops.object.select_all(action='DESELECT')
 for obj in models():obj.select_set(True)
 out=m/'Exports/TITAN_flexure.glb'
 bpy.ops.export_scene.gltf(filepath=str(out),export_format='GLB',use_selection=True,export_extras=True,
  export_normals=True,export_tangents=False,export_texcoords=False,export_animations=True,export_animation_mode='SCENE',
  export_current_frame=True,export_frame_range=True,export_frame_step=1,export_morph=True,export_morph_normal=True,
  export_morph_animation=True,export_vertex_color='ACTIVE',export_materials='EXPORT',export_yup=True)
 import check_titan
 check_titan.animation_clip(out,30,2.,'Quasistatic sequence  |  0 to 3 percent shortening')
 with out.open('rb')as f:
  h=struct.unpack('<4sIIII',f.read(20));g=json.loads(f.read(h[3]))
  assert h[0]==b'glTF' and h[2]==out.stat().st_size and len(g['animations'])==1
 bpy.ops.wm.read_factory_settings(use_empty=True)
 bpy.context.scene.render.fps=30
 bpy.ops.import_scene.gltf(filepath=str(out))
 imported=check(0)
 (m/'QA/Flexure.json').write_text(json.dumps(dict(native=native,glb=imported),indent=2),encoding='utf8')
if __name__=='__main__':main()