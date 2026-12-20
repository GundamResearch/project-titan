"""Blender glTF re-import, animation and morph audit. Run from a new factory scene."""
import bpy,os,sys,json,struct
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).parent))
import blend_titan as bb
import check_titan as qa
M=bb.M
def main():
 result={}
 for file in sorted((M/'Exports').glob('*.glb')):
  with file.open('rb')as f:
   h=struct.unpack('<4sIIII',f.read(20));g=json.loads(f.read(h[3]))
   assert h[0]==b'glTF' and h[2]==file.stat().st_size
  S=bb.init();bb.S=S;qa.S=S
  bpy.ops.import_scene.gltf(filepath=str(file))
  objs=[o for o in S.objects if o.type=='MESH']
  problems=[]
  for o in objs:
   if not o.data.materials or not o.data.color_attributes:problems.append(o.name)
  b=dict(meshes=len(objs),materials=len(bpy.data.materials),vertex_color_missing=problems,
   gltf_animations=len(g.get('animations',[])),images=len(g.get('images',[])),faces=sum(len(o.data.polygons)for o in objs))
  if file.stem=='TITAN_animated':
   b['morphs']=qa.morph_test()
   a=qa.motion_test(start=0);a.pop('trajectory');b.update(a)
   bb.studio();S.frame_set(15)
   bb.render('Three-quarter',M/'QA/Roundtrip.png',1216,672,12)
   b['frames']=sorted([(o.name,int(o.animation_data.action.frame_range[1]))for o in S.objects if o.animation_data and o.animation_data.action])
  S.frame_set(15)
  P=np.array([tuple(o.matrix_world@bb.Vector(c))for o in objs for c in o.bound_box])
  b.update(approx_min=P.min(0),approx_max=P.max(0))
  result[file.name]=b;qa.dump('imported.json',result)
  assert len(objs)>3 and not problems
 for n,r in result.items():
  if n=='TITAN_animated.glb':
   assert r['gltf_animations']==1 and r['images']>0 and r['stance_slide_step_m']<2.e-5 and r['max_pose_error']<2e-5 and r['max_contact_height_error_m']<2e-5
 print('Re-imported',len(result),'files successfully')
if __name__=='__main__':main()