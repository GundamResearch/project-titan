"""Blender QA and glTF delivery. Works on re-opened .blend files only."""
import bpy,bmesh,sys,json,os,numpy as np
from pathlib import Path
from mathutils import Vector
sys.path.insert(0,str(Path(__file__).parent))
import blend_titan as bb
M=bb.M;S=bpy.context.scene;bb.S=S
qa=M/'QA';args=sys.argv[sys.argv.index('--')+1:] if '--' in sys.argv else []
def dump(file,d):
 (qa/file).write_text(json.dumps(d,indent=2,ensure_ascii=False,default=lambda v:v.tolist()),encoding='utf8')
def select_numbers(allowed):
 bpy.ops.object.select_all(action='DESELECT')
 for c in bpy.data.collections:
  if not c.name[:2].isdigit():continue
  c.hide_viewport=c.hide_render=not(int(c.name[:2]) in (allowed+[0,99]))
 bpy.context.view_layer.update()
 for c in bpy.data.collections:
  if c.name[:2].isdigit() and int(c.name[:2])in allowed:
   for o in c.objects:
    o.select_set(True)
    while o.parent:
     o.parent.select_set(True);o=o.parent
def animation_clip(file,rate=50,duration=1.32,label='Acrocanthosaurus  |  stride  1.32 s'):
 # Blender exports rigid targets as simultaneous but separate actions.
 # Combine channels for default players and make t=0 the first contact sample.
 import struct
 p=Path(file);raw=p.read_bytes();h=struct.unpack('<4sIIII',raw[:20]);n=h[3]
 g=json.loads(raw[20:20+n]);blob=bytearray(raw[20+n:])
 anim=dict(name=label,channels=[],samplers=[])
 ids=set();targets=set()
 for a in g['animations']:
  for c in a['channels']:
   key=(c['target']['node'],c['target']['path'])
   assert key not in targets
   targets.add(key)
   anim['channels'].append(c|dict(sampler=c['sampler']+len(anim['samplers'])))
  for s in a['samplers']:ids.add(s['input'])
  anim['samplers']+=a['samplers']
 changed=set()
 for i in ids:
  entry=g['accessors'][i];view=g['bufferViews'][entry['bufferView']]
  off=8+view.get('byteOffset',0)+entry.get('byteOffset',0)
  assert entry['componentType']==5126
  t=np.frombuffer(blob,dtype='<f4',count=entry['count'],offset=off)
  if off not in changed:
   t[:]=np.round((t-t[0])*rate)/rate;changed.add(off)
  entry['min']=[float(t[0])];entry['max']=[float(t[-1])]
  assert abs(float(t[-1])-duration)<1e-5
 g['animations']=[anim];b=json.dumps(g,ensure_ascii=False,separators=(',',':')).encode()
 b+=b' '*(-len(b)%4)
 p.write_bytes(struct.pack('<4sIIII',h[0],h[1],20+len(b)+len(blob),len(b),h[-1])+b+blob)
def export(label,src,motion=False):
 select_numbers(src);S.frame_end=67;S.frame_set(15)
 filename=str(M/'Exports'/(label+'.glb'))
 bpy.ops.export_scene.gltf(filepath=filename,export_format='GLB',use_selection=True,export_extras=True,export_normals=True,export_tangents=True,export_texcoords=True,export_animations=motion,export_animation_mode='SCENE',export_current_frame=True,export_frame_range=True,export_frame_step=1,export_morph=True,export_morph_normal=True,export_morph_animation=False,export_vertex_color='ACTIVE',export_materials='EXPORT',export_yup=True)
 if motion:animation_clip(filename)
def geometry():
 results=[]
 for o in bpy.context.scene.objects:
  if o.type!='MESH' or o.name=='Ground':continue
  m=o.data
  V=np.zeros(len(m.vertices)*3,np.float32);m.vertices.foreach_get('co',V);V=V.reshape(-1,3).astype(float)
  t=np.empty(len(m.loops),np.int32);m.loops.foreach_get('vertex_index',t)
  assert np.isfinite(V).all();tris=V[t].reshape(-1,3,3)
  ar=np.linalg.norm(np.cross(tris[:,1]-tris[:,0],tris[:,2]-tris[:,0]),axis=1)
  bm=bmesh.new();bm.from_mesh(m)
  bad=sum(1 for e in bm.edges if not e.is_manifold);bador=sum(1 for e in bm.edges if not e.is_contiguous)
  vol=bm.calc_volume(signed=True);bm.free()
  r=dict(object=o.name,vertices=len(V),triangles=len(tris),bad_edges=bad,inconsistent_edges=bador,degenerate=int(sum(ar<1.e-12)),signed_volume_m3=vol)
  if 'kg' in o:
   # Flux through x-positive faces, independent of signed tetrahedra used in analysis
   a,b,c=tris.transpose(1,0,2);n=.5*np.cross(b-a,c-a)
   X=(a+b+c);Q=(X*X+a*a+b*b+c*c)/24.
   volume=(n*X/3).sum(0);centroid=(n*Q).sum(0)/volume
   mass=volume[0]*o['density_kg_m3'];ref=np.array([o[k] for k in 'xyz'])
   r.update(kg_from_shell=mass,stored_kg=o['kg'],error_kg=abs(mass-o['kg']),max_centroid_m=float(np.max(abs(centroid-ref))),divergence_volumes_m3=volume)
  results.append(r)
 return results
def morph_test():
 obj=next(o for o in S.objects if 'Axial skin' in o.name)
 k=obj.data.shape_keys.key_blocks
 out={};depg=bpy.context.evaluated_depsgraph_get()
 for label,a,b in [('short',0.,0.),('thin',1.,0.),('thick',0.,1.),('display',.38,.62)]:
  k[1].value=a;k[2].value=b;depg.update()
  v=obj.evaluated_get(depg).data.vertices
  P=np.empty(len(v)*3,np.float32);v.foreach_get('co',P);P=P.reshape(-1,3)
  out[label]=dict(max_z=float(P[:,2].max()),width_over_080m=float(np.ptp(P[P[:,2]>.80,1]))if max(P[:,2])>.8 else 0.)
 assert out['thin']['max_z']-out['short']['max_z']>.32 and out['thick']['width_over_080m']-out['thin']['width_over_080m']>.2
 return out
def motion_test(start=1):
 # Verify animated anatomical centres, length preservation, contact and closure
 reference=np.load(M/'Source/Restoration.npz')
 x=[];mx_err=0.;slide=0.;prev={};gap=0.;footmin=[];tipmin=[]
 for fr in range(1,68):
  S.frame_set(fr-1+start)
  i=(fr-1)%66
  for side,shift in [('L',0.),('R',.5)]:
   active=abs(((i/66+shift+.5)%1.)-.5)<.31+1.e-8
   for name,length,next_name in [('Femur',1.277,'Crus'),('Crus',1.030,'Tarsus'),('Tarsus',.439,'Digits'),('Digits',0.,None)]:
    lab=name+'.'+side
    o=bpy.data.objects[lab];ref=reference['ctrl_'+lab][i].copy();ref[0,3]+=2.706*(fr-1)/66
    mx_err=max(mx_err,abs(np.array(o.matrix_world)-ref).max())
    if next_name:gap=max(gap,(o.matrix_world@Vector((0,0,-length))-bpy.data.objects[next_name+'.'+side].matrix_world.translation).length)
   p=o.matrix_world.translation
   sole=min((q.matrix_world@Vector(v))[2]for q in o.children if q.type=='MESH' and q.visible_get() for v in q.bound_box)
   footmin.append(sole)
   if active:
    tipmin.append(abs(sole))
    if side in prev:slide=max(slide,abs(prev[side]-p.x))
    prev[side]=p.x
   else:prev.pop(side,None)
   x.append(dict(frame=fr,side=side,stance=active,sole_z=sole,x=p.x,y=p.y,z=p.z))
 S.frame_set(15)
 return dict(max_pose_error=float(mx_err),joint_gap_m=gap,stance_slide_step_m=slide,sole_min_m=min(footmin),max_contact_height_error_m=max(tipmin),trajectory=x)
def main():
 atlas='--atlas'in args
 if '--check'in args:
  r=geometry()
  d=dict(meshes=len(r),faces=sum(q['triangles']for q in r),nonmanifold=sum(q['bad_edges']for q in r),inconsistent=sum(q['inconsistent_edges']for q in r),min_volume=min(q['signed_volume_m3']for q in r),degenerate=sum(q['degenerate']for q in r))
  if atlas:
   d['max_mass_error_kg']=max(q.get('error_kg',0.)for q in r)
   d['max_CoM_error_m']=max(q.get('max_centroid_m',0.)for q in r)
  else:
   m=motion_test()
   dump('gait_frames.json',m.pop('trajectory'));d['pose']=m;d['morph']=morph_test()
  print('TITAN_CHECK',d);dump(('atlas' if atlas else 'life')+'_mesh.json',dict(summary=d,objects=r))
 if '--export'in args:
  if not atlas:
   export('TITAN_animated',[1,2,3],True)
   export('TITAN_axial',[4,5,6])
   export('TITAN_muscle',[2,4,6,7,8])
  else:
   for i,label in enumerate(['Acro_sail','Acro_hump','Allosaurus','Tyrannosaurus']):export(label+'_mass',[10+i*3])
 if '--views'in args:
  S.frame_set(15)
  if atlas:
   for i,label in enumerate(['Acro_sail','Acro_hump','Allosaurus','Tyrannosaurus']):
    select_numbers([10+i*3])
    c=bpy.data.objects['Profile'];c.data.ortho_scale=14.8 if i==3 else 12.63 if i<2 else 9.47
    c.location.z=3.5 if i in (0,1,3)else 3.92
    bb.render('Profile',M/'Previews'/(label+'_mass.png'),1824,820,16,True)
  else:
   for mode,view,label,w,h,alpha in [('life','Profile','Profile',3040,1240,False),('life','Profile','Animal',2960,1050,True),('life','Three-quarter','Three-quarter',2400,1420,False),('life','Face','Face',1596,966,False),('life','Dorsal','Dorsal',2496,832,False),('life','Reverse','Reverse',2100,1210,False),('spine','Guide detail','Paths',2048,1096,True),('systems','Profile','Anatomy',2640,1024,True),('life','Foot contact','Foot',1440,906,False)]:
    bb.layers(mode)
    bb.render(view,M/'Previews'/(label+'.png'),w,h,28 if mode=='life'else 18,alpha)
if __name__=='__main__':main()