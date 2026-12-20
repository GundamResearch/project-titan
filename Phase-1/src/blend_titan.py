"""Standalone Blender builder. Invoke with --background --factory-startup --disable-autoexec.
No CDN, no runtime add-ons, no Python code embedded in the .blend. SI coordinates.
"""
import bpy,bmesh,os,json,sys,numpy as np
from mathutils import Vector,Matrix
from pathlib import Path
import math
M=Path(os.environ['TITAN_3D']) if 'TITAN_3D'in os.environ else Path(__file__).resolve().parents[1]
SRC=M/'Source'
def init():
 bpy.ops.wm.read_factory_settings(use_empty=True)
 S=bpy.context.scene;S.name='TITAN • Acrocanthosaurus atokensis'
 S.unit_settings.system='METRIC';S.unit_settings.scale_length=1;S.unit_settings.length_unit='METERS'
 S.render.engine='CYCLES';S.cycles.samples=32;S.cycles.max_bounces=4;S.cycles.use_denoising=True
 S.render.resolution_percentage=100;S.render.film_transparent=False
 S.render.image_settings.file_format='PNG';S.render.image_settings.color_mode='RGBA'
 S.view_settings.view_transform='AgX';S.view_settings.look='AgX - Medium High Contrast'
 S.render.fps=50;S.render.fps_base=1.0;S.frame_start=1;S.frame_end=66
 S.render.resolution_x=1920;S.render.resolution_y=900
 S.render.filepath='//Previews/Frame.png'
 S.render.use_file_extension=True
 w=bpy.data.worlds.new('Pale north light');w.use_nodes=True;S.world=w
 w.node_tree.nodes['Background'].inputs['Color'].default_value=(.69,.78,.9,1)
 w.node_tree.nodes['Background'].inputs['Strength'].default_value=.255
 bpy.context.preferences.filepaths.save_version=0
 return S
def device(S):
 p=bpy.context.preferences.addons['cycles'].preferences
 try:
  p.compute_device_type='OPTIX';p.refresh_devices()
  for d in p.devices:d.use=d.type=='OPTIX'
  if any(d.use for d in p.devices):S.cycles.device='GPU'
  print('Cycles',S.cycles.device,[(d.type,d.name,d.use)for d in p.devices])
 except Exception as e:print(e)
def coll(name):
 if name not in bpy.data.collections:
  c=bpy.data.collections.new(name);S.collection.children.link(c)
 return bpy.data.collections[name]
def addmat(label):
 mat=bpy.data.materials.get(label)
 if mat:return mat
 mat=bpy.data.materials.new(label);mat.use_nodes=True
 prop=mat.node_tree.nodes.get('Principled BSDF')
 prop.inputs['Roughness'].default_value={'Wet':.26,'Horn':.35,'Bone':.63,'Ivory':.29,'Hide':.59}.get(label,.52)
 prop.inputs['Specular IOR Level'].default_value={'Wet':.55,'Horn':.37,'Ivory':.44}.get(label,.25)
 c=mat.node_tree.nodes.new('ShaderNodeVertexColor');c.layer_name='Colour';c.location=(-370,220)
 mat.node_tree.links.new(c.outputs[0],prop.inputs['Base Color'])
 if label=='Hide':
  nm=mat.node_tree.nodes.new('ShaderNodeNormalMap');nm.location=(-270,-130)
  nm.inputs['Strength'].default_value=.87
  t=mat.node_tree.nodes.new('ShaderNodeTexImage');t.location=(-580,-135)
  t.image=bpy.data.images.load(str(M/'Textures/Tegument_Normal.png'),check_existing=True)
  t.image.colorspace_settings.name='Non-Color';t.image.pack()
  mat.node_tree.links.new(t.outputs[0],nm.inputs['Color']);mat.node_tree.links.new(nm.outputs[0],prop.inputs['Normal'])
 return mat
def control(name,parent=None):
 obj=bpy.data.objects.new(name,None);coll('00  Motion controls').objects.link(obj)
 obj.empty_display_type='PLAIN_AXES';obj.empty_display_size=.109
 if parent:obj.parent=bpy.data.objects[parent]
 obj.rotation_mode='QUATERNION';return obj
def linear(obj):
 if not obj.animation_data or not obj.animation_data.action:return
 for layer in obj.animation_data.action.layers:
  for strip in layer.strips:
   for bag in strip.channelbags:
    for fc in bag.fcurves:
     for k in fc.keyframe_points:k.interpolation='LINEAR'
def geometry(stem,atlas=False):
 meta=json.loads((SRC/(stem+'.json')).read_bytes());npz=np.load(SRC/(stem+'.npz'),allow_pickle=False)
 settings=meta['settings'];N=settings['frames']
 move=control('Travel')
 if not atlas:
  for j in [0,N]:
   move.location.x=settings['forward_m']*j/N
   move.keyframe_insert(data_path='location',frame=j+1)
  linear(move)
 parents={}
 for name,par in meta['controls'].items():
  obj=control(name);parents[name]=par
  rows=npz['ctrl_'+name]
  quat=None
  for j in range(N+1 if len(rows)>1 else 1):
   mat=Matrix(rows[j%len(rows)].tolist());v=mat.to_quaternion()
   if quat is not None:v.make_compatible(quat)
   obj.rotation_quaternion=v;quat=v.copy();obj.location=mat.translation
   if len(rows)>1:
    obj.keyframe_insert(data_path='location',frame=j+1);obj.keyframe_insert(data_path='rotation_quaternion',frame=j+1)
  linear(obj)
 for name,parent in parents.items():
  if parent:bpy.data.objects[name].parent=bpy.data.objects[parent]
 for rec in meta['objects']:
  k=rec['key'];me=bpy.data.meshes.new(rec['name']);V=npz[k+'v'];tri=np.ascontiguousarray(npz[k+'f'])
  obj=bpy.data.objects.new(rec['name'],me);coll(rec['collection']).objects.link(obj)
  if rec['parent']:obj.parent=bpy.data.objects[rec['parent']]
  verts=len(V);faces=len(tri)
  me.vertices.add(verts);me.vertices.foreach_set('co',V.ravel())
  me.loops.add(3*faces);me.loops.foreach_set('vertex_index',tri.ravel())
  me.polygons.add(faces);me.polygons.foreach_set('loop_start',np.arange(0,faces*3,3,dtype=np.int32))
  me.polygons.foreach_set('use_smooth',np.full(faces,rec['mat']!='Hull',dtype=np.bool_))
  me.update(calc_edges=True);me.validate(verbose=False)
  if rec['mat']=='Hide':
   uv=me.uv_layers.new(name='Surface');uv.uv.foreach_set('vector',npz[k+'uv'].ravel())
  C=me.color_attributes.new(name='Colour',type='BYTE_COLOR',domain='POINT')
  value=np.column_stack([npz[k+'c'].astype(np.float32)/255,np.ones(len(V),np.float32)])
  C.data.foreach_set('color_srgb',value.ravel());me.color_attributes.active_color=C
  me.materials.append(addmat(rec['mat']))
  for label,val in rec['extras'].items():obj[label]=val
  if rec['shapes']:
   basis=obj.shape_key_add(name='00  Low back',from_mix=False)
   for i,key in enumerate(rec['shapes']):
    sh=obj.shape_key_add(name=key,from_mix=False);sh.data.foreach_set('co',npz[k+'key'+str(i)].ravel());sh.value=[.38,.62][i]
  me.update()
 npz.close()
 S.frame_set(settings['static_frame']);return settings
def plain(name,color,rough=.7):
 mat=bpy.data.materials.new(name);mat.use_nodes=True
 prop=mat.node_tree.nodes['Principled BSDF'];prop.inputs['Base Color'].default_value=(*color,1);prop.inputs['Roughness'].default_value=rough
 return mat
def aim(e,p):e.rotation_euler=(Vector(p)-e.location).to_track_quat('-Z','Y').to_euler()
def cam(name,eye,target,scale,parent=True,kind='ORTHO'):
 a=bpy.data.cameras.new(name);a.type=kind;a.ortho_scale=scale;a.lens=scale if kind=='PERSP'else 52.
 ob=bpy.data.objects.new(name,a);coll('99  Studio').objects.link(ob)
 if parent:ob.parent=bpy.data.objects['Travel']
 ob.location=eye;aim(ob,target)
 return ob
def lamp(name,point,size,energy,color,target=(0,0,1.9)):
 a=bpy.data.lights.new(name,'AREA');a.energy=energy;a.color=color;a.shape='DISK';a.size=size
 o=bpy.data.objects.new(name,a);coll('99  Studio').objects.link(o);o.location=point;aim(o,target)
 o.parent=bpy.data.objects['Travel']
def studio():
 lamp('Key • apricot',(3.4,-4,8.7),5.6,1200,(1,.89,.76))
 lamp('Fill • low lateral',(-5,-4.5,4.2),6.8,446,(.71,.84,1))
 lamp('Spine rim • skylight',(-1,3.7,6.3),4.9,1710,(1.,.87,.68))
 lamp('Face fill',(8,-3,3.5),3.,185,(.95,.91,.87),(3.8,0,2.2))
 me=bpy.data.meshes.new('Seamless ground');me.from_pydata([(-100,-100,-.001),(100,-100,-.001),(100,100,-.001),(-100,100,-.001)],[],[(0,1,2,3)])
 ob=bpy.data.objects.new('Ground',me);coll('99  Studio').objects.link(ob)
 me.materials.append(plain('Limestone • backdrop',(.39,.421,.404)))
 S.camera=cam('Profile',(-.90,-17.,3.03),(-.90,0.,1.67),12.65)
 cam('Three-quarter',(10.8,-12.4,5.85),(-.66,0,1.85),10.86)
 cam('Face',(6.38,-4.59,2.96),(3.895,0.,2.105),2.05)
 cam('Reverse',(-10.5,14.,6.),(-.95,0.,1.69),11.35)
 cam('Dorsal',(-.9,-.30,13.),(-.9,0,1.9),12.62)
 cam('Guide detail',(2.7,-6,3.9),(1.93,0,2.65),3.82)
 cam('Axial plan',(1.99,-8.,2.87),(1.99,0.,2.87),3.63)
 cam('Foot contact',(.5,-5,1.35),(.15,0,.8),3.0)
def layers(mode):
 show={'life':[0,1,2,3,99],'atlas':[0,10,12,99],'muscles':[0,4,7,8,99],'spine':[0,4,5,6,99],'high':[0,4,6,99],'low':[0,4,5,99],'systems':[0,2,4,6,7,8,99]}[mode]
 for c in bpy.data.collections:
  if not c.name[:2].isdigit():continue
  visible=int(c.name[:2])in show
  c.hide_viewport=c.hide_render=not visible
def save(filename):
 S.frame_set(15)
 S['Coordinate convention']='metres, x cranial / y left / z up. Origin reference at hip in source. Animated root travels in world X.'
 for a in bpy.context.screen.areas:
  if a.type=='VIEW_3D':
   a.spaces.active.region_3d.view_perspective='CAMERA'
   a.spaces.active.region_3d.view_camera_zoom=11.
   a.spaces.active.shading.color_type='VERTEX'
   a.spaces.active.shading.light='STUDIO'
   a.spaces.active.overlay.show_overlays=False
 bpy.ops.wm.save_as_mainfile(filepath=str(M/filename),compress=True,relative_remap=True)
def render(view,dst,width=1450,height=710,samples=12,alpha=False):
 device(S)
 S.camera=bpy.data.objects[view]
 S.render.resolution_x=width;S.render.resolution_y=height;S.cycles.samples=samples
 S.render.film_transparent=alpha
 bpy.data.objects['Ground'].hide_render=alpha
 S.render.filepath=str(dst);bpy.ops.render.render(write_still=True)
def main(args):
 global S
 S=init();atlas='--atlas'in args
 settings=geometry('Atlas' if atlas else 'Restoration',atlas)
 studio();layers('atlas'if atlas else 'life')
 if not atlas:
  S['Display status']='Comparative working illustration. Surface pattern, facial tissue, tendon widths and hues are hypotheses.'
  S['One stride']='Frames 1 to 67 inclusive with repeated end pose. 50 fps, 1.32 s, 2.706 m. Camera travels with model.'
  S['Rig']='Keyed rigid segment controls. Axial skin has two additive endpoint shape keys. No simulation scripts in this file.'
  for j,lab in [(1,'Left mid-stance'),(15,'Right loading'),(34,'Right mid-stance'),(48,'Left loading'),(67,'One stride')]:S.timeline_markers.new(lab,frame=j)
 save('TITAN — Mass atlas.blend' if atlas else 'TITAN — Acrocanthosaurus.blend')
 if '--quick'in args:
  for angle,w,h in [('Profile',1700,720),('Three-quarter',1400,760),('Face',1190,810)]:
   render(angle,M/'Previews'/(angle+'.png'),w,h,10)
if __name__=='__main__':main(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])