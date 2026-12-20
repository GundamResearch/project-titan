"""Three-dimensional solved deformations. Blender 5.x. No script execution on file open."""
import bpy,bmesh,math,numpy as np,os,sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent))
import blend_titan as bb
m=bb.M
a=np.load(m/'Source/Flexure.npz',allow_pickle=False)
off={'low':-.40,'high':0.}
pre=a['pre']
T=[1+10*k for k in range(len(pre))]
def paint(c):
 # Display color encoded as sRGB. Map mm monotonically through a square-root coordinate.
 pal=np.array([[32,70,98],[31,115,140],[30,166,155],[135,204,156],[252,207,105],[237,111,54],[183,48,44]])/255.
 u=np.sqrt(np.clip(np.array(c)/6.25,0,1))
 s=np.stack([np.interp(u,np.linspace(0,1,len(pal)),col)for col in pal.T],-1)
 return np.where(s<=.04045,s/12.92,((s+.055)/1.055)**2.4)

def mesh(label,coll,points,faces,color,material):
 me=bpy.data.meshes.new(label+'  mesh')
 me.from_pydata(points.tolist(),[],faces.tolist() if isinstance(faces,np.ndarray) else faces)
 assert not me.validate(verbose=True),label
 bm=bmesh.new();bm.from_mesh(me)
 assert all(e.is_manifold and e.is_contiguous for e in bm.edges),label
 if bm.calc_volume(signed=True)<0:
  bmesh.ops.reverse_faces(bm,faces=list(bm.faces));bm.to_mesh(me)
 bm.free();me.update()
 ob=bpy.data.objects.new(label,me);bb.coll(coll).objects.link(ob)
 phase=np.broadcast_to(color,points.shape)
 cols=me.color_attributes.new(name='Colour',domain='POINT',type='FLOAT_COLOR')
 cols.data.foreach_set('color',np.c_[phase,np.ones(len(points))].astype('f').ravel())
 me.color_attributes.active_color=cols
 mat=bb.addmat(material);me.materials.append(mat)
 return ob

def frames(o,path,route):
 o.location.z=off[route];o['route']=route
 o['display_Z_offset_m']=off[route]
 o['solved_frames']='1, 11, 21, 31, 41, 51, 61'
 o.shape_key_add(name='00  Unstrained')
 for k,xy in enumerate(path[1:],start=1):
  sk=o.shape_key_add(name=('%02d  %.1f pct shorter'%(k,pre[k]*100)),from_mix=False)
  sk.data.foreach_set('co',xy.astype('f').ravel())
  for i,t in enumerate(T):
   sk.value=float(i==k)
   sk.keyframe_insert(data_path='value',frame=t)
 bb.linear(o.data.shape_keys)
 return o
def rod(coords,r=.0035,n=16):
 a=np.c_[coords[:,0,0],np.zeros(len(coords)),coords[:,0,1]]
 b=np.c_[coords[:,1,0],np.zeros(len(coords)),coords[:,1,1]]
 u=b-a;u=u/np.linalg.norm(u,axis=1,keepdims=True)
 d=np.array([0.,1.,0.]);v=np.cross(u,d)
 th=np.arange(n)*2*np.pi/n
 w=(np.cos(th)[None,:,None]*d+np.sin(th)[None,:,None]*v[:,None])*r
 path=np.concatenate([a[:,None]+w,b[:,None]+w],1)
 f=[(i,(i+1)%n,(i+1)%n+n,i+n)for i in range(n)]
 f.extend([tuple(reversed(range(n))),tuple(range(n,2*n))])
 return path,f

def body(route,k):
 prefix=f'{route}_{k:02d}_'
 ids=a[prefix+'shell']
 path=a[prefix+'X'][ids]+a[prefix+'U'][:,ids]
 mm=np.linalg.norm(path[-1]-path[0],axis=1)*1e3
 return path,a[prefix+'faces'],mm,ids
def build(route):
 name=('01  Elevated' if route=='high' else '02  Shortened')
 child=route.upper()
 for k in range(11):
  path,f,d,ids=body(route,k)
  o=mesh('%s • H27 support %02d'%(child,k),name+' • solved supports',path[0],f,paint(d),'Flexure')
  for lab,kind,vals in [('Displacement_mm_at_3pct','FLOAT',d.astype('f')),('Node_id','INT',ids.astype(np.int32))]:
   at=o.data.attributes.new(name=lab,type=kind,domain='POINT')
   at.data.foreach_set('value',vals)
  o['guide']=int(k);o['peak_mm']=float(np.max(d))
  o['source']='assumed pelvic post' if not k else 'fitted lateral outline, assumed breadth'
  o['traction']='uniform on the outer 20 percent of the facing surface'
  frames(o,path,route)
 for k in range(10):
  q=a[route+'_anchors'][:,k]
  path,f=rod(q)
  o=mesh('%s • link %02d'%(child,k+1),name+' • tensile paths',path[0],f,np.array([.74,.268,.049]),'Tension')
  o['tension_N']=[float(t)for t in a[route+'_tension'][:,k]]
  o['EA_N']=540000.
  o['geometry']='centreline only, radius is a drawing convention'
  frames(o,path,route)
def flat(label,c):
 x=bpy.data.materials.get(label)
 if x:return x
 x=bpy.data.materials.new(label);x.use_nodes=True
 n=x.node_tree.nodes
 sh=n.new('ShaderNodeEmission')
 sh.inputs['Color'].default_value=(*c,1);sh.inputs['Strength'].default_value=1.
 x.node_tree.links.new(sh.outputs['Emission'],n['Material Output'].inputs['Surface'])
 x.diffuse_color=(*c,1)
 return x
def text(label,x,z,size,c=None,align='LEFT'):
 cv=bpy.data.curves.new(label,'FONT');cv.body=label;cv.align_x=align;cv.align_y='CENTER';cv.size=size;cv.resolution_u=6
 cv.materials.append(c or ink)
 ob=bpy.data.objects.new(label,cv);bb.coll('90  Figure labels • front view only').objects.link(ob)
 ob.location=(x,-.08,z);ob.rotation_euler.x=math.pi/2
 return ob
def rect(x0,x1,z0,z1,c):
 me=bpy.data.meshes.new('Key plate')
 me.from_pydata([(x0,0,z0),(x1,0,z0),(x1,0,z1),(x0,0,z1)],[],[(0,1,2,3)])
 o=bpy.data.objects.new('Plate',me)
 bb.coll('90  Figure labels • front view only').objects.link(o)
 me.materials.append(c)
def typeframe():
 global ink
 ink=flat('Ink',(.015,.055,.085));muted=flat('Ink secondary',(.08,.154,.195));ochre=flat('Marked pelvic support',(.52,.10,.025))
 text('TITAN    /    FLEXIBLE SUPPORTS',.151,1.119,.033,ink)
 text('End-state displacement   /   mm',1.096,1.119,.027,muted)
 for i,x in enumerate([0.,.25,1.,2.25,4.,6.25]):
  u=1.555+.126*i
  rect(u,u+.035,1.106,1.132,flat('Level %.2f'%x,paint(x)))
  text('%g'%x,u+.043,1.118,.0275,ink)
 rect(.151,2.296,1.045,1.047,muted)
 for r in ['high','low']:
  z=.735 if r=='high'else .135
  text(r.upper(),.153,z+.027,.052,ink)
  text('11 supports',.155,z-.034,.031,muted)
  text('10 links',.155,z-.073,.031,muted)
  for k in range(11):
   p=a[r+f'_{k:02d}_X']
   x=(p[0,0]+p[10,0])*.5
   text(str(k),x,(.356 if r=='high' else -.040),.033,ochre if not k else muted,'CENTER')
 rect(.151,2.296,-.094,-.092,muted)
 text('0  /  assumed pelvic support      1-10  /  mount-based outlines      3% free shortening at frame 61',.151,-.142,.028,muted)
 text('0.20 m',2.18,-.142,.028,ink,'CENTER')
 rect(2.08,2.28,-.116,-.111,ink)

def stage(s):
 s.render.resolution_percentage=100;s.render.fps=30;s.frame_start=1;s.frame_end=61
 s.render.resolution_x=2880;s.render.resolution_y=1728
 s.cycles.samples=20;s.cycles.use_denoising=True
 s.view_settings.view_transform='Standard';s.view_settings.look='None'
 w=s.world;w.use_nodes=True;bg=w.node_tree.nodes.get('Background')
 bg.inputs['Color'].default_value=(.92,.948,.951,1)
 n=w.node_tree.nodes
 lp=n.new('ShaderNodeLightPath');mathnode=n.new('ShaderNodeMath');mathnode.operation='MULTIPLY_ADD'
 mathnode.inputs[1].default_value=.52;mathnode.inputs[2].default_value=.48
 w.node_tree.links.new(lp.outputs['Is Camera Ray'],mathnode.inputs[0]);w.node_tree.links.new(mathnode.outputs[0],bg.inputs['Strength'])
 bb.control('Travel')
 bb.lamp('Key',(-.85,-2.2,2.7),2.4,90,(1,.95,.88),target=(1.3,0,.59))
 bb.lamp('Fill',(2.8,-2,1),1.8,38,(.85,.91,1),target=(1.3,0,.5))
 bb.lamp('Edge',(2.2,1.1,2.1),2.5,105,(1,.96,.88),target=(1.3,0,.5))
 s.camera=bb.cam('Planes',(1.225,-4,.487),(1.225,0,.487),2.365,False)
 bb.cam('Oblique',(3.18,-4.,1.52),(1.30,0,.49),2.135,False)
 bb.cam('Terminal',(1.56,-2.,1.26),(.655,0,.69),.97,False)
 for i,t in enumerate(T):s.timeline_markers.new('L0 = %.3f L'%(1-pre[i]),frame=t)
 s['geometry']='Metres. High row in source coordinates. Low row drawn 0.400 m below original position.'
 s['path']='Each state solves a static preload equilibrium with joints held fixed. Frame spacing is illustrative.'
 s['field']='Colour always shows displacement magnitude at 3 percent shortening, in mm. Geometry at natural amplitude.'
 s['element']='H27 quadratic hexahedron. Conforming exterior quad tessellation through all surface nodes.'
 s['limits']='Assumed width and tissue law. No fracture or fossil deformation inferred.'
 s['source']='Dempsey et al. (2025) Fig. S1C adapted, DOI 10.1111/brv.70026, CC BY 4.0. Positions and projected AP geometry refitted.'
 s.render.filepath='//Previews/Flexure.png'
 for area in bpy.context.screen.areas:
  if area.type=='VIEW_3D':
   a1=area.spaces.active
   a1.region_3d.view_perspective='CAMERA';a1.region_3d.view_camera_zoom=10
   a1.overlay.show_overlays=False;a1.shading.light='FLAT';a1.shading.color_type='VERTEX'
   a1.shading.background_type='VIEWPORT';a1.shading.background_color=(.58,.67,.69)
 s.frame_set(61)

def run():
 s=bb.init();bb.S=s
 build('high');build('low');typeframe();stage(s)
 bb.device(s)
 bpy.ops.wm.save_as_mainfile(filepath=str(m/'TITAN — Flexure.blend'),compress=True,relative_remap=True)
 for k,view in enumerate(['Planes','Oblique','Terminal']):
  s.camera=bpy.data.objects[view]
  c=bpy.data.collections['90  Figure labels • front view only'];c.hide_render=bool(k)
  s.render.filepath=str(m/'Previews'/['Flexure.png','Flexure-oblique.png','Flexure-detail.png'][k])
  if k:s.render.resolution_x=2070;s.render.resolution_y=1260
  if k==2:s.render.resolution_x=1820;s.render.resolution_y=1440
  bpy.ops.render.render(write_still=True)
if __name__=='__main__':run()