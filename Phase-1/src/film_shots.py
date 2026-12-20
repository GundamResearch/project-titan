"""Original Blender plates from the animated TITAN file, with a periodic world ground.
Render one unique stride for repeated profile motion and an orbit with physical parallax.
"""
import bpy,sys,os,numpy as np,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent))
import blend_titan as bb
from mathutils import Vector
R=Path(os.getenv('TITAN_ROOT',Path(__file__).resolve().parents[1]))
DIR=R/'work/renders'
S=bpy.context.scene;bb.S=S;bb.device(S);bb.layers('life')
args=sys.argv[sys.argv.index('--')+1:]
S.render.resolution_percentage=100;S.render.resolution_x=1920;S.render.resolution_y=1080
S.cycles.samples=13;S.cycles.use_adaptive_sampling=True;S.cycles.use_denoising=True
S.render.use_persistent_data=True
S.render.image_settings.file_format='PNG';S.render.image_settings.compression=12
def scene():
 # Shadow-receiving ground. Ticks are fixed in the lab frame and repeat at a stride.
 g=bpy.data.objects['Ground'];g.data.materials.clear()
 g.data.materials.append(bb.plain('Basalt',(0.033,0.042,0.047)))
 g.location.z=-.002
 for n,alpha in [('Key • apricot',1.),('Fill • low lateral',1.30),('Spine rim • skylight',1.55),('Face fill',1.18)]:
  q=bpy.data.objects.get(n)
  if q:q.data.energy*=alpha
 V=[];F=[]
 def strip(x,y,a,b,z):
  i=len(V);V.extend([(x-a,y-b,z),(x+a,y-b,z),(x+a,y+b,z),(x-a,y+b,z)]);F.append((i,i+1,i+2,i+3))
 for j in range(-90,101):
  x=j*2.706/6
  for sg in [-1,1]:
   strip(x,sg*.611,.006,.116 if j%6==0 else .042,-.001)
 for sg in [-1,1]:strip(0.,sg*.59,46.,.002,-.0011)
 t=bpy.data.meshes.new('Ground marks');t.from_pydata(V,[],F)
 ob=bpy.data.objects.new('World ticks',t);bb.coll('99  Studio').objects.link(ob)
 t.materials.append(bb.plain('Chalk',(0.22,.234,.22)))
def pose(j):
 S.frame_set(1+(j%33)*2)
def draw(f):
 S.render.filepath=str(f);bpy.ops.render.render(write_still=True)
def shoot(name,N):
 d=DIR/name;d.mkdir(parents=True,exist_ok=True)
 for j in range(N):
  f=d/f'{j:04d}.png'
  if f.exists()and '--redo' not in args:continue
  t=j/max(N-1,1);u=t*t*(3.-2*t)
  pose(j);cam=bpy.data.objects['Profile'];S.camera=cam
  if name=='walk':
   S.cycles.samples=22
   target=Vector((-.89,0.,1.8));cam.location=target+Vector((0,-17,3.6));cam.data.ortho_scale=13.56
   bb.aim(cam,target)
  if name=='intro':
   # Begin beside the skull. Track the skin up to the tallest neural spines.
   target=Vector((3.73-3.18*u,0.,2.28+.47*u));phi=.69-.51*u
   cam.location=target+Vector((13.*math.sin(phi),-13.*math.cos(phi),2.6+2.7*u));cam.data.ortho_scale=3.16+3.3*u
   bb.aim(cam,target)
  if name=='orbit':
   phi=(1-u)*.91-.105
   target=Vector((-.51-.38*u,.0,1.68));cam.location=target+Vector((15.*math.sin(phi),-15.*math.cos(phi),5.7-3.6*u))
   bb.aim(cam,target);cam.data.ortho_scale=11.43+2.05*u
  if name=='out':
   phi=.018-.994*u
   target=Vector((-.88+.24*u,0.,1.58));cam.location=target+Vector((15.*math.sin(phi),-15.*math.cos(phi),2.3+5.15*u))
   bb.aim(cam,target);cam.data.ortho_scale=13.65-2.68*u
  if name=='compare':
   pose(7)
   target=Vector((.55,0.,2.48));cam.location=target+Vector((8.-5.5*u,-11.,3.9));cam.data.ortho_scale=6.75
   bb.aim(cam,target)
   obj=next(o for o in S.objects if o.name.startswith('Axial skin'))
   keys=obj.data.shape_keys.key_blocks
   h=.5-.5*math.cos(math.pi*u);keys[1].value=1.-h;keys[2].value=h
  draw(f)
if __name__=='__main__':
 scene()
 for n,cnt in [('walk',33),('intro',225),('orbit',210),('out',312),('compare',145)]:
  if n in args:shoot(n,cnt)