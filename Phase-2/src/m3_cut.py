"""Work with the source surfaces in memory. Share measurements, not derivative meshes."""
from archive_m3 import M
import zipfile,trimesh,io,os,sys,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image,ImageDraw
from sections import R,OUT,save,write
QA=OUT/'work/qa'
def objects():
 for n in range(44,49):
  with zipfile.ZipFile(M/f'M3_{n}.zip')as z:
   for key in sorted(z.namelist()):
    if key.lower().endswith('.stl'):
     name=Path(key).stem
     yield n,name,trimesh.load(io.BytesIO(z.read(key)),file_type='stl',process=True)
def inspect():
 w=184;h=174;n=3
 im=Image.new('RGB',(n*w*2,h*14),'#152533')
 for k,(j,code,t) in enumerate(objects()):
  x=k//14*(n*w);y=(k%14)*h
  print(code,len(t.faces),'closed',t.is_watertight,t.bounds.mean(axis=0).round(1),t.extents.round(2))
  verts=t.vertices.copy()
  for i,(a,b)in enumerate([(0,1),(0,2),(1,2)]):
   p=verts[:,[a,b]]-t.bounds.mean(0)[[a,b]]
   p[:,1]*=-1
   uv=np.int32(p*((h-19)/max(t.extents))+[(w-1)/2,(h+12)/2])
   px=np.zeros((h,w,3),np.uint8);px[uv[:,1],uv[:,0]]=[230,220,200]
   block=Image.fromarray(px);d=ImageDraw.Draw(block)
   d.text((4,1),code+str((a,b)),fill='#35b9cb')
   im.paste(block,(x+i*w,y))
 im.save(QA/'m3_raw.png')
if __name__=='__main__'and '--inspect'in sys.argv:inspect()


from shapely import Polygon,MultiPolygon
from scipy.spatial import ConvexHull
from scipy.spatial.transform import Rotation
from functools import lru_cache
from scipy.linalg import eigh
@lru_cache(maxsize=1)
def windows():return pd.read_csv(R/'data/M3_windows.csv').set_index('stem')
def raw(stem):
 n=int(windows().loc[stem,'m3'])
 with zipfile.ZipFile(M/f'M3_{n}.zip')as z:
  k=next(t for t in z.namelist()if Path(t).stem==stem.replace('TG_LS_','TG_L5-S_') and t.lower().endswith('.stl'))
  return trimesh.load(io.BytesIO(z.read(k)),file_type='stl',process=True)
def normal(stem,start=None,stop=None):
 t=raw(stem)
 w=windows().loc[stem]
 if start is None:start=w.start
 if stop is None:stop=w.end
 off=t.bounds.mean(axis=0);off[2]=t.bounds[0,2]+start*t.extents[2]
 size=(stop-start)*t.extents[2]
 t.vertices=(t.vertices-off)/size
 return t,size
def ring(t,z):
 # Surface intersection, stitching only identical segment ends at 8 decimal places in normalized units.
 seg=trimesh.intersections.mesh_plane(t,plane_normal=[0,0,1],plane_origin=[0,0,z])[:,:,:2]
 if len(seg)==0:return None,0,0.
 from shapely import polygonize,get_parts,linestrings
 out=get_parts(polygonize(linestrings(seg.round(8))))
 if not len(out):
  # Self-crossing closed traces (e.g. PT_V15-S_cranial). Insert crossing nodes only.
  import shapely as s
  v=s.line_merge(s.multilinestrings(linestrings(seg.round(8))))
  if s.is_closed(s.get_parts(v)).all():
   out=get_parts(polygonize(get_parts(s.node(v))))
 if not len(out):return None,0,0.
 a=sorted(out,key=lambda x:-x.area)
 main=Polygon(a[0].exterior)
 return np.array(main.exterior.coords)[:-1],len(a),a[0].area/sum(b.area for b in a)
def column(t,z):
 r=ring(t,z)
 if r[0] is None:raise ValueError('No ring')
 return r[0]
def moments(q):
 # Coordinates (ML, AP). Exact polygonal raw moments.
 x,y=q.T;u,v=np.roll(q,-1,axis=0).T;det=x*v-u*y
 A=det.sum()/2
 c=np.array([np.dot(det,x+u),np.dot(det,y+v)])/(6*A)
 mx,my,xy=det@(x*x+x*u+u*u)/12,det@(y*y+y*v+v*v)/12,det@(2*x*y+x*v+u*y+2*u*v)/24
 S=np.array([[mx,xy],[xy,my]])/A-np.outer(c,c)
 val,U=eigh(S);pts=(q-c)@U;B,L=np.ptp(pts,axis=0)
 assert min(val)>0
 I=abs(A)*val[1]
 v0=B*L**3/12
 b,d=np.ptp(q,axis=0)
 return dict(ml_n=B,ap_n=L,area_n2=abs(A),I_n4=I,shape=I/v0,shape_axis=(abs(A)*S[1,1])/(b*d**3/12),angle=np.degrees(np.arccos(min(1.,abs(U[1,1])))),cx=c[0],cy=c[1],aspect=L/B)
def shape_rows():
 logs=[];rows=[]
 for name,w in windows().iterrows():
  t,size=normal(name)
  logs.append(dict(id=w.id,m3=w.m3,stem=name,include=w.include,source_closed=t.is_watertight,consistent=t.is_winding_consistent,faces=len(t.faces),height_share=w.end-w.start,window_source_units=size,nloops=0,no_ring=0))
  if not w.include:continue
  for i,z in enumerate(np.linspace(.25,.75,7)):
   q,n,f=ring(t,z)
   if q is None:logs[-1]['no_ring']+=1;continue
   logs[-1]['nloops']+=1
   data=moments(q)
   rows.append(dict(id=w.id,m3=w.m3,stem=name,plane=i+1,z=z,components=n,fraction=f,**data))
 save(pd.DataFrame(logs),'M3_inventory')
 d=pd.DataFrame(rows);save(d,'M3_cross')
 return d
def evaluate(s,shape='shape'):
 d=s.copy()
 c=d[shape]
 for name,k in [('rect',1.),('ell',np.pi*3/16),('YPM',.5983266431662188),('eff',.70)]:
  d[name+'_ratio']=k/c
  d[name+'_abslog']=np.abs(np.log(k/c))
 keep=['shape','shape_axis','angle','aspect','fraction']+[k for k in d if k.endswith(('_ratio','_abslog'))]
 g=d.groupby(['m3','stem'])
 a=g[keep].median().reset_index()
 a['n']=g.size().values
 a=a[a.n>=3]
 p=a.groupby('m3')
 t=p[keep].median().reset_index()
 t['spines']=p.size().values
 t=t[t.spines>=2]
 r=t[keep].median()
 summary=dict(r)
 summary.update(specimens=len(t),eligible_spines=int(t.spines.sum()),E1=r.rect_ratio>1.5,E2=r.ell_abslog<r.rect_abslog,E3=r.YPM_abslog<np.log(1.25))
 return a,t,summary
def compare():
 d=shape_rows()
 a,t,z=evaluate(d)
 save(a,'M3_by_spine');save(t,'M3_by_specimen')
 print(t[['m3','spines','rect_ratio','rect_abslog','ell_abslog','YPM_abslog','angle']].round(3).to_string(index=False))
 print(z)
 w=windows()
 out=[]
 for name,u in [('primary',d),('axis',d),('longer',d[d.stem.isin(w.index[(w.end-w.start)>.15])]),('single',d[d.fraction>.99]),('flat',d[d.angle<30])]:
  score=evaluate(u,'shape_axis'if name=='axis'else'shape')[-1]
  out.append(dict(case=name,**score))
 save(pd.DataFrame(out),'M3_transfer')
 write('M3_result',z)
if __name__=='__main__' and '--score'in sys.argv:compare()

