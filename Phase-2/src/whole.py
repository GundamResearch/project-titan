"""O. Full arch comparison in deposited coordinates. Output summaries, no derivative meshes."""
from support3d import *
from m3_cut import raw
import json,argparse
from sections import O
from scipy import ndimage as ndi
from functools import lru_cache
STEMS=windows().query('id in [5,6,9,10,19,20,25,26]').index.to_list()
def raymask(t,n,shift=0.):
 # Cast vertical rays at cell centres. A generic shift avoids edges exactly on sample rays.
 scale=t.extents[2];h=1./n
 dim=np.ceil(t.extents*n/scale-1.e-9).astype(int);dim[:2]+=3
 origin=t.bounds.mean(axis=0)/scale-dim*h*.5
 origin[:2]+=h*(shift+np.array([.039252,-.071336]))
 abc=(t.triangles/scale-origin)/h-.5
 a=abc[:,0];b=abc[:,1]-a;c=abc[:,2]-a
 det=b[:,0]*c[:,1]-b[:,1]*c[:,0]
 lo=np.ceil(abc[:,:,:2].min(axis=1)).astype(int);hi=np.floor(abc[:,:,:2].max(axis=1)).astype(int)
 count=np.maximum(0,hi-lo+1)
 size=count.prod(axis=1)*(abs(det)>1.e-11)
 face=np.repeat(np.arange(len(det)),size)
 j=np.arange(len(face))-np.repeat(np.cumsum(size)-size,size)
 x=lo[face,0]+j//count[face,1]
 y=lo[face,1]+j%count[face,1]
 s=x-a[face,0];q=y-a[face,1]
 u=(s*c[face,1]-q*c[face,0])/det[face]
 v=(q*b[face,0]-s*b[face,1])/det[face]
 m=(u>=0)&(v>=0)&(u+v<1)
 z=(a[face,2]+u*b[face,2]+v*c[face,2])[m]
 z=np.clip(np.ceil(z).astype(int),0,n)
 ar=np.zeros((*dim[:2],n+1),dtype=np.int16)
 np.add.at(ar,(x[m],y[m],z),1)
 odd=ar.sum(2)%2
 assert odd.sum()==0,(odd.sum(),n)
 mask=np.cumsum(ar[:,:,:n],axis=2)%2==1
 connected=largest_connected(mask)
 ref=t.volume/scale**3
 extra=dict(n=int(n),volume_ratio=connected.sum()*h**3/ref,kept=connected.sum()/mask.sum(),height_source=scale,nray=int(len(z)),odd_columns=int(odd.sum()))
 return connected,origin,extra
def detail(case,solveit=True):
 stem,n,shift,solver=case
 t=raw(stem)
 assert t.is_watertight and t.is_volume
 mask,origin,g=raymask(t,n,shift)
 w=windows().loc[stem];h=1./n
 elem,xyz,conn=connect(mask,np.ones(3)*h)
 zones=w.start+(w.end-w.start)*np.array([[.7,.9],[.35,.55]])
 P=faces(mask,elem,conn,xyz,np.ones(3)*h,.15,zones=zones).reshape(len(xyz),3,4)[:,1,:]*np.array([-1.,1.,-1.,1.])
 at=P.T@(xyz+origin)*g['height_source']
 F=np.zeros((len(xyz),3,8))
 F[:,1,::2]=P
 F[:,2,1::2]=P
 X=xyz[:,0]+origin[0]
 Z=xyz[:,2]
 left=X<=.65*X.min()
 right=X>=.65*X.max()
 clamps=dict(window=Z<=w.start+1.e-10,ventral=Z<=.25+1.e-10)
 if stem in STEMS and stem.endswith('caudal'):clamps['outboard']=(left|right)&clamps['window']
 g.update(stem=stem,m3=int(w.m3),id=int(w.id),member=stem.split('_')[-1],shift=shift,ne=len(elem),nn=len(xyz),volume_positive=float(t.volume),location=at.tolist(),nleft=int((left&clamps['window']).sum()),nright=int((right&clamps['window']).sum()),ap_length=(at[1,1]-at[0,1])/g['height_source'],bands_vox=(w.end-w.start)*.2*n)
 if not solveit:return g,mask,origin
 start=time.perf_counter()
 K=assemble(conn,xyz,h*np.ones(3))
 wall={}
 for key,fix in clamps.items():
  if not np.any(fix) or (key=='outboard'and (not g['nleft'] or not g['nright'])):
   wall[key]=dict(ok=False,error='empty clamp');continue
  assert not np.any(abs(F[fix])>1e-13)
  dof=int((~fix).sum())*3
  method='chol'if solver=='chol'or (solver=='auto'and dof<110000)else True
  if solver=='lu':method=False
  Fflat=F.reshape(-1,8)
  C,a=solve(K,xyz,Fflat,method,fix=fix)
  order=np.diag([-1.,1.,-1.,1.])
  Q=order@C[::2,::2]@order
  b=quantities(Q)
  wall[key]=dict(**a,**b,ok=True,nfreedofs=dof,method=str(method),support=int(fix.sum()),C=C.tolist(),sum_diag=Q[0,0]+Q[1,1],opp=Q[:2,:2].sum(),eig0=np.linalg.eigvalsh(C)[0])
  print(stem,n,key,dof,method,round(b['paired'],4),round(time.perf_counter()-start,2),flush=True)
 for key in ['ventral','outboard']:
  if key not in wall or not wall[key]['ok']:continue
  d=np.array(wall[key]['C'])-np.array(wall['window']['C'])
  wall[key]['min_free_change']=np.linalg.eigvalsh(d)[0]
  assert wall[key]['min_free_change']>-1.e-6*np.linalg.norm(d)
 return dict(**g,clamps=wall)
def compute(case):
 np.random.seed(10128)
 stem,n,shift,solver=case
 cache=OUT/'work/whole';cache.mkdir(parents=True,exist_ok=True)
 f=cache/f'{stem}_{n}_{shift}_{solver}.json'
 if f.exists():return json.loads(f.read_bytes())
 a=detail(case)
 f.write_text(json.dumps(a,default=lambda x:x.item(),allow_nan=False))
 return a
def run(argv=None):
 parser=argparse.ArgumentParser()
 parser.add_argument('--n',type=int,nargs='+',default=[40,56,76])
 parser.add_argument('--stem',nargs='+',default=STEMS)
 parser.add_argument('--shift',type=float,default=0.)
 parser.add_argument('--solver',choices=['chol','lu','cg','auto'],default='auto')
 parser.add_argument('--jobs',type=int,default=int(os.environ.get('TITAN_JOBS',4)))
 parser.add_argument('--plan',action='store_true')
 args=parser.parse_args(argv)
 todo=[(stem,n,args.shift,args.solver)for n in args.n for stem in args.stem]
 if args.plan:
  for x in todo:
   g,_,_=detail(x,False)
   print(x[:2],g['nn']*3,round(g['volume_ratio'],4),round(g['kept'],4),g['nleft'],g['nright'],np.round(g['location'],2)[:2,:].ravel(),flush=True)
  return
 if args.jobs==1:rows=[compute(x)for x in todo]
 else:
  with ProcessPoolExecutor(args.jobs)as pool:rows=list(pool.map(compute,todo))
 print('completed',len(rows),'full-vertebra analyses',flush=True)
if __name__=='__main__':run()
