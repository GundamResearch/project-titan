"""Paired within-shape perturbations. Condensed compliance only. No surfaces exported."""
from support3d import *
import json
def simulate(case,force=None):
 np.random.seed(20261218)
 stem,n,ratio,adjust=case
 ts=time.perf_counter()
 mask,dx,a=profile(stem,n)
 old=a['shape_aspect']
 if ratio>0:dx[:2]*=old/ratio
 if adjust:dx[0]*=(40/104)/a['width_ratio']
 elem,xyz,conn=connect(mask,dx)
 F=faces(mask,elem,conn,xyz,dx,.15).reshape(-1,3,4)
 G=faces(mask,elem,conn,xyz,dx,.15,((.8,1.),(.55,.75))).reshape(-1,3,4)
 # Basis (+AP,+DV) on the trailing face, then the leading face.
 P=np.zeros_like(G)
 P[:,1,0::2]=np.abs(G[:,1,:2])
 P[:,2,1::2]=np.abs(G[:,1,:2])
 H=np.concatenate([F,P],axis=2).reshape(xyz.size,-1)
 assert np.allclose(H.reshape(-1,3,8).sum(0).sum(0),[-1,1,-1,1,1,1,1,1])
 K=assemble(conn,xyz,dx)
 solver=force if force is not None else ("chol" if xyz.size>14500 else False)
 C,q=solve(K,xyz,H,solver)
 w=windows().loc[stem]
 row=dict(id=w.id,m3=w.m3,stem=stem,n=n,ratio=ratio,adjust=adjust,original=old,ml_ap=a['width_ratio'],nelems=len(conn),minvoxel=dx.min(),maxvoxel=dx.max(),**q,**quantities(C[:4,:4]))
 c=C[4:,4:]
 for i in range(4):
  for j in range(i,4):row[f'C{i}{j}']=c[i,j]
 def frac(v):
  v=np.array(v)
  return v@c@v/(v[:2]@c[:2,:2]@v[:2]+v[2:]@c[2:,2:]@v[2:])
 row['upper']=frac([-1,0,1,0])
 row['best']=1.-row['paired_rho']
 for angle in [5,15,30]:
  h=np.tan(np.deg2rad(angle))
  row['aligned'+str(angle)]=np.mean([frac([-1,-s*h,1,s*h]) for s in [-1,1]])
  row['diverge'+str(angle)]=np.mean([frac([-1,s*h,1,s*h]) for s in [-1,1]])
 for pc in [50,75,90]:
  x=pc/100.
  row['imbalance'+str(pc)]=np.mean([frac([-1,0,x,0]),frac([-x,0,1,0])])
 print(case,round(row['paired'],4),round(time.perf_counter()-ts,2),flush=True)
 return row
def cases(pilot=False):
 for n,ratio,adjust in [(16,5.4,0),(16,2.16,0),(16,1.,0),(16,5.4,1),(16,2.16,1),(22,5.4,1),(22,2.16,1),(22,5.4,0),(28,5.4,0),(28,5.4,1),(28,2.16,1)]:
  for t,m in windows().query('include==1').iterrows():
   if pilot and not (m.id in [1,8,14,19,24] and n==16 and ratio==5.4 and adjust==0):continue
   yield (t,n,ratio,adjust)
def runstretch(pilot=False):
 d=OUT/'work/stages_stretch_direct';d.mkdir(parents=True,exist_ok=True)
 def path(c):return d/('_'.join(map(str,c))+'.json')
 errors=[]
 with ProcessPoolExecutor(int(os.getenv('TITAN_WORKERS','6')))as ex:
  jobs={ex.submit(simulate,c):c for c in cases(pilot) if not path(c).exists()}
  for fut in as_completed(jobs):
   c=jobs[fut]
   try:v=fut.result()
   except Exception as e:
    errors.append([c,str(e)]);print('FAILED',c,str(e)[:200],flush=True);continue
   path(c).write_text(json.dumps(v,indent=2,default=lambda x:x.item()),encoding='utf8')
 if errors:raise RuntimeError((len(errors),errors[:3]))
 a=pd.DataFrame([json.loads(path(c).read_bytes()) for c in cases(pilot)])
 if not pilot:save(a,'M3_stretch')
 cols=['n','ratio','adjust'];p=a.groupby(cols+['m3']).median(numeric_only=True).reset_index()
 print(p.groupby(cols)[['paired','offset','upper','imbalance75','diverge15']].median().sort_index())
if __name__=='__main__':runstretch('--pilot'in sys.argv)
