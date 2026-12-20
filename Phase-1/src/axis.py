"""Segmental inverse dynamics along a reconstructed presacral chain.
We extract the available height from published hulls, not unobserved entheses.
Forelimb loads enter at the glenoid, skull load at the assumed craniocervical joint.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np,pandas as pd
from scipy.ndimage import gaussian_filter1d
from geometry import *
from paths import *

G=9.80665
# geometry bounds follow the basal neck and rostral neck divisions in the hulls.
# x beginning mobile trunk, neck base, skull articulation, maxilla reaction, z, GA
BOUNDS={'acro':(.48,2.43,3.55,4.60,-.52,2.06873),
        'allo':(.29,1.46,2.20,2.77,-.19,1.308),
        'rex':(.45,2.28,3.31,4.32,-.43,2.106)}
# z of a hypothetical curve through joint centres. Values vary below dorsal envelope.
ZCOORD={'acro':[.213,.218,.191,.096,.006,-.024,-.018],
        'allo':[.134,.138,.126,.084,.044,.036,.040],
        'rex':[.241,.238,.206,.161,.101,.110,.127]}
PROFILES={'short':(0.,0.),'sail':(1.,0.),'fat':(1.,1.),'muscle':(1.,1.),'ligament':(1.,.1),'mixed':(1.,.55)}
# (retained fraction of isolated ridge, mixing of thick endpoint). Fat and muscle share geometry by design.
def upper(meshes,xs,labels):
 """Sagittal upper envelope from plane/edge intersections."""
 vals=np.full(len(xs),-np.inf)
 for name,m,*_ in meshes:
  if name not in labels:continue
  a,b=m.vertices[m.edges_unique].transpose(1,0,2)
  for i,x in enumerate(xs):
   ok=((a[:,0]<=x)&(b[:,0]>x))|((b[:,0]<=x)&(a[:,0]>x))
   if ok.any():
    u,v=a[ok],b[ok]
    z=u[:,2]+(v[:,2]-u[:,2])*(x-u[:,0])/(v[:,0]-u[:,0])
    vals[i]=max(vals[i],z.max())
 return vals
@lru_cache(None)
def envelope(species):
 key={'acro':'sail'}.get(species,species)
 meshes=list(load_meshes(key));a,b,c,*_=BOUNDS[species];x=np.linspace(a-.055*(c-a),c+.015*(c-a),451)
 lo=upper(meshes,x,['Torso','Neck1','Neck2'])
 hi=upper(meshes,x,['TorsoSail','NeckSail'])if species=='acro' else lo
 top=np.maximum(hi,lo);d=dict(x=x,low_raw=lo,high_raw=top)
 for name,y in [('low',lo),('high',top)]:
  ok=np.isfinite(y)
  # reconstruct very short gaps, then smooth over ~0.1 m in the focal trunk.
  yi=np.interp(x,x[ok],y[ok])
  d[name]=gaussian_filter1d(yi,0.035*(c-a)/(x[1]-x[0]),mode='nearest')
 return pd.DataFrame(d)
def serial(species='acro',nd=13,nc=8,profile=None,axis_shift=0.,smooth=True):
 a,b,c,mx,mz,ga=BOUNDS[species]
 x=np.r_[np.linspace(a,b,nd+1),np.linspace(b,c,nc+1)[1:]]
 z=np.interp(x,np.r_[np.linspace(a,b,5),b+(c-b)*.5,c],ZCOORD[species])+axis_shift
 nodes=np.c_[x,np.zeros_like(x),z];joints=(nodes[:-1]+nodes[1:])*.5
 if profile is None:profile=envelope(species)
 def at(s):
  t=s if smooth else s+'_raw'
  ok=np.isfinite(profile[t]);return np.interp(x,profile.x[ok],profile[t][ok])-z
 h0,h1=at('low'),at('high')
 assert np.all(h0>0) and np.all(h1>=h0-1e-8)
 return dict(nodes=nodes,joints=joints,h0=h0,h1=h1,skull=np.array([mx,0.,mz]),ga=ga,nd=nd,nc=nc)
def distal(parts,geo,species='acro'):
 """Distal sub-body homogeneous moments about world origin by group at each cut.
 The axial mass is a continuous segmentation proxy. Non-axial parts enter as units.
 """
 x=geo['joints'][:,0];ga=geo['ga']
 Qs={}
 for p in parts:
  if p.group in ('Thigh','MT','PD','Shank','Tail')or p.name=='TailSail':continue
  if p.group in ('UpperArm','Forearm','Hand'):qr=(x<ga)[:,None,None]*p.Q
  elif p.group=='Head':qr=np.tile(p.Q,(len(x),1,1))
  else:qr=np.stack([p.sliced(v) for v in x])
  Qs[p.group]=Qs.get(p.group,0.)+qr
 return Qs
@lru_cache(None)
def _reusable_basis_parts(endpoint,volume,inflate):
 return build(endpoint,volume,inflate)
def make_basis(species='acro',nd=13,nc=8,volume='published',inflate=True,**kw):
 """Array of three elementary distributions: body core, separate sail, thick envelope.
 Every component is positive. Weights [1-t, alpha*(1-t), t] for sail retention alpha and fill t.
 """
 env=envelope(species)
 g=serial(species,nd,nc,env,**kw)
 dist=[];body=[];per=[]
 for endpoint in (['sail','hump'] if species=='acro'else [species]):
  parts,_=_reusable_basis_parts(endpoint,volume,inflate)
  d=distal(parts,g,species)
  for which in ([False,True]if endpoint=='sail'else [False]):
   test=lambda key:(key=='Sail')==which
   body.append(sum(p.Q for p in parts if test(p.group)))
   dist.append(sum(v for k,v in d.items()if test(k)))
   per.append({k:v for k,v in d.items()if test(k)})
 # group-specific outputs for independent perturbations (skull vs anterior vs limbs)
 masks=['Head','Neck','Torso','Arms','Sail']
 tensors=np.zeros((len(body),len(masks),len(g['joints']),4,4))
 for i,d in enumerate(per):
  for k,v in d.items():tensors[i,masks.index(k if k in masks else 'Arms')]+=v
 assert np.allclose(tensors.sum(1),dist,atol=1e-7)
 return {**g,'body':np.array(body),'dist':np.array(dist),'bygroup':tensors,'species':species}
@lru_cache(None)
def region_mass(region):
 return sum(p.Q for p in build('sail')[0] if p.group==region)
def mix(geo,alpha=1.,fill=0.,match='native',factor=1.):
 """Counterfactuals. 'fixed' uniformly normalizes every tissue to short mass.
 'ballast' pads all states to maximum at the hip, leaving presacral self-weight unchanged.
 """
 if len(geo['body'])==1:w=np.array([1.])
 else:w=np.array([1.-fill,alpha*(1.-fill),fill])
 q=np.einsum('a,aij->ij',w,geo['body']);d=np.einsum('a,anij->nij',w,geo['dist'])
 if match=='fixed':
  s=geo['body'][0,0,0]/q[0,0];q*=s;d*=s
 elif match=='ballast':q[0,0]=geo['body'][-1,0,0]
 elif match in ('trunk','tail'):
  assert geo['species']=='acro'
  core=region_mass('Torso' if match=='trunk'else 'Tail')
  f=(q[0,0]-geo['body'][0,0,0])/core[0,0]
  assert 0<=f<1
  q-=f*core
  if match=='trunk':d-=f*geo['bygroup'][0,2]
  assert np.linalg.eigvalsh(q).min()>0 and np.linalg.eigvalsh(d).min()>-1e-8
 elif match!='native':raise ValueError(match)
 return q*factor,d*factor
def force_moment(geo,dist,force=(0.,0.,0.),accel=(0.,0.,0.),angacc=(0.,0.,0.),omega=(0.,0.,0.)):
 """Body force + applied reaction - translational, Euler and centripetal inertia.
 Angular terms relative to the hip, evaluated by integrating r x a over each distal cut.
 """
 R=geo['joints']; F=np.array(force,float);g=np.array([0.,0.,-G])-accel
 m=dist[:,0,0];m1=dist[:,1:,0];q=dist[:,1:,1:]
 def skew(u):
  x,y,z=u;return np.array([[0.,-z,y],[z,0.,-x],[-y,x,0.]])
 B=skew(angacc)+skew(omega)@skew(omega)
 af=m[:,None]*g-m1@B.T
 K=q@B.T
 rot=np.stack([K[:,1,2]-K[:,2,1],K[:,2,0]-K[:,0,2],K[:,0,1]-K[:,1,0]],axis=-1)
 M=np.cross(m1,g)-rot-np.cross(R,af)+np.cross(geo['skull']-R,F)
 return af+F,M
def path(geo,fraction,engage,offset=0.,tips=None):
 """One segmented tension line with constant y offset or arbitrary nodes.
 h = fraction of basal height + engagement of extra height.
 """
 h=geo['h0']*fraction+(geo['h1']-geo['h0'])*engage
 t=geo['nodes'].copy();t[:,2]+=h;t[:,1]+=offset
 if tips is not None:t=tips
 d=np.diff(t,axis=0);length=np.linalg.norm(d,axis=1)
 u=d/length[:,None]
 arm=np.cross(t[1:]-geo['joints'],u)
 return dict(tips=t,u=u,length=length,arm=arm,r=arm[:,1],h=t[:,2]-geo['nodes'][:,2])
def save_basis():
 tab=[];suite=[];arrays={}
 for species in ('acro','allo','rex'):
  b=make_basis(species)
  for k,v in b.items():arrays[species+'_'+k]=v
  csvout(envelope(species),DATA/('envelope_'+species+'.csv'))
  for i,(pt,h0,h1)in enumerate(zip(b['nodes'],b['h0'],b['h1'])):
   tab.append(dict(species=species,guide=i,x_m=pt[0],z_m=pt[2],low_height_m=h0,high_height_m=h1))
  for k,(a,t)in (PROFILES.items() if species=='acro'else [(species,(0.,0.))]):
   for match in (['native','fixed','ballast'] if species=='acro'else ['native']):
    q,d=mix(b,a,t,match)
    F,M=force_moment(b,d)
    suite.append(dict(profile=k,matching=match,**describe(q),root_kNm=M[0,1]/1000,neck_kNm=M[b['nd'],1]/1000))
 np.savez_compressed(DATA/'axis_basis.npz',**arrays)
 csvout(pd.DataFrame(tab),DATA/'guide_nodes.csv')
 df=pd.DataFrame(suite);csvout(df,RES/'mass_scenarios.csv')
 print(df.round(4)[['profile','matching','kg','x','z','Ipitch','root_kNm','neck_kNm']].to_string(index=False))
def read_basis(species='acro'):
 with np.load(DATA/'axis_basis.npz',allow_pickle=False)as z:return {n[len(species)+1:]:(z[n].item() if z[n].ndim==0 else z[n])for n in z if n.startswith(species+'_')}
if __name__=='__main__':save_basis()