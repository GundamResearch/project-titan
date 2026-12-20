"""Build reusable meshes, deformation endpoints, reference data and pose controls for TITAN.
Package geometry lives exclusively in the designated 3D library. No meshes from APEX.
Life reconstruction is a didactic illustration. Quantitative hulls are separate.
"""
from __future__ import annotations
from scipy.interpolate import PchipInterpolator,CubicSpline
from scipy.spatial.transform import Rotation
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter
from PIL import Image
import os,sys,shutil,re,math,json
from pathlib import Path
import numpy as np
from paths import *
from geometry import *
from mechanics import *
from gait import kinematics,orientation
M=Path(os.environ['TITAN_3D']);SRC=M/'Source'
for name in ['Source','Textures','Previews','Exports','QA']:(M/name).mkdir(parents=True,exist_ok=True)
registry={};things=[];controls={};data={}
def unit(a):
 return np.asarray(a)/np.maximum(np.linalg.norm(a,axis=-1,keepdims=True),1e-13)
def rgb(a):
 if isinstance(a,str):return np.array(list(bytes.fromhex(a.strip('#'))))/255.
 return np.asarray(a)
def blend(a,b,t):
 t=np.clip(t,0,1)[...,None];return rgb(a)*(1-t)+rgb(b)*t
def ss(t):
 u=np.clip(t,0,1);return u*u*(3.-2.*u)
def hexf(a):return np.array([*bytes.fromhex(a)])/255
def mixlut(t,colors):
 v=[rgb(x[1])for x in colors];steps=[x[0]for x in colors];return np.stack([np.interp(t,steps,c)for c in np.array(v).T],axis=-1)
def field(x,y,z,k=1.):
 return (.34*np.sin(k*(18*x+9*y-11*z))+.19*np.sin(k*(37*y-35*z+23*x)+1.3)+.22*np.cos(k*(55*z+13*y-6*x))+.13*np.cos(k*(81*x-28*y+136*z))+.1*np.sin(k*(240*x+188*y+113*z)+.42))
def warp(P,scale=.01):
 x,y,z=P.T
 return P+scale*np.stack([field(x,y,z,1.1),field(y,z,x,.85),field(z,x,y,.95)],axis=-1)
def put(name,v,f,c='b59575',mat='Hide',parent='Body',collection='01  Life  •  integument',uv=None,extra=None,keys=None):
 v=np.asarray(v).reshape(-1,3).astype(float);f=np.asarray(f).reshape(-1,3).astype(np.int32)
 rgbc=np.broadcast_to(rgb(c).reshape(-1,3),v.shape).copy()
 assert np.isfinite(v).all() and np.isfinite(rgbc).all()and f.max()<len(v)
 signed=np.sum(v[f[:,0]]*np.cross(v[f[:,1]],v[f[:,2]]))
 if signed<0:
  f=f[:,::-1].copy()
  if uv is not None:uv=uv[:,::-1,:].copy()
 key=(name,mat,parent,collection)
 if key not in registry:registry[key]=dict(v=[],f=[],c=[],uv=[],n=0,extras=extra or {},keys={})
 rec=registry[key];rec['v'].append(v);rec['c'].append(rgbc);rec['f'].append(f+rec['n'])
 rec['n']+=len(v);rec['uv'].append(uv if uv is not None else np.zeros((len(f),3,2)))
 if keys:
  for k,val in keys.items():rec['keys'].setdefault(k,[]).append(val.reshape(-1,3))
def shell(name,P,colors='b59575',tile=.5,vreps=2,**kw):
 m,n,_=P.shape
 a=np.arange((m-1)*n).reshape(-1,n);b=np.roll(a,-1,1)
 f=np.vstack([np.stack([a,b,b+n],2).reshape(-1,3),np.stack([a,b+n,a+n],2).reshape(-1,3)])
 # Caps use ring barycentres, avoiding singular polar rows.
 j=np.arange(n);r=np.roll(j,-1);o=(m-1)*n
 F=np.vstack([f,np.column_stack([r,j,np.full(n,m*n)]),np.column_stack([o+j,o+r,np.full(n,m*n+1)])])
 def finish(X):return np.vstack([X.reshape(-1,3),X[[0,-1]].mean(1)])
 C=finish(np.broadcast_to(rgb(colors),P.shape))
 V=finish(P)
 u=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=2).mean(1))]/tile
 tc=np.stack(np.meshgrid(u,np.arange(n)/n,indexing='ij'),axis=-1)
 UV=np.vstack([tc.reshape(-1,2),[[u[0],0.],[u[-1],0.]]])[F]
 cross=np.ptp(UV[:,:,1],axis=1)>.7;UV[:,:,1]+=cross[:,None]*(UV[:,:,1]<.1);UV[:,:,1]*=vreps
 keys=kw.pop('keys',{})
 put(name,V,F,c=C,uv=UV,keys={k:finish(v)for k,v in keys.items()},**kw)
def curve(table,n,method='p'):
 tab=np.array(table,float);x=np.linspace(tab[0,0],tab[-1,0],n)
 fn=PchipInterpolator if method=='p'else CubicSpline
 return x[:,None],fn(tab[:,0],tab[:,1:])(x)[:,:,None]
def circles(a,n):
 ang=2*np.pi*np.arange(n)/n
 return a[:,None,:],np.cos(ang)[None,:,None],np.sin(ang)[None,:,None]
def tube(name,pts,width,color='ad8a57',depth=None,ring=12,along=0,ref=(0,1,0),variation=0.,tile=.42,transform=None,**kw):
 P=np.array(pts,float);m=len(P)
 r=np.broadcast_to(width,(m,));r2=np.broadcast_to(depth if depth is not None else r,(m,))
 if along:
  t=np.r_[0.,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=-1))]
  u=np.linspace(0.,t[-1],along);P=CubicSpline(t,P)(u);r=PchipInterpolator(t,r)(u);r2=PchipInterpolator(t,r2)(u)
 w=unit(np.gradient(P,axis=0));e=np.zeros_like(P);e[0]=unit(np.cross(w[0],ref))
 if np.linalg.norm(e[0])<.1:e[0]=unit(np.cross(w[0],[1,0,0]))
 for i in range(1,len(e)):e[i]=unit(e[i-1]-w[i]*(w[i]@e[i-1]))
 a=np.cross(e,w);p,c,s=circles(P,ring)
 v=p+c*(r[:,None]*e)[:,None,:]+s*(r2[:,None]*a)[:,None,:]
 if variation:
  v=warp(v.reshape(-1,3),variation).reshape(v.shape)
 if transform is not None:v=transform(v)
 C=color(v) if callable(color)else color
 shell(name,v,C,tile=tile,vreps=max(1,int(np.pi*(max(r)+max(r2))/tile)),**kw)
def egg(name,center,radii,color,rot=None,ring=16,n=10,variation=0.,transform=None,**kw):
 p=np.linspace(-np.pi*.5+.012,np.pi*.5-.012,n)[:,None];t=2*np.pi*np.arange(ring)[None,:]/ring
 a=np.stack(np.broadcast_arrays(np.cos(p)*np.cos(t),np.cos(p)*np.sin(t),np.sin(p)),axis=2)*radii
 if rot is not None:a=a@rot.T
 a+=center
 if variation:a=warp(a.reshape(-1,3),variation).reshape(a.shape)
 if transform is not None:a=transform(a)
 shell(name,a,color(a) if callable(color) else color,tile=.45,vreps=max(1,int(2*np.pi*max(radii)/.45)),**kw)
def texture():
 # Periodic anisotropic polygonal scales, baked tangent normals for glTF and Blender.
 rng=np.random.default_rng(232323);res=1024
 pts=[];nx=31;ny=35
 for i in range(nx):
  for j in range(ny):pts.append(((i+.5*(j%2)+rng.uniform(-.33,.33))/nx,(j+rng.uniform(-.35,.35))/ny))
 tree=cKDTree(np.mod(pts,1.),boxsize=1.)
 x,y=np.meshgrid(np.arange(res)/res,np.arange(res)/res)
 a,idx=tree.query(np.column_stack([x.ravel(),y.ravel()]),k=3,workers=10)
 u,v,w=a.T
 raw=(.59*ss((v-u)/.007)+.35*(1.-(u/(v+.0001))**2)+.16*rng.normal(0,.55,len(pts))[idx[:,0]]).reshape(x.shape)
 z=gaussian_filter(raw,1.05,mode='wrap')+.035*gaussian_filter(rng.normal(size=x.shape),.6,mode='wrap')
 du=(np.roll(z,1,1)-np.roll(z,-1,1))*1.54;dv=(np.roll(z,-1,0)-np.roll(z,1,0))*1.54
 C=unit(np.stack([du,dv,np.ones_like(x)],axis=2))
 Image.fromarray(np.round(127.5*(1.+C)).astype('uint8')).save(M/'Textures'/'Tegument_Normal.png',compress_level=6)
def init_pose():
 p=read_json(RES/'gait_preset.json');n=66
 u,xyz,A,l,r=kinematics(n,p)
 def add(name,parent,P,R=None):
  m=np.tile(np.eye(4),(len(P),1,1))
  m[:,:3,3]=P
  if R is not None:m[:,:3,:3]=R
  data['ctrl_'+name]=m.astype(np.float64);controls[name]=parent
 def const(name,parent='Body',shift=(0,0,0),ang=0.):
  add(name,parent,np.array(shift,float)[None,:],Rotation.from_euler('y',ang,degrees=True).as_matrix())
 add('Body','Travel',xyz,A)
 const('Cranium','Body',(3.515,0.,-.189),14.)
 const('Mandible','Cranium',(.017,0.,.002),.35)
 for lab,d in [('L',l),('R',r)]:
  for name,a,b in [('Femur','hip','knee'),('Crus','knee','ankle'),('Tarsus','ankle','mtp')]:
   add(name+'.'+lab,'Travel',d[a],orientation(d[a],d[b]))
  add('Digits.'+lab,'Travel',d['mtp'])
 const('MassReference',None,(0,0,2.64))
 const('Axes','Body')
 const('LowerRoute','Body')
 const('UpperRoute','Body')
 return dict(frames=n,fps=50,forward_m=p['period']*p['speed'],static_frame=15,speed=p['speed'],hip=p['hipheight'])
BODY='01  Life  •  integument';HEAD='02  Life  •  head';LIMBS='03  Life  •  limbs';CONTROL='00  Motion controls'
GEO='04  Axial reconstruction';LOW='05  Short path';HIGH='06  Elevated path';BONES='07  Osteological proxies';TIES='08  Muscle groups'
def life():
 # Sculpted cross-sections: x, half width, ventral and basal dorsal boundaries,
 # high dorsal boundary and the half-width of the crest in the two morphs.
 stations=[
 [-6.67,.009,.055,.082,.082,.015,.016],[-6.42,.041,.013,.117,.120,.018,.04],[-5.97,.068,-.035,.15,.17,.024,.073],[-5.47,.094,-.083,.164,.225,.026,.088],
 [-4.95,.146,-.121,.202,.296,.032,.116],[-4.28,.20,-.176,.254,.384,.036,.17],
 [-3.4,.26,-.236,.322,.465,.041,.22],[-2.60,.296,-.293,.373,.575,.047,.242],[-1.9,.344,-.39,.413,.692,.062,.284],[-1.19,.416,-.471,.487,.79,.071,.351],
 [-.76,.478,-.580,.526,.89,.076,.393],[-.43,.522,-.672,.551,.974,.078,.425],[-.11,.535,-.751,.575,1.015,.086,.46],
 [.27,.605,-1.066,.577,1.048,.094,.518],[.58,.641,-1.115,.564,1.065,.099,.574],[.96,.658,-1.119,.563,1.056,.104,.609],
 [1.28,.649,-1.073,.558,1.018,.109,.59],[1.67,.59,-.981,.54,.941,.110,.523],[1.962,.514,-.894,.47,.827,.095,.457],
 [2.195,.459,-.735,.391,.681,.076,.385],[2.451,.392,-.519,.314,.539,.063,.345],
 [2.70,.325,-.422,.255,.459,.056,.275],[2.96,.297,-.406,.232,.409,.047,.25],[3.27,.285,-.438,.207,.352,.046,.217],[3.47,.267,-.435,.182,.294,.035,.198],
 [3.666,.212,-.334,.171,.203,.028,.16],[3.79,.12,-.293,.125,.125,.031,.117]]
 x,table=curve(stations,461);w,bot,top,ridge,thin,broad=[table[:,i]for i in range(6)]
 n=152;t=np.arange(n)[None,:]*np.pi*2/n;c=np.cos(t);s=np.sin(t)
 # Narrow the pelvic waist to preserve the lateral thigh volume in flexion.
 bot+=.099*np.exp(-((x-.55)/.97)**2)
 w*=1.-.212*np.exp(-((x-.32)/.9)**2)
 w*=1.+.17*np.exp(-((x-3.44)/.24)**2)
 cent=(top+bot)*.5;rz=(top-bot)*.5
 X=x+np.zeros_like(t);c0=np.broadcast_to(c,X.shape);centre=.31*ss((-x-2.)/4.7)*np.sin((x+1.5)*1.41)
 Y=w*s*(1.-.060*c);Z=cent+rz*c
 # rib and occipital contour relief and minute skin folds
 rib=ss((x-.41)/.48)*ss((2.48-x)/.47)*np.maximum(0,1.-c*c)**1.7
 throat=ss((x-1.97)/.65)*ss((3.78-x)/.25)
 yfac=1.+.0085*rib*np.cos(x*34.+3.4*c)+.018*throat*np.cos(x*47.-7.*c)*np.maximum(0.,-c)
 yfac+=.016*field(X,Y,Z,1.2)+.0065*np.sin(35*c-1.7*x)*np.sin(6*x)
 Y*=yfac
 Z+=.009*w*field(X,Z,Y,1.3)+throat*.006*np.cos(x*21.-1.5*np.abs(s))*np.maximum(0.,-c)**3
 # deep iliotibial relief and a shallow throat keel
 Z-=.038*ss((x-1.3)/1.1)*np.exp(-((x-2.72)/.6)**2)*np.maximum(-c,0.)**20
 def profile(width,reach):
  d=np.clip(width/w,.11,1.)
  C=np.exp(-(1-c)/(d*d*.76))*ss((c-.02)/.49)
  slope=np.sin(39*X+np.sin(2.*X))*.008+.0037*field(Z,X,Y)
  extra=(ridge-top)*(1+slope)*C*reach
  return np.stack([X+.007*field(X,Z,Y)*w,Y+centre,Z+extra],axis=-1)
 low=profile(thin,0.);sail=profile(thin,1.);thick=profile(broad,1.)
 tvar=field(X,Y,Z,1.21);fine=field(X,Z,Y,2.9)
 tone=c0+.085*tvar
 base=mixlut(tone,[(-1,'e3ccb0'),(-.74,'d4b892'),(-.49,'ad916d'),(-.29,'897350'),(.1,'786341'),(.63,'5e5239'),(1,'414132')])
 sh=np.maximum(0.,1.-c0**2)
 waves=2*np.pi*(1.58*X+.096*np.sin(5*X)+.24*sh+.094*np.sin(X*5+3*c0)+.033*tvar)
 stripe=np.cos(waves+1.75*tvar*.58+.48*c0+1.5*np.sin(9*X)*c0)
 mask=ss((stripe-.12)/.48)*ss((c0+.29+.35*np.sin(8.*X)+.32*tvar)/.5)
 base=blend(base,'2a3834',mask*.87)
 # Narrow amber chevrons and mottled countershading
 rim=ss((stripe+.26)/.21)*ss((.13-stripe)/.25)*ss((c0+.37)/.7)
 base=blend(base,'bf9155',.43*rim)
 fleck=ss((field(X,Y,Z,2.8)-.3)/.29)*ss((c0+.7)/.5)
 base=blend(base,'342d27',.64*fleck)
 crest=ss((c0-.89+.06*tvar)/.1)*ss((X+5.3)/3.5)
 red=mixlut(tvar+.47*np.sin(7*X+.7*np.cos(32*Y)),[(-1,'4b2a20'),(0,'954b2d'),(.6,'b9683a'),(1,'de9857')])
 base=blend(base,red,crest*.89)
 base=blend(base,'452c23',.55*ss((c0-.994)/.004))
 base*=1.+.12*tvar[...,None]+.07*fine[...,None]
 shell('Axial skin • morphable ridge',low,base,keys={'01  Thin sail':sail,'02  Deep fill':thick},tile=.815,vreps=4,
       extra={'description':'Low basis plus thin and broad endpoints. Use nonnegative weights with sum <= 1. Display envelope only.','default_thin':.38,'default_deep':.62})
def hind_colour(P):
 x,y,z=P.transpose(2,0,1);a=field(x,y,z,1.17)
 c=mixlut(a,[(-1.,'60513b'),(-.25,'827051'),(.45,'977c56'),(1,'b49b74')])
 return blend(c,'343736',.85*ss((.52*np.cos(17*z+5*x+2.8*np.sin(13*x)+1.8*y)+.9*a-.09)/.55))
def hind():
 for sign,lab in [(1,'L'),(-1,'R')]:
  for name,profile in [('Femur',[
   [-.37,.033,.032,-.117,.173],[-.24,.269,.162,-.11,.197],[-.05,.377,.227,-.082,.229],[.12,.437,.26,-.063,.238],[.34,.442,.257,-.031,.217],[.55,.39,.234,-.006,.176],[.82,.316,.181,.037,.117],[1.04,.227,.158,.046,.064],[1.22,.17,.145,.026,.039],[1.34,.142,.116,.017,.034],[1.433,.035,.052,.012,.033]]),
   ('Crus',[[-.144,.053,.045,.014,.036],[-.045,.155,.119,.017,.041],[.128,.187,.148,-.018,.047],[.292,.185,.134,-.052,.053],[.476,.161,.109,-.062,.037],[.674,.117,.087,-.045,.029],[.834,.091,.074,-.027,.016],[.979,.098,.086,-.01,.008],[1.063,.09,.08,.005,0],[1.125,.026,.031,.015,0]]),
   ('Tarsus',[[-.086,.039,.035,-.024,.003],[.001,.100,.08,-.01,.004],[.093,.086,.077,-.021,.003],[.231,.061,.068,-.017,0],[.351,.064,.075,0,0],[.415,.076,.083,.01,0],[.475,.054,.068,.023,0],[.5,.027,.034,.025,0]])]:
   s,q=curve(profile,74);a,b,ox,oy=[q[:,i]for i in range(4)]
   if name=='Femur':
    a*=1.08
    muscle=np.clip(np.interp(s,[-.37,-.24,.0,.25,.62,.95,1.14,1.25,1.43],[.1,.3,.55,.8,1.,1.,.94,.69,.14]),0,1)
    b+=.102*muscle
    oy+=.13*muscle
    ox-=.06*muscle
   elif name=='Crus':
    muscle=np.interp(s,[-.144,-.04,.075,.35,.67,.83,1.12],[.4,.73,1.,.98,.46,.24,.0])
    oy+=.102*muscle
    b+=.053*muscle
    a*=1.21
   else:b*=1.06
   ang=np.arange(68)[None,:]*np.pi/34
   # Delineate the quadriceps and lateral gastrocnemius as shallow striations.
   mu=1.+.037*np.cos(4*ang+s*2)+.017*np.sin(6*ang-s*1.8)
   if name=='Tarsus':mu+=.026*np.cos(113*s-1.9*np.cos(2*ang))
   v=np.stack(np.broadcast_arrays(ox+a*np.cos(ang)*mu,sign*(oy+b*np.sin(ang)*mu),-s),axis=2)
   v=warp(v.reshape(-1,3),.004 if name!='Tarsus'else .0018).reshape(v.shape)
   c=hind_colour(v)
   c=blend(c,'b59d77',ss((-np.sin(ang)-.12)/.78)*.56)
   if name=='Femur':c=blend(c,'51432c',.59*ss((.92-s)/.86))
   if name=='Tarsus':c=blend(c,'5b4836',.5+.28*np.cos(113*s-1.9*np.cos(2*ang)))
   shell(name+' • muscle contour '+lab,v,c,parent=name+'.'+lab,collection=LIMBS,tile=.38,vreps={'Femur':5,'Crus':3,'Tarsus':1}[name])
  foot=dict(parent='Digits.'+lab,collection=LIMBS)
  egg('Metatarsal pad '+lab,[.023,0,-.019],[.116,.105,.075],hind_colour,ring=26,n=20,**foot)
  for digit,(length,lateral,thick)in enumerate([(.301,-.107,.046),(.413,.0,.052),(.329,.112,.042)],2):
   nm='Pes '+lab+' • '+str(digit)
   arc=np.array([.01,.19,.38,.58,.77,.85])
   x=length*arc;y=sign*lateral*(.35+.65*arc)
   z=np.array([-.018,-.031,-.047,-.044,-.055,-.057])
   r=np.array([.68,1.,.94,.92,.85,.54])*thick
   tube(nm,np.column_stack([x,y,z]),r,hind_colour,r,ring=19,along=32,**foot)
   # Grounded cutaneous pads lie at exactly -94 mm, toes point anteriorly.
   for j,(xx,yy)in enumerate(zip(x[2:5],y[2:5])):
    egg('Plantar pads '+lab,[xx,yy,-.066],[length*.142,r[j+2]*.94,.028],'564630',ring=16,**foot)
   for j in range(6):
    xx=length*(.26+.098*j);yy=sign*lateral*(.35+.65*xx/length);zz=np.interp(xx,x,z)+thick*.78
    egg('Pedal scutes '+lab,[xx,yy,zz],[.023,thick*.79,.0105],'745c3f',ring=12,n=6,**foot)
   tube('Pedal unguals '+lab,[[length*a_,sign*lateral*(.35+.65*a_),z_]for a_,z_ in [(.74,-.053),(.81,-.041),(.91,-.049),(.98,-.067),(1.025,-.086)]],[.026,.035,.022,.012,.0018],'3a3025',[.025,.027,.021,.01,.0018],ring=16,along=20,mat='Horn',**foot)
  tube('Hallux '+lab,[[.012,sign*-.055,.074],[-.04,sign*-.081,.031],[-.078,sign*-.095,.012]], [.027,.023,.012],'665039',ring=12,along=10,**foot)
  tube('Hallux claw '+lab,[[-.055,sign*-.09,.028],[-.092,sign*-.099,.018],[-.114,sign*-.103,-.005]], [.018,.016,.0017],'3d3329',ring=12,along=9,mat='Horn',**foot)
def fore():
 # The glenoid remains close to the analytical x. Palms face inward.
 for s,lab in [(1,'L'),(-1,'R')]:
  info=dict(parent='Body',collection=LIMBS)
  offset=.036*s
  def pts(a):return [[x+offset,s*y,z]for x,y,z in a]
  tube('Scapulohumeral '+lab,pts([[1.65,.443,-.152],[1.873,.436,-.411],[2.041,.397,-.632],[2.05,.407,-.792],[1.946,.415,-.930],[1.803,.428,-1.009],[1.768,.435,-1.088]]),
  [.110,.185,.171,.132,.113,.087,.04],hind_colour,[.057,.101,.127,.134,.12,.09,.05],ring=42,along=51,variation=.005,**info)
  tube('Antebrachium '+lab,pts([[1.775,.431,-.962],[1.818,.439,-1.014],[1.92,.418,-1.098],[2.013,.397,-1.17],[2.083,.39,-1.214]]),[.039,.089,.093,.069,.054],hind_colour,[.041,.092,.084,.063,.051],ring=27,along=31,variation=.002,**info)
  tube('Carpus '+lab,pts([[2.045,.397,-1.185],[2.091,.389,-1.229],[2.132,.38,-1.293],[2.147,.372,-1.357],[2.151,.367,-1.377]]),[.053,.062,.098,.098,.038],hind_colour,[.049,.056,.06,.055,.038],ring=24,along=24,**info)
  for j,(dx,dy,amt)in enumerate([(.075,-.039,.163),(.012,.0,.214),(-.06,.023,.172)],1):
   base=2.145+dx;w=.033 if j!=3 else .024
   u,v=base+.052, .371+dy
   tube('Manus '+lab+' • '+str(j),pts([[base-.026,.38+dy*.5,-1.298],[base,.372+dy,-1.352],[base+.031,.368+dy,-1.37-amt*.33],[u,v,-1.369-amt*.58]]),[w*.88,w*1.14,w,w*.91],hind_colour,ring=18,along=16,**info)
   a=.125 if j==1 else .102 if j==2 else .086;z=-1.358-amt*.56
   tube('Manual unguals '+lab,pts([[u-.01,v,z],[u+.004,v,z-.027],[u+.012,v-.005,z-.05],[u-.005,v-.012,z-.83*a],[u-.059,v-.024,z-1.13*a]]),[w*.9,w*1.06,w*.81,w*.48,.002],'332b24',[w*.7,w*.82,w*.68,w*.41,.0014],ring=20,along=24,mat='Horn',**info)
def head():
 # Reference morphology after Eddy & Clarke 2011, figure 2.
 # Local x runs rostrally along the tooth row. z=0 near the quadrate joint.
 h=dict(collection=HEAD,parent='Cranium')
 j=dict(collection=HEAD,parent='Mandible')
 upper=[[-.25,.061,-.029,.215],[-.151,.215,-.088,.29],[-.027,.266,-.067,.369],[.104,.323,-.04,.418],[.244,.331,-.044,.444],[.345,.316,-.038,.418],[.406,.305,-.031,.408],[.471,.304,-.012,.431],[.54,.294,.004,.449],[.665,.263,.024,.418],[.77,.235,.01,.371],[.893,.205,-.01,.327],[1.01,.179,-.033,.285],[1.145,.157,-.055,.227],[1.222,.142,-.071,.166],[1.267,.116,-.067,.122],[1.294,.079,-.051,.076],[1.306,.034,-.031,.047]]
 lower=[[-.13,.098,-.111,-.026],[-.04,.207,-.169,.064],[.12,.307,-.219,.044],[.26,.31,-.214,.02],[.43,.285,-.195,.023],[.58,.261,-.165,.032],[.714,.218,-.116,.044],[.805,.177,-.101,.032],[.928,.162,-.115,.005],[1.061,.143,-.144,-.006],[1.182,.122,-.175,-.035],[1.237,.097,-.157,-.048],[1.256,.071,-.127,-.062],[1.268,.03,-.111,-.076]]
 def build_jaw(table,name,info,isupper):
  x,q=curve(table,312);w,bot,top=[q[:,i]for i in range(3)]
  t=np.arange(198)[None,:]*np.pi/99
  a=np.sin(t);b=np.cos(t)
  def superell(v,pow):return np.sign(v)*abs(v)**pow
  r=superell(b,.83 if isupper else .85)
  z=.5*(top+bot)+.5*(top-bot)*r
  y=superell(a,.76)*w*(1.-.103*b if isupper else 1.+.105*b)
  if isupper:
   # Soft concavities at the orbit and antorbital fossa. Preserve a fleshy head.
   y*=1.-.075*np.exp(-((x-.427)/.074)**2-((z-.305)/.066)**2)-.135*np.exp(-((x-.758)/.186)**2-((z-.194)/.102)**2)
   z+=.016*np.exp(-((x-.493)/.224)**2)*np.sin(3.2*a)**2*np.maximum(0,b)
   y*=1.+.034*np.exp(-((x-.238)/.168)**2)*np.cos(z*21.-2.8*x)
   # Real depressions in the mesh, with inset pigmentation and an integral rim.
   ear=np.hypot((x-.122+.21*(z-.20))/.024,(z-.189)/.036)
   nose=np.hypot((x-1.174-.05*(z-.15))/.036,(z-.14+.47*(x-1.174))/.019)
   d=np.minimum(ear,nose)
   y*=1.-.116*np.exp(-(d/.85)**4)+.028*np.exp(-((d-1.22)/.3)**2)
   brow=np.exp(-((x-.535)/.073)**2-((z-.371)/.062)**2)
   y+=np.sign(y)*brow*.027
   z+=.020*brow
  else:y*=1.+.033*np.sin(23*x+17*z)
  X=x+np.zeros_like(t)
  variation=field(X,y,z,2.3)
  v=np.stack([X,y,z],axis=2);v=warp(v.reshape(-1,3),.0027).reshape(v.shape)
  if isupper:
   C=mixlut(b+.16*variation,[(-1,'957750'),(-.62,'927046'),(-.12,'795239'),(.34,'6f4932'),(.85,'734027'),(1,'603820')])
   mask=ss((.06+.043*variation-abs(z-.291+.223*(x-.46)))/.032)*ss((1.14-x)/.42)
   C=blend(C,'2b3029',.82*mask)
   markings=ss((np.sin(34*x-7*z+np.cos(16*x)+variation)+.61*variation-.1)/.6)*ss((.46-x)/.3)
   C=blend(C,'383c2e',.55*markings)
   C=blend(C,'c48749',.7*ss((b-.55)/.42)*ss((x-.16)/.27)*ss((1.15-x)/.73))
   C=blend(C,'2e2923',ss((-b-.885)/.108)*.84)
   C=blend(C,'402a1c',.52*ss((1.5-d)/.38))
   C=blend(C,'100e0c',ss((1.-d)/.33))
  else:
   C=mixlut(b+.1*variation,[(-1,'cdb795'),(-.39,'b59a73'),(.3,'927044'),(1,'715033')])
   C=blend(C,'3e322a',ss((b-.79)/.2)*.87)
  C*=1.+variation[...,None]*.20+.08*field(X,y,z,5.8)[...,None]
  shell(name,v,C,tile=.431,vreps=3 if isupper else 2,**info)
  return PchipInterpolator(np.array(table)[:,0],np.array(table)[:,1:])
 top=build_jaw(upper,'Cranial sheath',h,True)
 low=build_jaw(lower,'Mandibular sheath',j,False)
 def side(x,z):
  width,l,t=top(x)
  v=np.clip((z-.5*(l+t))/(.5*(t-l)),-.999,.999)
  b=np.sign(v)*abs(v)**(1/.83)
  return width*max(.0001,1-b*b)**.38*(1.-.103*b)*(1.-.075*np.exp(-((x-.427)/.074)**2-((z-.305)/.066)**2)-.135*np.exp(-((x-.758)/.186)**2-((z-.194)/.102)**2))*(1.+.034*np.exp(-((x-.238)/.168)**2)*np.cos(z*21.-2.8*x))
 # Closed profile with a narrow labial seam. The dental arcade is inside the lips.
 xx=np.linspace(.039,1.294,153)[:,None];wb,lip,tall=[top(xx)[:,:,i]for i in range(3)]
 tt=np.arange(36)[None,:]*np.pi/18
 A=np.sign(np.sin(tt))*abs(np.sin(tt))**.67
 edge=lip-.003
 z=edge+.043*np.cos(tt)
 P=np.stack(np.broadcast_arrays(xx,wb*A*(.874-.021*np.sin(5*xx))*np.minimum(1.,.5+.5*ss((xx-.039)/.23)),z),axis=2)
 pigment=blend('6d492e','271b14',ss((.22-abs(np.cos(tt)))/.2))
 pigment=blend(pigment,'86633d',ss((-np.cos(tt)-.24)/.38))
 pigment=blend(pigment,'6f5137',ss((.52-xx)/.46)*.55)
 shell('Labial covering',P,pigment*(1.+.12*field(*P.transpose(2,0,1),3.6)[...,None]),tile=.46,vreps=1,**h)
 rng=np.random.default_rng(73091)
 for sg,lab in [(-1,'R'),(1,'L')]:
  # Double ridge, the anterior prominence is centred above the lacrimal.
  for inds,rad in [([(.228,.357),(.315,.369),(.372,.365),(.429,.343),(.471,.36),(.513,.386),(.57,.378),(.686,.32),(.815,.282)],[.005,.013,.019,.016,.028,.035,.027,.011,.002]),([(.354,.299),(.367,.28),(.399,.268),(.452,.271),(.493,.296)],[.005,.011,.017,.018,.008])]:
   tube('Brow relief '+lab,[[x,sg*(side(x,z)-.010),z]for x,z in inds],rad,'694128',depth=np.array(rad)*.86,along=53,ring=20,variation=.0028,**h)
  x=.419;z=.301;ey=side(x,z)+.003;eyecentre=[x,sg*ey,z]
  egg('Orbit '+lab,[x,sg*(ey-.006),z],[.063,.036,.046],'332820',ring=34,n=19,**h)
  # Camera-independent spherical eye layers, anatomically modest relative size.
  for title,move,radius,col in [('Globe',0.,[.04,.039,.04],'321d11'),('Iris',.032,[.026,.010,.026],'6b3412'),('Iris rim',.0367,[.019,.007,.019],'895426'),('Pupil',.041,[.0126,.004,.0126],'050605')]:
   egg(title+' '+lab,[x+.17*move,sg*(ey+move),z],radius,col,rot=Rotation.from_euler('z',-sg*.17).as_matrix(),mat='Wet',ring=36,n=22,**h)
  for sign in [1,-1]:
   ar=np.linspace(0.,np.pi,17);dz=.026*sign if sign==1 else -.022
   pts=np.column_stack([x+.046*np.cos(ar),sg*(ey+.016+.015*np.sin(ar)),z+dz*np.sin(ar)+.004*np.cos(ar)])
   tube('Eyelid '+lab,pts,.006+.006*np.sin(ar),'57402b',ring=12,**h)
  for it in range(135):
   x=rng.uniform(.04,1.276);l,u=top(x)[1:]
   z=rng.uniform(l+.035,u-.015);d=side(x,z)
   if d<.045 or (.35<x<.49 and z>.24)or (1.122<x<1.231 and z>.09)or(x<.14 and abs(z-.20)<.059):continue
   rad=rng.uniform(.006,.011)
   egg('Facial scutes '+lab,[x,sg*(d-.0038),z],[rad,rad*.52,rad*.76],rng.choice(['724831','865833','6d492c','90683f','57412a']),ring=8,n=5,**h)
  for k,x in enumerate(np.linspace(.661,1.279,19)):
   width,z,t=top(x);y=sg*width*(.43+.19*np.sin(np.pi*k/20))
   height=(.045+.045*np.exp(-((x-1.091)/.21)**2))*(.86+.19*np.cos(37*x))
   if k>15:height*=.73
   root=z+.054
   rad=.013+.009*np.exp(-((x-1.07)/.25)**2)
   src=[[x-.019*e*e,y*(1.+e*.025),root-e*height]for e in [0,.32,.66,.92,1.]]
   tube('Maxillary arcade '+lab,src,np.array([.93,1.,.72,.22,.036])*rad,'d7c4a0',depth=np.array([.67,.8,.49,.22,.05])*rad,ring=12,along=10,mat='Ivory',**h)
  for x in np.linspace(.71,1.227,15):
   w,z,t=low(x);y=sg*w*.43
   tube('Dentary arcade '+lab,[[x,y,t-.02],[x-.008,y,t+.012],[x-.019,y,t+.043]],[.011,.009,.0014],'c7ae89',ring=10,along=7,mat='Ivory',**j)
def finish(settings,stem):
 total_faces=0;total_vertices=0
 for i,((name,mat,parent,collection),rec)in enumerate(registry.items()):
  k='m%03d_'%i
  for fld in ('v','f','uv','c'):
   dat=np.vstack(rec[fld])
   if fld=='v'and parent.startswith('Digits.'):dat[:,2]=np.maximum(dat[:,2],-.094)
   if fld=='c':dat=np.round(np.clip(dat,0,1)*255).astype(np.uint8)
   if fld in ('v','uv'):dat=dat.astype(np.float32)
   data[k+fld]=dat
  for jj,(label,vals)in enumerate(rec['keys'].items()):
   data[k+'key'+str(jj)]=np.vstack(vals).astype(np.float32);assert len(data[k+'key'+str(jj)])==rec['n']
  nv=len(data[k+'v']);nf=len(data[k+'f'])
  things.append(dict(name=name,mat=mat,parent=parent,collection=collection,key=k,shapes=list(rec['keys']),extras=rec['extras'],vertices=nv,faces=nf))
  total_faces+=nf;total_vertices+=nv
 np.savez_compressed(SRC/(stem+'.npz'),**data)
 save_json(SRC/(stem+'.json'),dict(objects=things,controls=controls,settings=settings,mesh_stats=dict(triangles=total_faces,vertices=total_vertices,parts=len(things))))
 print(stem,len(things),'meshes',total_vertices,'vertices',total_faces,'triangles')
def create_life():
 registry.clear();things.clear();controls.clear();data.clear()
 p=init_pose()
 texture();life();hind();fore();head()
 if 'skeleton' in globals():skeleton()
 finish(p,'Restoration')
# Main entry below.
def skeleton():
 b=read_basis();base=.34*b['h0'];rte=path(b,.85,.90)
 low=path(b,.85,0.)
 ac=loading(b,'muscle')
 n=b['nodes'];ocher='a95c24';green='0b867c';bone='dcc59f';end='ac8b62'
 O=dict(collection=GEO,mat='Bone',parent='Axes')
 for i,(x,y,z) in enumerate(n):
  dx=.15 if i<13 else .14
  r=.082 if i<12 else .072-.019*(i-12)/9
  name=f'Guide {i:02d}  •  centrum proxy'
  Z=z+base[i];top=z+b['h1'][i];d=top-Z
  kw=dict(**O,extra={'index':int(i),'evidence':'Scenario. Axial centre interpolated. Heights from smoothed source envelopes.','available_m':float(b['h1'][i]),'joint_z_m':float(z)})
  tube(name,[[x+t*dx,0,z-.021]for t in [-.47,-.35,-.05,.35,.47]],np.array([.78,1.,.77,1.,.78])*r,bone,np.array([.81,.97,.78,.94,.76])*r,ref=(0,0,1),ring=22,along=14,variation=.0028,**kw)
  for sg in [-1,1]:
   y=sg*r*.67
   tube(name,[[x,y,z],[x-.003,y*1.3,z+r*.55],[x-.018,y*.73,Z],[x-.013,0,Z+r*.186]],[.051,.049,.056,.039],bone,[.024,.022,.032,.032],variation=.0017,**O)
   tube(name,[[x-.07,y,Z-.005],[x,y*1.23,Z-.009],[x+.07,y*1.05,Z+.005]],[.017,.038,.017],bone,**O)
  # Section except for cosmetic fine relief. All 22 bases deliberately share the same proxy dimensions.
  width=.04;ap=AP
  v=[]
  for t,wv in [(0.,1.05),(.07,1.02),(.32,.90),(.64,.99),(.9,1.21),(.97,98/76),(1.,1.14)]:
   a=np.arange(24)*np.pi/12
   cx=np.sign(np.cos(a))*abs(np.cos(a))**.63;sy=np.sign(np.sin(a))*abs(np.sin(a))**.76
   v.append(np.column_stack([x+cx*ap*.5*wv+.002*np.sin(7*a+i),sy*width*.5*(1.+.15*np.sin(t*8))+.0013*np.cos(i+3*a),np.full(24,Z+d*t)]))
  shell('Post '+f'{i:02d}'+' • neural spine',np.array(v),bone,**kw)
  egg('Distal cap '+f'{i:02d}',[x,0,top-.006],[ap*.621,width*.55,.0125],end,ring=16,n=6,**O)
  if i in range(1,14):
   v=i/13.;lateral=.32+.19*np.sin(v*np.pi);drop=(.51+.53*np.sin(v*np.pi*.8))*(1.0-.39*v**4)
   for sg in [1,-1]:
    tube('Costal arches • proxy',[[x-.015,sg*.047,z+.04],[x-.05,sg*.19,z+.027],[x-.17,sg*lateral*.89,z-.20],[x-.275,sg*lateral,z-drop*.57],[x-.29,sg*lateral*.67,z-drop*.94],[x-.285,sg*lateral*.37,z-drop]],[.028,.036,.026,.021,.015,.006],bone,[.023,.026,.019,.015,.012,.004],ring=12,along=23,ref=(1,0,0),variation=.002,mat='Bone',collection=BONES)
 for route,col,ct,ctl in [(low,green,LOW,'LowerRoute'),(rte,ocher,HIGH,'UpperRoute')]:
  for i,pt in enumerate(route['tips']):
   egg(f'Attachment {i:02d} {ctl}',pt,[.026,.030,.026],col,ring=16,n=9,collection=ct,mat='Cord',parent=ctl,extra={'height_above_axis_m':float(route['h'][i])})
   if i<21:
    name=f'Tie {i:02d} • {ctl}'
    rod=route['tips'][i:i+2]
    # A slight radial bulge makes the centreline legible. Diameter is symbolic.
    tube(name,rod,.015,col,ring=16,collection=ct,mat='Cord',parent=ctl,extra={'moment_arm_m':float(route['r'][i]),'span_m':float(route['length'][i]),'free_surface':'Drawing diameter, not ligament area'})
 for i,x in enumerate(b['joints']):
  egg('Intervertebral centres',x,[.014,.019,.014],'415b61',ring=14,n=8,**O)
  tube('Local pitch axes',[x-[0,.119,0],x+[0,.119,0]],.005,'36545a',**O)
 # Bilateral epaxial muscle proxies occupy space outside the guide. Keep the force centreline explicit.
 k=dict(collection=TIES,mat='Fibre',parent='Axes')
 for sign in (-1,1):
  for i,(u,v) in enumerate(zip(ac['act']['tips'][:-1],ac['act']['tips'][1:])):
   delta=v-u;r=.049+.031*(1.-i/21.)
   points=[u+delta*f+[0,sign*(.054+r*.62),0]for f in (0,.24,.5,.76,1.)]
   tube('Epaxial slips • '+('L'if sign>0 else 'R'),points,np.array([.027,.83,1,.85,.03])*r,'a3412f',depth=np.array([.009,.45,.66,.45,.009])*r,ring=14,along=9,**k)
   for zoff in (-.42,0,.42):
    points=[u+delta*f+[0,sign*(.057+r*.62+.62*r*np.sin(np.pi*f)),zoff*r*np.sin(np.pi*f)]for f in (0,.18,.45,.66,.84,1.)]
    tube('Fascicle accents',points,.0037,'df8a68',ring=7,along=9,**k)
  for off in range(3):
   sel=ac['act']['tips'][::2].copy()
   sel[:,2]-=.085+.058*off;sel[:,1]=sign*(.11+off*.041)
   sel[:,1]*=np.linspace(1.,.68,len(sel))
   tube('Long epaxial fascicles',sel,.042,'953d31',.037,ring=16,along=65,**k)
 for side,sg in [('L',1),('R',-1)]:
  for key,dist,r in [('Femur',1.277,.072),('Crus',1.03,.053),('Tarsus',.439,.041)]:
   spec=dict(parent=key+'.'+side,collection=BONES,mat='Bone')
   tube(key+' • bony axis '+side,[[0,0,-t*dist]for t in [0.,.06,.15,.48,.8,.93,1.]],r*np.array([.9,1.39,1.,.79,.8,1.24,.83]),bone,ring=18,along=24,variation=.0024,**spec)
   egg('Condyles '+key+' '+side,[0,0,-dist],[r*1.2,r*1.5,r*.75],end,**spec)
   for k0 in [-1,1]:
    zz=[.04,.22,.38,.58,.88,.98]
    pts=np.array([[k0*r*(1.+.62*np.sin(v*np.pi)),sg*r*.93,-v*dist]for v in zz])
    muscle={'Femur':.147,'Crus':.095,'Tarsus':.042}[key]
    tube(key+' • muscle group '+side,pts,np.array([.12,.85,1.,.86,.41,.06])*muscle,'9e4233',ring=16,along=23,mat='Fibre',parent=key+'.'+side,collection=TIES)
  for j in [-1,0,1]:
   tube('Pedal rays '+side,[[0,0,0],[.112,.049*j,-.044],[.232,.081*j,-.046],[.38-.061*abs(j),.113*j,-.059]],[.026,.023,.018,.005],bone,ring=12,along=13,collection=BONES,mat='Bone',parent='Digits.'+side)
  # Pelvic girdle and arms are landmarks for interpretation only.
  tube('Ilium and ischial span',[[x,sg*y,z]for x,y,z in [(-.71,.17,.09),(-.35,.243,.178),(0,.25,.135),(.182,.244,.166),(.487,.189,.24)]],[.047,.138,.181,.152,.052],bone,[.016,.045,.061,.041,.022],along=35,ring=17,variation=.004,collection=BONES,mat='Bone')
  for xend in [.41,-.89]:
   tube('Pelvic bracing',[[0,sg*.24,0],[xend*.31,sg*.163,-.326],[xend,sg*.054,-.803]],[.082,.044,.069],bone,ring=14,along=19,variation=.004,collection=BONES,mat='Bone')
  for ii,coords in enumerate([[(1.49,.423,-.027),(1.82,.417,-.36),(2.038,.404,-.68)],[(2.038,.404,-.68),(1.806,.429,-1.02)],[(1.806,.429,-1.02),(2.096,.377,-1.221)],[(2.096,.377,-1.221),(2.187,.36,-1.419)]]):
   pts=[[x,sg*y,z]for x,y,z in coords]
   tube('Pectoral chain '+side,pts,[.069,.061,.079] if ii==0 else .046 if ii==1 else .033,bone,ring=13,variation=.002,collection=BONES,mat='Bone')
   if ii in [1,2]:tube('Forelimb fibres '+side,np.array(pts)+[.043,sg*.035,0],.07,'a94437',ring=14,collection=TIES,mat='Fibre')
 for i,(x0,x1) in enumerate(zip(np.linspace(.479,-6.63,53)[:-1],np.linspace(.479,-6.63,53)[1:])):
  x=.5*(x1+x0);u=(x+.0)/6.63;r=max(.009,.098*(1.-u*u))
  z=.173+.076*np.sin(2.5*u);y=.31*ss((-x-2.)/4.7)*np.sin((x+1.5)*1.41)
  tube('Caudal and sacral proxies',[[x1+.007,y,z],[x,y,z],[x0-.007,y,z]],[r,.80*r,r],bone,ref=(0,0,1),ring=12,collection=BONES,mat='Bone')
  w=max(.006,r*.436);height=np.interp(x,[-6.63,-4.8,-2.,-.4,.5],[.014,.159,.502,.795,.815])
  tube('Caudal posts',[[x,y,z],[x-.013,y,z+height*.68],[x-.026,y,z+height]],[w,.88*w,1.09*w],bone,depth=.44*w,ring=12,collection=BONES,mat='Bone')
  if i>7:tube('Chevrons',[[x,y,z-r*.66],[x-.065,y,z-r*2.95]],[.35*r,.093*r],end,ring=9,collection=BONES,mat='Bone')
def atlas():
 registry.clear();things.clear();controls.clear();data.clear()
 cm=np.eye(4)[None,:];cm[0,2,3]=2.84
 # Common numerical origin at hip. Only the stand-alone display controller includes a floor offset.
 controls['MassReference']=None;data['ctrl_MassReference']=cm
 palette={'Head':'bc8c50','Neck':'769c93','Torso':'90aaa6','Sail':'bd542d','Tail':'627e81','UpperArm':'ae7a4a','Forearm':'a68666','Hand':'827054','Thigh':'698697','Shank':'72849a','MT':'89979d','PD':'455867'}
 for idx,(key,title)in enumerate([('sail','Acro · thin'),('hump','Acro · thick'),('allo','Allosaurus'),('rex','Tyrannosaurus')]):
  base=10+idx*3
  for j,(selection,nm)in enumerate([('published','Expanded mass'),('raw','Source hull')]):
   layer=f'{base+j:02d}  {title}  •  {nm}'
   if selection=='published':
    shells={lab:m for lab,m,*_ in load_meshes(key)}
    for p in build(key)[0]:
     mesh=shells[p.name.removesuffix('_L')]
     faces=mesh.faces[:,::-1] if p.name.endswith('_L') else mesh.faces
     V=np.empty_like(mesh.vertices);V[faces]=p.T
     assert np.array_equal(V[faces],p.T)
     put(title+' '+p.name+' • mass',V,faces.reshape(-1,3),palette[p.group],mat='Hull',parent='MassReference',collection=layer,extra={'group':p.group,'density_kg_m3':float(p.rho),**{n:float(v)for n,v in describe(p.Q).items()}})
   else:
    for lab,mesh,*_ in load_meshes(key):
     put(title+' '+lab+' • hull',mesh.vertices,mesh.faces,palette[groupof(key,lab)],mat='Hull',parent='MassReference',collection=layer,extra={'group':groupof(key,lab),'volume_m3':float(mesh.volume),'doi':'10.6084/m9.figshare.27283401.v2'})
  group=f'{base+2:02d}  {title}  •  frame'
  q=sum(p.Q for p in build(key)[0]);c=q[1:,0]/q[0,0]
  for n0,c0,col in [('Hip origin',np.zeros(3),'273d50'),('COM',c,'aa4425')]:
   egg(title+' '+n0,c0,[.059]*3,col,collection=group,mat='Cord',parent='MassReference')
   for a in np.eye(3):tube(title+' '+n0,[c0-.42*a,c0+.42*a],.006,col,ref=(1,1,1),collection=group,mat='Cord',parent='MassReference')
  axis=read_basis('acro' if key in ['sail','hump']else key)
  for j in range(2 if key in ['sail','hump']else 1):
   route=path(axis,.70,.6 if j else 0.)
   tube(title+' active path '+str(j),route['tips'],.012,'c36128' if j else '174746',ring=10,collection=group,mat='Cord',parent='MassReference')
 p=dict(frames=1,static_frame=15,speed=0.,forward_m=0.,fps=50)
 finish(p,'Atlas')
if __name__=='__main__':
 if '--atlas' in sys.argv or len(sys.argv)==1:atlas()
 if '--life' in sys.argv or len(sys.argv)==1:create_life()