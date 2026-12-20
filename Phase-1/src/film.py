"""A short film made from the Cycles renders, the numerical tables and the score.
The deflections are linear post-tip translations multiplied for visibility, with
a schematic beam shape. Each field is normalized separately. No natural modes.
"""
from __future__ import annotations
from paths import *
from typefaces import fontpath
import math,sys,os,time,subprocess as sp
import numpy as np,pandas as pd
from PIL import Image,ImageFont,ImageDraw,ImageColor,ImageOps
from functools import lru_cache
from bisect import bisect_right
from math import sin,cos,pi,sqrt
from network import net,read_basis,modes
D=ROOT/'outreach';M=Path(os.environ.get('TITAN_3D',ROOT/'model'));W=ROOT/'work/film';W.mkdir(parents=True,exist_ok=True)
TI=read_json(D/'edit.json');fps=TI['fps'];SH=TI['shots'];SUBS=TI['captions']
H=1080;B=1920
A='#f4b272';C='#89dfd4';Z='#f8f3e8';I='#b8c7c8';O='#839a9f';RULE='#365057';BG='#0e1c23';PINK='#fa9785'
ST=pd.read_csv(RES/'statics.csv').query("load=='stand' and matching=='native'").set_index('profile')
G=pd.read_csv(RES/'modal_network.csv').query("region=='trunk' and topology=='shared' and model=='prism' and equal_volume==False").gain.to_numpy()
FW=pd.read_csv(RES/'work_resolved.csv').query("n==4800 and split=='nearest'")
FT=FW[FW.feasible]
@lru_cache(144)
def font(s,w=500):return ImageFont.truetype(fontpath(w),int(s))
def col(x):return ImageColor.getrgb(x)if isinstance(x,str)else x
def rgb(x,y,p):
 return tuple(round((1-p)*a+p*b) for a,b in zip(col(x),col(y)))
def lim(p):return min(max(p,0.),1.)
def ease(p):
 x=lim(p);return x*x*(3-2*x)
def ramp(t,a=0,b=.65):return ease((t-a)/(b-a))
def L(im,points,c,w=2):ImageDraw.Draw(im).line(points,fill=c,width=w,joint='curve')
def dot(im,x,y,r,c,b=None,w=1):ImageDraw.Draw(im).ellipse([x-r,y-r,x+r,y+r],c,b,w)
def T(im,x,y,s,p=36,c=Z,w=500,a='lm',ma=1800):
 f=font(p,w)
 while f.getlength(s)>ma:
  p-=1;f=font(p,w)
 ImageDraw.Draw(im).text((x,y),s,font=f,fill=c,anchor=a)
def blend(im,new,alpha):
 if alpha>0:im.paste(new,(0,0),Image.new('L',new.size,round(255*min(alpha,1.))))
def overlay(im,fun,u):
 if u>=1:fun(im)
 elif u>0:
  other=im.copy();fun(other);blend(im,other,u)
def drawarrow(im,x,y,xx,yy,c=Z,w=5,n=14):
 dx,dy=xx-x,yy-y;l=math.hypot(dx,dy)
 if l<1:return
 n=min(l,n);dx*=n/l;dy*=n/l
 L(im,[(x,y),(xx-dx*.6,yy-dy*.6)],c,w)
 ImageDraw.Draw(im).polygon([(xx,yy),(xx-dx+.56*dy,yy-dy-.56*dx),(xx-dx-.56*dy,yy-dy+.56*dx)],c)
def dash(im,x,y,xx,yy,c=RULE):
 dist=math.hypot(xx-x,yy-y);n=max(1,round(dist/18))
 for i in range(n):
  L(im,[(x+(xx-x)*q/n,y+(yy-y)*q/n)for q in(i,i+.54)],c,2)
@lru_cache(None)
def art(id,w,h):
 im=Image.open(M/'Previews'/(id+'.png')).convert('RGBA')
 im=im.crop(im.getchannel('A').getbbox())
 im.thumbnail((w,h),Image.Resampling.LANCZOS)
 return im
def still(f,x,y,id,w,h,alpha=1.):
 a=art(id,w,h)
 f.paste(a,(round(x-a.width/2),round(y-a.height/2)),a if alpha>=.999 else a.getchannel('A').point(lambda v:int(max(alpha,0)*v)))
def under():
 y,x=np.mgrid[:H,:B]
 gl=np.exp(-((x-930)/1140)**2-((y-425)/530)**2)
 b=Image.fromarray((np.array([11,21,27])+np.array([14,22,24])*gl[:,:,None]).astype('uint8'))
 return b
PAPER=under()
@lru_cache(None)
def grad(where,thick=270,d=.73):
 a=np.linspace(d,0,thick)if where=='top'else np.linspace(0,d,thick)
 return Image.fromarray((np.broadcast_to(a[:,None],(thick,B))*255).astype('uint8'))
def shade(im,where='top',h=270,d=.7):
 y=0 if where=='top'else H-h
 im.paste((5,12,17),(0,y,B,y+h),grad(where,h,d))
def render(name,frame,last,hold=False):
 file=ROOT/'work/renders'/name/(f'{int(max(0,min(frame,last))):04d}.png')
 if not file.is_file():raise FileNotFoundError(file)
 with Image.open(file)as p:
  im=p.convert('RGB')
 return im
def title(im,n,tag,x,t=0):
 T(im,102,80,n+'   /   '+tag.upper(),29,A,650)
 L(im,[(102,117),(1814,117)],RULE,2)
 T(im,102,200,x,66,Z,'book',ma=1700)
def strap(im,s,c=I):T(im,102,819,s,33,c,450)
def label(im,t,s,head='PROJECT   TITAN',latin=False):
 shade(im,h=360,d=.83)
 def typ(q):
  T(q,100,74,head,30,A,680)
  T(q,96,163,s,75,Z,'latin'if latin else'book')
 overlay(im,typ,ramp(t,.15,.85))
def showcap(im,now):
 k=bisect_right([s['start'] for s in SUBS],now)-1
 if k<0 or now>=SUBS[k]['end']:return
 lines=SUBS[k]['text'].splitlines()
 for j,s in enumerate(lines):
  h=952+60*(j-(len(lines)-1)/2)
  ImageDraw.Draw(im).text((960,h),s,font=font(48,570),fill='#fcfcf9',anchor='mm',stroke_width=2,stroke_fill='#10171b')
def hulls(im,t):
 title(im,'01','Mass reconstruction','Two outlines, two estimates')
 for j,(a,b,name,lab) in enumerate([('Acro_sail_mass','sail','Thin sail',C),('Acro_hump_mass','fat','Thick hump',A)]):
  u=ramp(t,.25+.69*j,1.35+.69*j);xc=518+j*882
  def one(img):
   still(img,xc,467,a,800,362)
   T(img,xc,694,name,43,lab,650,'mm')
   T(img,xc,762,f'{ST.loc[b,"kg"]/1000:.3f} t',54,Z,500,'mm')
  overlay(im,one,u)
 T(im,960,858,'Dempsey et al. (2025)   /   Mass hulls, lateral view   /   Near limbs shown',29,I,450,'mm')
 if t>5.8:
  delta=ST.loc['fat','kg']-ST.loc['sail','kg']
  overlay(im,lambda f:T(f,1796,201,f'+{delta/1000:.2f} t',57,A,670,'rm'),ramp(t,5.8,6.57))
def route(im,t):
 title(im,'02','Attachment test','Where does the muscle pull?')
 still(im,1102,548,'Paths',1440,470)
 for j,(x,y,s,c) in enumerate([(100,362,'Higher path',A),(100,530,'Lower path',C)]):
  def info(f):
   T(f,x,y,s,37,c,650,'lm')
   L(f,[(308,y),(411,y)],c,3);dot(f,412,y,5,c)
  overlay(im,info,ramp(t,.42+.5*j,1.04+.5*j))
 strap(im,'Hypothetical paths along a reconstructed column',I)
def lever(im,t):
 title(im,'02','Leverage','The same turning effect')
 u=ramp(t,1.72,4.17);r=178+175*u;force=441*178/r
 x=869;y=695
 L(im,[(x,332),(x,y),(1420,y)],I,18)
 L(im,[(x,y),(x,332)],Z,14)
 dot(im,x,y,37,BG,Z,8);dot(im,x,y,9,Z)
 T(im,x,y+79,'Joint',37,I,570,'mm')
 drawarrow(im,1420,y,1420,834,A,8,26)
 T(im,1472,y,'Fixed load',39,A,600)
 co=rgb(C,A,u)
 dot(im,x,y-r,15,co)
 drawarrow(im,x-14,y-r,x-14-force,y-r,co,9,26)
 T(im,x-force-46,y-r,'Muscle force',40,co,630,'rm')
 L(im,[(x+52,y-9),(x+52,y-r)],I,3)
 for h in [y-r,y-9]:L(im,[(x+39,h),(x+65,h)],I,3)
 T(im,x+88,y-r/2,'Moment arm',40,Z,570)
 T(im,110,819,'Torque  =  force  ×  moment arm',39,I,520)
def bars(im,t):
 title(im,'02','Standing   /   muscle model','The load shifts')
 st=ST.loc[['short','muscle']]
 for k,(var,txt,unit,limx,dec)in enumerate([('peak_extensor_N','Peak muscle force','kN',229,1),('peak_interior_root_Nm','Peak interior base moment','kN·m',5.4,2)]):
  y=322+288*k;u=ramp(t,.22+4.10*k,1.+4.10*k)
  if u<=0:continue
  def plot(g):
   T(g,108,y,txt,43,Z,570)
   v=st[var].values/1000
   for j,(name,val,c) in enumerate(zip(['Low','High'],v,[C,A])):
    h=y+82+74*j
    T(g,110,h,name,37,c,610)
    width=1006*val/limx
    L(g,[(305,h),(305+width*ease(1.1*u),h)],c,24)
    T(g,335+width,h,(f'{val:.{dec}f} '+unit),39,Z,580)
   num=100*(v[1]/v[0]-1)
   T(g,1801,y+108,(f'{num:+.0f}%').replace('-','−'),86,c,670,'rm')
  overlay(im,plot,u)
 strap(im,'Unequal mass   /   Assumed muscle paths   /   End anchors excluded')
def network_view(im,t,k,assembly=False):
 a=network_fields(k)
 T0,vals,defl,a0=a
 if assembly:title(im,'03','Elastic network','Two links share an inner spine')
 else:title(im,'03','Imposed joint rotation','A smooth bend'if k==1 else 'A sharp zigzag')
 u=lim(t/1.9)if assembly else 1.
 # The displayed joint rotations, changes in tension and displacement use
 # independent visual scales. Initial route and compliant lengths use the model.
 v=(.71-.29*cos((t-1.4)*pi*.72))*ramp(t,1.63,3.05)if assembly else .73-.27*cos((t+.11)*pi*.76)
 a1=artnet(k,round(v*180),round(u*100))
 im.paste(a1,(100,270),a1)
 if assembly:
  T(im,960,789,'13 elastic links     /     14 flexible supports',41,Z,550,'mm')
 else:
  T(im,140,782,'Joint angle',32,I,600)
  p=vals*v;xs=tuple(np.linspace(412,1750,13))
  L(im,[(xs[0],781),(xs[-1],781)],RULE,2)
  pts=[(x,781-47*q) for x,q in zip(xs,p)]
  L(im,pts,C if k==1 else A,4)
  for x,y in pts:dot(im,x,y,6,C if k==1 else A)
 T(im,960,861,'Tension change    /    Orange rises, blue falls    /    Each motion scaled for visibility',28,I,450,'mm')
@lru_cache(None)
def network_fields(k):
 g=net(read_basis(),True,'prism')
 p=modes(13)[:,k-1];t=np.linalg.solve(g['S'],g['R']@p*.005)
 dx=(-g['D'].T@t).reshape(-1,3)*g['C']
 return t/max(abs(t)),p/max(abs(p)),dx[:,0]/max(abs(dx[:,0])),g['d']
@lru_cache(64)
def artnet(k,i,progress):
 scale=2;w=1720;h=431
 im=Image.new('RGBA',(w*scale,h*scale))
 t,p,dx,top=network_fields(k);amp=i/180
 mid=None
 knots=np.linspace(72,1645,14)
 for j,(x,d) in enumerate(zip(knots,top)):
  z=ramp(progress,j*5,j*5+30)
  if z<=0:continue
  y=376;yt=376-508*d*z
  pts=[(x+amp*dx[j]*32*.5*a**2*(3-a),y-(y-yt)*a)for a in np.linspace(0,1,24)]
  topcolor=rgb('#6c8188','#efdebf',z)
  L(im,[(x*2,y*2),(x*2,yt*2)],RULE,4)
  L(im,[(x*2,y*2)for x,y in pts],topcolor,24)
  L(im,[((x-23)*2,2*y),((x+23)*2,2*y)],I,16)
  tx,ty=pts[-1]
  dot(im,tx*2,ty*2,16,Z)
  if j and progress>j*5+22:
   col0=rgb('#778e94',A if t[j-1]>0 else C,min(1,sqrt(abs(t[j-1])*amp)*1.25))
   L(im,[(prev[0]*2,prev[1]*2),(tx*2,ty*2)],col0,int(7+18*abs(t[j-1])*amp))
   dot(im,2*prev[0],2*prev[1],15,Z);dot(im,2*tx,2*ty,15,Z)
  if j==6:mid=(tx,ty)
  prev=(tx,ty)
 if mid and progress>=99 and amp>.05:
  x,y=mid
  dot(im,2*x,2*y,26,None,Z,4)
  for j,sgn in [(5,-1),(6,1)]:
   a=t[j]
   mag=abs(a)*amp
   # Incremental pull vectors about a taut reference, not signs of absolute tension.
   v=sgn*(1 if a>0 else -1)
   yy=y-24-20*(j==5)
   drawarrow(im,2*x,2*yy,2*x+v*(46+126*mag),2*yy,C if a<0 else A,9,22)
 return im.resize((w,h),Image.Resampling.LANCZOS)

def gains(im,t,k):
 title(im,'03','Pattern stiffness','High network divided by low')
 u=ramp(t,.08,2.42)
 y0=747;y=lambda g:y0-g*103
 for m in [0,1,2,3,4]:
  T(im,171,y(m),str(m)+'×',32,I,540,'rm')
  L(im,[(192,y(m)),(1137,y(m))],I if m==1 else RULE,3 if m==1 else 1)
 xs=np.linspace(214,1115,13)
 prev=None
 for j,x in enumerate(xs):
  a=ease((u*15-j)/2) if k==1 else 1.
  yy=y(a*G[j])
  if a>0:
   if prev:L(im,[prev,(x,yy)],O,4)
   co=C if G[j]>1 else A
   dot(im,x,yy,9 if j!=k-1 else 15,co)
  prev=x,yy
  T(im,x,779,str(j+1),28,I,550,'mm')
 m=1137 if k==13 else 192
 T(im,194,837,'Smooth',32,C,600)
 T(im,1137,837,'Zigzag',32,A,600,'rm')
 T(im,658,837,'Imposed pattern',29,I,450,'mm')
 def result(f):
  c=C if k==1 else A
  T(f,1499,383,('SMOOTH'if k==1 else'ZIGZAG'),37,c,630,'mm')
  T(f,1499,517,f'{G[k-1]:.2f}×',137,Z,650,'mm')
  T(f,1499,665,'Elastic links held taut',34,I,450,'mm')
  T(f,1499,719,'Small rotations',34,I,450,'mm')
 overlay(im,result,ramp(t,.38,1.25))
def cost(im,t,control):
 sel='trunk' if control else 'native'
 sub=FW[FW.match==sel];ok=sub[sub.feasible]
 title(im,'04','Mechanical work per stride','Equal mass, lighter trunk' if control else 'Added tissue and mass')
 u=ramp(t,.06,2.01)
 f=len(ok);L0=len(sub)
 x0=119;y0=354;spac=54
 co=C if control else A
 # One glyph for each prescribed pair. Infeasible cells remain hollow.
 for j,valid in enumerate(sub.feasible):
  x=x0+j%8*spac;y=y0+j//8*spac
  dot(im,x,y,15,BG,RULE,3)
  if u*65>=j:
   if valid:dot(im,x,y,14,co)
   else: L(im,[(x-8,y+8),(x+8,y-8)],O,2)
 T(im,310,812,f'{f} / {L0} pairs passed',36,co,610,'mm')
 T(im,698,328,'Positive joint work   /   High minus low',42,Z,550)
 def points(g):
  x=lambda delta:1253+delta*223
  for v in range(-2,3):
   r=x(v)
   L(g,[(r,398),(r,703)],I if v==0 else RULE,3 if v==0 else 2)
   T(g,r,742,('+'if v>0 else '')+str(v).replace('-','−'),35,I,550,'mm')
  T(g,1780,743,'kJ',32,I,550,'mm')
  vals=np.sort(ok.delta_total_J.values/1000)
  for j,v in enumerate(vals):
   Y=669-j*221/(len(vals)-1)
   xx=x(v)
   dot(g,xx,Y,7,co)
  T(g,1260,819,('Median  '+f'{np.median(vals):+.2f} kJ').replace('-','−'),42,co,620,'mm')
 overlay(im,points,ramp(t,.63 if control else 3.92,1.6 if control else 4.98))
 if control and t>=5.44:
  def fade(g):
   g.paste(PAPER,(0,0))
   title(g,'04','Interpretation','What does work measure?')
   T(g,117,365,'Mechanical work',54,C,600)
   T(g,117,447,'Sum of positive joint power over one stride',46,Z,450)
   L(g,[(117,547),(1793,547)],RULE,2)
   T(g,117,644,'Food energy',54,A,600)
   T(g,117,728,'Also depends on activation, heat and muscle efficiency',46,Z,450)
  overlay(im,fade,ramp(t,5.44,6.25))
def credits(im,t):
 T(im,104,123,'P R O J E C T    T I T A N',31,A,620)
 T(im,99,247,'The Mountain on Its Back',78,Z,'book')
 L(im,[(103,346),(1805,346)],RULE,2)
 T(im,105,451,'Reconstruction data',39,C,600)
 T(im,105,520,'Matthew Dempsey  ·  Dinosaur Convex Hull Volumes  ·  CC BY 4.0  ·  Adapted',37,Z,500)
 T(im,105,589,'10.6084/m9.figshare.27283401.v2     /     Dempsey et al.  (2025)     /     10.1111/brv.70026',32,I,450)
 T(im,105,744,'Independent modelling study',39,C,600)
 T(im,105,811,'AI-assisted research and reconstruction   /   Synthetic voice   /   Original score',37,Z,500)
 T(im,105,901,'Explore the data and assumptions in the accompanying paper and interactive lab.',32,I,450)
def scene(k,f,n):
 t=f/fps
 if k==1:
  im=render('intro',f-3,224);label(im,t,'The Mountain on Its Back','P R O J E C T    T I T A N')
 elif k==2:
  im=render('orbit',f+12,209);label(im,t,'Acrocanthosaurus atokensis','EARLY CRETACEOUS    /    NORTH AMERICA',True)
 elif k==3:
  im=render('compare',f,144);label(im,t,'What filled the ridge?','SOFT TISSUE    /    ILLUSTRATIVE RECONSTRUCTION')
 elif k==13:
  im=render('walk',f%33,32);label(im,t,'One prescribed stride','04    /    WALKING    ·    2.05 m/s    ·    1.32 s')
 elif k==17:
  im=render('out',f+15,311);label(im,t,'One height. Two effects.','P R O J E C T    T I T A N')
 else:
  im=PAPER.copy()
  if k==4:hulls(im,t)
  elif k==5:route(im,t)
  elif k==6:lever(im,t)
  elif k==7:bars(im,t)
  elif k in [8,9,11]:network_view(im,t,13 if k==11 else 1,k==8)
  elif k in [10,12]:gains(im,t,1 if k==10 else 13)
  elif k in [14,15]:cost(im,t,k==15)
  elif k==16:
   title(im,'05','Open questions','Soft tissue remains uncertain')
   still(im,763,558,'Anatomy',1336,512)
   for j,(s,t0) in enumerate(zip(['Attachment','Stiffness','Sliding'],[3.57,5.27,6.84])):
    overlay(im,lambda g:T(g,1490,422+124*j,s,54,C,520),ramp(t,t0,t0+.6))
   strap(im,'Conceptual anatomy   /   Muscle paths are hypothetical')
  elif k==18:credits(im,t)
  else:raise ValueError(k)
 if k!=18:shade(im,'bottom',286,.88)
 return im
def frame(k,f,previous=None):
 row=SH[k-1];n=row['count'];now=row['start']+f/fps
 im=scene(k,f,n)
 if f<10 and previous is not None and k in (2,3,4,5,8,13,14,16,17,18):
  im=Image.blend(previous,im,ramp(f,0,10))
 if k==1 and f<16:im=Image.blend(Image.new('RGB',im.size,'#060a0d'),im,ramp(f,0,16))
 if k==18 and f>=n-24:im=Image.blend(im,Image.new('RGB',im.size,'#060a0d'),ramp(f,n-24,n-1))
 return im
def preview():
 q=W/'preview';q.mkdir(exist_ok=True)
 for r in SH:
  k=r['id']
  for t in ([.25,.84] if k in [1,3,6,7,14,15]else [.71]):
   f=round(t*r['count'])
   if k==3 and not (ROOT/'work/renders/compare'/f'{f:04d}.png').exists():continue
   im=frame(k,f);showcap(im,r['start']+f/fps)
   im.resize((960,540),Image.Resampling.LANCZOS).save(q/f'{k:02d}-{int(t*100)}.png')
def encode():
 # The main film uses burned English subtitles for social and offline players.
 # A sidecar is included for accessibility and localization.
 ff=os.getenv('FFMPEG','ffmpeg');out=D/'TITAN.mp4'
 options=[ff,'-hide_banner','-y','-f','rawvideo','-pix_fmt','rgb24','-s:v','1920x1080','-r',str(fps),'-i','pipe:0','-i',str(W/'master.wav'),
 '-map','0:v','-map','1:a','-vf','scale=in_range=full:out_range=tv:out_color_matrix=bt709,format=yuv420p',
 '-c:v','libx264','-profile:v','high','-level:v','4.1','-threads','14','-crf','16','-preset','medium','-g','50','-pix_fmt','yuv420p','-colorspace','bt709','-color_primaries','bt709','-color_trc','bt709',
 '-c:a','aac','-b:a','224k','-ar','48000','-metadata','title=The Mountain on Its Back','-metadata','artist=Project TITAN','-metadata:s:a:0','language=eng','-metadata','comment=Exploratory biomechanics. Synthetic narrator. Adapted volume data CC BY 4.0, Dempsey, doi 10.6084/m9.figshare.27283401.v2','-movflags','+faststart',str(W/'TITAN.final.mp4')]
 previous=None;begin=time.time();n=0
 with (HIST/'ffmpeg.log').open('wb')as lg:
  proc=sp.Popen(options,stdin=sp.PIPE,stderr=lg)
  try:
   for r in SH:
    k=r['id'];print(k,r['shot'],r['count'],round(time.time()-begin,1),flush=True)
    for f in range(r['count']):
     im=frame(k,f,previous)
     if f==r['count']-1:previous=im.copy()
     showcap(im,r['start']+f/fps)
     proc.stdin.write(im.tobytes());n+=1
  finally:
   proc.stdin.close()
   if proc.wait():raise RuntimeError('encoder failed')
 assert n==TI['frames']
 (W/'TITAN.final.mp4').replace(out)
 print('encoded',n,out.stat().st_size,round(time.time()-begin,1))
if __name__=='__main__':
 if '--encode'in sys.argv:encode()
 else:preview()