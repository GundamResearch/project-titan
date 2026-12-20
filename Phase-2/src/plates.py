"""Journal plates. Explicit axes in physical units, vector master files and TIFF.
Run after numerical reproduction. Figure 2 uses the original CT input locally.
"""
from pathlib import Path
import os,sys,json
import pandas as pd,numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon,Rectangle,Circle,Arc,FancyArrowPatch
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter,FixedLocator,NullLocator
from PIL import Image
ROOT=Path(__file__).resolve().parents[1]
F=ROOT/'figures'
F.mkdir(exist_ok=True)
REG=ROOT/'results'
EXT=ROOT/'extension'
def r(stem,ex=False):
 return pd.read_csv((EXT if ex else REG)/(stem+'.csv'))
def e(stem):return r(stem,True)
ink='#142e41';gray='#546677';fog='#dae1e5';cold='#17679b';warm='#b44b20';green='#007469'
pale='#e0efef';sand='#f8e9de';steel='#eef2f5';gold='#9d6410';mauve='#76518b';white='#ffffff'
mpl.rcParams.update({'font.sans-serif':['Arial','DejaVu Sans'],'font.family':'sans-serif',
 'font.size':8.1,'text.color':ink,'axes.edgecolor':gray,'axes.labelcolor':ink,
 'xtick.color':gray,'ytick.color':gray,'axes.labelpad':3.5,'axes.labelsize':8.3,
 'xtick.labelsize':7.6,'ytick.labelsize':7.6,'legend.fontsize':7.8,'legend.frameon':False,
 'xtick.major.size':2.5,'ytick.major.size':2.5,'xtick.major.pad':3.5,'ytick.major.pad':3,
 'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'xtick.major.width':.65,
 'ytick.major.width':.65,'pdf.fonttype':42,'ps.fonttype':42,'lines.linewidth':1.35,'lines.markersize':4,
 'mathtext.fontset':'dejavusans','savefig.facecolor':'white','axes.unicode_minus':True})
def fig(h):return plt.figure(figsize=(18/2.54,h/2.54))
def box(f,x,y,w,h):
 return f.add_axes([x/180,1-(y+h)/H(f),w/180,h/H(f)])
def H(f):return f.get_figheight()*25.4
def head(f,x,y,label,name):
 f.text(x/180,1-y/H(f),label,fontsize=10.5,weight='bold',va='baseline')
 f.text((x+7)/180,1-y/H(f),name,fontsize=9,weight='bold',va='baseline')
def line(a,x,y,u,v,c=gray,lw=1,**k):a.plot([x,u],[y,v],color=c,lw=lw,**k)
def tag(a,x,y,s,c=ink,size=8,ha='left',va='center',**k):return a.text(x,y,s,ha=ha,va=va,color=c,size=size,**k)
def dot(a,x,y,c=ink,m='o',s=22,**k):a.scatter(x,y,c=c,marker=m,s=s,lw=.35,edgecolors=white,zorder=4,**k)
def grid(a,axis='y'):a.set_axisbelow(True);a.grid(axis=axis,color=fog,lw=.48)
def axis(a,x,y,xt=None,yt=None):
 a.set_xlim(x);a.set_ylim(y)
 if xt is not None:a.set_xticks(xt)
 if yt is not None:a.set_yticks(yt)
def legend(a,*vals,**k):
 a.legend([Line2D([0],[0],marker=m,color=c,lw=1.1,markersize=4,ls=ls)for s,c,m,ls in vals],[s for s,c,m,ls in vals],handlelength=1.75,handletextpad=.5,columnspacing=1.2,**k)
def write(f,i):
 name=F/('Figure%d_2col'%i)
 for ext in ['pdf','eps','png']:
  f.savefig(str(name)+'.'+ext,dpi=270 if ext=='png'else 600)
 if '--proof'not in sys.argv:
  f.savefig(str(name)+'.tif',dpi=1200,pil_kwargs={'compression':'tiff_lzw'})
 plt.close(f)
 print('saved',name.name,flush=True)
def arrow(a,p,q,c=ink,m=7,lw=1.1,**kw):
 a.add_patch(FancyArrowPatch(p,q,arrowstyle='-|>',mutation_scale=m,lw=lw,color=c,shrinkA=0,shrinkB=0,**kw))
def plate1():
 f=fig(16.7)
 head(f,2,5,'A','Initial model and loading order')
 a=box(f,3,8,174,94);a.set_axis_off();a.set_aspect('equal')
 from two_levels import structure
 posts,j,m=structure();b=posts[0]
 axis(a,(-.04,2.24),(-.05,1.182))
 for i,g in enumerate(b):
  pts=[g.at(t,h)for t,h in [(0,-1),(0,1),(1,1),(1,-1)]]
  col=ink if i>=3 else gray
  a.add_patch(Polygon(pts,fc=pale if i==3 else steel if i>3 else sand,ec=col,lw=.85))
  a.plot(*np.array([g.at(.4,-1),g.at(.4,1)]).T,lw=.9,ls='--',color=gray)
  a.plot(*np.array([g.at(.8,-1),g.at(1,-1)]).T,lw=1.8,color=cold)
  a.plot(*np.array([g.at(.8,1),g.at(1,1)]).T,lw=1.8,color=cold)
  if i==0:pt0=j[0]-np.array([.0937,0])
  elif i==12:pt0=np.array([2.092,.0975])
  else:pt0=(j[i-1]+j[i])*.5
  a.add_patch(Polygon([g.at(0,-1),g.at(0,1),pt0+[.042,.04],pt0+[-.042,.04]],fc='#f4f6f7',ec=fog,lw=.5,zorder=0))
  if i<=2:tag(a,g.x,g.z-.057,'S'+str(3-i),gray,7.3,ha='center')
  if i==3:tag(a,g.x,g.z-.060,'D1',green,7.5,ha='center',weight='bold')
  if i in [4,5,12]:tag(a,g.x,g.z-.060,'D'+str(i-2),ink,7.5,ha='center')
  if i<12:
   p=g.at(.9,1);q=b[i+1].at(.9,-1)
   a.plot(*np.array([p,q]).T,color=warm if i==2 else ink if i==0 else cold,lw=2.7 if i==0 else 1.5)
   if i>=3:tag(a,j[i,0],j[i,1]-.062,str(i-2),green if i==3 else ink,8,ha='center',weight='bold')
 line(a,*j[0],*j[-1],fog,.6,zorder=0)
 for i,(x,y)in enumerate(j):
  if i<2:
   a.add_patch(Rectangle((x-.026,y-.022),.052,.044,fc=ink,ec='none'))
  else:a.add_patch(Circle((x,y),.019,fc=white,ec=warm if i==2 else green if i==3 else ink,lw=1.3))
  if i==2:
   tag(a,x,y-.064,'k',warm,9,ha='center',style='italic')
   t=np.linspace(.02,np.pi*4,180);rad=.003+.004*t
   a.plot(x+rad*np.cos(t),y+rad*np.sin(t),lw=.8,c=warm)
 tag(a,.201,1.054,'Distal tie',ink,8,ha='center')
 arrow(a,(.201,1.007),(.201,.888),ink,6,.75)
 tag(a,.22,.296,'Fixed',gray,7.8,ha='center')
 arrow(a,(.216,.255),(.206,.15),gray,6,.7)
 tag(a,.385,.688,'Entry',warm,8,ha='center',weight='bold')
 arrow(a,(.408,.730),(.54,.892),warm,6,.8)
 tag(a,.85,1.116,'First loaded gap',green,8.3,ha='center',weight='bold')
 arrow(a,(.765,1.069),(.685,.945),green,6,.8)
 tag(a,1.622,1.102,'Cranial',ink,8);arrow(a,(1.80,1.102),(2.14,1.102),ink,8,.9)
 line(a,1.60,.990,1.80,.990,ink,1.7);tag(a,1.834,.990,'0.20 m',ink,7.6)
 tag(a,1.36,-.019,'Loaded gaps',gray,7.7,ha='center')
 head(f,2,111,'B','Applied trunk moments')
 a=box(f,19,118,62,34)
 grid(a);a.bar(range(1,10),m,width=.64,color=[green]+[ink]*8)
 axis(a,(.4,9.6),(0,840),range(1,10),[0,200,400,600,800])
 a.set_xlabel('Loaded gap');a.set_ylabel('Moment (N m)')
 head(f,91,111,'C','Attachment alternatives')
 a=box(f,91,114,87,52);a.axis('off');axis(a,(0,9),(0,5.45))
 for i,(h,pads,name)in enumerate([(1,[.90],'Upper'),(1,[.5,.9],'Two paths'),(.40,[.9],'Shortened')]):
  x=1.44+3.05*i;w=.63
  for s in [-1,1]:
   x0=x+s*.54-(w if s<0 else 0)
   a.add_patch(Rectangle((x0,1.15),w,3.8,fc=white,ec=fog,lw=.8,ls=':'))
   a.add_patch(Rectangle((x0,1.15),w,3.8*h,fc=steel,ec=ink,lw=.8))
   for p in pads:
    line(a,x+s*.54,1.15+3.8*h*(p-.1),x+s*.54,1.15+3.8*h*(p+.1),cold if p>.6 else green,2.7,solid_capstyle='butt')
  for p in pads:line(a,x-.54,1.15+3.8*h*p,x+.54,1.15+3.8*h*p,cold if p>.6 else green,1.55)
  tag(a,x,.50,name,ink,7.9,ha='center')
 write(f,1)

def cellfill(a,b,dx,dy,c):
 # Every horizontal run covers closed cells in the indexed coordinate system.
 for i,row in enumerate(b.T):
  ranges=np.flatnonzero(np.diff(np.r_[0,row,0])).reshape(-1,2)
  for j,k in ranges:
   a.add_patch(Rectangle(((j-.5)*dx,(i-.5)*dy),(k-j)*dx,dy,fc=c,ec=c,lw=.05))
def plate2():
 from cleft import slab,lo,isolate,one
 v,d=one('sacrum','B40s')
 t=isolate(v[slab],700)
 u1,u2=(z.any(1)for z in t)
 f=fig(13.6)
 head(f,2,5,'A','Lateral projection of two CT components')
 head(f,92,5,'B','Transverse separation at index 99')
 a=box(f,4,9,82,50);a.axis('off');a.set_aspect('equal')
 axis(a,(35.4,65.4),(24.9,6.7))
 for p,c in [(u1,cold),(u2,warm),(u1&u2,mauve)]:cellfill(a,p,d[0],d[2],c)
 line(a,35.4,d[2]*34,65.4,d[2]*34,white,1.05,ls='--')
 line(a,35.4,d[2]*34,65.4,d[2]*34,ink,.55,ls='--')
 tag(a,40,10.6,'Q1',white,8.5,ha='center',weight='bold',bbox=dict(fc=cold,ec='none',pad=1))
 tag(a,60,10.6,'Q2',white,8.5,ha='center',weight='bold',bbox=dict(fc=warm,ec='none',pad=1))
 tag(a,41.4,21,'5 mm',white,7.7,ha='center',bbox=dict(fc=cold,ec='none',pad=1))
 line(a,38.9,22.5,43.9,22.5,ink,2.35,solid_capstyle='butt')
 line(a,38.9,22.5,43.9,22.5,white,1.25,solid_capstyle='butt')
 arrow(a,(51.7,8),(50.2,13.3),ink,6,.8)
 a=box(f,94,9,82,50);a.axis('off');a.set_aspect('equal')
 axis(a,(41.4,59.4),(17.95,7.05))
 i,j=(b[:,:,34]for b in t)
 for p,c in [(i,cold),(j,warm)]:cellfill(a,p,d[0],d[1],c)
 for x in [(np.max(np.where(i)[0])+.5)*d[0],(np.min(np.where(j)[0])-.5)*d[0]]:
  line(a,x,7.4,x,17.6,ink,.7,ls=':')
 line(a,43.4,8.4,45.4,8.4,ink,1.6)
 tag(a,46,8.4,'2 mm',ink,7.7)
 tag(a,54.2,16.4,'Open cleft',ink,8)
 arrow(a,(54,16.4),(50.8,13.2),ink,6,.8)
 head(f,2,70,'C','Projected overlap and planar separation')
 a=box(f,18,79,65,40)
 z=r('Z_resolved').query('kernel=="B40s" and threshold==700 and adjacency==26 and 89<=h<=113')
 grid(a)
 for y,c,md in [('signed_projection',warm,'s'),('euclidean',cold,'o')]:
  a.plot(z.h,z[y],c=c,marker=md,ms=2.8,mec=white,mew=.3)
 axis(a,(89,113),(-1.7,7.6),[90,95,100,105,110],[-1,0,2,4,6])
 a.axhline(0,color=ink,lw=.8);a.axvline(99,color=gray,lw=.7,ls='--')
 a.set_xlabel('Section index');a.set_ylabel('Distance (mm)')
 tag(a,97.7,5.7,'In plane',cold,7.8,ha='right')
 tag(a,100.3,3.6,'Projected',warm,7.8)
 head(f,92,70,'D','Sagittal second moment')
 a=box(f,108,79,66,40)
 grid(a);a.axhline(1,c=gray,ls='--',lw=.85)
 ct=r('CT_planes').query("run==0 and valid==True").groupby('code')[['rect_over_I','ellipse_over_I']].median().values
 ms=r('M3_by_spine')[['rect_ratio','ell_ratio']].values
 assert len(ct)==9 and len(ms)==26
 for ix,y in enumerate([ct,ms]):
  for t,c in enumerate([warm,cold]):
   vals=np.sort(y[:,t]);x=ix*2.5+t
   dot(a,x+np.linspace(-.24,.24,len(vals)),vals,c,'o' if t==1 else '^',13)
   line(a,x-.34,np.median(vals),x+.34,np.median(vals),ink,1.5,zorder=5)
 axis(a,(-.6,4.1),(.48,2.83),[0,1,2.5,3.5],[.5,1,1.5,2,2.5])
 a.set_xticklabels(['Rect.','Ellipse']*2)
 tag(a,.50,2.56,'CT   n = 9',ink,7.9,ha='center')
 tag(a,3,2.56,'Mesh   n = 26',ink,7.9,ha='center')
 a.set_ylabel('Estimated / contour I')
 write(f,2)
def getV():
 def filt(x):return x.query("n==76 and phase==0 and (group!='V' or low==.64)").copy()
 q=filt(r('V_increment')).query("L==0 and R==0 and band=='upper'").copy()
 d=filt(r('V_balance'))
 assert len(q)==21 and len(d)==21*9
 return q,d
def plate3():
 f=fig(14.7)
 q,d=getV()
 head(f,2,5,'A','Opposed pulls on one support')
 a=box(f,3,10,84,53);a.axis('off');axis(a,(0,9),(0,5.6))
 for j in [0,1]:
  x=2.05+j*4.6
  pts=np.array([[-.32,5.2],[.32,5.2],[.42,3.1],[1.32,2],[1.,1.25],[.82,.98],[-.82,.98],[-1.,1.25],[-1.32,2],[-.42,3.1]])+[x,0]
  a.add_patch(Polygon(pts,fc=steel,ec=ink,lw=.9))
  for s in [-1,1]:
   u=x+.347*s;line(a,u,4.45,u,5.12,cold,2.5)
   arrow(a,(u,4.79),(x+s*1.72,4.79),cold,7,1.4)
  z=.98 if j else 3.1;w=1.12 if j else .74
  line(a,x-w,z,x+w,z,warm,1.65)
  for u in np.linspace(x-w,x+w,11):line(a,u,z,u-.17,z-.18,warm,.7)
  tag(a,x,.34,'Ventral clamp' if j else 'Local clamp',ink,8,ha='center')
 head(f,92,5,'B','Work relative to two isolated pulls')
 a=box(f,109,12,64,46);grid(a);line(a,0,0,1,1,gray,.9,ls='--')
 for g,c,m in [('O',cold,'o'),('P',green,'s'),('V',warm,'D')]:
  p=q.query('group==@g')
  dot(a,p.Q0,p.Q1,c,m,21 if g!='V'else 32)
 axis(a,(-.03,1.04),(-.03,1.04),[0,.25,.5,.75,1],[0,.25,.5,.75,1])
 a.set_xlabel('Q with local clamp');a.set_ylabel('Q with ventral clamp')
 tag(a,.93,.89,'Equal',gray,7.5,ha='right',rotation=36)
 legend(a,('Transition',cold,'o',''),('Other trunk',green,'s',''),('UFSM 11602a',warm,'D',''),loc='upper left',borderpad=.1,labelspacing=.25)
 head(f,2,80,'C','Absolute response to moving the clamp')
 a=box(f,19,86,63,45);grid(a)
 a.axhline(1,ls='--',lw=.7,c=gray)
 a.set_xscale('log')
 for g,c,m in [('O',cold,'o'),('P',green,'s'),('V',warm,'D')]:
  p=q.query('group==@g')
  dot(a,p.rel_iso,p.rel_abs,c,m,21 if g!='V'else 32)
 axis(a,(2,112),(.96,1.55),[2,5,10,20,50,100],[1,1.25,1.5])
 a.xaxis.set_major_formatter(FuncFormatter(lambda x,p:'%g'%x));a.xaxis.set_minor_locator(NullLocator())
 a.set_xlabel('Separate pulls, ventral / local');a.set_ylabel('Opposed, ventral / local')
 head(f,92,80,'D','Sensitivity to imbalance')
 a=box(f,109,86,64,45);grid(a)
 a.set_xscale('log',base=2)
 n=d.groupby('force_ratio').V2.sum()
 a.plot(n.index,n,c=ink,lw=1.25);dot(a,n.index,n,ink,'o',20)
 axis(a,(.46,2.18),(-.6,22.5),[.5,.8,1,1.25,2],[0,5,10,15,20])
 a.xaxis.set_major_formatter(FuncFormatter(lambda x,p:'%g'%x));a.xaxis.set_minor_locator(NullLocator())
 a.set_xlabel('Ratio of the two forces');a.set_ylabel('Passing both criteria (of 21)')
 tag(a,1.10,20.3,'20',green,8,weight='bold')
 tag(a,1.96,4.3,'1',warm,8,weight='bold',ha='center')
 write(f,3)

def efficiency(a,xlim):
 a.axhline(1,c=gray,lw=.9,ls='--',zorder=0)
 a.set_ylabel('Work ratio G')
 a.set_xlim(xlim)
 grid(a)
def prob(stem):return pd.read_csv(ROOT/'probe'/(stem+'.csv'))
def view(stem):return pd.read_csv(ROOT/'views'/(stem+'.csv'))
def pj(stem):return json.loads((ROOT/'probe'/(stem+'.json')).read_bytes())
def equal(a,x=1.):a.axvline(x,c=gray,ls='--',lw=1,zorder=0)
def plate4():
 from view_elastic import contours
 f=fig(15.9)
 head(f,2,5,'A','Unplaced spine, type series')
 head(f,92,5,'B','SMU 74646, attached spine')
 for j,nm in enumerate(['S78','H19B']):
  a=box(f,18+89*j,11,65.5,49.8);grid(a)
  v,L=contours(nm)
  h=np.round(v[0]*.8+.1,3)
  rows=[('AP',ink,v[3]*2,'-','o')]
  if not j:rows.append(('Transverse',cold,v[4]*2,'--','s'))
  for label,c,y,ls,m in rows:a.plot(h,y,color=c,ls=ls,marker=m,markevery=2,ms=2.8)
  axis(a,(.075,.925),(20,125)if not j else (30,68),[.1,.3,.5,.7,.9],[20,40,60,80,100,120]if not j else [30,40,50,60])
  if not j:
   a.plot([.2,.8],[76,98],ls='none',ms=6,marker='D',mfc=white,mec=warm,mew=1.25)
   tag(a,.132,106,'AP',ink,8,weight='bold')
   tag(a,.492,29,'Transverse',cold,8,ha='center',weight='bold')
  else:
   a.axhline(60,c=warm,ls='--',lw=1.2)
   tag(a,.115,63.3,'Table 2 minimum',warm,7.7)
   a.axhline(39,c=cold,ls=':',lw=1.25)
   tag(a,.475,35.35,'Transverse assumption',cold,7.6,ha='center')
  a.set_xlabel('Fraction from lower end of guide');a.set_ylabel('Projected span (mm)')
 head(f,2,81,'C','Opposite pulls on one post')
 head(f,92,81,'D','Comparison with uniform sections')
 a=box(f,19,89,64,51);b=box(f,108,89,65,51)
 x=view('piece_work')
 x=x[(x.level==1)&(x.base_mm==0)&(x.width==1)&(x.drift)&(x.registration==0)&(x.nu==.30)&(x.threshold==135)&(x['axis']=='design')&(x['section']=='ellipse')].set_index('case')
 t=view('piece_pulls')
 t=t[(t.height=='high')&(t.test=='both')&(t.frame=='focal')&(t.section=='ellipse')]
 for i,(name,c) in enumerate([('S78',ink),('H19B',cold),('H21',green)]):
  v=x.loc[name]
  for j,(fld,col,m)in enumerate([('balanced',ink,'o'),('imbalance_right',warm,'s'),('shift_right',cold,'^')]):
   dot(a,i+(j-1)*.18,v['Q_'+fld],col,m,28)
  y=t[t['case']==name]
  for shift,field,col,m in [(-.14,'Q_vs_volume',cold,'o'),(.14,'W_vs_volume',warm,'D')]:
   values=y[field].to_numpy();p=np.median(values)
   lo,hi=min(values),max(values)
   line(b,i+shift,lo,i+shift,hi,col,1.4)
   for tv in [lo,hi]:line(b,i+shift-.05,tv,i+shift+.05,tv,col,.8)
   dot(b,i+shift,p,col,m,30)
 for v in [a,b]:
  v.set_xticks([0,1,2],['Type','A2-1/1','2A-3']);v.set_xlim(-.56,2.56);grid(v)
 a.set_yscale('log');a.set_ylim(.001,.64);a.set_yticks([.001,.003,.01,.03,.1,.3],['0.001','0.003','0.01','0.03','0.1','0.3'])
 a.yaxis.set_minor_locator(NullLocator());a.set_ylabel('Normalized work Q')
 b.axhline(1.,c=gray,ls='--',lw=.8);b.set_ylabel('Profile / prism')
 tmin=min(t.Q_vs_volume.min(),t.W_vs_volume.min());tmax=max(t.Q_vs_volume.max(),t.W_vs_volume.max())
 b.set_ylim(0.,np.ceil(1.07*tmax*5)/5)
 for v,items in [(a,[('Equal',ink,'o',''),('Unequal',warm,'s',''),('Offset',cold,'^','')]),(b,[('Normalized Q',cold,'o',''),('Absolute W',warm,'D','')])]:
  legend(v,*items,loc='upper center',bbox_to_anchor=(.5,-.145),ncol=len(items))
 write(f,4)

def plate5():
 f=fig(16.9)
 head(f,2,5,'A','D1 in the mount projection')
 head(f,89,5,'B','A one-pixel change in width')
 a=box(f,17,11,57.5,54.3);q=prob('aperture_observations').query('guide==1')
 for z in q.itertuples():
  a.add_patch(Rectangle((z.left-.5,z.y-.5),z.span,1,ec='none',fc=green if z.usable else fog))
  a.add_patch(Rectangle((z.original_left-.5,z.y-.5),z.original_span,1,ec='none',fc=ink if z.usable else '#a6b6c0'))
  if z.usable and z.left>z.original_left:
   a.add_patch(Rectangle((z.original_left-.5,z.y-.5),z.left-z.original_left,1,ec='none',fc=sand))
 a.axvline(992.5,ls='--',color=warm,lw=1.1)
 axis(a,(971.5,1012),(86,33),[975,985,995,1005],[35,45,55,65,75,85])
 a.set_ylabel('Row (pixels)');a.set_xlabel('Column (pixels)')
 tag(a,975,72,'Window',warm,7.8)
 arrow(a,(984.2,72),(992,72),warm,6,.8)
 tag(a,983,49,'Merged',gray,7.7,ha='center')
 a=box(f,104,11,69.3,54.3)
 x=prob('trace_summary');x=x[x.budget=='own'].set_index('case')
 k=np.arange(1,11)
 y=[np.array([x.loc['width%d_'%i+u,['lower','upper']].astype(float).mean()for i in k])for u in ['minus','plus']]
 grid(a);a.axhline(1,ls='--',color=gray,lw=1)
 a.axhline(x.loc['trace','lower'],ls=':',lw=1.3,c=ink)
 for i in range(10):line(a,i+1-.1,y[0][i],i+1+.1,y[1][i],fog,1.5)
 dot(a,k-.1,y[0],cold,'o',26);dot(a,k+.1,y[1],warm,'s',26)
 axis(a,(.4,10.6),(.866,1.085),k,[.9,.95,1,1.05]);a.set_xlabel('Changed dorsal post');a.set_ylabel('Largest paired G')
 legend(a,('−1 pixel',cold,'o',''),('+1 pixel',warm,'s',''),loc='upper right',ncol=2)
 head(f,2,87,'C','Change to the projected profile')
 head(f,89,87,'D','Scale and serial assignment')
 r=prob('remap_summary').query('level==1 and budget=="own" and shared==1 and layout=="fixed"').set_index('case')
 t=prob('optical_summary').query('budget=="own"').set_index('case')
 for j in [0,1]:
  b=box(f,27+91*j,94,54.5,57.9)
  if not j:
   items=['Initial','Line only','Width only','Refit D1','Refit all']
   vals=[x.loc['trace','lower']]+[r.loc[k,'low_max'] for k in ['line','span','focal','all']]
   ends=[None]*len(vals)
   lim=(.905,1.226);ticks=[.95,1.,1.05,1.10,1.15,1.20]
  else:
   items=['D1 fixed','D2 fixed','Sum fixed','By pitch','At D1','At D2']
   vals=[t.loc[k,'L']for k in ['keep1_target','keep2_target','sum_target','pitch','posterior1','posterior2']]
   ends=[[t.loc[k+'_'+ss,'L'] for ss in ['low1','high1']]for k in ['keep1','keep2','sum']]+[None]*3
   lim=(.545,1.32);ticks=[.6,.8,1.,1.2]
  grid(b,'x');equal(b)
  b.set_yticks(np.arange(len(vals)),items);axis(b,lim,(len(vals)-.45,-.55),ticks)
  b.set_xlabel('Largest paired G')
  for i,v in enumerate(vals):
   col=green if v>1 else warm
   if ends[i]:line(b,*[ends[i][0],i,ends[i][1],i],gray,1.3)
   dot(b,v,i,col,'o'if v>1 else 's',28)
   xx=v+.013 if j==0 else (max(ends[i])if ends[i]else v)+.034
   tag(b,xx,i,'%.3f'%v,col,7.4,bbox=dict(fc=white,ec='none',pad=.6))
  if j:b.axhline(3.5,color=fog,lw=1)
 write(f,5)
def plate6():
 f=fig(17.)
 head(f,2,5,'A','Separate optimization, D1 refit')
 head(f,91,5,'B','Identical relative attachments')
 a=box(f,17,12,64.8,52)
 t=prob('remap_permissions').query('case=="focal" and budget=="own"')
 for status,c,m,n in [(0,warm,'s',-1),(1,cold,'o',1)]:
  x=t[t.shared==status].copy()
  x['number']=x['mask'].map(lambda z:int(z).bit_count())
  for key,g in x.groupby('number'):
   y=(g.min_ratio+g.max_ratio)*.5
   z=g['mask'].to_numpy()
   w=(np.argsort(np.argsort(z))+.5)/len(z)
   a.scatter(key+.17*n+.26*(w-.5),y,s=8,marker=m,c=c,edgecolors=white,lw=.1,zorder=3)
 a.axhline(1,c=gray,ls='--',lw=.9);grid(a)
 axis(a,(-.62,9.62),(.19,1.81),range(10),[.25,.5,.75,1.,1.25,1.50])
 a.set_ylabel('Ratio of minimum works');a.set_xlabel('Number of adjustable gaps')
 legend(a,('Shared',cold,'o',''),('Separated',warm,'s',''),ncol=2,loc='upper left')
 b=box(f,116,12,57.5,52)
 x=prob('remap_summary').query('budget=="own" and level==1 and case in ["focal","all"]')
 labels=[]
 for k,(cond,name)in enumerate([('any','Free'),('fixed','First high')]):
  for j,(sh,c,m)in enumerate([(1,cold,'o'),(0,warm,'s')]):
   for i,case in enumerate(['focal','all']):
    y=4*k+2*j+i
    v=x[(x['case']==case)&(x.layout==cond)&(x.shared==sh)].iloc[0]
    line(b,v.low_min,y,v.high_max,y,c,1.5)
    dot(b,[v.low_min,v.high_max],[y,y],c,m,18)
    labels.append(('D1'if i==0 else 'All')+'  '+name)
 grid(b,'x');equal(b)
 axis(b,(.18,2.02),(7.63,-.68),[.25,.5,.75,1,1.25,1.5,1.75,2])
 b.set_yticks(np.arange(8),labels);b.set_xlabel('Attainable work ratio G')
 b.axhline(3.5,color=fog,lw=1.2)
 head(f,2,86,'C','Selective interaction at internal posts')
 head(f,91,86,'D','Reversals possible under changed loads')
 a=box(f,17,94,64.8,54)
 t=prob('cross_face_binary')
 k=np.arange(9)
 for i,(g,l,c)in enumerate([('focal','Refit D1',ink),('all','Refit all',green)]):
  q=t[(t['case']==g)&(t.admitted==1)].groupby('number').size().reindex(k,fill_value=0)
  a.bar(k+(i-.5)*.36,q,width=.34,color=c)
  for n,y in q.items():
   if y:tag(a,n+(i-.5)*.36,y+1,str(y),c,7,ha='center')
 grid(a);axis(a,(-.65,8.65),(0,24),k,[0,5,10,15,20])
 a.set_xlabel('Posts with interaction retained');a.set_ylabel('Subsets permitting G > 1')
 legend(a,('Refit D1',ink,'s',''),('Refit all',green,'s',''),loc='upper left')
 b=box(f,122,96,51,54.5)
 z=prob('load_binary')
 labels=['Reference','Reversed','Reverse, gap 9','Uniform','Light','Light, equal','Heavy','Heavy, equal']
 for y,(ld,k)in enumerate([('common',1),('reverse',1),('reverse',9),('constant',1),('native0',1),('equal0',1),('native1',1),('equal1',1)]):
  for j,(case,c)in enumerate([('focal',ink),('all',green)]):
   v=z[(z['case']==case)&(z.load==ld)&(z.gap==k)].positive.item()
   rgb=np.array(mpl.colors.to_rgb(c));h=(v/256)**.52
   bg=rgb*h+np.array([.95,.96,.97])*(1-h)
   b.add_patch(Rectangle((j-.486,y-.475),.972,.95,fc=bg,ec='none'))
   tag(b,j,y,str(v),white if h>.63 else ink,8,ha='center',weight='bold')
 axis(b,(-.5,1.5),(7.5,-.5))
 for k in b.spines:b.spines[k].set_visible(False)
 b.set_yticks(range(8),labels);b.set_xticks([0,1],['Refit D1','Refit all']);b.tick_params(length=0)
 b.set_xlabel('Successful subsets out of 256')
 write(f,6)
def plate7():
 f=fig(16.45)
 head(f,2,5,'A','One section replaced')
 head(f,91,5,'B','Missing breadth, A at D1')
 a=box(f,17,14,64.7,48.5);b=box(f,108,14,65.6,48.5)
 t=view('breadth_direct')
 v=t.query('load=="common" and width==39 and level==1')
 labels=['Normal','Oblique','Table']
 for pos,c,m,name in [(1,warm,'s','A at D1'),(2,green,'o','A at D2')]:
  for j,ap in enumerate(['normal','angled','table']):
   y=v[(v.position==pos)&(v.AP==ap)].set_index('case').Gmax
   line(a,j-.12,y.focal,j+.12,y['all'],c,.9)
   dot(a,[j-.12,j+.12],y.loc[['focal','all']],c,m,28)
 axis(a,(-.45,2.45),(.33,1.49),None,[.4,.6,.8,1,1.2,1.4])
 a.set_xticks([0,1,2],labels);a.set_xlabel('Source of AP span');a.set_ylabel('Largest paired G on the grid')
 a.axhline(1,c=gray,ls='--',lw=.9);grid(a)
 legend(a,('A at D1',warm,'s',''),('A at D2',green,'o',''),ncol=2,loc='upper center')
 z=t.query('load=="common" and AP=="table" and position==1 and level==1 and case=="focal" and width<=150')
 width=np.linspace(18,153,450)
 h=view('breadth_limits').query('load=="common" and AP=="table" and position==1 and case=="focal"').iloc[0]
 lo=h.permit_Amax+h.permit_Bmax/width;hi=h.exclude_Amax+h.exclude_Bmax/width
 b.fill_between(width,lo,hi,color='#bbd9dc',zorder=1)
 b.plot(width,lo,c=green,lw=.8);b.plot(width,hi,c=green,lw=.8)
 b.axhline(0,c=gray,ls='--',lw=.9)
 dot(b,z.width,z.delta,ink,'o',20)
 grid(b)
 axis(b,(15,155),(-5.6,1.),[20,40,60,80,100,120,140],range(-5,2))
 b.set_xlabel('Breadth before scaling (mm)');b.set_ylabel('Largest work difference (J)')
 tag(b,79,-2.55,'Plane bounds',green,7.8);arrow(b,(85,-2.19),(64,-.72),green,6,.8)
 dot(b,78,-3.63,ink,'o',19);tag(b,84,-3.63,'3D grid',ink,7.8)
 head(f,2,83,'C','Exchange at fixed volume')
 head(f,91,83,'D','Switching off interaction at D2')
 a=box(f,17,92,64.7,50.7);b=box(f,108,92,65.6,50.7)
 t=view('exchange_match').query('AP=="table" and budget=="fixed" and width==39')
 q=['narrow','pitch2','pitch1','wide']
 for j,case in enumerate(['focal','all']):
  v=t[t['case']==case].set_index('partner')
  for k,partner in enumerate(q):
   d=v.loc[partner];yes=d[d.paired==1].iloc[0];no=d[d.paired==0].iloc[0]
   x=k+(j-.5)*.31
   for axes,y,z in [(a,yes.Gmax_grid_base,yes.Gmax_grid_volume),(b,no.Gmax_grid_volume,yes.Gmax_grid_volume)]:
    line(axes,x,y,x,z,gray,.9)
    dot(axes,x,y,warm if axes==a else cold,'s'if axes==a else 'D',26)
    dot(axes,x,z,green,'o',26)
 for w in [a,b]:
  grid(w)
  w.axhline(1,c=gray,ls='--',lw=.9)
  axis(w,(-.5,3.5),(.47,1.23),None,[.5,.7,.9,1.,1.1,1.2])
  w.set_xticks(range(4),['81.9','93.7','104.0','119.1'])
  w.set_ylabel('Largest paired G on the grid');w.set_xlabel('Partner AP span after scaling (mm)')
 legend(a,('A at D1',warm,'s',''),('A at D2',green,'o',''),bbox_to_anchor=(.5,-.23),loc='upper center',ncol=2)
 legend(b,('D2 separated',cold,'D',''),('D2 shared',green,'o',''),bbox_to_anchor=(.5,-.23),loc='upper center',ncol=2)
 write(f,7)

def delta(a,k=0,d=0):
 def diff(b,c,m):
  m=m*d
  return (b*m*m+2*c*m-k*c*c)/(1+k*b)
 return a.start+diff(a.Sa,a.Sb,a.Sm)-diff(a.Ha,a.Hb,a.Hm)
def plate8():
 f=fig(16.95)
 head(f,2,5,'A','Changing the body reconstruction')
 head(f,91,5,'B','Effects of an unloaded entry')
 a=box(f,29,12,53.7,51);b=box(f,108,12,65.6,51)
 s=prob('mass_summary')
 items=['Common','Light','Light, equal','Heavy','Heavy, equal','Heavy, free']
 for i,(kind,mode,col)in enumerate([('common','fixed','paired_lo'),('light','fixed','paired_lo'),('light','fixed','equal_lo'),('heavy','fixed','paired_lo'),('heavy','fixed','equal_lo'),('heavy','free','paired_lo')]):
  n=s[(s.load==kind)&(s.layout==mode)].set_index('case')[col]
  line(a,n.focal,i-.08,n['all'],i+.08,gray,.8)
  dot(a,n.focal,i-.08,ink,'o',22);dot(a,n['all'],i+.08,green,'s',22)
 grid(a,'x');equal(a)
 axis(a,(.78,1.63),(5.55,-.55),[.8,1.,1.2,1.4,1.6])
 a.set_yticks(range(6),items);a.set_xlabel('Largest paired G')
 z=prob('pelvic_envelope').query('load=="heavy"')
 for j,(name,c)in enumerate([('focal',ink),('all',green)]):
  k=np.linspace(0,400,401)
  y=z[z['case']==name].set_index('posterior')
  b.fill_between(k,delta(y.loc['adverse'],k*1000),delta(y.loc['favorable'],k*1000),color=['#dde4eb','#c8e7df'][j])
 for j,(name,c,style,m)in enumerate([('focal',ink,'-','o'),('all',green,'--','s')]):
  y=z[(z['case']==name)&(z.posterior=='tie')].iloc[0]
  b.plot(k,delta(y,k*1000),color=c,ls=style)
  dot(b,y.k0L/1000,0,c,m,25)
 axis(b,(0,400),(-.34,.42),[0,100,200,300,400],[-.3,-.15,0,.15,.30])
 b.set_xlabel('Entry stiffness (kN m/rad)');b.set_ylabel('Largest work difference (J)');b.axhline(0,c=gray,lw=.8,ls=':');grid(b)
 legend(b,('Refit D1',ink,'o','-'),('Refit all',green,'s','--'),loc='lower right')
 head(f,2,85,'C','Applying a moment at the entry')
 head(f,91,85,'D','A at D1 with uncertain breadth')
 a=box(f,17,94,65.6,52.2);b=box(f,116,94,57.6,52.2)
 x=np.linspace(0,1.47,351)
 for name,c,style,m in [('focal',ink,'-','o'),('all',green,'--','s')]:
  v=z[(z['case']==name)&(z.posterior=='tie')].iloc[0]
  a.plot(x,delta(v,d=x),color=c,ls=style)
  dot(a,[v.d0L,v.d1L],[0,0],c,m,24)
 a.axhline(0,c=gray,ls=':',lw=1)
 grid(a)
 legend(a,('Refit D1',ink,'o','-'),('Refit all',green,'s','--'),loc='lower center',ncol=2)
 a.set_xlabel('Fraction of own entry moment');a.set_ylabel('Largest work difference (J)')
 a.set_xlim(0,1.48);a.set_ylim(min(delta(v,d=x))-.38,a.get_ylim()[1]*1.05)
 t=view('entry_width').query('load=="common" and posterior=="bounds" and true3d==False')
 v=view('entry_width').query('load=="common" and posterior=="ordinary" and true3d and width_min==39')
 labels=[]
 for y,(ap,lab)in enumerate([('normal','Normal'),('angled','Oblique'),('table','Table')]):
  for j,(case,c,m)in enumerate([('focal',ink,'o'),('all',green,'s')]):
   r=t[(t.AP==ap)&(t['case']==case)].iloc[0]
   k=v[(v.AP==ap)&(v['case']==case)].iloc[0]
   i=2*y+j
   line(b,r.max_first/1000,i,r.min_last/1000,i,c,1.4)
   for p in [r.max_first/1000,r.min_last/1000]:line(b,p,i-.13,p,i+.13,c,.7)
   dot(b,(k.max_first+k.min_last)/2000,i,c,m,27)
   labels.append(lab+'  '+['D1','All'][j])
 b.set_yticks(np.arange(6),labels);axis(b,(130,470),(5.56,-.5),[150,225,300,375,450]);grid(b,'x')
 b.set_xlabel('Entry stiffness (kN m/rad)')
 write(f,8)
def pathdata(stem):return pd.read_csv(ROOT/'pathways'/(stem+'.csv'))
def plate9():
 from fractions import Fraction
 f=fig(16.75)
 head(f,2,5,'A','Where the added moment comes from')
 head(f,91,5,'B','Changing one region at a time')
 a=box(f,17,12,64.5,49);b=box(f,116,12,57.5,49)
 d=pathdata('increments')
 for src,c,m,ls in [('neck',ink,'o','-'),('torso',warm,'s','--')]:
  a.plot(d.cut,d[src+'_add_Nm'],color=c,marker=m,ls=ls,ms=3.75)
 grid(a);axis(a,(-.3,9.3),(0,63),range(10),[0,15,30,45,60])
 a.set_xticks(range(10),['E']+list(map(str,range(1,10))))
 a.set_xlabel('Entry and dorsal gaps');a.set_ylabel('Added moment (N m)')
 legend(a,('Neck',ink,'o','-'),('Torso',warm,'s','--'),loc='upper right')
 u=pathdata('isolated');s=prob('mass_summary').query('layout=="fixed"')
 for i,j in enumerate(['common','neck','torso','heavy']):
  w=u[u.kind==j].set_index('case').g0 if i in [1,2]else s[s.load==j].set_index('case').paired_lo
  line(b,w.focal,i-.105,w['all'],i+.105,gray,.75)
  dot(b,w.focal,i-.105,ink,'o',28);dot(b,w['all'],i+.105,green,'s',28)
 equal(b);grid(b,'x')
 axis(b,(.845,1.18),(4.32,-.5),[.85,.9,.95,1.,1.05,1.1,1.15]);b.set_yticks(range(4),['Reference','Neck','Torso','Both'])
 b.set_xlabel('Largest paired G, free unforced entry')
 legend(b,('Refit D1',ink,'o','None'),('Refit all',green,'s','None'),loc='lower center',ncol=2,fontsize=7.45,frameon=True,framealpha=1,edgecolor='none')
 head(f,2,83,'C','Layouts with the entry loaded')
 head(f,91,83,'D','How many spines must share load?')
 a=box(f,17,92,64.5,51.4);b=box(f,108.5,92,65,51.4)
 y=pathdata('critical_ranges').query('test=="simple" and level==1').set_index('case')
 for name,c,m,ls in [('focal',ink,'o','-'),('all',green,'s','--')]:
  p=[float(Fraction(t))for t in y.loc[name,'centers'].split(',')]
  a.plot(range(1,10),p,color=c,ls=ls,marker=m,ms=4.2)
 a.plot(range(1,10),np.arange(9,0,-1)/10,color=warm,marker='^',ms=4.,ls=':')
 grid(a);axis(a,(.7,9.3),(.03,.97),range(1,10),[.1,.3,.5,.7,.9])
 a.set_xlabel('Dorsal gap');a.set_ylabel('Attachment center')
 legend(a,('D1–D3',ink,'o','-'),('D1–D4',green,'s','--'),('Step limit',warm,'^',':'),loc='upper right',fontsize=7.6)
 t=pathdata('slope_bounds').query('case=="all" and level==1').set_index('mask')
 # Compress [0,infinity] strictly monotonically to show both limiting conditions.
 def pos(k):return k/(k+120000)
 def roots(name):return [pos(t.loc[m,name+'_lo_r'+str(j)])for m,j in [(31,0),(15,0),(15,1)]]
 shapes=[('ordinary',green,'-'),('tie',ink,'--')]
 for lo,hi in zip(roots('worst'),roots('best')):b.axvspan(min(lo,hi),max(lo,hi),color=fog,lw=0)
 for name,c,ls in shapes:
  x=roots(name)
  b.step([0,*x,1],[6,5,4,5,5],where='post',ls=ls,color=c,lw=1.5)
  for z,w in zip(x,[6,5,5]):
   b.plot(z,w,'o',ms=3.2,color=c)
   b.plot(z,w-1,'o',ms=3.2,mfc=white,mec=c,mew=.9)
 axis(b,(-.018,1.018),(3.75,6.42),None,[4,5,6])
 b.set_xticks([0,*[pos(z*1000)for z in [25,75,200,450,1400]],1],['0','25','75','200','450','1400','∞'])
 b.set_xlabel('Entry stiffness (kN m/rad)');b.set_ylabel('Minimum count')
 legend(b,('Elastic end',green,None,'-'),('Tied end',ink,None,'--'),loc='upper center',bbox_to_anchor=(.48,.99))
 tag(b,.35,4.14,'Refit all, step limit 0.10',gray,7.5,ha='center')
 write(f,9)
if __name__=='__main__':
 ids=[int(x) for x in sys.argv[1:]if x.isdigit()]or list(range(1,10))
 for i in ids:globals()['plate'+str(i)]()
