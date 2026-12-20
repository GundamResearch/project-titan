"""Data-to-figure pipeline. Main figures in native 180-mm two-column vector PDF
with live embedded type. The PNG proofs and optional TIFFs are rendered directly.
"""
from pathlib import Path
from paths import *
from typefaces import sans
import os,sys,math
import numpy as np,pandas as pd
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import font_manager as fm
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle,Polygon,Circle,FancyArrowPatch,PathPatch
from matplotlib.ticker import MaxNLocator,ScalarFormatter,FuncFormatter,FixedLocator
from matplotlib.text import Text
from functools import lru_cache
for weight in [450,650,720]:
 fm.fontManager.addfont(sans(weight))
 # Each family holds one already-instantiated (not variable) face.
 from dataclasses import replace
 fm.fontManager.ttflist[-1]=replace(fm.fontManager.ttflist[-1],weight=400)
ink='#142f3a';sub='#405b68';grid='#d6e0e2';gray='#657e8c';blue='#375687';teal='#00786e';rust='#b74b1a';gold='#c07811';purple='#734b81';mid='#80939b';sage='#d9eee7';sand='#f9e5d3';light='#f0f5f6';navy='#193b4c';copper='#ab4b25'
col={'short':blue,'sail':gray,'fat':purple,'muscle':rust,'ligament':teal,'mixed':gold}
cn={'short':'Low','sail':'Thin','fat':'Fat','muscle':'Muscle','ligament':'Ligament','mixed':'Mixed'}
FONT='Source Sans 450';MED='Source Sans 650';HEAVY='Source Sans 720'
mpl.rcParams.update({'font.family':[FONT,'DejaVu Sans'],'axes.unicode_minus':True,'font.size':8.8,'text.color':ink,'axes.labelsize':9.1,'axes.labelcolor':ink,
 'axes.labelpad':3.,'axes.linewidth':.55,'axes.edgecolor':sub,'xtick.color':sub,'ytick.color':sub,'xtick.labelsize':8.35,'ytick.labelsize':8.35,
 'xtick.major.width':.5,'ytick.major.width':.5,'xtick.major.size':2.8,'ytick.major.size':2.8,'axes.axisbelow':True,'lines.linewidth':1.,'lines.markersize':3.7,
 'grid.color':grid,'grid.linewidth':.42,'legend.fontsize':8.35,'legend.frameon':False,'legend.handlelength':1.8,'legend.handletextpad':.45,'legend.columnspacing':1.2,
 'legend.labelspacing':.43,'xtick.major.pad':2.2,'ytick.major.pad':2.2,'pdf.fonttype':42,'ps.fonttype':42,'mathtext.fontset':'dejavusans','savefig.facecolor':'white'})
@lru_cache(None)
def table(k,folder=RES):return pd.read_csv(folder/(k+'.csv'))
def new(ht):
 f=plt.figure(figsize=(180/25.4,ht/25.4),dpi=142);f.ht=ht;return f
def axes(f,x,y,w,h,axis=True,g='y'):
 ax=f.add_axes([x/180,(f.ht-y-h)/f.ht,w/180,h/f.ht])
 if not axis:ax.set_axis_off()
 else:
  ax.spines[['top','right']].set_visible(False)
  if g:ax.grid(axis=g)
 return ax
def ft(f,x,y,s,size=9,c=ink,b=0,ha='left',**k):
 return f.text(x/180,1-y/f.ht,s,va='center',ha=ha,fontsize=size,fontfamily=[(FONT,MED,HEAVY)[b],'DejaVu Sans'],color=c,**k)
def tag(f,x,y,k,s):
 ft(f,x,y,k,11.6,ink,2)
 ft(f,x+6,y,s,10.,ink,1)
def rule(f,x1,x2,y,c=grid):
 f.add_artist(Line2D([x1/180,x2/180],[1-y/f.ht]*2,transform=f.transFigure,color=c,lw=.5))
def label(ax,x,y,s,c=ink,sz=8.6,ha='left',va='center',b=0,**kw):
 return ax.text(x,y,s,color=c,fontsize=sz,fontfamily=[(FONT,MED,HEAVY)[b],'DejaVu Sans'],ha=ha,va=va,**kw)
def arrow(ax,p,q,c=ink,w=.9,sz=7,style='-|>',**kw):
 ax.add_patch(FancyArrowPatch(p,q,mutation_scale=sz,arrowstyle=style,shrinkA=0,shrinkB=0,linewidth=w,color=c,**kw))
def legends(f,x,y,data,n=None):
 items=[]
 for el in data:
  name,c,*v=el;mode=v[0]if v else '-';s=v[1]if len(v)>1 else ''
  items.append(Line2D([0,1],[0,0],label=name,color=c,ls=mode,lw=1.12,marker=s,markersize=4))
 return f.legend(handles=items,ncol=len(items)if n is None else n,loc='center',bbox_to_anchor=(x/180,1-y/f.ht),borderaxespad=0)
def ref(ax,val=1,vertical=False):
 (ax.axvline if vertical else ax.axhline)(val,c=sub,ls=(0,(3.8,2.5)),lw=.8,zorder=1)
def present(f,num):
 key='Figure'+str(num)+'_2col';d=OUT/'work/figure_check';d.mkdir(parents=True,exist_ok=True)
 f.canvas.draw();rend=f.canvas.get_renderer()
 rr=[]
 for it in f.findobj(Text):
  if not it.get_text() or not it.get_visible():continue
  bbox=it.get_window_extent(rend)
  if not np.isfinite(bbox.bounds).all():continue
  if it.get_fontsize()<7.99:rr.append('small '+it.get_text())
  if bbox.xmin<-.1 or bbox.ymin<-.1 or bbox.xmax>f.bbox.xmax+.1 or bbox.ymax>f.bbox.ymax+.1:rr.append('edge '+it.get_text())
 print(key,'bounds',rr[:7],flush=True)
 f.savefig(d/(key+'.png'),dpi=156)
 if '--proof'not in sys.argv:
  f.savefig(FIG/(key+'.pdf'),metadata={'Title':'Project TITAN, Figure '+str(num),'Author':'Project TITAN','CreationDate':None,'ModDate':None})
  f.savefig(FIG/(key+'.png'),dpi=600,pil_kwargs=dict(compress_level=8))
  if '--tiff'in sys.argv:
   (FIG/'Tiff').mkdir(exist_ok=True)
   f.savefig(FIG/'Tiff'/(key+'.tif'),dpi=800,pil_kwargs={'compression':'tiff_lzw'})
 plt.close(f)
def hull(ax,case,raw=False,edge=True):
 from geometry import build,load_meshes,groupof
 import shapely
 shade={'Head':'#d69d6e','Neck':'#ccb99e','Torso':'#bdd0cc','Sail':rust,'Tail':'#92afba','Thigh':'#7a9da9','Shank':'#628997','MT':'#547a88','PD':'#547a88'}
 parts=[(k,groupof(case,k),m.triangles)for k,m,*_ in load_meshes(case)]if raw else [(p.name,p.group,p.T)for p in build(case)[0]if not p.name.endswith('_L')]
 shapes=[]
 for k,g,v in parts:
  w=v[:,:,[0,2]]
  # Orthographic union of the non-degenerate projection of each triangle.
  p=shapely.polygons(w)
  p=shapely.union_all(p[shapely.area(p)>1.e-12],grid_size=1e-6)
  for poly in shapely.get_parts(p):
   if poly.area<1.e-7 or poly.geom_type!='Polygon':continue
   shapes.append((g,poly))
 order={'Tail':0,'Torso':1,'Neck':2,'Head':3,'Sail':4,'Thigh':5,'Shank':6,'MT':7,'PD':8}
 for g,poly in sorted(shapes,key=lambda pair:order.get(pair[0],9)):
  p=poly.simplify(.001)
  ax.fill(*p.exterior.xy,fc=shade.get(g,'#607986'),ec=ink if edge else 'none',lw=.42)
def fig1():
 from mechanics import read_basis,path
 f=new(149);b=read_basis()
 props=table('endpoint_inertia',DATA).query("normalization=='published' and inflate").set_index('endpoint')
 for j,(key,tag1,name)in enumerate([('sail','A','Thin reconstruction'),('hump','B','Thick reconstruction')]):
  x=3+90*j;tag(f,x,5.5,tag1,name)
  ax=axes(f,x,11,84,35,False)
  ax.set(xlim=(-6.92,5.13),ylim=(-3.23,1.78),aspect='equal')
  hull(ax,key)
  # Hip origin and centroid of the separate all-segment mass model.
  q=props.loc[key]
  ax.scatter([0],[0],s=36,facecolors='white',edgecolors=ink,lw=.86,zorder=6)
  ax.scatter([q.x],[q.z],s=19,facecolors=ink,edgecolors='white',lw=.45,zorder=7)
  ax.plot([-6.4,-4.4],[-2.53,-2.53],color=ink,lw=1.3)
  label(ax,-5.4,-2.12,'2 m',sub,8.25,'center')
  label(ax,4.95,-2.25,f'{q.kg/1000:.3f} t',ink,10.2,'right',b=1)
 ft(f,90,51,'Expanded mass hulls in lateral projection    /    White circle, hip origin    /    Filled circle, center of mass',8.5,sub,0,'center')
 rule(f,3,177,56)
 tag(f,3,62,'C','Dorsal profiles and assumed paths')
 tag(f,115,62,'D','One joint and two supports')
 g=table('envelope_acro',DATA)
 ax=axes(f,17,78,89,53)
 x=b['nodes'][:,0];z=b['nodes'][:,2];a=g.x.to_numpy()
 ax.fill_between(a,g.low,g.high,color=sand)
 for y in [g.low_raw,g.high_raw]:ax.plot(a,y,c=mid,lw=.66,ls=':')
 for y in [g.low,g.high]:ax.plot(a,y,c='#967652',lw=.74)
 for xx,zz,hh in zip(x,z,b['h1']):
  ax.plot([xx,xx],[zz,zz+hh],c='#9eb4bb',lw=.62)
 ax.plot(x,z,c=ink,marker='o',ms=2.7)
 for h,colour in [(0,blue),(.9,teal)]:
  rt=path(b,.85,h)
  ax.plot(rt['tips'][:,0],rt['tips'][:,2],'-o',c=colour,ms=2.9,lw=1.05)
 ref(ax,x[13],True);label(ax,.54,1.087,'Trunk',sub,8.6,b=1);label(ax,2.50,1.087,'Neck',sub,8.6,b=1)
 ax.set(xlim=(.32,3.60),ylim=(-.1,1.18),xticks=np.arange(.5,3.51,.5),yticks=np.arange(0,1.05,.25),xlabel='Cranial distance from hip (m)',ylabel='Height above hip (m)')
 legends(f,61,70.3,[('Joint axis',ink,'-','o'),('Low',blue,'-','o'),('High',teal,'-','o'),('Envelope','#967652')])
 ax=axes(f,114,72,63,68,False);ax.set(xlim=(0,63),ylim=(0,68),aspect='equal')
 for i,(x0,x1,y)in enumerate([(12,20,56),(43,51,53)]):
  ax.add_patch(Rectangle((x0,15),8,y-15,fc='#deebed',ec=navy,lw=.68))
  ax.plot([x0-2,x1+2],[15,15],c=ink,lw=1.5)
  ax.plot([(x0+x1)/2]*2,[8,15],c=mid,lw=1,ls='--')
 ax.plot([16,47],[8,8],c=ink,lw=1.1)
 ax.plot(31.5,8,'o',c='white',mec=ink,mew=.9,ms=5)
 ax.plot([16,47],[52,49],c=teal,lw=1.3);ax.plot([16,47],[26,24],c=blue,lw=1.1,ls='--')
 for a0,a1 in [(16,52),(47,49)]:ax.plot(a0,a1,'o',c=teal,ms=4)
 arrow(ax,(21,51.5),(30,50.63),teal,1.1)
 arrow(ax,(42,49.48),(33,50.36),teal,1.1)
 arrow(ax,(31.5,9.65),(35.55,50.10),ink,.76,6,'<->')
 label(ax,31.5,62,'Tensile link',teal,8.8,'center',b=1)
 label(ax,31.5,34.2,'Arm',ink,8.4,'center',bbox=dict(facecolor='white',edgecolor='none',pad=1.0))
 label(ax,31.5,2.8,'Rotation center',ink,8.7,'center')
 label(ax,1.2,15,'Root',sub,8.4)
 label(ax,2.,31.,'Low path',blue,8.15,'left',bbox=dict(facecolor='white',edgecolor='none',pad=.65))
 ax.plot([10,15.7],[29,26.3],c=blue,lw=.6)
 present(f,1)

def fig2():
 from network import net,modes,read_basis
 f=new(159);b=read_basis();g=net(b,True,'prism')
 for j,(k,lab,c)in enumerate([(1,'Smooth rotation',teal),(13,'Alternating rotation',rust)]):
  x=3+j*90
  tag(f,x,5.3,'AB'[j],lab+'  (k = '+str(k)+')')
  ax=axes(f,x+1.,11,82,43,False)
  ax.set(xlim=(-.62,13.67),ylim=(-.44,6.23))
  ang=modes(13)[:,k-1]
  link=np.linalg.solve(g['S'],g['R']@ang)
  q=link/max(abs(link))
  xx=g['tips'][:,0];t=(g['tips'][:,2]-.18)*5.28+1.53
  r=(g['roots'][:,2]-.18)*5.28+1.53
  for i in range(14):
   ax.plot([i,i],[r[i],t[i]],lw=2.4,c='#95abb2',solid_capstyle='round')
   ax.plot([i-.22,i+.22],[r[i],r[i]],c=ink,lw=1.)
   if i<13:
    co=teal if q[i]>0 else rust
    ax.plot([i,i+1],[t[i],t[i+1]],c=co,lw=.56+2*abs(q[i]),solid_capstyle='round')
   ax.scatter(i,t[i],s=10,ec=ink,fc='white',lw=.55,zorder=3)
  ix=6
  for index,sgn,dy in [(ix-1,-1,.78),(ix,1,.38)]:
   arrow(ax,(ix,t[ix]+dy),(ix+2*q[index]*sgn,t[ix]+dy),teal if q[index]>0 else rust,1.25,6.4)
  xs=np.arange(13)+.5;F=ang/np.max(abs(ang))
  ax.plot([0,13],[.44,.44],lw=.5,c=mid)
  for i,a in enumerate(F):
   ax.plot([xs[i]]*2,[.44,.44+.77*a],c=c,lw=1.05)
  ax.plot(xs,.44+.77*F,'o',c=c,ms=2.8)
 ft(f,90,59.3,'Lines and arrows, scaled tension increments     /     Lower stems, signed joint rotations',8.55,sub,0,'center')
 rule(f,3,177,65.)
 tag(f,3,71.2,'C','Stiffness by bend pattern')
 tag(f,94,71.2,'D','Dependence on shared compliance')
 df=table('modal_network').query("region=='trunk' and equal_volume==False")
 ax=axes(f,15,89,69,53)
 ax.set(xlim=(.55,13.48),ylim=(0,5.92),xticks=np.arange(1,14,2),yticks=np.arange(6),xlabel='Imposed sine index, k',ylabel='High / low stiffness')
 ref(ax)
 for model,t,co,ls,m in [('rigid','shared',gray,'--',''),('prism','independent',blue,'-.',''),('prism','shared',teal,'-','o')]:
  r=df.query('model==@model and topology==@t')
  ax.plot(r['mode'],r.gain,ls,c=co,marker=m,lw=1.1,ms=3.9)
 r=table('rod_patterns').query('shortening==.03 and cells==24')
 ax.plot(r.pattern,r.ratio,'o',mec=rust,mfc='white',mew=.8,ms=2.6)
 label(ax,2.35,3.7,'3.74',teal,b=1)
 label(ax,12.8,1.45,'0.32',teal,b=1,ha='right')
 ax.plot([12,12.9],[1.24,.46],c=teal,lw=.6)
 legends(f,49.4,80.7,[('Elastic solid',teal,'-','o'),('Preloaded rods',rust,'','o'),('Rigid',gray,'--'),('Independent',blue,'-.')],2)
 ax=axes(f,106,89,69,53)
 d=table('sharing').query("pattern==1")
 ax.set(xlim=(0,1.007),ylim=(0,4.),xticks=[0.,.25,.5,.75,1],yticks=np.arange(5),xlabel='Shared fraction of compliance',ylabel='Smooth stiffness ratio')
 ref(ax)
 for budget,kind,co,ls in [('same_section','AP_fixed',teal,'-'),('low','AP_fixed',blue,'--'),('low','similar',rust,'-.')]:
  r=d.query('budget==@budget and change==@kind')
  ax.plot(r.shared_fraction,r.gain,ls,c=co,lw=1.1)
  v=table('sharing_threshold').query('budget==@budget and change==@kind and pattern==1').first_root.iloc[0]
  ax.scatter(v,1,s=15,fc=co,ec='white',lw=.54,zorder=4)
 label(ax,.05,3.35,'Crossing at',sub,8.3)
 for j,(s,c) in enumerate([('74.2%',teal),('94.6%',blue),('99.7%',rust)]):
  label(ax,.057+j*.219,2.83,s,c,8.5,b=1)
 legends(f,140,80.7,[('Fixed section',teal,'-'),('Width only',blue,'--'),('Similar shape',rust,'-.')],2)
 present(f,2)

def fig3():
 from faces import path_data
 from network import read_basis
 b=read_basis();f=new(170)
 tag(f,3,5,'A','Opposing attachment faces')
 tag(f,94,5,'B','Stiffness by bend pattern')
 for j,(pair,txt0) in enumerate([((0,0),'Aligned'),((0,4),'Cranial lower')]):
  g=path_data(b,True,pair)
  k=[3,4,5]
  ax=axes(f,3+44*j,14,40.2,56,False)
  ax.set(xlim=(-.075,.375),ylim=(-.045,.65))
  x=g['lo'][3,0]+.5*.084173;z=g['lo'][3,2]-.9*g['d'][3]
  for ix in k:
   d=g['d'][ix];base=g['lo'][ix,2]-.9*d-z
   x1=g['lo'][ix,0]-x;x2=g['hi'][ix,0]-x
   ax.add_patch(Rectangle((x1,base),x2-x1,d,fc='#e6eff0',ec=sub,lw=.62))
   ax.plot([x1-.014,x2+.014],[base,base],lw=1.35,c=ink)
   for a,side,cc in [(x1,'lo',teal),(x2,'hi',rust if j else teal)]:
    y=g[side][ix,2]-z
    ax.plot([a]*2,[y-.10*d,y+.10*d],c=cc,lw=3.1,solid_capstyle='butt')
   if ix!=k[-1]:
    ax.plot([x2,g['lo'][ix+1,0]-x],[g['hi'][ix,2]-z,g['lo'][ix+1,2]-z],c=ink,lw=1.05)
   if ix==3 and j:
    arrow(ax,(x1+(x2-x1)*.50,base+.9*d),(x1+(x2-x1)*.50,base+.70*d),rust,1.1,6)
  ft(f,23+44*j,74,txt0,8.7,teal if j==0 else rust,1,'center')
 ax=axes(f,106,21,69,43)
 df=table('face_patterns').query("level==1 and scheme=='area' and caudal_patch==0")
 ax.set(xticks=np.arange(1,14,2),yticks=[0,1,2,3],ylim=(0,3.3),xlim=(.55,13.5),xlabel='Imposed sine index, k',ylabel='High / low stiffness')
 ref(ax)
 for i,co in [(0,teal),(4,rust)]:
  dr=df.query('cranial_patch==@i')
  ax.plot(dr.pattern,dr.gain,'-' if i==0 else '--',c=co,marker='o'if i==0 else 's',ms=3.55,markeredgewidth=.65)
  tt=table('face_independent').query('level==2 and offset==@off',local_dict={'off':.2 if i else 0.})
  ax.plot(tt.pattern,tt.gain_tet10,'o',ms=1.7,markeredgewidth=0.,color='white')
 label(ax,2.1,2.77,'2.96',teal,b=1)
 label(ax,5,1.44,'0.77',rust,b=1);ax.plot([1.1,4.6],[.84,1.43],c=rust,lw=.56)
 legends(f,139.8,13,[('Aligned',teal,'-','o'),('Cranial lower',rust,'--','s')])
 rule(f,3,177,80)
 tag(f,3,86,'C','Shift by fraction of free height')
 tag(f,94,86,'D','Shift by equal distance')
 legends(f,90,94.9,[('Smooth, equal area',teal,'-'),('Smooth, equal volume',blue,'--'),('Alternating, equal area',rust,'-.')])
 for q,kind in enumerate(['fraction','mm']):
  ax=axes(f,15+91*q,101,69,48)
  ax.set(ylim=(0,5.5),yticks=range(6),xlim=((-40,40)if q==0 else (-65,65)),
    xticks=([-40,-20,0,20,40]if q==0 else [-60,-30,0,30,60]),ylabel='High / low stiffness')
  ref(ax);ref(ax,0,True)
  df=table('alignment').query('scale==@kind')
  for curve,scheme,co,ls in [('last','area',rust,'-.'),('first','volume',blue,'--'),('first','area',teal,'-')]:
   z=df.query('scheme==@scheme')
   ax.plot(z.signed_drop*(100 if q==0 else 1),z[curve],ls,c=co,lw=1.19)
  left=15+91*q
  ft(f,left,162,'Caudal lower',8.5,sub,0)
  ft(f,left+69,162,'Cranial lower',8.5,sub,0,'right')
  ft(f,left+34.5,162,'%'if q==0 else'mm',8.5,ink,1,'center')
  if not q:
   for which,sgn in [('caudal',-1),('cranial',1)]:
    x=table('alignment_crossings').query("scale=='fraction' and scheme=='area' and lower_face==@which").first_root.iloc[0]*100
    ax.scatter([x*sgn],[1],s=19,color=teal,ec='white',lw=.6,zorder=6)
    pos=x*sgn+sgn*10.5
    label(ax,pos,2.53,f'{x:.1f}%',teal,8.35,'center',b=1)
    ax.plot([x*sgn,pos],[1.16,2.24],c=teal,lw=.67)
 present(f,3)
def fig4():
 f=new(215)
 tag(f,3,5,'A','Projected supports fitted to the mount')
 tag(f,109,5,'B','Nine imposed patterns')
 ax=axes(f,3,10,102,51,False)
 d=table('mount_sections',DATA);mt=table('mount_route',DATA).iloc[:11]
 cal=read_json(DATA/'mount_calibration.json')
 e=table('mount_pixels',DATA)
 for k in ['left','right']:
  ax.scatter((e[k]-cal['x_origin'])/cal['scale_px_per_m'],(cal['y_origin_crop']-e.y)/cal['scale_px_per_m'],color=gray,s=.7,alpha=.64,zorder=3,edgecolors='none')
 u=mt.iloc[0]
 bars=[(u.x,u.z_arch_proxy,.90*(u.z_tip-u.z_arch_proxy),.076*1277/1153,0.)]+[(p.root_x_m,p.root_z_m,p.free_m,p.width_m,p.dx_dz)for p in d.itertuples()]
 p=None
 for k,(x,z,h,w,s)in enumerate(bars):
  def at(sign,t):return x+s*t*h+sign*w/2,z+t*h
  ax.add_patch(Polygon([at(-1,0),at(1,0),at(1,1),at(-1,1)],edgecolor=ink if k else purple,facecolor='#edf3f6'if k else'#f0e6f3',lw=.6,ls='-'if k else'--'))
  for sign in [-1,1]:
   ax.plot(*zip(at(sign,.8),at(sign,1)),lw=1.7,c=teal,zorder=5)
  ax.plot(*zip(at(-1,.4),at(1,.4)),lw=.78,c=blue,ls='--',zorder=5)
  if p is not None:ax.plot(*zip(p,at(-1,.9)),c=rust if k>1 else purple,lw=1.12,ls='-'if k>1 else'--',zorder=6)
  p=at(1,.9)
  x1,z1=at(0,1.)
  label(ax,x1,z1+.056,str(k),ink if k else purple,8.15,'center',b=1)
 ax.plot(mt.x,mt.z,'o-',c=ink,ms=2.7,lw=.66)
 ax.plot([1.90,2.15],[.245,.245],c=ink,lw=1.16)
 label(ax,2.025,.317,'0.25 m',ink,8.2,'center')
 label(ax,.415,.253,'Added gap',purple,8.1,'left',b=1)
 arrow(ax,(.505,.32),(.544,.848),purple,.64,5)
 ax.set(xlim=(.29,2.26),ylim=(.05,1.103));ax.set_aspect('equal')
 ft(f,54,64,'Grey dots, pixel edges     /     Blue dashes, short ends',8.05,sub,0,'center')
 ax=axes(f,122,16,53,38)
 d=table('outline_patterns').query('case=="outline" and level==1 and rule=="area" and crossed==False')
 ref(ax)
 for i,c,mark,ln in [(1,teal,'o','-'),(16,rust,'s','--')]:
  a=d.query('strips==@i')
  ax.plot(a.pattern,a.gain,marker=mark,ls=ln,c=c,mfc='white'if i==16 else c,ms=3.6 if i==1 else 2.9)
 ax.set(xlim=(.6,9.4),ylim=(0,1.43),xticks=[1,3,5,7,9],yticks=[0,.4,.8,1.2],ylabel='High / low stiffness',xlabel='Imposed sine index')
 legends(f,147,11,[('1 patch',teal,'-','o'),('16 strips',rust,'--','s')])
 label(ax,2.28,1.245,'1.23',teal,8.4,b=1)
 label(ax,8.97,.49,'0.26',teal,8.4,'right',b=1)
 rule(f,3,177,69)
 tag(f,3,75,'C','Elastic compliance under a common load')
 tag(f,95,75,'D','Stiffening the caudal end')
 ax=axes(f,16,88,68,40,True,'x')
 a=table('edge_shares').query('load=="gravity"').set_index('route').loc[['low','high']]
 x=np.zeros(2);xx=a.compliance.to_numpy()*1e6
 for j,(key,c) in enumerate([('soft_fraction',teal),('caudal_fraction',rust),('inner_fraction',blue),('cranial_fraction',purple)]):
  y=xx*a[key].to_numpy()
  ax.barh([0,1],y,left=x,height=.49,color=c,edgecolor='white',linewidth=.4)
  if j<2:
   for i in range(2):
    if y[i]>.1:label(ax,x[i]+y[i]/2,i,f'{(y[i]/xx[i]):.0%}','white',8.8,'center',b=1)
  x+=y
 ax.set(yticks=[0,1],yticklabels=['Low','High'],ylim=(1.59,-.59),xlim=(0,.93),xlabel='Compliance (µrad per N m)',xticks=[0,.2,.4,.6,.8])
 ax.tick_params(axis='y',length=0)
 legends(f,47,82,[('Links',teal),('Caudal',rust),('Inner',blue),('Cranial',purple)])
 ax=axes(f,111,88,64,40)
 d=table('edge_curves').query('stiffened=="caudal" and multiplier<=10')
 ref(ax)
 for s,col1,ls in [('gravity',teal,'-'),('pull',rust,'--')]:
  a=d[d.load==s]
  ax.plot(a.multiplier,a.gain,c=col1,ls=ls,lw=1.3)
 q=table('edge_breakpoints').query('stiffened=="caudal" and load=="gravity"').iloc[0].multiplier_crossing
 ax.plot(q,1,'o',ms=4.4,c=teal);label(ax,q+.62,.872,f'{q:.2f}×',teal,8.6,b=1)
 ax.set_xscale('log');ax.set(xlim=(.96,10.1),ylim=(.72,1.89),ylabel='Effective stiffness ratio',yticks=[.8,1,1.2,1.4,1.6,1.8],xlabel='Caudal stiffness multiplier')
 ax.set_xticks([1,1.5,2,3,5,10],['1','1.5','2','3','5','10']);ax.minorticks_off()
 legends(f,143,82,[('Gravity',teal),('Muzzle load',rust,'--')])
 rule(f,3,177,142)
 tag(f,3,148,'E','Mass loading with a pelvic connection')
 tag(f,95,148,'F','Local rotation with a pelvic connection')
 ax=axes(f,18,161,65,38)
 d=table('incremental_curves').query('span=="extended" and multiplier==1 and k==0 and dx==0')
 root=table('incremental_roots').query('span=="extended" and multiplier==1 and k==0 and dx==0')
 ref(ax)
 for s,c,ls in [('area',teal,'-'),('volume',rust,'--')]:
  a=d[d.rule==s];ax.plot(a.kg/1000,a.work_ratio,c=c,ls=ls,lw=1.2)
  p=root[root.rule==s].iloc[0].kg_at_first/1000
  ax.plot(p,1,'o',ms=4.2,c=c)
  label(ax,p+.01,.962 if s=='area' else 1.052,f'{p:.2f} t',c,8.5,b=1)
 ax.set(xlim=(7.15,8.42),ylim=(.924,1.217),xticks=[7.2,7.5,7.8,8.1,8.4],xlabel='High body mass (t)',yticks=[.95,1.,1.05,1.1,1.15,1.2],ylabel='High / low elastic energy')
 legends(f,50,155.5,[('Equal area',teal),('Equal volume',rust,'--')])
 ax=axes(f,111,161,64,38)
 d=table('incremental_profiles').query("span=='extended' and rule=='area' and k==0 and mass=='ligament'")
 ax.axhline(0,c=mid,lw=.56)
 for k,c,m in [('low_deg',blue,'o'),('high_deg',teal,'s')]:
  ax.plot(d.gap,d[k],marker=m,c=c,lw=.98)
 ax.set(xlim=(-.38,9.38),ylim=(-.012,.063),xticks=range(10),yticks=[0,.02,.04,.06],xlabel='Gap from pelvic end',ylabel='Rotation increment (°)')
 legends(f,142,155.5,[('Low',blue,'-','o'),('High',teal,'-','s')])
 label(ax,2,.046,'Peak ratio  2.12',teal,8.8,b=1)
 present(f,4)

def fig5():
 f=new(161)
 tag(f,3,5,'A','Peak extensor force')
 tag(f,94,5,'B','Base moment after flexure')
 df=table('statics').query("matching=='native'")
 ax=axes(f,22,18,62,46,True,'x')
 ax.set(xlim=(0,315),ylim=(5.55,-.55),xticks=[0,75,150,225,300],yticks=np.arange(6),yticklabels=list(cn.values()),xlabel='Peak force (kN)')
 ax.tick_params(axis='y',length=0)
 for i,p in enumerate(cn):
  w=df[df.profile==p].set_index('load')
  q=w.loc[['stand','pull']].peak_extensor_N.values/1.e3
  ax.plot(q,[i]*2,c=gray,lw=.86)
  ax.plot(q[0],i,'o',c=blue,ms=4.7)
  ax.plot(q[1],i,'s',mec=rust,mew=1.05,mfc='white',ms=4.3)
 legends(f,52,12,[('Standing',blue,'','o'),('Muzzle load',rust,'','s')])
 ax=axes(f,106.5,18,68.5,46)
 d=table('active_guides').query('guide>0 and guide<21 and cells==24')
 for k,c in [('short',blue),('muscle',rust)]:
  for ld,ls in [('stand','-'),('pull','--')]:
   a=d.query('profile==@k and load==@ld')
   ax.plot(a.guide,abs(a.M_Nm)/1000,c=c,lw=1.03,ls=ls)
 ax.set(xlim=(.7,20.2),ylim=(0,6.25),xticks=[1,5,10,15,20],yticks=[0,2,4,6],xlabel='Interior support index',ylabel='Moment magnitude (kN m)')
 label(ax,7.5,5.33,'Solid, standing',sub,8.4)
 label(ax,7.5,4.39,'Dashed, muzzle load',sub,8.4)
 legends(f,141,12,[('Low',blue),('Muscle',rust)])
 rule(f,3,177,79.4)
 tag(f,3,86,'C','Excursion and muscle demand')
 tag(f,94,86,'D','Local torque capacity')
 ax=axes(f,16,99,68,45.7)
 d=table('exact_excursion').query("match=='native' and load=='stand'")
 for p,c,ls in [('short',blue,'-'),('muscle',rust,'--')]:
  a=d[d.profile==p]
  ax.plot(a.angle_deg,a.exact_kg,c=c,ls=ls,lw=1.1)
 v=table('angle_thresholds').query("load=='stand' and match=='native' and capture==.60 and lf==.55 and strain==.25").break_even_deg.iloc[0]
 ref(ax,v,True)
 ax.set(xlim=(0,12),ylim=(0,1150),yticks=[0,250,500,750,1000],xticks=range(0,13,2),xlabel='Excursion of one joint (°)',ylabel='Equivalent muscle mass (kg)')
 label(ax,v-.45,999,f'{v:.2f}°',sub,8.6,b=1,ha='right')
 legends(f,50,93.7,[('Low',blue),('Muscle',rust,'--')])
 ax=axes(f,106.5,99,68.5,45.7)
 S=table('space_budget').query("load=='stand' and angle==3 and fibre_ratio==.55 and cut<13")
 ax.axhspan(1,2.4,fc='#fcf1e6');ref(ax)
 for p,c,m in [('short',blue,'o'),('muscle',rust,'s')]:
  a=S[S.profile==p]
  ax.plot(a.cut+1,a.uniform_fraction,lw=1.,color=c,marker=m,ms=3.5)
 ax.set(xlim=(.62,13.38),ylim=(0,2.4),xticks=np.arange(1,14,2),yticks=[0,.5,1.,1.5,2.],ylabel='Required / ceiling torque',xlabel='Trunk bin from pelvis')
 label(ax,12.6,1.96,'Above ceiling',rust,8.35,ha='right',b=1)
 legends(f,140,93.7,[('Low',blue,'-','o'),('Muscle',rust,'-','s')])
 present(f,5)
def fig6():
 f=new(164);tag(f,3,5,'A','Head response to a short impulse')
 tag(f,94,5,'B','End stiffness in axial twist')
 ax=axes(f,16.5,20,68,44.8);z=table('head_trace').query("match=='native'")
 ax.axvspan(0,.1,fc=sand);ax.axhline(0,color=mid,lw=.55)
 for p,c,ls in [('short',blue,'-'),('ligament',teal,'--'),('muscle',rust,'-.')]:
  s=z[z.profile==p];ax.plot(s.t_s,s.z_mm,c=c,ls=ls,lw=1.1)
 ax.set(xlim=(0.,2.),ylim=(-35,33),xticks=np.arange(0,2.01,.5),yticks=[-30,-15,0,15,30],xlabel='Time (s)',ylabel='Vertical displacement (mm)')
 legends(f,49.5,12.6,[('Low',blue),('Ligament',teal,'--'),('Muscle',rust,'-.')])
 ax=axes(f,112,20,63,44.8)
 z=table('torsion').query('assumed_prestretch==0 and halfwidth_m==.018')
 for i,path in enumerate(['midline','parallel','crossed']):
  a=z[z.topology==path].set_index('height').loc[['low','high']].end_torsion_Nm_rad.values/1000
  ax.plot([i-.17,i+.17],a,c=mid,lw=.9)
  for j,c in enumerate([blue,teal]):
   xx=i+(j-.5)*.34
   ax.plot(xx,a[j],'o'if not j else's',c=c,ms=4.2)
   label(ax,xx,a[j]+(.48 if j else -.55),f'{a[j]:.2f}',c,8.05,'center',b=1)
 ax.set(xlim=(-.5,2.5),ylim=(14.6,18),xticks=[0,1,2],xticklabels=['Midline','Parallel','Crossed'],yticks=[15,16,17,18],xlabel='Tensile layout',ylabel='Stiffness (kN m/rad)')
 legends(f,142,12.6,[('Low',blue,'','o'),('High',teal,'','s')])
 rule(f,3,177,81.)
 tag(f,3,87,'C','Paired work across mass rules')
 tag(f,100,87,'D','Where the work changes')
 w=table('work_resolved').query('n==4800 and split=="nearest"')
 ax=axes(f,27,100,64,45,True,'x')
 ref(ax,0,True)
 for j,k in enumerate(['native','fixed','trunk','ballast','tail']):
  t=w[(w.match==k)&w.feasible];v=np.sort(t.delta_total_J.values/1000)
  if len(v):
   # Deterministic jitter within each row. Dots are matched movement pairs.
   jitter=(np.arange(len(t))*0.61803398875%1-.50)*.55
   ax.scatter(v,j+jitter,c=np.where(v>0,rust,teal),s=6.5,ec='white',lw=.32,zorder=3)
   ax.plot(np.median(v),j,marker='D',mec='white',mfc=ink,mew=.65,ms=5.7,zorder=5)
  else:label(ax,-2.39,j,'No shared pair',sub,8.3)
  label(ax,2.48,j,f'{len(v)}/64',sub,8.25,'right')
 ax.set(xlim=(-2.53,2.55),ylim=(4.55,-.65),xticks=[-2,-1,0,1,2],yticks=range(5),yticklabels=['Native','Scaled','Trunk','Hip ballast','Tail'],xlabel='High minus low (kJ/stride)')
 ax.tick_params(axis='y',length=0)
 legends(f,50,94.7,[('Less',teal,'','o'),('More',rust,'','o'),('Median',ink,'','D')])
 ax=axes(f,114,100,60.5,45)
 t=w[(w.match=='native')&w.feasible].sort_values('delta_total_J')
 for v,c,m in [('leg',rust,'o'),('axial',blue,'s'),('total',ink,'')]:
  y=t['delta_'+v+'_J']/1000
  if m:ax.scatter(np.arange(1,len(y)+1),y,c=c,s=8.2,marker=m,lw=0)
  else:ax.plot(np.arange(1,len(y)+1),y,c=c,lw=1.03)
 ax.axhline(0,c=mid,lw=.6)
 ax.set(xlim=(-.3,48),xticks=[1,12,24,36,47],xlabel='Native pair, ranked by total',ylabel='Difference (kJ/stride)')
 legends(f,144,94.7,[('Legs',rust,'','o'),('Axis',blue,'','s'),('Total',ink)])
 present(f,6)
def fig7():
 f=new(169);tag(f,3,5,'A','Force and equivalent muscle mass')
 tag(f,95,5,'B','Total sensitivity indices')
 u=table('uncertainty_examples').query('row<4096')
 ax=axes(f,16.5,16,66.7,57)
 x,y=u.force_ratio,u.muscle_ratio
 m=(x<1)&(y>1)
 ax.add_patch(Rectangle((.15,1.),.85,.2,color=sand,lw=0))
 ax.scatter(x[~m],y[~m],s=2.2,color=teal,alpha=.44,lw=0)
 ax.scatter(x[m],y[m],s=2.6,color=rust,alpha=.51,lw=0)
 ref(ax);ref(ax,1,True)
 ax.set(xlim=(.17,1.17),ylim=(.2,1.22),xticks=[.2,.4,.6,.8,1.],yticks=np.arange(.2,1.21,.2),
   xlabel='Peak force ratio',ylabel='Equivalent muscle mass ratio')
 label(ax,.2,1.15,'Less force, more muscle',rust,8.4,b=1)
 label(ax,.94,.32,'High / low',sub,8.2,ha='right')
 s=table('sobol')
 keys=['capture','gradient','fill','basal','axis_shift_m','head_scale','ridge_factor','down_N','forward_N','up_accel','excursion_deg','fiber_length_ratio','strain','base_AP_m','width_m','root_offset']
 names=['Height used','Path gradient','Fill fraction','Basal height use','Axis shift','Head mass','Dorsal load scale','Downward pull','Cranial pull','Upward acceleration','Excursion','Fiber length','Fiber strain','Base depth','Base width','Root offset']
 metrics=['force_ratio','muscle_ratio','joint_B_ratio','root_stress_MPa']
 ax=axes(f,130,16,46,68)
 v=s.pivot(index='factor',columns='metric',values='ST').loc[keys,metrics].values
 cmap=LinearSegmentedColormap.from_list('teals',['#f1f5f6','#6cb9ad','#005c55','#103c44'])
 ax.grid(False)
 ax.pcolormesh(np.arange(5)-.5,np.arange(17)-.5,v,vmin=0,vmax=.90,cmap=cmap,shading='flat')
 ax.set_ylim(15.5,-.5)
 ax.set_yticks(range(16),names,fontsize=8.1)
 ax.set_xticks(range(4),['Force','Mass','Bend','Stress'],fontsize=8.2)
 ax.tick_params(length=0,labeltop=True,labelbottom=False,pad=2.2)
 ax.spines[:].set_visible(False)
 for i,a in enumerate(v):
  for j,z in enumerate(a):
   label(ax,j,i,f'{z:.2f}'if z>=.005 else '·',('white'if z>.44 else ink),8.1,'center',b=1 if z>.13 else 0)
 for j in [1.5,6.5,9.5,12.5]:ax.axhline(j,lw=.55,c='#9db8bf')
 rule(f,3,177,90.6)
 tag(f,3,97,'C','Reversal across the parameter grid')
 tag(f,95,97,'D','Transfer to other body shapes')
 ax=axes(f,16.5,110,66.7,42)
 d=table('network_ranges').groupby('EA_kN').crossover.agg(['sum','size']).reset_index()
 x=np.arange(5)
 ax.bar(x,d['size'],width=.7,color=light,edgecolor=grid,lw=.4)
 ax.bar(x,d['sum'],width=.70,color=teal)
 for j,p in enumerate(d['sum']):label(ax,j,p-8,f'{int(p)}',c='white',sz=8.8,ha='center',b=1)
 ax.set(xticks=x,xticklabels=[str(int(v))for v in d.EA_kN],ylim=(0,86),yticks=[0,20,40,60,81],ylabel='Designs with reversal (of 81)',xlabel='Link rigidity (kN)')
 ax=axes(f,123,110,52,42,True,'x')
 d=table('host_transfer').query("artificial_extension=='length_scaled'")
 ref(ax,1,True)
 for k,(_,r) in enumerate(d.iterrows()):
  for jj,(field,c,m)in enumerate([('mode1',teal,'o'),('mode13',rust,'s')]):
   val=r[field];y=k-.13+jj*.26
   ax.plot([0,val],[y]*2,c=c,lw=1.)
   ax.plot(val,y,m,c=c,ms=4.3);label(ax,val+.18 if jj==0 else 1.14,y,f'{val:.2f}',c,8.15,b=1)
 ax.set(xlim=(0,4.8),ylim=(2.49,-.5),xticks=[0,1,2,3,4],yticks=range(3),yticklabels=['Acrocanthosaurus','Allosaurus','Tyrannosaurus'],xlabel='High / low stiffness')
 for a in ax.get_yticklabels():a.set_fontfamily('DejaVu Sans');a.set_style('italic');a.set_fontsize(8.05)
 ax.tick_params(axis='y',length=0)
 legends(f,139.,104.5,[('Smooth',teal,'-','o'),('Alternating',rust,'-','s')])
 present(f,7)
def fig8():
 f=new(167)
 tag(f,3,5,'A','Refitted volume rule')
 tag(f,95,5,'B','Shared-mount comparison')
 t=table('B1_individual')
 ax=axes(f,17,18,66,46.5,True,'x');ax.set_xscale('log',base=2);ref(ax,1,True)
 for j,key in enumerate(['Torso','Neck','Head','Tail']):
  r=t[t.segment==key].sort_values('signed_pct')
  for k,(_,v)in enumerate(r.iterrows()):
   mark=v.transfer=='avian'
   ax.scatter(v.pred_m3/v.actual_m3,j+(.5244*k%1-.5)*.60,s=14.7,lw=.45,ec='white',fc=teal if mark else rust,marker='o'if mark else's',zorder=4)
 ax.set(yticks=range(4),yticklabels=['Torso','Neck','Head','Tail'],ylim=(3.6,-.7),xlim=(.42,8),xticks=[.5,1,2,4,8],xticklabels=['0.5','1','2','4','8'],xlabel='Predicted / reference volume')
 ax.tick_params(axis='y',length=0)
 label(ax,4,.33,'Ostrich',sub,8.25,'center')
 arrow(ax,(5.,.48),(6.60,1.16),sub,.6,4.8)
 legends(f,51,12,[('Bird',teal,'','o'),('Crocodylian',rust,'','s')])
 ax=axes(f,109,18,65,46.5)
 d=table('B3_comparison')
 for j,(x,y,txt,c,marker)in enumerate([(d.bates_whole_kg.iloc[0],1000*d.bates_whole_hip_x.iloc[0],'2009 reference',ink,'D'),(d.pred_kg.iloc[0],1000*d.pred_x.iloc[0],'Thin',blue,'o'),(d.pred_kg.iloc[1],1000*d.pred_x.iloc[1],'Thick',rust,'s')]):
  ax.plot(x/1000,y,marker,c=c,ms=5)
  label(ax,x/1000+(-.11 if j==2 else .11),y+1,txt,c,8.45,ha='right'if j==2 else'left',b=1)
 ax.set(xlim=(5.85,8.65),ylim=(60,370),xticks=[6,6.5,7,7.5,8,8.5],yticks=[100,200,300],xlabel='Mass (t)',ylabel='Center ahead of hip (mm)')
 rule(f,3,177,80)
 tag(f,3,86,'C','Epaxial removal in crocodiles')
 tag(f,95,86,'D','Ligament removal in ostriches')
 ax=axes(f,20,102,63,45,True,'x')
 ref(ax,0,True)
 d=table('B2_declines')
 for j,dire in enumerate(['ventral','dorsal','lateral']):
  for k,c in enumerate([teal,rust]):
   a=d[(d.direction==dire)&(d.specimen==k+1)].iloc[0]
   yy=j+(-.13 if k==0 else .13)
   ax.plot(np.array([a.decline_lo,a.decline_hi])*100,[yy,yy],c=c,lw=1.3)
   ax.plot(a.decline*100,yy,'o'if k==0 else's',ms=4.6,c=c)
 ax.set(xlim=(-16,16),ylim=(2.5,-.48),yticks=range(3),yticklabels=['Ventral','Dorsal','Lateral'],xticks=[-15,-10,-5,0,5,10,15],xlabel='Decline in slope (%)')
 ax.tick_params(axis='y',length=0)
 legends(f,49.5,94.3,[('Specimen 1',teal,'','o'),('Specimen 2',rust,'','s')])
 ax=axes(f,109,102,65,45)
 d=table('B4_joints').query("removal=='ligament'")
 ax.axhline(0,c=mid,lw=.5)
 ref(ax,.5)
 for name,c,off,marker in [('dV_deg',teal,-.12,'o'),('dD_deg',rust,.12,'s')]:
  ax.vlines(d.joint+off,0,d[name],colors=c,lw=.78)
  ax.plot(d.joint+off,d[name],marker,c=c,ms=3.4)
 ax.set(xlim=(3.5,15.5),xticks=[4,6,8,10,12,14],ylim=(-7.6,18.1),yticks=[-5,0,5,10,15],xlabel='Cervical joint number',ylabel='Change in excursion (°)')
 legends(f,142,94.3,[('Ventral',teal,'','o'),('Dorsal',rust,'','s')])
 ft(f,90,162,'C and D measure different outcomes. The ostrich sample falls from two necks to one in the final step.',8.35,sub,0,'center')
 present(f,8)
if __name__=='__main__':
 choice=[n for n in sys.argv if n.isdigit()] or list('12345678')
 for n in choice:globals()['fig'+n]()