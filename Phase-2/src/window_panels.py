"""The independently placed termination. Source tables from reproducible runs."""
from si_panels import *
J=ROOT/'junction'
def read(k):return pd.read_csv(J/(k+'.csv'))
def seven():
 f=fig(7.4)
 head(f,2,5,'A','Two positions on facing spines')
 head(f,92,5,'B','Moving the two centers together')
 a=box(f,10,10,71,56);a.set_axis_off()
 b=box(f,106,11,66,47)
 a.set_xlim(-.2,2.7);a.set_ylim(-.13,1.40)
 for x,z,l,k in [(.34,.60,'S1','s'),(1.91,.82,'D1','d')]:
  a.add_patch(Rectangle((x-.22,0),.44,1.10,facecolor=steel,edgecolor=gray,lw=.9))
  a.add_patch(Polygon([[x-.30,-.03],[x-.26,.07],[x+.26,.07],[x+.30,-.03]],facecolor=gray))
  tag(a,x,1.24,l,ink,8.7,'center',weight='bold')
  edge=x+(.22 if k=='s'else-.22)
  line(a,edge,z-.11,edge,z+.11,cold,4.6,solid_capstyle='butt')
  dot(a,edge,z,ink,s=19)
  tag(a,x,z,'s'if k=='s'else'd',cold,9,'center',style='italic',weight='bold')
  if k=='d':
   line(a,x+.22,.88,x+.22,1.1,green,4.6,solid_capstyle='butt')
   arrow(a,(x+.24,.99),(2.66,.99),green,8)
   tag(a,2.45,1.115,'0.90',green,7.6,'center')
 line(a,.56,.60,1.69,.82,ink,1.35)
 tag(a,1.10,.89,'Entry link',ink,8,'center')
 arrow(a,(.58,.604),(.94,.674),ink,8)
 arrow(a,(1.67,.816),(1.31,.746),ink,8)
 for x in [.34,1.91]:line(a,x,.0,x,-.095,gray,.8)
 line(a,.34,-.095,1.91,-.095,gray,.8)
 dot(a,1.125,-.095,ink,s=26)
 a.add_patch(FancyArrowPatch((.95,.12),(1.32,.12),connectionstyle='arc3,rad=-1.10',arrowstyle='-|>',lw=1.1,mutation_scale=7,color=warm))
 tag(a,1.125,.50,'Moment m',warm,7.6,'center')
 tag(a,1.125,.012,'k',ink,8,'center',style='italic')
 grid(b)
 t=np.linspace(0,1,651);scale=500000.
 g=read('height_grid').query("mode=='equal' and pattern=='four' and posterior=='ordinary'")
 for h,cc,ls in [(.8,green,'-'),(.85,cold,'--'),(.9,warm,'-.')]:
  d=g[g.p==h].iloc[0]
  def work(x,y,m):
   assert y<0
   return ((x*m*m+2*y*m)*(1-t)-t*scale*y*y)/(1-t+scale*t*x)
  y=d.low+work(d.Sa,d.Sb,d.Sm)-work(d.Ha,d.Hb,d.Hm)
  b.plot(t,y,lw=1.4,ls=ls,c=cc,label=f'{h:.2f}')
  dot(b,0,y[0],cc,'o',16);dot(b,1,y[-1],cc,'o',16)
  if h==.9:dot(b,t[y.argmax()],y.max(),warm,'D',24)
 b.axhline(0,c=gray,lw=.75,zorder=1)
 axis(b,(-.015,1.015),(-.23,.71),[0,.2,.5,.8,1.],[-.2,0,.2,.4,.6])
 b.set_xticklabels(['0','125','500','2000','Lock'])
 b.legend(loc='upper right',ncol=1,labelspacing=.35,title='s = d',title_fontsize=8)
 b.set_xlabel('Entry stiffness (kN m/rad)');b.set_ylabel('Short minus tall W (J)')
 export(f,7)
def eight():
 f=fig(10.3)
 d=read('placement_field')
 v=np.sort(d.S1.unique());k=len(v)
 m=d.plus.values.reshape(k,k).T
 ranges=read('windows').query('pattern=="plus" and case=="all" and level==1')
 for i,(l,h,ticks,cap)in enumerate([(.35,.9,[.35,.45,.55,.65,.75,.85],'Screen at two limits of stiffness'),(.795,.9,[.80,.82,.84,.86,.88,.90],'Upper placements in detail')]):
  head(f,2+i*90,5,'AB'[i],cap)
  a=box(f,16+i*90,11,64,64)
  a.contourf(v,v,m,[-1.e7,0,1.e7],colors=[sand,pale],extend='neither',antialiased=False)
  a.contour(v,v,m,[0],colors=[gray],linewidths=[.8])
  line(a,l,l,h,h,gray,.67,ls=(0,(3,2)))
  for j,z in enumerate(ranges.itertuples()):
   if z.test.endswith('top'):
    dot(a,.90,.90,ink,'D',23,clip_on=False)
   else:a.add_patch(Rectangle((z.a,z.a),z.width,z.width,lw=1.7,fc='none',ec=ink))
  if not i:
   tag(a,.48,.825,'Fails at a limit',warm,8.2,'center')
   arrow(a,(.573,.769),(.707,.738),ink,6,.75)
   tag(a,.473,.77,'0.7095–0.7545',ink,7.7,'center')
   tag(a,.764,.46,'Fails at a limit',warm,8.2,'center')
  else:
   tag(a,.8745,.842,'Both limits pass',green,8,'center')
   tag(a,.861,.814,'0.800–0.824',ink,7.7,'center')
   arrow(a,(.842,.814),(.825,.814),ink,6,.75)
   tag(a,.879,.892,'Top',ink,7.7,'center')
  axis(a,(l,h),(l,h),ticks,ticks)
  a.set_xlabel('Center on S1, s');a.set_ylabel('Center on D1, d')
  for sp in ['right','top']:a.spines[sp].set_visible(True)
 for x,w,col,name in [(14,9,sand,'Fails at least one limit'),(69,9,pale,'Passes both limits'),(124,9,white,'Verified for all stiffnesses')]:
  f.add_artist(Rectangle((x/180,.035),w/180,.036,fc=col,ec=ink if x==124 else gray,lw=1 if x==124 else .45))
  f.text((x+w+2)/180,.051,name,fontsize=7.7,ha='left',va='center')
 export(f,8)
if __name__=='__main__':seven();eight()
