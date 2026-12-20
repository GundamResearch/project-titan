"""Companion figures from the post-audit comparisons. No source images required."""
from si_panels import *
def five():
 f,a,b=pair(5,['Equal and transferred pulls','Absolute change after clamp release'])
 q=prob('sharing_pairs').query('pattern=="upper" and height=="high"')
 for case,c,m,tag0 in [('focal',ink,'o','D1 refit'),('all',green,'s','Full refit'),('balanced',gray,'D','Balanced')]:
  if case=='balanced':v=q[(q['frame']=='focal')&(q.test=='AP')]
  else:v=q[(q['frame']==case)&(q.test=='both')]
  x=v.interior.to_numpy()+1
  for ax,field in [(a,'successful'),(b,'relative')]:
   ax.plot(x,v[field],c=c,marker=m,ls='--'if case=='balanced'else'-',lw=1.05,markersize=4.,mfc=white if case=='all'else c,label=tag0)
 axis(a,(1.6,9.4),(7,42.8),range(2,10),range(10,41,5))
 axis(b,(1.6,9.4),(.98,1.55),range(2,10),[1,1.1,1.2,1.3,1.4,1.5])
 a.legend(loc='lower left',labelspacing=.21,handlelength=1.8)
 for ax in (a,b):ax.set_xlabel('Post supplying the pull directions')
 a.set_ylabel('Passing both criteria (of 42)')
 b.set_ylabel('Median paired W, ventral / local')
 export(f,5)
def six():
 f,a,b=pair(6,['Where the two entry rotations agree','Work difference with four shared posts'])
 z=prob('pelvic_envelope').query('load=="heavy" and case=="all" and posterior=="ordinary"').iloc[0]
 w=pathdata('turning').query('level==1 and case=="all" and posterior=="ordinary"').iloc[0]
 v=pathdata('slope_bounds').query('level==1 and case=="all" and mask==15').iloc[0]
 t=np.linspace(0,1,1001);K=500000.
 tr=lambda k:k/(k+K)
 k=np.array([v.ordinary_lo_r0,v.ordinary_lo_r1])
 def rel(x,y,m):
  return (x*m+y)*(1-t)/(1-t+K*x*t),((x*m*m+2*y*m)*(1-t)-K*t*y*y)/(1-t+K*x*t)
 r,sh=rel(z.Sa,z.Sb,z.Sm)
 s,ta=rel(z.Ha,z.Hb,z.Hm)
 diff=v.lo+sh-ta
 assert abs(diff.max()-w.delta4)<.000001
 a.plot(t,r*1e3,lw=1.7,c=ink,label='Short')
 a.plot(t,s*1e3,lw=1.7,ls='--',c=warm,label='Tall')
 axis(a,(-.016,1.02),(-.06,1.80),None,[0,.4,.8,1.2,1.6])
 a.set_ylabel('Entry rotation (mrad)');a.legend(loc='upper right',labelspacing=.38)
 dot(a,tr(w.k),1e3*w.theta0_short/(1+z.Sa*w.k),green,'o',25)
 b.axhline(0,color=ink,ls=':',lw=1)
 b.fill_between(t,0,diff,where=diff>=0,fc=green,interpolate=True)
 b.plot(t,diff,color=green,lw=1.65)
 b.plot(tr(k),[0,0],'o',mec=green,mfc=white,ms=4)
 dot(b,tr(w.k),w.delta4,ink,'o',22)
 tag(b,tr(w.k),-.073,'Peak +0.00866 J',ink,7.55,ha='center',bbox=dict(fc='white',ec='none',pad=.75))
 b.set_ylabel('Short minus tall W (J)')
 axis(b,(-.016,1.02),(-.207,.028),None,[-.2,-.15,-.10,-.05,0])
 for ax in (a,b):
  ax.axvline(tr(w.k),c=gray,ls='--',lw=.8,zorder=-1)
  ax.set_xlabel('Entry stiffness (kN m/rad)')
  ax.set_xticks([0,*tr(np.array([100,250,500,1000,2500])*1000),1],['0','100','250','500','1000','2500','∞'])
 export(f,6)
if __name__=='__main__':five();six()
