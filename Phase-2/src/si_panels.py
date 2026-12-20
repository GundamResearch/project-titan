"""Supplementary quantitative figures for the methods and Chinese report."""
from plates import *
def pair(i,names):
 f=fig(6.95)
 a,b=box(f,18,11,65,44),box(f,108,11,65,44)
 for j,(name,x)in enumerate(zip(names,[a,b])):
  head(f,2+j*90,5,'AB'[j],name);grid(x)
 return f,a,b
def export(f,n):
 for t in ['png','pdf']:f.savefig(F/('Supplement%d.'%n+t),dpi=300)
 plt.close(f)
def main():
 f,a,b=pair(1,['Partition by window or component','Threshold and kernel dependence'])
 s=r('Z_before_after')
 for key,l,c,style in [('euclidean_split','Window',warm,'--'),('euclidean','Component',cold,'-')]:
  a.plot(s.h,s[key],lw=1.35,ls=style,c=c,label=l)
 a.set_xlabel('CT section index');a.set_ylabel('In-plane clearance (mm)')
 a.set_xticks([115,120,125,130,135,140])
 a.legend(loc='upper left',labelspacing=.25)
 z=r('Z_minimum').query('adjacency==26')
 for k,t,c,m in [('B40s','B40s',cold,'o'),('B60s','B60s',warm,'s')]:
  y=z.query('kernel==@k')
  b.plot(y.threshold,y.clear_mm,c=c,marker=m,label=t)
 b.set_xlabel('Rescaled CT threshold');b.set_ylabel('Minimum 3D gap (mm)')
 b.set_xticks([0,350,700,1200]);b.legend(loc='upper left',labelspacing=.25)
 export(f,1)
 f,a,b=pair(2,['Isolated-joint comparison','Prediction and whole-trunk response'])
 q=r('H_pairs').query("variant=='primary' and direction=='ventral'")
 for i,t in enumerate(q.itertuples()):
  line(a,0,t.j567,1,t.j8,gray,.85);dot(a,0,t.j567,cold,'s',21);dot(a,1,t.j8,green,'o',21)
  tag(a,1.08,t.j8,'ID '+str(t.animal),green,7.6)
 axis(a,(-.35,1.48),(.1,.32),[0,1],[.1,.15,.2,.25,.3]);a.set_xticklabels(['J5–7 median','J8'])
 a.set_ylabel('Stiffness / (weight × length)')
 m=r('M_decision')
 b.set_yscale('log')
 for i,t in enumerate(m.itertuples()):
  line(b,i-.23,t.pred_min,i-.23,t.pred_max,cold,2.6)
  dot(b,i-.23,t.pred_min,cold,'s');dot(b,i-.23,t.pred_max,cold,'s')
  dot(b,i+.17,t.fit,warm,'D',32)
 b.set_xlabel('Whole-trunk specimen');b.set_ylabel('Stiffness (N m / degree)')
 axis(b,(-.63,1.74),(.001,.13),[0,1],[.001,.003,.01,.03,.1]);b.set_xticklabels(['1','2'])
 b.yaxis.set_minor_locator(NullLocator());b.yaxis.set_major_formatter(FuncFormatter(lambda x,p:'%g'%x))
 tag(b,.09,.0039,'Predicted',cold,7.6)
 tag(b,.48,.079,'Refitted',warm,7.6)
 export(f,2)
 f,a,b=pair(3,['Local bridge and opposite base','Limits of posterior support'])
 d=r('K_Q2_ratio').query("level==2 and root==720 and band=='middle' and vertical==1 and bond==1 and seam==0").set_index('side')
 for j,(side,c)in enumerate([('L',cold),('R',warm)]):
  y=d.loc[side,[k+'_fraction'for k in ['fixed','rotfree','slide','floating']]].values.astype(float)
  a.bar(np.arange(4)+(j-.5)*.36,y,.36,color=c,label='Pull '+side)
 axis(a,(-.55,3.55),(0,1.32),range(4),[0,.25,.5,.75,1.])
 a.set_xticklabels(['Fixed','Rotate','Slide','Free']);a.set_ylabel('Joined / split work')
 a.legend(ncol=2,loc='upper center',borderpad=.2)
 x=r('one_port_curves')
 for j,(t,c,ls)in enumerate([('lower',gray,':'),('upper',gray,'--'),('bridge',green,'-')]):
  z=x.query('bound==@t and 1000<=kd<=1.e8')
  b.plot(z.kd/1000,z.gain,c=c,ls=ls,lw=1.3)
 b.set_xscale('log');b.set_xlabel('Entry stiffness (kN m / rad)');b.set_ylabel('Work ratio G')
 b.axhline(1,c=ink,lw=.8,ls='--');b.xaxis.set_minor_locator(NullLocator())
 tag(b,13,1.41,'Distal tie',green,8)
 tag(b,780,1.15,'Bounds',gray,8)
 export(f,3)
 f,a,b=pair(4,['Variation across four geometries','Total effects on log G'])
 q=r('sweep_counts').groupby('geometry',sort=False).sum()
 for i,(k,c,l)in enumerate([('gain',ink,'Common'),('native',warm,'Added'),('equal',green,'Equal')]):
  a.bar(np.arange(4)+(i-1)*.235,100*q[k]/q.n,.235,color=c,label=l)
 axis(a,(-.55,3.55),(0.,105),range(4),[0,25,50,75,100]);a.set_xticklabels(['Trace','Pair 5','Pair 20','All'])
 a.set_ylabel('Draws with G > 1 (%)')
 a.legend(ncol=3,handlelength=.72,handletextpad=.35,columnspacing=.6,loc='upper center',borderpad=.1,fontsize=7.4)
 z=r('sobol').query("geometry==0 and metric=='log_gain'").sort_values('total',ascending=False).iloc[:6, :]
 b.barh(np.arange(6),z.total,color=[cold]+[gray]*5,height=.58)
 b.set_yticks(np.arange(6));b.set_yticklabels(z.factor);b.invert_yaxis();b.set_xlim(0,1.12)
 for i,m in enumerate(z.total):tag(b,m+.02,i,'%.3f'%m,ink,7.5)
 b.set_xlabel('Total-effect index')
 export(f,4)
if __name__=='__main__':main()

