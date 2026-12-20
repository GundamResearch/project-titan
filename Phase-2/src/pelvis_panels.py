"""Evidence and conditions of mobile sacral support. No plate from Harris is copied."""
from si_panels import *
P=ROOT/'experiments/sacrum/tables'
def nine():
 f=fig(11.45)
 head(f,2,5,'A','Two unforced rotations behind the driven entry')
 a=box(f,7,9,159,32);a.set_axis_off()
 axis(a,(-.55,5.83),(-.53,1.78))
 for x,name,h in [(0,'S3',1.23),(1,'S2',1.23),(2,'S1',1.23),(3,'D1',1.40),(4,'D2',1.48)]:
  a.add_patch(Rectangle((x-.135,.04),.27,h-.04,fc=steel if x<3 else pale,ec=gray,lw=.86))
  a.add_patch(Rectangle((x-.29,-.14),.58,.18,fc=gray,lw=0))
  tag(a,x,h+.18,name,ink,8.5,'center',weight='bold')
  if x<4:
   z=h*.9;v=([1.23,1.23,1.4,1.48][x])*.9
   col=warm if x==2 else green if x<2 else cold
   line(a,x+.135,z,x+.865,v,col,1.7)
   dot(a,x+.135,z,col,s=15);dot(a,x+.865,v,col,s=15)
   line(a,x+.29,-.05,x+.71,-.05,gray,.75)
   dot(a,x+.5,-.05,col,s=22)
   if x<3:
    a.add_patch(FancyArrowPatch((x+.36,.22),(x+.64,.22),connectionstyle='arc3,rad=-1.22',arrowstyle='-|>',lw=1.1,mutation_scale=7,color=col))
    tag(a,x+.5,.32,['$g_d$','$g_p$','$k$'][x],col,9.7,'center')
    tag(a,x+.5,-.36,['Distal','Proximal','Entry'][x],col,8.1,'center')
 arrow(a,(4.14,1.33),(4.5,1.33),cold,8)
 tag(a,4.63,1.33,'To D3–D10',cold,8.2)
 tag(a,4.60,.69,'External moment',ink,8.2)
 tag(a,4.60,.34,'at entry and',ink,8.2)
 tag(a,4.60,-.01,'dorsal joints',ink,8.2)
 head(f,2,51,'B','Four posts at some entry stiffness')
 head(f,92,51,'C','Nine posts at every entry stiffness')
 # "Some" and "all" have different thresholds. Do not code failure as a zero.
 t=pd.read_csv(P/'mobile.csv')
 q=t[(t['mode']=='paired')&(t.proximal==165)]
 for i,(name,prefix,yrange,yticks) in enumerate([('four','some',(4,10.1),[4,6,8,10]),('plus','all',(0,66),[0,20,40,60])]):
  b=box(f,17+90*i,61,69,39)
  grid(b)
  for j,(budget,c,m,ls)in enumerate([('fixed',cold,'o','-'),('rematched',warm,'s','--')]):
   d=q[(q.design==name)&(q.budget==budget)]
   v=(d[prefix+'_lower']+d[prefix+'_upper'])/(2e6)
   b.plot(d.distal,v,ls=ls,c=c,marker=m,ms=4,mew=.45,mec='white')
  axis(b,(157,201),yrange,[160,175,186,198],yticks)
  b.set_xlabel('Trial distal pitch before scaling (mm)')
  b.set_ylabel('Threshold g (MN m/rad)')
  tag(b,159,yrange[1]-(yrange[1]-yrange[0])*.105,'Native load'if i==0 else'7.7% extra load',ink,7.9)
 # Shared legend above the panels, separated from data.
 f.legend([Line2D([0],[0],c=c,marker=m,ls=ls,lw=1.2,ms=4)for c,m,ls in [(cold,'o','-'),(warm,'s','--')]],
          ['Fixed material','Rematched material'],loc='center',bbox_to_anchor=(.5,.517),ncol=2,fontsize=7.8)
 export(f,9)
if __name__=='__main__':nine()

