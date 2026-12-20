"""Quantitative plate on opposed pulls, continuous cones and an oblique reversal."""
from si_panels import *
P=ROOT/'experiments/lateral/tables'
def table(k):return pd.read_csv(P/(k+'.csv'))
def ten():
 f=fig(13.6)
 head(f,1,5,'A','Two ways to turn the forces')
 head(f,90,5,'B','Transverse tests on 13 elements')
 head(f,1,73,'C','Sign limits in the ventral clamp')
 head(f,90,73,'D','A reversal in three dimensions')
 a=box(f,1,10,80,48);a.set_axis_off()
 a.set_aspect('equal',adjustable='box')
 axis(a,(-2.95,5.1),(-1,3.76))
 for j,(y,c,side)in enumerate([(2.5,cold,-1),(0,warm,1)]):
    a.add_patch(Rectangle((-.66,y-.31),1.32,.62,fc=steel,ec=gray,lw=.85))
    for v in (-1,1):
        line(a,v*.68,y,v*2.45,y,gray,.65,ls='--')
        dot(a,v*.68,y,ink,s=14)
        arrow(a,(v*.68,y),(v*2.45,y+np.tan(np.pi/12)*1.77*(side if v<0 else 1)),c,8,1.65)
    tag(a,.86,y+.74,'15°',ink,8.3)
    tag(a,2.85,y+.31,['Opposed','Common'][j],c,8.7,weight='bold')
    tag(a,2.85,y-.12,['Zero net','Net side'][j],gray,7.8)
    tag(a,2.85,y-.49,['force','force'][j],gray,7.8)
 arrow(a,(-2.56,.78),(-2.56,1.66),ink,6,.75)
 arrow(a,(-2.56,.78),(-1.64,.78),ink,6,.75)
 tag(a,-2.22,1.42,'ML',ink,7.4,'center')
 tag(a,-1.36,.78,'AP',ink,7.4,'center')
 b=box(f,105,11,69,43)
 df=table('PV_work').query("n==76 and phase==0 and bc=='ventral'")
 data=df[['ap_Q','opposed_Q','common_Q']].values
 xx=np.arange(3)
 for row in data:b.plot(xx,row,color='#adbfc6',lw=.67,marker='o',mew=.2,ms=2.8)
 mid=np.median(data,0)
 b.plot(xx,mid,color=ink,lw=1.5,zorder=3)
 for x,y,c in zip(xx,mid,[ink,cold,warm]):dot(b,x,y,c,s=32)
 axis(b,(-.28,2.28),(0,1.),None,[0,.25,.50,.75,1])
 b.set_xticks([0,1,2],['AP','Opposed','Common'])
 b.set_ylabel('Relative work, Q');grid(b)
 tag(b,.01,.91,'Median',ink,7.5,ha='left')
 line(b,-.23,.91,-.04,.91,ink,1.5)
 b.axhline(1,color=ink,lw=.75)
 tag(b,2.23,.91,'No interaction',gray,7.5,ha='right')
 h=box(f,16,81,65,41.5)
 line(h,20,20,75,75,gray,.75,ls=':')
 for g,c,m in [('O',gray,'^'),('PV',green,'o')]:
    z=table(g+'_cone').query("n==76 and phase==0 and bc=='ventral'")
    v=z[['lateral_limit','vertical_limit']].min(axis=1)
    dot(h,v,z.low_angle,c,m,s=19)
    if g=='PV':
        d=z[z.id==7].iloc[0]
        h.scatter([d.vertical_limit],[d.low_angle],facecolor='none',edgecolors=warm,s=55,lw=.85,zorder=5)
        h.annotate('TG, no. 7',(d.vertical_limit,d.low_angle),xytext=(51,28),fontsize=7.7,color=warm,arrowprops={'arrowstyle':'-','color':warm,'lw':.7})
 axis(h,(20,75),(20,75),[20,30,40,50,60,70],[20,30,40,50,60,70]);grid(h)
 h.set_xlabel('Smaller of the two planar limits (°)');h.set_ylabel('Three-dimensional limit (°)')
 legend(h,('First 8',gray,'^','None'),('Later 13',green,'o','None'),loc='upper left',fontsize=7.3)
 d=box(f,108,81,65,41.5)
 g=table('mixed').query('id==7')
 axis(d,(-.7,3.7),(.99,1.037),None,[.99,1.,1.01,1.02,1.03])
 d.set_xticks(range(4),['40','56','76','76*'])
 grid(d)
 d.axhline(1,color=ink,lw=.8)
 for lab,col,mm in [('ventral',warm,'o'),('window',cold,'s')]:
    for i,(n,p)in enumerate([(40,0),(56,0),(76,0),(76,.3)]):
        v=g[(g.bc==lab)&(g.n==n)&(g.phase==p)].sort_values('margin').Q.values
        assert len(v)==3
        a=i+np.array([-.18,0,.18])
        d.plot(a,v,color=col,lw=.65)
        dot(d,a,v,col,mm,s=16)
 d.set_xlabel('Cells per height (*shifted grid)');d.set_ylabel('Relative work, Q')
 legend(d,('Ventral',warm,'o','-'),('Window',cold,'s','-'),loc='center',bbox_to_anchor=(.51,.525),fontsize=7.25,ncol=2)
 export(f,10)
if __name__=='__main__':ten()
