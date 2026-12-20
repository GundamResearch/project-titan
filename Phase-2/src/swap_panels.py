"""Figures S12–13. All marks refer to the numerical supplement."""
from material_panels import *
def principal(stem):
    return table(stem).query("case=='all' and level==1")
def twelve():
    f=fig(14.6)
    for x,y,k,s in [(1,5,'A','Span from S1 to D1'),(91,5,'B','Energy stored with free entry'),(1,79,'C','Translating the dorsal block'),(91,79,'D','Bounds under two-axis translation')]:
        head(f,x,y,k,s)
    L=principal('registration').query('x==0 and y==0 and s>=890 and d>=890')
    a=box(f,16,12,65,46)
    axis(a,(-19,108),(-38,52));a.set_aspect('equal');a.set_axis_off()
    line(a,-12,0,105,0,fog,.7)
    for i,row in enumerate(L.itertuples()):
        h=60*i
        dot(a,h,0,ink,'o',21)
        tag(a,h-4,0,'S1',gray,7.7,'right')
        for kind,c,m,off in [('short',cold,'s',-1),('tall',warm,'o',1)]:
            u=getattr(row,kind+'_x')*1000
            v=getattr(row,kind+'_y')*1000
            line(a,h,0,h+u,v,c,1.4);dot(a,h+u,v,c,m,21)
            tag(a,h+u+4,v,'D1',c,7.6)
        tag(a,h+10,-45,str(row.s//10)+' / '+str(row.d//10),ink,8.3,'center',weight='bold')
    line(a,-12,-26,-2,-26,ink,1.9);tag(a,-7,-20,'10 mm',ink,7.1,'center')
    tag(a,-10,31,'Tall',warm,7.7,'center');tag(a,-10,-12,'Short',cold,7.7,'center')
    b=box(f,108,12,66,46)
    z=principal('rotations').query('pool==1 and k==0 and s+d!=1800')
    b.axhline(0,color=ink,lw=.7);grid(b)
    for i,t in enumerate([890,880,870]):
        for j,v in enumerate([(900,t),(t,900)]):
            w=z[(z.s==v[0])&(z.d==v[1])].iloc[0]
            p=i*2+j
            for g,c,m,k in [('linear',green,'o',-.15),('U2',mauve,'s',.15)]:
                h=w[g];line(b,p+k,0,p+k,h,c,1.4);dot(b,p+k,h,c,m,20)
    axis(b,(-.5,5.5),(-1.32,1.27),range(6),[-1,-.5,0,.5,1])
    b.set_xticklabels(['90\n89','89\n90','90\n88','88\n90','90\n87','87\n90'])
    b.set_xlabel('S1 (top) and D1 (bottom), % height');b.set_ylabel('Twice energy difference (J)')
    legend(b,('Linear',green,'o','-'),('Rotating',mauve,'s','-'),loc='upper left',fontsize=7.1,ncol=1,borderpad=.03)
    z=principal('registration').query('x==0')
    a=box(f,16,86,65,44)
    grid(a);a.axvline(0,color=fog,lw=.85);a.axhline(0,color=ink,lw=.7)
    for (s,d),c,m,l in [((900,890),warm,'o','−'),((890,900),cold,'s','--')]:
        u=z.query('s==@s and d==@d').sort_values('y')
        a.plot(u.y,u.delta,lw=1.15,color=c,ms=4,marker=m,ls=l.replace('−','-'),label=f'{s//10} / {d//10}')
    axis(a,(-8,8),(-1.72,1.85),[-7.44,-3,0,3,7.44],[-1.5,-1,-.5,0,.5,1,1.5])
    a.set_ylabel('Linear work difference (J)');a.set_xlabel('Vertical translation (mm)');a.legend(loc='lower left',borderpad=0,fontsize=7.5)
    w=table('registration_bound')
    h=box(f,108,86,66,44)
    grid(h);h.axhline(0,color=ink,lw=.7)
    for i,t in enumerate([890,880,870]):
        for j0 in (0,1):
            q=w[(w.s==([900,t][j0]))&(w.d==([t,900][j0]))]
            v=q.bound.min()if not j0 else q.bound.max()
            xpos=i+(-.12 if not j0 else .12);c=cold if j0 else warm
            line(h,xpos,0,xpos,v,c,1.55);dot(h,xpos,v,c,'s'if j0 else'o',22)
            tag(h,xpos,v+(-.046 if j0 else .046),f'{v:+.3f}'.replace('-','−'),c,7.3,'center')
    axis(h,(-.55,2.55),(-.36,.50),[0,1,2],[-.3,-.15,0,.15,.3,.45])
    h.set_xticklabels(['90 vs. 89\n±1 mm','90 vs. 88\n±3 mm','90 vs. 87\n±7.44 mm'])
    h.set_ylabel('Bound on work difference (J)')
    export(f,12)
def thirteen():
    f,a,b=pair(13,['At the original stiffness','After retuning the stiffness'])
    for j0,h in enumerate([a,b]):
        z=table('rotation_peak').query('level==1')
        h.axhline(0,color=ink,lw=.8)
        for label,no,c,m,l in [('U2','Energy',green,'o','-'),('end','End product',mauve,'s','--'),('complement','Complement',warm,'^',':')]:
            u=z.query('metric==@label')
            h.plot(u.factor*2,u['peak' if j0 else 'initial']*1000,marker=m,lw=1.15,color=c,ls=l,label=no)
        axis(h,(1.5,10.6),(-6.8,8.55),[2,4,6,8,10],[-6,-3,0,3,6])
        h.set_xlabel('Applied moment (% of gravity)')
        h.set_ylabel('Scaled difference (mJ)')
        if j0:h.legend(loc='lower left',borderpad=0,handlelength=1.5,fontsize=7.25)
    export(f,13)
if __name__=='__main__':twelve();thirteen()
