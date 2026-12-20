"""Independent budgets and minimum interaction counts, Fig. S11."""
from si_panels import *
P=ROOT/'experiments/material/tables'
def table(k):return pd.read_csv(P/(k+'.csv'))
def eleven():
 f=fig(13.75)
 for x,y,letter,title in [(1,5,'A','How the material moves'),(91,5,'B','Four interactions at their best k'),
                           (1,74,'C','At some entry stiffness'),(91,74,'D','At every entry stiffness')]:head(f,x,y,letter,title)
 a=box(f,16,12,65,42)
 t=table('links').query("load=='four'")
 assert len(t)==9
 grid(a);a.axhline(1,lw=.9,color=ink)
 for name,l,cc,m,s in [('S_ratio','Short',cold,'s','-'),('H_ratio','Tall',warm,'o','--')]:
    a.plot(t.gap,t[name],marker=m,ms=4,lw=1.15,ls=s,color=cc,label=l)
 axis(a,(.5,9.5),(.25,2.25),range(1,10),[.5,1,1.5,2])
 a.set_ylabel('Optimal / initial allowance');a.set_xlabel('Loaded gap from the entry')
 a.legend(loc='upper right',ncol=1)
 b=box(f,121,12,54,42)
 t=table('four').iloc[:4]
 assert t.allocation.tolist()==['fixed','pool','transfer_short','transfer_tall']
 grid(b,'x');b.axvline(0,color=ink,lw=.85)
 b.set_yticks([3,2,1,0],['Initial','Separate','Short to both','Tall to both'])
 for i,v in enumerate(t.maximum_low):
    c=[ink,green,cold,warm][i]
    line(b,0,3-i,v,3-i,c,1.6);dot(b,v,3-i,c,['D','o','s','^'][i],26)
    tag(b,v+(.011 if i else -.018),3-i+.24,f'{v:+.3f}'.replace('-','−'),c,7.4,'left'if i else'right')
 axis(b,(-.35,.047),(-.53,3.67),[-.3,-.2,-.1,0]);b.set_xlabel('Maximum work difference, Δ (J)')
 tab=table('ramp').query('level==1')
 for j,(x,key) in enumerate([(16,'peak'),(106,'least')]):
    h=box(f,x,81,66.5,42.5)
    grid(h)
    h.axhline(0,color=ink,lw=.82)
    for i,(tag0,color,mark) in enumerate([('all',green,'o'),('focal',mauve,'s')]):
        t=tab[tab.case==tag0].groupby('count')[['witness_'+key,'upper_'+key]].max().loc[5:]
        x=t.index.to_numpy()+.14*(2*i-1);v=t['witness_'+key].values;u=t['upper_'+key].values
        assert (u-v>=-1.e-8).all()
        h.vlines(x,v,u,colors=color,lw=1.15)
        h.hlines(u,x-.09,x+.09,colors=color,lw=1.15)
        dot(h,x,v,color,mark,s=18)
    axis(h,(4.55,9.45),((-.185,.475)if j==0 else(-.33,.24)),range(5,10),([-.1,0,.1,.2,.3,.4]if not j else[-.3,-.2,-.1,0,.1,.2]))
    h.set_xlabel('Number of shared posts')
    h.set_ylabel(('Best peak'if not j else'Best minimum')+' Δ (J)')
    legend(h,('Full',green,'o','None'),('D1',mauve,'s','None'),loc='upper left',fontsize=7.4,ncol=2,borderpad=.05)
 export(f,11)
if __name__=='__main__':eleven()
