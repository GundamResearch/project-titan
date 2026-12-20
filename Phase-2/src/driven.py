"""One scalar continuation behind the first sacral proxy, now with a directly driven entry."""
from pathways import M0,response
from sweep import raw,GEOS
from transfer import *
def make(v,end):
 d,c,w=v
 p=prep(v);r=d['r'][2];t=w/d['r'][3:]
 wo=t@p['T']@t
 b=p['B'][2,3]*t[0]
 assert b<0
 kw={}
 if end=='fixed':kw=dict(xtra=0.)
 if end=='fixed':end='two'
 _,x,_=modify(p,INF,INF,end,**kw)
 a=-p['B'][2,3]/x[2]
 # Incremental entry stretching compliance a, face interaction b
 assert a>0 and x[2]>0
 return dict(wo=wo,b=b,a=a,r=r,U=wo-b*b/a,D=r*r/a,f_star=-b*r/(a*M0()[2]))
def poly(p,k):
 # Coefficients of 2*energy in increasing powers of the extra load multiplier.
 m=M0()[2];q=m**2/(k+p['D'])
 return np.array([p['U']+q*p['f_star']**2,-2*q*p['f_star'],q])
def roots(z):
 return sorted(x.real for x in np.polynomial.polynomial.polyroots(z)if abs(x.imag)<1.e-8*max(abs(x.real),1.) and x.real>=0.)
def gain(ps,k,f):
 v=np.array([1,f,f*f]);a,b=ps
 return (poly(a,k)@v)/(poly(b,k)@v)
def levels(ps,k):
 a,b=[poly(p,k)for p in ps]
 f=roots(a-b)
 q0,q1,q2=a;h0,h1,h2=b
 stat=roots([q1*h0-q0*h1,2*(q2*h0-q0*h2),q2*h1-q1*h2])
 return dict(low=f[0]if f else np.nan,high=f[1]if len(f)>1 else np.nan,nroots=len(f),g0=a[0]/b[0],g1=a.sum()/b.sum(),g150=gain(ps,k,1.5),nturn=len(stat),turn=stat[0]if stat else np.nan,gturn=gain(ps,k,stat[0]) if stat else np.nan,turn2=stat[1]if len(stat)>1 else np.nan)
def envelope(ps):
 # Numerator of Wshort-Whigh after clearing the two positive k + D factors.
 # Check the exact minimum over the finite interval 0 <= f <= 1.5 via the vertex.
 from numpy.polynomial import Polynomial as P
 a,b=ps;D=a['D'];R=b['D'];m=M0()[2]
 B=P([D,1]);C=P([R,1])
 A0=(a['U']-b['U'])*B*C+m*m*(a['f_star']**2*C-b['f_star']**2*B)
 A1=2*m*m*(b['f_star']*B-a['f_star']*C)
 A2=m*m*(R-D)
 # Vertex test required only for positive A2, general for other geometries.
 roots0=roots(A0.coef)
 roots15=roots((A0+1.5*A1+2.25*A2).coef)
 vtx=roots((4*A2*A0-A1**2).coef)if A2>0 else []
 vtx=[k for k in vtx if 0<=-A1(k)/(2*A2)<=1.5]
 cand=sorted([0.]+roots0+roots15+vtx+[INF])
 def point(k):
  seq=[A0(k),A0(k)+A1(k)*1.5+A2*2.25]
  if A2>0 and 0<=-A1(k)/(2*A2)<=1.5:seq.append(A0(k)-A1(k)**2/(4*A2))
  return min(seq)>0.
 wins=[]
 for l,r in zip(cand,cand[1:]):
  if point((l+r)/2 if r<INF else l*2+1.):wins.append((l,r))
 return dict(n_intervals=len(wins),first_full=wins[0][0]if wins else np.nan,full_until=wins[0][1]if wins else np.nan,all_above=bool(wins and wins[-1][1]==INF),concave=bool(A2<=0),cut0=roots0[0]if roots0 else np.nan,cut15=roots15[0]if roots15 else np.nan)
def main():
 all=[];cuts=[];coeff=[];audit=[]
 options=dict(lower=('fixed','one'),upper=('one','fixed'),bridge=('bone','bone'),ordinary=('ordinary','ordinary'),first_only=('one','one'))
 observed=pd.read_csv(O/'Q_entry.csv')
 for j in GEOS:
  for key,ends in options.items():
   ps=[make(v,e)for v,e in zip(raw(j),ends)]
   row=dict(frame=j,bound=key)
   for p,h in zip(ps,['short','high']):coeff.append(dict(**row,height=h,**p))
   cover=envelope(ps)
   cuts.append(dict(**row,**cover))
   for k in np.unique(np.r_[0.,np.logspace(2,9,85),1.e5,196859.39851677435,1.2e6,INF]):
    all.append(dict(**row,kd=k,**levels(ps,k)))
   if key in ('bridge','ordinary'):
    q=observed.query('frame==@j and end==@ends[0]')
    diffs=[abs(gain(ps,v.kd,v.entry_load)-v.gain)for v in q.itertuples()]
    assert max(diffs)<1.e-9
    audit.append(dict(**row,n=len(q),maxerr=max(diffs)))
   if j==0 and key!='first_only':
    print(key, {k:round(v,5) for k,v in levels(ps,0).items()if k in ['low','high','g1','turn','gturn']},cover)
 a=pd.DataFrame(all);c=pd.DataFrame(cuts)
 for key in ['lower','upper','bridge','ordinary','first_only']:
  p=c.query('frame==0 and bound==@key').cut0.item()
  assert np.isclose(p,pd.read_csv(O/'one_port_bounds.csv').query('bound==@key')['first'].item(),rtol=1.e-9)
 for k,d in [('bands',a),('cuts',c),('coeff',pd.DataFrame(coeff)),('audit',pd.DataFrame(audit))]:save(d,'R_'+k)
if __name__=='__main__':main()
