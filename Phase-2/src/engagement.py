"""S. A directional angular stop with finite clearance, verified in full rotation coordinates."""
from driven import *
from scipy.optimize import brentq
from functools import lru_cache
@lru_cache(None)
def coeff(j,end='bone'):return [make(row,end)for row in raw(j)]
def scalar(p,f,h,base,k,mode,deg):
 x=M0()[2]*h*(f-p['f_star']);gap=np.radians(deg)
 a=p['D']+base;u0=x/a
 allowed=mode=='both'or (mode=='+'and x>0)or(mode=='-'and x<0)
 on=allowed and abs(u0)>gap
 corner=allowed and abs(abs(u0)-gap)<1.e-14 and k>0
 if on:
  ang=(x+np.sign(x)*k*gap)/(a+k)if np.isfinite(k)else np.sign(x)*gap
  tangent=x/(a+k)
 else:ang=u0;tangent=u0
 energy0=p['U']*h*h
 return dict(angle=np.degrees(ang),on=on,kink=corner,sec=energy0+x*ang,tan=energy0+x*tangent,force=k*(ang-np.sign(x)*gap)if on and np.isfinite(k)else x-a*ang if on else 0.)
@lru_cache(None)
def matrix(j,v):
 d,c,w=raw(j)[v];r=d['r']
 S=d['A']@block_diag(*c)@d['A'].T+np.diag(np.r_[0.,d['L'][1:]/EA])
 R=np.diag(r)
 K=R@np.linalg.solve(S,R)
 return K[2:,2:],np.linalg.solve(S,R)[:,2:]
def direct(j,v,f,h,base,k,mode,deg):
 # Solve independently for the intact gap, testing each possible face of the stop.
 K,F=matrix(j,v)
 m=M0()[2:]*h;m[0]*=f
 gap=np.radians(deg);A=K.copy();A[0,0]+=base
 q=np.linalg.solve(A,m)
 s=0.
 if mode!='-'and q[0]>gap:s=1.
 if mode!='+'and q[0]<-gap:s=-1.
 tangent=q
 if s and np.isfinite(k):
  A[0,0]+=k;rhs=m.copy();rhs[0]+=k*s*gap
  q=np.linalg.solve(A,rhs)
  tangent=np.linalg.solve(A,m)
 if s and not np.isfinite(k):
  D=A[1:,1:];a=A[1:,0]
  q=np.r_[s*gap,np.linalg.solve(D,m[1:]-a*(s*gap))]
  tangent=np.r_[0.,np.linalg.solve(D,m[1:])]
 t=F@q
 assert min(t[1:])>=-1.e-7
 return dict(angle=np.degrees(q[0]),sec=q@m,tan=tangent@m,peak_deg=np.degrees(abs(q[1:]).max()),strain=max(t[1:])/EA)
def run(j,f,h,base,k,mode,deg,check=True):
 rows=[scalar(p,f,h,base,k,mode,deg)for p in coeff(j)]
 a,b=rows;g=a['sec']/b['sec'];y=a['tan']/b['tan']
 row=dict(frame=j,entry_load=f,scale=h,base=base,stop=k,mode=mode,gap_deg=deg,active_s=a['on'],active_h=b['on'],sec=g,tan=y if not (a['kink']or b['kink'])else np.nan,angle_s=a['angle'],angle_h=b['angle'],stop_s=a['force'],stop_h=b['force'])
 if check:
  vals=[direct(j,v,f,h,base,k,mode,deg)for v in [0,1]]
  diff=max(abs(z[q]-w[q])/max(1.e-9,abs(z[q]))for z,w in zip(rows,vals)for q in ['sec','tan'])
  assert diff<1.e-9,diff
  row.update(max_rel_error=diff,max_peak=max(z['peak_deg']for z in vals),max_strain=max(z['strain']for z in vals),within=all(z['peak_deg']<=2. and z['strain']<=.01 for z in vals))
 return row
def breaks(j,f,h,base,k,mode):
 a,b=coeff(j)
 cuts=[0.]+[abs(scalar(z,f,h,base,0.,mode,0.)['angle'])for z in [a,b]]
 x=np.array(sorted(set(cuts)))
 def fun(t):return run(j,f,h,base,k,mode,t,False)['sec']-1.
 rr=[brentq(fun,u,v,xtol=1.e-14)for u,v in zip(x,x[1:])if fun(u)*fun(v)<0.]
 rr+=list(t for t in x if abs(fun(t))<1.e-11)
 return dict(frame=j,entry_load=f,scale=h,base=base,stop=k,mode=mode,zero=fun(0.)+1.,free=fun(max(cuts)+1.)+1.,free_angle_s=cuts[1],free_angle_h=cuts[2],nroots=len(rr),first_deg=min(rr)if rr else np.nan,second_deg=max(rr)if len(rr)>1 else np.nan)
def main():
 grid=[];roots=[]
 for args in product(GEOS,[0.,.25,.5,1.,1.5],[.005,.02,.05],[0.,1.e5],[2.e5,1.2e6,INF],['-','+','both']):
  roots.append(breaks(*args))
  for gap in [0.,.01,.025,.05,.10,.25,1.]:grid.append(run(*args,gap))
 a=pd.DataFrame(grid);r=pd.DataFrame(roots)
 save(a,'S_contact');save(r,'S_breaks')
 g=r.query("frame==0 and entry_load==0 and base==0 and scale==.02")
 print(g[['stop','mode','zero','free','free_angle_s','free_angle_h','first_deg']].round(6).to_string(index=False))
 print('solves',len(a)*2,'error',a.max_rel_error.max(),'budget',a.within.sum())
 assert np.isclose(g[g['mode']=='+'].zero,g[g['mode']=='+'].free).all()
 v=r.query("frame==0 and entry_load==0 and base==0 and stop>1.e12 and mode=='both'")
 assert np.ptp(v.first_deg/v.scale)<1.e-9
if __name__=='__main__':main()
