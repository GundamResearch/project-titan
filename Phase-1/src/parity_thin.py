"""Post-M sensitivity at the one distribution with an attainable near-tie.
Distinguish a change of distribution from a change in the number of kg.
Test the effect of retaining a fraction of reference contact at every time.
"""
from parity import *

def branch(case):
 pat,amp,ph,n=case
 b,p=setup();dt=p['period']/n
 L,H,low,up0,up1,Ph=pair_fields(b,p,pat,amp,ph,n)
 S=assemble(b,p,pat,amp,ph,n,'sail')
 assert S is not None
 added=S['m']-L['m']
 thin=(S['tau']+Ph)*S['dq']
 t=added/(H['m']-L['m'])
 upper=up0+t*(up1-up0)
 hist=[]
 X=L['leg']
 Z0=X+t*(H['leg']-X)
 comp=pat=='alternating' and amp==4 and ph==0
 def diag(Z,post,name,policy):
  A=X+policy*(X[:,:1]-X);B=Z+policy*(Z[:,:1]-Z)
  diff=dt*(np.maximum(post,0.).sum()-np.maximum(low,0.).sum())
  sel=np.any((A!=A[:,:1])|(B!=B[:,:1]),axis=(1,2))
  if sel.any():
   fixed=dt*(np.maximum(B[~sel,0],0).sum()-np.maximum(A[~sel,0],0).sum())
   mm=minimize(B[sel],A[sel])
   attained=diff+fixed+dt*mm['common'].sum()
   bound=diff+fixed+dt*envelope(B[sel],A[sel]).sum()
   assert bound<=attained+1e-6
  else:attained=bound=diff+dt*(np.maximum(B[:,0],0).sum()-np.maximum(A[:,0],0).sum())
  ref=diff+dt*(np.maximum(Z[:,0],0).sum()-np.maximum(X[:,0],0).sum())
  assert attained<=ref+.00001
  hist.append(dict(pattern=pat,amp=amp,phase=ph,n=n,distribution=name,mandatory_share=policy,
     added_kg=added,reference_J=ref,attained_J=attained,lower_bound_J=bound,axial_change_J=diff))
 for U,Z,name in [(thin,S['leg'],'thin'),(upper,Z0,'scaled')]:
  for frac in ([0.,.0025,.005,.01,.02,.05,.1,.25,.5,1.] if comp else [0.]):diag(Z,U,name,frac)
 # Conditional mass range on a straight segment between the low and published thin geometries.
 g,f,_=work_family(L,S,low,up0,thin,dt)
 refkg=ascend(lambda t:g(t)[0])*added
 first=ascend(lambda t:f(t,True))*added
 if f(1.,False)>0:last=ascend(lambda t:f(t,False))*added
 else:last=np.nan
 result=dict(pattern=pat,amp=amp,phase=ph,n=n,thin_added_kg=added,thin_first_kg=first,
      thin_reference_kg=refkg,thin_last_kg=last)
 return hist,result

def main():
 checkpoint()
 d=pd.read_csv(RES/'work_parity.csv')
 c=[(r.pattern,r.amp,r.phase,4800) for r in d.query('n==4800').itertuples()]
 c.extend([('alternating',4.,0.,n) for n in (9600,19200)])
 out=[];roots=[]
 with ProcessPoolExecutor(max_workers=min(int(os.getenv('TITAN_WORKERS','12')),os.cpu_count()))as pool:
  for h,r in pool.map(branch,c):out+=h;roots.append(r)
 a=pd.DataFrame(out);b=pd.DataFrame(roots)
 check=a.query("n==4800 and mandatory_share==0 and distribution=='thin'").merge(d,on=['pattern','amp','phase','n'])
 assert len(check)==47 and abs(check.thin_body_J-check.reference_J).max()<1.e-5
 test=a.query("n==4800 and mandatory_share==0 and distribution=='scaled'").merge(d,on=['pattern','amp','phase','n'])
 assert len(test)==47 and abs(test.thin_amount_min_J-test.attained_J).max()<1.e-5
 print(a.query('n==4800 and mandatory_share==0').groupby('distribution')[['lower_bound_J','attained_J','reference_J']].min())
 print(b[b.n==4800][['thin_first_kg','thin_reference_kg','thin_last_kg']].agg(['min','median','max']))
 print(a.query("n==19200 and distribution=='scaled'")[['mandatory_share','attained_J','lower_bound_J']].round(4))
 csvout(a,RES/'work_distribution.csv')
 csvout(b,RES/'work_parity_thin.csv')
if __name__=='__main__':main()