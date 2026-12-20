"""Uniform shared supports: Tension T, horizontal compliance C=d^3/(3EI), ligament rigidity EA.
D maps guide translations to successive differences along x. Moment reactions R theta.
"""
import numpy as np,pandas as pd
from mechanics import *
EB=14e9;RED=.70;WW=.040
def eigval(n,k):return 2.-2.*np.cos(np.pi*k/(n+1.))
def optimum(L,EA,EI,base,eig):
 return base+brentq(lambda d:d**3+3*base*d*d-6*EI*L/(eig*EA),0.,100.)
def uniform():
 L=.150;EA=.0045*120e6;b=.102;EI=EB*RED*WW*AP**3/12
 ls=[]
 for n in [1,2,3,4,5,6,7,8,9,10,11,12,13,21]:
  D=np.diff(np.eye(n+1),axis=0)
  for k in range(1,n+1):
   ev=eigval(n,k);hopt=optimum(L,EA,EI,b,ev)
   K=lambda h:h*h/(L/EA+ev*(h-b)**3/(3*EI))
   s=np.sin(np.arange(1,n+1)*np.pi*k/(n+1))
   err=0.
   for h in [.255,.68,hopt]:
    S=L/EA*np.eye(n)+(h-b)**3/(3*EI)*(D@D.T)
    Knum=h*h*(s@np.linalg.solve(S,s))/(s@s)
    err=max(err,abs(Knum/K(h)-1))
   ls.append(dict(n=n,k=k,eigenvalue=ev,hopt_m=hopt,low_Nm_rad=K(.255),high_Nm_rad=K(.68),gain=K(.68)/K(.255),err=err))
 df=pd.DataFrame(ls)
 assert df.err.max()<1e-12
 return df
if __name__=='__main__':
 df=uniform()
 csvout(df,RES/'uniform_theory.csv')
 print(df.query('k==1')[['n','hopt_m','gain']].round(4).to_string(index=False))