"""Preserve frozen arithmetic separately from anatomical measurement limits."""
from sections import *
from itertools import product
def inputs():return pd.read_csv(R/'data/anatomy.csv').set_index('key').value
def score_A():
 f=pd.read_csv(R/'data/Harris_Table2.csv',dtype=str).set_index('element')
 x=inputs()
 def dims(s):
  a=f.loc[s]
  return float(a.centrum_length_mm),float(a.centrum_posterior_width_mm.rstrip('e-'))
 l,w=dims('2-15-3');assert f.loc['2-15-3'].centrum_posterior_width_mm=='173-'
 r=x.A_sac/x.A_post
 m=np.mean([i/j for i,j in (dims('A1-2-14'),dims('A1-2-9'))])
 c=l/w
 a=abs(c/r-1);b=abs(m/r-1)
 clo=l/(r*1.2);chi=l/(r*.8)
 lo,hi=sorted([l/m,l*m/(r*r)])
 output=dict(element='UA-2016-13-40',observed=r,prespecified_S3=c,prespecified_dorsal=m,A1_error_fraction=a,A1_pass=a<.20,A2_pass=abs(np.log(c/r))<abs(np.log(m/r)),dorsal_abs_relative_error=b,
  abs_log_S3=abs(np.log(c/r)),abs_log_dorsal=abs(np.log(m/r)),A1_width_bounds_mm=[clo,chi],A2_width_bounds_mm=[lo,hi],note='Harris Table 2 S3 width flagged 173 minus. The numeric tests use the prespecified constants. Unknown original width can reverse either outcome.')
 write('A_score',output);print(output)
def main():score_A()
if __name__=='__main__':main()

