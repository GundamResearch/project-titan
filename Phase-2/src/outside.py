"""P. Site holdout, cases previously cropped, no additional specimen."""
from whole import *
from base_score import assemble
from sections import O,OUT,save,write
GROUPS=[[3,4],[7,8],[17,18],[21,22],[23,24],[27,28]]
lookup=windows().reset_index().set_index('id').stem.to_dict()
def score(levels=[40,56,76],shift=0.,tag=''):
 rows=[];mats=[];actual=[]
 for g in GROUPS:
  cases={}
  for n in levels:
   for id in g:
    r=compute((lookup[id],n,shift,'auto'))
    cases.setdefault((n,r['m3']),{})[r['member']]=r
  a,b,c=assemble(cases)
  rows.append(a);mats.append(c);b['site']=g[0];actual.append(b)
 t=pd.concat(rows,ignore_index=True)
 c=pd.concat(mats,ignore_index=True)
 z=pd.concat(actual,ignore_index=True)
 m=t.query("bc=='ventral'").copy()
 assert len(m)==12*len(levels)
 m['criterion']=(m.relative_both<1.5)&(m.relative_diag>2.)
 assert min(m.relative_diag)>=.9999999 and min(m.relative_both)>=.9999999
 x=m.groupby(['n','m3']).agg(Q=('paired','median'),difference=('shift_Q','median'),Rboth=('relative_both','median'),Rdiag=('relative_diag','median'),total=('id','size'),met=('criterion','sum')).reset_index()
 x['criterion']=x.difference<=-.1
 v=x.groupby('n').agg(P1_count=('criterion','sum'),P2_count=('met','sum'),sites=('total','sum'),median_delta=('difference','median'),median_Q=('Q','median')).reset_index()
 v['P1']=v.P1_count>=3;v['P2']=v.P2_count>=9
 print(x.tail(4).round(5).to_string(index=False))
 print(v.round(5).to_string(index=False))
 for part,y in [('whole',t),('matrices',c),('links',z),('by_element',m),('specimen',x),('score',v)]:save(y,'P_'+part+tag)
if __name__=='__main__':
 if '--run'in sys.argv:run(['--stem']+[lookup[i]for g in GROUPS for i in g])
 if '--shift'in sys.argv:
  run(['--n','76','--shift','.30','--stem']+[lookup[i]for g in GROUPS for i in g]);score([76],.30,'_shift')
 else:score()
