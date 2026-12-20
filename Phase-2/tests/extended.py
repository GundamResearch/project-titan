"""Checks for the path and entry extensions. No external geometry needed."""
from pathlib import Path
import json,sys
import numpy as np,pandas as pd
from functools import lru_cache
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'src'))
def check(E):
 def obj(k):return json.loads((E/(k+'.json')).read_bytes())
 def df(k):return pd.read_csv(E/(k+'.csv'))
 def match(x,y):np.testing.assert_allclose(x,y,rtol=4.e-7,atol=5.e-10)
 q=obj('route_score')
 assert [q['T'+str(i)]for i in range(1,5)]==[False,True,False,True]
 assert q['number']==1566 and q['branches']==5892
 match([q['reference'],q['single'],q['restrained']],[1.37280195,.881013865,1.68025304])
 assert df('strip_geometry').valid.all()
 t=df('route_cases')
 assert len(t)==4698 and t.filter(like='_error_').max().max()<1.e-8
 assert df('route_intervals').shape[0]==q['branches']
 routes=df('route_intervals')
 blocks=routes.groupby(['frame','level','budget','lower','end','share','height'])
 assert len(blocks)==3132 and (blocks.lo.min()==0.).all()
 m=t.query("frame==0 and level==1 and end=='tie' and K==0 and lower==.5 and share==.5").set_index('budget')
 match(m.loc['matched','G'],1.3728019525)
 assert min(m.G)>1.2
 u=obj('allocation_score')
 assert u['U1']and u['U2']and not u['U3']
 match([u['one'],u['split'],u['high_drop']],[1.41469230,1.44586324,.027699856])
 a=df('allocation_work')
 assert a.linear_gap.max()<1.e-8 and a.positive_min.min()>-1.e-10 and max(a.re_solve_error)<1.e-8 and a.enum_err.max()<1.e-9
 assert a.shape[0]==266
 n=df('gap_subsets').query("kind=='one' and design=='reference'")
 assert len(n)==512 and np.array_equal(n.G>1,n.subset%2==1)
 z=df('gap_summary').query("kind=='one' and design=='reference'").iloc[0]
 assert all(z['G'+str(i)]for i in range(1,5))
 match([z['first'],z.except_first,z.high_first,z.high_first_pair],[1.11563006,.889015356,.74185958,.91597515])
 assert z.order_error<1.e-10
 x=df('posterior_dims')
 assert len(x)==105 and (x.high_peak==1).all()
 v=x.query("frame==0 and control=='matched' and profile=='both'").set_index('order')
 assert v.loc['text','first']<1<v.loc['table','first']
 assert obj('edge_score')['followed']==5
 y=df('edge_load').set_index('mode');assert y.loc['reversed','high_peak']==9
 q=obj('entry_score')
 assert q['ref_switch']==2 and q['checked']==2520 and q['relative_error']<1.e-8
 a=df('entry_crossings').query('frame==0 and drive==0')
 assert len(a)==512 and np.array_equal(a.roots==1,a.case%2==0)
 match([a['first'].min(),a['first'].max()],[89255.23672,101613.246034])
 assert len(df('entry_check'))==2520
 y=df('nested')
 assert np.all(y.min_subsets>=1.-1.e-7)
 match(y.query('level==1 and frame==0').upper,[1.00806298])
 assert obj('paired_score')['max_error']<1.e-8
 p=obj('layout_proof')
 from exact_dp import check as independent
 assert p==independent(E)
 x=p['extremes'][0]
 assert x['paths']==17**8
 match(x['G'],.96538963)
 assert p['conditional'][-1]['hi']<1<p['conditional'][-2]['hi']
 print('PASS  |  distributed attachments, support changes, anatomical order, paired layouts and integer certificates')
if __name__=='__main__':check(Path(sys.argv[1])if len(sys.argv)>1 else R/'extension')
