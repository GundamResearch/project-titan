"""Disentangle compliance coupling from the prescribed external geometry.
This module exchanges mechanical two-port matrices only. No transformed fossil assembly.
"""
from identified import *
from survey import get
from iso3 import matrix_in
def distance(raw,share=1.,which='all',penalty=1.):
 M=np.kron([[1.,share],[share,1.]],np.ones((2,2)))
 out=[]
 for d,c,w in raw:
  cs=[]
  for i,u in enumerate(c):
   active={'all':True,'interior':i>=4 and i<len(c)-1,'end':i==3}[which]
   if active:
    z=M*u*penalty
    assert np.linalg.eigvalsh(z).min()>0
   else:z=u
   cs.append(z)
  out.append((d,cs,w))
 return list(map(prep,out))
def lookup(raw):
 rows=[]
 for where in ['all','interior','end']:
  for x in np.linspace(0.,1.,101):
   p=distance(raw,x,where)
   for kd in [0.,2e5,1.2e6,INF]:
    y=assess(p,kd)
    rows.append(dict(where=where,share=x,kd=kd,**y))
 a=pd.DataFrame(rows);save(a,'sharing')
 cuts=[]
 for (ty,k),g in a.groupby(['where','kd']):
  def fun(z):return assess(distance(raw,z,ty),k)['gain']-1.
  roots=[]
  h=g.gain.to_numpy()-1;s=g.share.to_numpy()
  for i in np.where(h[:-1]*h[1:]<0)[0]:roots.append(brentq(fun,s[i],s[i+1]))
  cuts.append(dict(where=ty,kd=k,uncoupled=1+h[0],shared=1+h[-1],nroots=len(roots),threshold=roots[0]if roots else np.nan))
 v=pd.DataFrame(cuts);save(v,'sharing_threshold')
 print(v.round(6).to_string(index=False))
def matrix(row,reverse):
 v=matrix_in(row,n=4,prefix='C')
 if reverse:
  a=np.eye(4)[[2,3,0,1]]*np.array([-1.,1.,-1.,1.])[:,None]
  v=a@v@a.T
 assert np.linalg.eigvalsh(v)[0]>0
 return v
def exchange(raw,left,right):
 # Assign normalized compliance by similarity using each individual height.
 # Preserve actual lever arms and nominal face positions of reference rig.
 # The link locations are imposed via generalized coordinates, not surface alignment.
 ds=[]
 bars,_,_=mounting()
 for f,v,(d,c,w)in zip([.4,1.],[left,right],raw):
  q=[v/(E*f*b.h) for b in bars[1:]]
  ds.append((d,c[:3]+q,w))
 return ds
def interchange(raw):
 g=get('M3_stretch').query('adjust==1')
 rows=[]
 for (m,i,n),k in g.groupby(['m3','id','n']):
  a=k.set_index('ratio')
  for rev in [False,True]:
   l,h=[matrix(a.loc[u],rev)for u in [2.16,5.4]]
   ds=exchange(raw,l,h);ps=list(map(prep,ds))
   for name,z in [('full',ps),('zero_interior',distance(ds,0.,'interior')),('zero_all',distance(ds,0.,'all'))]:
    for kd in [0.,2e5,1.2e6,INF]:
     val=assess(z,kd)
     rows.append(dict(m3=m,id=i,n=n,reversed=rev,coupling=name,kd=kd,**val))
 a=pd.DataFrame(rows)
 save(a,'exchange')
 sel=a.groupby(['n','coupling','kd','m3','id']).gain.mean().reset_index()
 p=sel.groupby(['n','coupling','kd','m3']).gain.median().reset_index()
 q=p.groupby(['n','coupling','kd']).gain.agg(['min','median','max']).reset_index()
 x=a.groupby(['n','coupling','kd']).gain.agg(['min','max','count',lambda g:(g>1.).sum()]).reset_index()
 x.columns=['n','coupling','kd','lowest_case','highest_case','n_cases','n_above']
 table=q.merge(x,on=['n','coupling','kd'])
 save(p,'exchange_specimen');save(table,'exchange_summary')
 print(table.query("n==22 and kd!=200000 and kd!=1200000").round(4).to_string(index=False))
def main():
 raw=new_chain()
 lookup(raw)
 interchange(raw)
if __name__=='__main__':main()
