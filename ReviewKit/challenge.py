import recheck as rc, chord, itertools, numpy as np, pandas as pd, csv
from concurrent.futures import ProcessPoolExecutor
D=rc.D
def task(row):
 tag,n,s,d,axis,Cmult,alloc,load,factor,points=row
 pairs=[]
 for x,y in points:
  result=[]
  for f in (0,1):
   stem=f'{tag}_{n}_{s}_{d}_'
   def get(k,i=f):return rc.data[stem+str(i)+'_'+k].copy()
   L,R,V,m,C=get('x'),get('y'),get(alloc),get('m',f if load=='native' else 0),get('c')*Cmult
   if f:m*=factor
   t=np.array([x,y])/1000.
   if axis=='sacral':R[2]+=t
   else:L[2]-=t
   z=rc.equilibrium(L,R,np.linalg.inv(C),V,m)
   a=chord.solve((L,R,np.linalg.norm(R-L,axis=1),V,m,np.linalg.cholesky(C)))
   result.extend([z[0],a['U2']/2,z[1],z[2],z[3]])
  pairs.append([*row[:-1],x,y,*result])
 return pairs
def main():
 table=pd.read_csv(D/'pairs.csv')
 group='archive common common_gap gap minus2 plus2 sacral_axis dorsal_axis half_C double_C'.split()
 margins=table[table.scenario.isin(group)].groupby(['d_pct','x','y']).min_pct.min()
 margins.to_csv(D/'margin.csv')
 selected=margins.loc[87];positions=[(x,y) for x,y in itertools.product(rc.offsets,repeat=2) if selected.loc[round(x,8),round(y,8)]>5]
 assert len(positions)==10
 tasks=[(tag,n,s,d,a,c,v,m,g,positions) for tag,n,(s,d),a,c,v,m,g in itertools.product(('focal','all'),range(3),[(900,870),(870,900)],('sacral','dorsal'),(.5,2.),('v','b'),('native','common'),(.98,1.02))]
 with ProcessPoolExecutor(8,initializer=rc.init) as pool,open(D/'corners.csv','w',newline='') as f:
  w=csv.writer(f);w.writerow('case level s d axis Cmult alloc load factor x y'.split()+[k+'_'+v for k in ['short','tall'] for v in ['U','alt','minT','err','em']])
  for block in pool.map(task,tasks):w.writerows(block)
 a=pd.read_csv(D/'corners.csv')
 assert len(a)==3840 and np.isfinite(a.select_dtypes('number')).all().all()
 for k in ['short','tall']:
  assert a[k+'_minT'].min()>0
  print(k,abs(a[k+'_U']-a[k+'_alt']).max())
  assert abs(a[k+'_U']-a[k+'_alt']).max()<1.e-8
 assert ((a.short_U>a.tall_U)==(a.short_alt>a.tall_alt)).all()
 a['signed']=100*(1-a.tall_U/a.short_U)*np.where(a.s==900,1,-1)
 cell=a.groupby(['x','y','axis','Cmult','alloc','load','factor']).signed.min()
 report=cell.groupby(level=[0,1]).agg(['min','max',lambda t:sum(t>0)]);report.columns=['minimum_pct','maximum_of_minima_pct','passes_of_32']
 print(report.to_string());report.to_csv(D/'corner_summary.csv')
 print('position count',sum(report.minimum_pct>0))
if __name__=='__main__':main()
