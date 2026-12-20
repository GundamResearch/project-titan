"""Z. Native CT resolution bounds on within-section apparent separation.
Stack axis as AP proxy. Threshold cells are rectangular closed sets. No assumed soft tissue.
"""
import numpy as np,pandas as pd
from scipy.ndimage import label
from sections import R,one,limits,write,save
def clean(a,area):
 lab,n=label(a,np.ones((3,3)))
 k=np.bincount(lab.ravel())*area>=.30
 k[0]=False
 return k[lab]
def measure(x,y,dx,dy):
 i=np.where(x.any(0))[0];j=np.where(y.any(0))[0]
 data=dict(empty=not(len(i)and len(j)))
 if data['empty']:return data
 u=len(x)-1-np.argmax(x[::-1,i],axis=0)
 v=np.argmax(y[:,j],axis=0)
 assert u.max()<v.min()
 H=v[None,:]-u[:,None]-1
 V=abs(i[:,None]-j[None,:])
 sep=np.hypot(H*dx,np.maximum(V-1,0)*dy)
 projected=(v.min()-u.max()-1)*dx
 width=H[V==0]*dx
 p=np.unravel_index(sep.argmin(),sep.shape)
 data.update(nrays=len(width),width=len(width)*dy,boundary_gap=int(v.min()-u.max()-1),projected=projected,
 euclidean=sep.min(),ml_closest=V[p]*dy,horizontal_closest=dx*H[p])
 assert sep.min()>=projected-1.e-9
 if len(width):
  assert width.min()>=sep.min()-1.e-9
  data.update(straight=width.min(),q25=np.quantile(width,.25),typical=np.median(width),extra=width.min()-projected)
 return data
def rows():
 tab=pd.read_csv(R/'data/sections.csv')
 for kernel in ['B40s','B60s']:
  for name,d in tab.groupby('archive'):
   v,(dx,dy,dz)=one(name,kernel)
   for a,b in zip(list(d.itertuples())[:-1],list(d.itertuples())[1:]):
    for h in range(max(a.h_first,b.h_first),min(a.h_last,b.h_last)+1):
     left,mid=limits(a,h);right,last=limits(b,h)
     # Adjacent manually delineated regions can have a deliberately excluded strip.
     assert mid<=right
     lo,lim,up,hi=np.ceil([left,mid,right,last]).astype(int)
     raw=v[lo:hi,:,h]
     for t in [350,700,1200]:
      xy=raw>t
      x=xy.copy();x[lim-lo:]=False
      y=xy.copy();y[:up-lo]=False
      x=clean(x,dx*dy);y=clean(y,dx*dy)
      touch_l=bool(x[lim-1-lo].any());touch_r=bool(y[up-lo].any())
      r=measure(x,y,dx,dy)
      yield dict(pair=a.code+'_'+b.code,kernel=kernel,threshold=t,h=h,cut=touch_l or touch_r,
       touch_left=touch_l,touch_right=touch_r,excluded_cells=up-lim,dx=dx,dy=dy,dh=dz,**r)
def main():
 a=pd.DataFrame(rows())
 save(a,'Z_clearance')
 out=[]
 for case,d in a.groupby(['pair','kernel','threshold']):
  for reject in (False,True):
   z=d[~d.cut]if reject else d
   c=z.dropna(subset=['straight'])
   o=dict(zip(['pair','kernel','threshold'],case))
   o.update(reject_cuts=reject,n=len(d),considered=len(z),nrays_present=len(c),score=len(c)>=5,
    unresolved_projected=int((z.projected==0).sum()),unresolved_euclidean=int((z.euclidean==0).sum()))
   for k in ['projected','euclidean','straight','q25','typical','width','extra']:
    o['min_'+k]=c[k].min()
    o['median_'+k]=c[k].median()
   out.append(o)
 b=pd.DataFrame(out);save(b,'Z_pairs')
 u=b.query('kernel=="B40s" and threshold==700 and reject_cuts==False')
 print(u[['pair','n','nrays_present','min_projected','min_euclidean','median_extra','median_straight','median_typical']].round(4).to_string(index=False))
 t=b[b.score].groupby(['kernel','threshold','reject_cuts']).agg(n=('pair','size'),median_extra=('median_extra','median')).reset_index()
 print(t.to_string(index=False))
 save(t,'Z_settings')
 pairs=u[u.score].pair.to_list()
 sub=a.query('kernel=="B40s" and threshold==700 and pair in @pairs').dropna(subset=['straight'])
 d=round(float(u[u.score].median_extra.median()),9)
 check=dict(Z1=bool(d>.6)if len(pairs)>=4 else None,n=len(pairs),median_extra_mm=d,
 Z2=bool((sub.extra>1.e-9).any()),strict=int((sub.extra>1.e-9).sum()),heights=len(sub),
 max_excess=sub.extra.max(),cuts=int(sub.cut.sum()))
 print(check)
 write('Z_score',check)
if __name__=='__main__':main()
