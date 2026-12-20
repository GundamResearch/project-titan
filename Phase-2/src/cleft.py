"""Z follow-up. Correct a two-fragment separation artifact at YPM 57100 Q1-Q2.
Distances between *closed* threshold voxels, no smoothed surfaces and no claimed tissue.
"""
import numpy as np,pandas as pd
from scipy.ndimage import label,generate_binary_structure,binary_erosion,distance_transform_edt,maximum_filter
from scipy.spatial import cKDTree
from sections import R,O,cut,frame,one,save,write,score
lo=np.array([0,228,65])
hi=np.array([165,288,145])
slab=tuple(slice(x,y)for x,y in zip(lo,hi))
def isolate(s,t,k=3):
 # Select components at or below 700. For stronger erosion keep the component ID
 # inherited from 700, avoiding a switch to a different fracture fragment.
 a,n=label(s>min(t,700),generate_binary_structure(3,k))
 counts=np.bincount(a.ravel());counts[0]=0
 first=np.argsort(-counts)[0:2]
 m=[(a==i)&(s>t)for i in first]
 m.sort(key=lambda v:np.where(v)[0].mean())
 assert np.where(m[0])[0].mean()<65 and np.where(m[1])[0].mean()>100
 return m
def pairs(x,y,d):
 u=np.where(x.any(0))[0];v=np.where(y.any(0))[0]
 if not len(u)or not len(v):return
 a=len(x)-1-np.argmax(x[::-1,u],axis=0)
 b=np.argmax(y[:,v],axis=0)
 gap=b[None,:]-a[:,None]-1
 ml=abs(v[None,:]-u[:,None])
 # All common rays point to the right. Euclidean uses all occupied pixels,
 # including any overlap of the AP projections at different transverse coordinates.
 ray=gap[ml==0]*d[0]
 assert all(ray>=0)
 c=np.argwhere(x);e=np.argwhere(y)
 delta=abs(c[:,None,:]-e[None,:,:])-1
 eu=np.linalg.norm(np.maximum(delta,0)*d[:2],axis=2).min()
 view=gap.min()*d[0]
 assert eu>=view-1.e-8 and (not len(ray)or eu<=ray.min()+1.e-8)
 return dict(signed_projection=view,projected=max(view,0.),euclidean=eu,common=len(ray),xmax=int(a.max()),ymin=int(b.min()),
  straight=ray.min()if len(ray)else np.nan,median_ray=np.median(ray)if len(ray)else np.nan,extra=ray.min()-max(view,0.)if len(ray)else np.nan)
def closest(x,y,d,verify=False):
 m,n=[np.argwhere(w&~binary_erosion(w))for w in (x,y)]
 a,b=cKDTree(m*d),cKDTree(n*d)
 distance,j=b.query(m*d)
 i=int(distance.argmin())
 upper=np.linalg.norm(np.maximum(abs(m[i]-n[j[i]])-1,0)*d)
 eligible=a.sparse_distance_matrix(b,float(upper+np.linalg.norm(d)+1.e-9),output_type='coo_matrix')
 p,q=m[eligible.row],n[eligible.col]
 r=np.linalg.norm(np.maximum(abs(p-q)-1,0)*d,axis=1)
 at=np.where(abs(r-r.min())<1.e-10)[0]
 one=at[np.lexsort((q[at,2],p[at,2],q[at,1],p[at,1],q[at,0],p[at,0]))[0]]
 if verify:
  # Independent half-cell lattice. The closest endpoints occur on integer multiples of d/2.
  def close(mask):
   ar=np.zeros(2*np.array(mask.shape)+1,dtype='u1')
   ar[1::2,1::2,1::2]=mask
   return maximum_filter(ar,size=3,mode='constant')!=0
  check=distance_transform_edt(~close(x),sampling=d/2.)[close(y)].min()
  assert abs(check-r.min())<1.e-9
 return dict(center_mm=distance.min(),clear_mm=r.min(),tested=r.size,tied=len(at),
 **{'p'+str(k):i for k,i in enumerate(p[one]+lo)},**{'q'+str(k):i for k,i in enumerate(q[one]+lo)})
def remeasure():
 rows=[];spans=[];components=[]
 for ker in ['B40s','B60s']:
  v,d=one('sacrum',ker);s=np.array(v[slab])
  for th in [-500,-100,0,350,700,1200]:
   for k in [1,3]:
    b,n=label(s>th,generate_binary_structure(3,k))
    size=np.sort(np.bincount(b.ravel())[1:])[::-1]
    components.append(dict(kernel=ker,threshold=th,neighbors=[0,6,18,26][k],components=n,large=(size>=2000).sum(),
        first=size[0],second=size[1]if len(size)>1 else 0,third=size[2]if len(size)>2 else 0))
   if th<0:continue
   for k in [1,3]:
    x,y=isolate(s,th,k)
    z=dict(kernel=ker,threshold=th,adjacency=6 if k==1 else 26)
    # The outer edge of the slab catches a fragment close to the far side of Q2.
    # Mask it out for an inward-only challenge. Preserve all facing surfaces.
    x1=x.copy();x1[:54]=False
    y1=y.copy();y1[120:]=False
    f=closest(x,y,d,k==3 and th==700)
    test=closest(x1,y1,d)
    assert abs(f['clear_mm']-test['clear_mm'])<1.e-9
    spans.append(dict(**z,left=x.sum(),right=y.sum(),inward_check=test['clear_mm'],**f))
    for h in range(x.shape[-1]):
     point=pairs(x[:,:,h],y[:,:,h],d)
     if point:rows.append(dict(**z,h=h+lo[2],**point))
 return pd.DataFrame(rows),pd.DataFrame(spans),pd.DataFrame(components)
def audit():
 a=pd.read_csv(R/'data/sections.csv')
 inp=pd.read_csv(O/'CT_planes.csv').query('run==0').copy()
 out=[]
 for name,k in a.groupby('archive'):
  v,d=one(name,'B40s')
  for t in k.itertuples():
   f=frame(t,v,d,700)
   for j,h in enumerate(np.linspace(t.h_first,t.h_last,9)):
    r,near=cut(t,h,v,d,f,700,.1,'audit')
    out.append(dict(code=t.code,plane=j+1,margin_index=near,prior_valid=r['valid'],check_I=r['I_mm4']))
 b=inp.merge(pd.DataFrame(out),on=['code','plane'])
 assert len(b)==81 and (b.valid==b.prior_valid).all()
 assert np.allclose(b.I_mm4,b.check_I,rtol=1.e-9,atol=0)
 save(b[['code','plane','h','valid','margin_index','check_I']],'Z_oblique')
 for gap in [0.,1.,2.,3.,5.]:
  s=b.copy();s['valid']=s.valid&(s.margin_index>=gap)
  yield dict(distance_index=gap,**score(s))
def main():
 a,b,d=remeasure()
 for t,stem in zip([a,b,d],['resolved','minimum','components']):save(t,'Z_'+stem)
 c=a.query('kernel=="B40s" and threshold==700 and adjacency==26')
 w=c.query('113<=h<=143')
 score0=pd.read_csv(O/'Z_pairs.csv').query('kernel=="B40s" and threshold==700 and reject_cuts==False').copy()
 score0.loc[score0.pair=='Q1_Q2','median_extra']=w.extra.median()
 s=pd.DataFrame(audit());save(s,'Z_oblique_effect')
 orig=pd.read_csv(O/'Z_clearance.csv').query('kernel=="B40s" and threshold==700 and pair=="Q1_Q2"')
 m=orig[['h','cut','projected','euclidean','straight']].merge(w,on='h',suffixes=('_split',''))
 save(m,'Z_before_after')
 record=dict(in_window=len(w),apparent_zero=int((m.euclidean_split==0).sum()),resolved_zero=int((m.euclidean==0).sum()),minimum_section=w.euclidean.min(),
   silhouettes_overlap=int((c.signed_projection<0).sum()),silhouettes_touch=int((c.signed_projection==0).sum()),
   minimum_signed=c.signed_projection.min(),n_sections=len(c),minimum_3D=b.query('kernel=="B40s" and threshold==700 and adjacency==26').clear_mm.item(),
   n_ray=int(w.straight.notna().sum()),corrected_Q12=w.extra.median(),corrected_median=score0.median_extra.median(),Z1=bool(score0.median_extra.median()>.6000000001),
   min_retained_margin=pd.read_csv(O/'Z_oblique.csv').query('valid').margin_index.min())
 print(record);write('Z_correction',record)
 print(b.query('adjacency==26')[['kernel','threshold','center_mm','clear_mm','p0','p1','p2','q0','q1','q2']].round(5).to_string(index=False))
 print(s[['distance_index','n_spines','n_planes','rect_over_I','ellipse_over_I','B1','B2']].round(5).to_string(index=False))
if __name__=='__main__':main()
