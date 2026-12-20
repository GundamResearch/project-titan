"""Six independent images of one referred sacral centrum from Suarez et al. (2021) Fig. 18A--F.
Silhouette compatibility tests in millimetres. Visual hulls are never tomographic segmentations.
"""
from functools import lru_cache
from pathlib import Path
from itertools import product
import hashlib,json,sys,os
import numpy as np,pandas as pd
from PIL import Image
from scipy import ndimage as ndi
from scipy.optimize import brentq
from sections import R,O,OUT,save,write
DATA=R/'data/source'
ax={'A':(0,1),'B':(0,1),'C':(1,2),'D':(0,2),'E':(0,2),'F':(1,2)}
PAIR=['AB','DE','CF']
@lru_cache(None)
def rgb():
 a=np.asarray(Image.open(DATA/'Suarez_2021_F18.png').convert('RGB'))
 meta=json.loads((DATA/'Suarez_2021_F18.json').read_bytes())
 assert hashlib.sha256(a).hexdigest()==meta['sha256_rgb']
 return a[:1600]
def bars():
 counts=[]
 for x,y in [(213,822),(150,1526)]:
  t=rgb()[y-17:y+17,x-68:x+68].max(-1)<104
  rows=t.sum(1);b=rows[rows>=.9*rows.max()]
  counts.append(int(np.median(b)))
 assert counts==[85,85]
 return counts
@lru_cache(None)
def raw(th=240):
 v=rgb().min(2)<th
 lab,n=ndi.label(v,np.ones((3,3)))
 objs=ndi.find_objects(lab)
 keep=sorted(np.where(np.bincount(lab.ravel())[1:]>100000)[0],key=lambda i:(objs[i][0].start>=810,objs[i][1].start))
 assert len(keep)==6
 a={};info=[]
 for letter,i in zip('ABCDEF',keep):
  h,w=objs[i];mask=lab[h,w]==i+1
  solid=ndi.binary_fill_holes(mask)
  a[letter]=solid
  info.append(dict(panel=letter,threshold=th,left=w.start,top=h.start,right_exclusive=w.stop,bottom_exclusive=h.stop,raw_px=mask.sum(),outer_px=solid.sum(),fill_px=solid.sum()-mask.sum()))
 return a,info
def oriented(th=240,variant='reference'):
 a,_=raw(th)
 # Return in (AP posterior+, ML anatomical right+, DV dorsal+) order, omitting the depth axis.
 masks=dict(A=a['A'],B=a['B'][:,::-1],C=a['C'].T[::-1,::-1],D=a['D'].T[:,::-1],E=a['E'].T[::-1,::-1],F=a['F'].T[:,::-1])
 def flip(letter,i):masks[letter]=np.flip(masks[letter],i)
 if variant=='reverse_lateral_polarity':
  for key in 'DE':flip(key,0)
 if variant=='flip_B':flip('B',1)
 if variant=='flip_C':flip('C',0)
 if variant=='flip_E':flip('E',0)
 return masks
def span(m):
 z=m.shape[1]-np.argmax(m,axis=1)-np.argmax(m[:,::-1],axis=1)
 return np.where(m.any(axis=1),z,0.)
def dimensions():
 data=[];box=[]
 for th in [190,240,252]:
  b=raw(th)[1];box+=b
  for bar in [84,85,86]:
   unit=10./bar
   for key,z in oriented(th).items():
    r,c=np.array(z.shape)*unit
    mid=span(z)[int(.25*len(z)):int(.65*len(z))].min()*unit if key in 'AB'else np.nan
    paper=92 if key in 'ABDE'else 77 if key=='C' else 88
    data.append(dict(panel=key,threshold=th,bar_px=bar,dimension='AP'if key in 'ABDE'else'ML',published_mm=paper,span_mm=r,residual_mm=r-paper,other_mm=c,waist_mm=mid,waist_residual=mid-47,outer_mm2=z.sum()*unit**2))
 d=pd.DataFrame(data);save(d,'T_scales');save(pd.DataFrame(box),'T_masks')
 print(d.query('bar_px==85 and threshold==240')[['panel','span_mm','published_mm','residual_mm','waist_mm']].round(4).to_string(index=False))
def planes(pitch=.5,variant='reference',th=240,bar=85):
 d=oriented(th,variant)
 n=int(np.ceil(56./pitch));axis=(np.arange(-n,n)+.5)*pitch
 out={}
 for key,x in d.items():
  h,w=x.shape
  shift={'A':(-1.,1.),'B':(1.,-1.),'D':(-1.,-1.),'E':(1.,1.),'C':(1.,-1.),'F':(-1.,1.)}
  v=shift[key] if variant.startswith('shift') else (0.,0.)
  scale=-1. if variant.endswith('minus')else 1.
  i=np.floor((axis+v[0]*scale)*(bar/10.)+h/2).astype(int)
  j=np.floor((axis+v[1]*scale)*(bar/10.)+w/2).astype(int)
  m=x[np.clip(i,0,h-1)[:,None],np.clip(j,0,w-1)[None,:]]
  m&=((i>=0)&(i<h))[:,None]&((j>=0)&(j<w))[None,:]
  if variant in ['dilate','erode']:
   m=(ndi.distance_transform_edt(~m)*pitch<=.75)if variant=='dilate' else (ndi.distance_transform_edt(m)*pitch>.75)
  out[key]=m
 return out,axis
def overlap(x,y):
 common=(x&y).sum()
 return dict(iou=common/(x|y).sum(),coverage=common/y.sum(),precision=common/x.sum())
def intersect(p,kind='four',omit='',volume=False):
 def family(pair):
  k=[p[j]for j in pair if j!=omit]
  if not k:return None
  return np.logical_or.reduce(k) if kind.startswith('outer')else np.logical_and.reduce(k)
 A,D,F=[family(pair)for pair in PAIR]
 if kind.endswith('four'):F=None
 n=len(A)
 if F is None:
  a=D.any(1);d=A.any(1)
  # The product gives the exact number of occupied samples, and projected silhouettes.
  count=int(A.sum(1)@D.sum(1));x=A&a[:,None];y=D&d[:,None]
  z=None
  v=(x[:,:,None]&y[:,None,:]) if volume else None
 else:
  # Use Boolean products to avoid allocating a dense 3-D block during sweeps.
  x=A&((D.astype('f')@F.astype('f').T)>0.)
  y=D&((A.astype('f')@F.astype('f'))>0.)
  z=F&((A.astype('f').T@D.astype('f'))>0.)
  count=int(np.rint(np.sum((A.astype(float)@F.astype(float))*D)))
  v=(x[:,:,None]&y[:,None,:]&z[None,:,:]) if volume else None
 if volume:assert v.sum()==count
 preds={k:w for pair,w in zip(PAIR,[x,y,z])for k in pair if w is not None}
 return count,preds,v
def plans():
 for pitch in [1.,.5,.25,.125]:yield pitch,'reference',240,85
 for tag in ['reverse_lateral_polarity','flip_B','flip_C','flip_E','shift_plus','shift_minus','dilate','erode']:yield .5,tag,240,85
 for th in [190,252]:yield .5,'reference',th,85
 for bar in [84,86]:yield .5,'reference',240,bar
def measure():
 assert bars()==[85,85];dimensions()
 summary=[];views=[];pairs=[]
 for pitch,tag,th,bar in plans():
  p,x=planes(pitch,tag,th,bar)
  row=dict(pitch=pitch,variant=tag,threshold=th,bar=bar)
  for k,m in PAIR:pairs.append(dict(**row,pair=k+m,**overlap(p[k],p[m])))
  for kind in ['four','six','outer_four','outer_six']:
   n,a,_=intersect(p,kind)
   b=a['A'];dv=a['D'].any(0).sum()*pitch
   first=np.where(b.any(1))[0]
   summary.append(dict(**row,kind=kind,vol_ml=n*pitch**3/1000,AP_mm=(first[-1]-first[0]+1)*pitch,ML_mm=b.any(0).sum()*pitch,DV_mm=dv,mean_iou=np.mean([overlap(a[k],p[k])['iou']for k in a])))
   for k in a:
    views.append(dict(**row,kind=kind,view=k,withheld=False,**overlap(a[k],p[k])))
    if pitch==.5 and tag=='reference' and th==240 and bar==85:
     _,u,_=intersect(p,kind,k)
     views.append(dict(**row,kind=kind,view=k,withheld=True,**overlap(u[k],p[k])))
 d=pd.DataFrame(summary);v=pd.DataFrame(views);a=pd.DataFrame(pairs)
 save(d,'T_hulls');save(a,'T_pairs');save(v,'T_views')
 print(d.query("variant=='reference' and bar==85 and threshold==240 and pitch==.5").round(5).to_string(index=False))
 print(a.query("variant=='reference' and bar==85 and threshold==240 and pitch==.5").round(4).to_string(index=False))
 print(v.query("withheld==True").groupby('kind').iou.agg(['mean','min','max']).round(4))
if __name__=='__main__':measure()
