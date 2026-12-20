"""Manual point residuals in two photographs and an illustration of NHMUK PV R 1828.
The purpose is to test image registration precision. No pose, strain or 3D clearance reconstruction.
"""
from PIL import Image,ImageDraw,ImageFont
from pathlib import Path
import numpy as np,pandas as pd
import os,sys
from sections import R,O,save,write
data=R/'data'
E=R/'evidence'
C=R/'work/search'
Q=R/'work/qa'
def overlay(d):
 from pypdf import PdfReader
 f=next(iter(PdfReader(C/'naish07.pdf').pages[10].images)).image
 f.save(Q/'nm_original.png')
 for k,p,z in [('jones',C/'r1828_3.jpg',.70),('plate',C/'r1828_4.jpg',.86),('naish',Q/'nm_original.png',2.)]:
  a=Image.open(p).convert('RGB')
  if k=='naish':a=a.crop((0,0,290,580))
  a=a.resize(tuple(int(t*z)for t in a.size))
  b=ImageDraw.Draw(a)
  for i,v in d.iterrows():
   x,y=v[k+'_x']*z,v[k+'_y']*z
   if not np.isfinite(x+y):continue
   b.ellipse((x-3,y-3,x+3,y+3),outline='#ff5300',width=2)
   b.text((x+4,y-7),str(i+1),font=ImageFont.truetype("C:/Windows/Fonts/arialbd.ttf",14),fill='#14f5f0',stroke_width=2,stroke_fill='#000000')
  a.save(Q/('read_'+k+'.png'))
if __name__=='__main__'and '--overlay'in sys.argv:overlay(pd.read_csv(data/'R1828_landmarks.csv'))

def predict(x,y,z,kind):
 if kind=='similarity':
  xc=x.mean(0);yc=y.mean(0)
  a=x-xc;b=y-yc
  u,s,vt=np.linalg.svd(a.T@b);r=u@vt
  assert np.linalg.det(r)>0
  return (z-xc)@r*s.sum()/np.sum(a*a)+yc
 if kind=='affine':
  return np.r_[z,1]@np.linalg.lstsq(np.c_[x,np.ones(len(x))],y,rcond=None)[0]
 raise ValueError(kind)
def run():
 d=pd.read_csv(data/'R1828_landmarks.csv')
 assert len(d)==23 and d.mark.nunique()==23
 rows=[]
 for a in ('jones','plate'):
  for sample in ('all','comparable','fracture_margin'):
   use=d if sample=='all'else d.dropna()
   if sample=='fracture_margin':use=use[use.part.isin(['fracture','margin'])]
   use=use.dropna(subset=[a+'_x']).reset_index(drop=True)
   if a=='plate'and sample=='all':continue
   x=use[[a+'_x',a+'_y']].to_numpy()
   y=use[['naish_x','naish_y']].to_numpy()
   for kind in ('similarity','affine'):
    for j,r in use.iterrows():
     keep=np.arange(len(x))!=j
     p=predict(x[keep],y[keep],x[j],kind)
     err=np.linalg.norm(p-y[j])
     rows.append(dict(source=a,fit=kind,set=sample,n_fit=sum(keep),left_out=r.mark,
      predicted_x=p[0],predicted_y=p[1],error_px=err,projected_error_mm=err*200/165))
 h=pd.DataFrame(rows)
 m=h.groupby(['source','set','fit','n_fit']).agg(median_px=('error_px','median'),maximum_px=('error_px','max'),
  median_proj_mm=('projected_error_mm','median'),rms_px=('error_px',lambda u:np.sqrt(np.mean(u*u)))).reset_index()
 print(m.round(3).to_string(index=False))
 for b,n in [(h,'registration'),(m,'summary')]:
  b.to_csv(E/('R1828_'+n+'.csv'),index=False,float_format='%.10g',lineterminator='\n')
if __name__=='__main__':run()

