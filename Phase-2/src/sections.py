"""Calibrated sections through a separate fossil CT scan. Lengths in millimetres."""
from pathlib import Path
import sys,json,os,itertools
import numpy as np,pandas as pd
from scipy.ndimage import map_coordinates,label,find_objects
from scipy.stats import theilslopes
from volume import R,OUT
from PIL import Image,ImageDraw
O=OUT/'results'
def save(df,name):df.to_csv(O/(name+'.csv'),index=False,float_format='%.12g',lineterminator='\n')
def write(name,info):(O/(name+'.json')).write_text(json.dumps(info,indent=2,allow_nan=False,default=lambda x:x.item()),encoding='utf8')
def one(part,kernel):
 base=OUT if kernel=='B40s' else OUT/'work/kernel60'
 info=json.loads((base/'results'/('dicom_'+part+'.json')).read_bytes())
 assert info['kernel']==kernel
 a=np.load(base/'work/ct'/(part+'.npy'),mmap_mode='r')
 if part=='sacrum':a=a.transpose(0,2,1)
 return a,np.array(info['spacing_zyx_mm'])
def interp(t,h,a,b):
 return a+(h-t.axis_h_a)*(b-a)/(t.axis_h_b-t.axis_h_a)
def limits(t,h):
 return interp(t,h,t.z_min_a,t.z_min_b),interp(t,h,t.z_max_a,t.z_max_b)
def unit(x):return x/np.linalg.norm(x)
def frame(t,v,d,th):
 loc=[]
 for h in np.arange(t.h_first,t.h_last+1):
  a,b=limits(t,h)
  z,y=np.where(v[int(a):int(b),185:355,h]>th)
  if len(y)>10:loc.append((h,np.median(y)+185))
 h,y=np.array(loc).T
 m,ic,*_=theilslopes(y,h,method='joint')
 direction=unit(d*np.array([(t.axis_z_b-t.axis_z_a)/(t.axis_h_b-t.axis_h_a),m,1]))
 eAP=unit(np.array([1.,0,0])-direction[0]*direction)
 eML=np.cross(direction,eAP)
 return direction,eAP,eML,m,ic
def keep_large(mask,spacing):
 lab,n=label(mask,np.ones((3,3)))
 size=np.bincount(lab.ravel())*spacing**2
 ok=size>=.30;ok[0]=False
 return ok[lab]
def moment(u,dy):
 mu=np.average(u,weights=dy)
 return np.sum(dy*((u-mu)**2+1/12))
def cut(t,h,v,d,f,th=700,step=.1,record=False):
 direction,eAP,eML,m,ic=f
 p=d*[interp(t,h,t.axis_z_a,t.axis_z_b),m*h+ic,h]
 W=int(np.ceil(36/step));H=int(np.ceil(13/step))
 u=np.arange(-W,W+1)*step
 w=np.arange(-H,H+1)*step
 def get(ax,bx):
  pts=(p[:,None,None]+ax[:,None,None]*u[None,None,:]+bx[:,None,None]*w[None,:,None])/d[:,None,None]
  z,y,hh=pts
  l,r=limits(t,hh)
  box=(z>=l)&(z<r)
  gray=map_coordinates(v,pts,order=1,cval=-1024,prefilter=False)
  raw=keep_large(box&(gray>th),step)
  return raw,z,l,r,gray
 raw,*_=get(eAP,eML)
 yy,xx=np.where(raw)
 if len(xx)<100:raise RuntimeError((t.code,h,th))
 ev=np.linalg.eigh(np.cov(xx,yy))[1][:,1]
 if ev[0]<0:ev=-ev
 a,b=ev
 ap=eAP*a+eML*b
 ml=eML*a-eAP*b
 raw,z,l,r,gray=get(ap,ml)
 iy,ix=np.where(raw)
 il,ir=ix.min(),ix.max()
 u0=np.arange(il,ir+1)
 occ=raw.any(axis=0)
 j=np.where(occ)[0]
 bottom=np.argmax(raw[:,j],axis=0)
 top=2*H-np.argmax(raw[::-1,j],axis=0)
 w0=np.interp(u0,j,bottom);w1=np.interp(u0,j,top)
 thickness=(w1-w0+1.)
 length=len(u0)*step;breadth=(iy.max()-iy.min()+1)*step
 I=moment(u0,thickness)*step**4
 iraw=((ix-ix.mean())**2+1/12).sum()*step**4
 area=sum(thickness)*step**2
 rect=breadth*length**3/12
 ellipse=rect*(3*np.pi/16)
 gaps=np.diff(j)-1;g=gaps.max(initial=0)/len(u0)
 near=np.minimum(z-l,r-z)[raw]
 # Within half a sampling cell (in stack index coordinates) flags truncation.
 clipped=(near.min()<.10 or il==0 or ir==2*W or iy.min()==0 or iy.max()==2*H)
 valid=bool(g<=.20 and not clipped)
 row=dict(code=t.code,h=h,threshold=th,pixel_mm=step,axial_pos_mm=h*d[2]/direction[2],axis_z=direction[0],axis_y=direction[1],axis_h=direction[2],roll_rad=np.arctan2(b,a),
    ap_mm=length,ml_mm=breadth,raw_area_mm2=raw.sum()*step**2,area_mm2=area,raw_I_mm4=iraw,I_mm4=I,rect_I_mm4=rect,ellipse_I_mm4=ellipse,section_shape=I/rect,
    rect_over_I=rect/I,ellipse_over_I=ellipse/I,rect_abs_log=abs(np.log(rect/I)),ellipse_abs_log=abs(np.log(ellipse/I)),
    raw_fraction=iraw/I,raw_rect_over_I=rect/iraw,max_gap=g,missing_fraction=1-len(j)/len(u0),clipped=bool(clipped),valid=valid)
 extra=None
 if record=='audit':return row,float(near.min())
 if record:
  img=np.zeros(raw.shape+(3,),dtype=np.uint8)
  img[:]=[15,43,51]
  inside=((np.arange(2*H+1)[:,None]>=np.rint(w0))&(np.arange(2*H+1)[:,None]<=np.rint(w1)))
  img[:,u0]+=inside[:,:,None]*np.uint8([225,100,36])
  img[raw]=np.uint8([212,237,226])
  extra=(Image.fromarray(img),dict(center_mm=p,ap=ap,ml=ml,u_mm=u[u0],left_mm=(w0-H-.5)*step,right_mm=(w1-H+.5)*step))
 return row,extra
def analyse(part,kernel,th=700,step=.1,vis=False):
 data=pd.read_csv(R/'data/sections.csv')
 v,d=one(part,kernel)
 output=[];profiles={}
 for t in data[data.archive==part].itertuples():
  f=frame(t,v,d,th)
  if vis:im=Image.new('RGB',(3*440,3*180),'#f9f6ef');pen=ImageDraw.Draw(im)
  for k,h in enumerate(np.linspace(t.h_first,t.h_last,9)):
   row,extra=cut(t,h,v,d,f,th,step,vis)
   row.update(kernel=kernel,plane=k+1)
   output.append(row)
   if vis:
    x=(k%3)*440;y=(k//3)*180
    im.paste(extra[0].resize((438,152)),(x,y+20))
    pen.text((x+5,y+4),f"{t.code} {k+1}   {'retained' if row['valid'] else 'excluded'}    {row['ap_mm']:.1f} x {row['ml_mm']:.1f} mm",fill='#133842')
    for j,item in extra[1].items():profiles[t.code+'_'+str(k+1)+'_'+j]=item
  if vis:im.save(OUT/'work/ct'/(t.code+'.png'))
 if vis:np.savez_compressed(O/('profiles_'+part+'.npz'),**profiles)
 return output
def summarise(df):
 tab=[]
 for c,s in df.groupby('code'):
  sub=s[s.valid].copy()
  b=sub.ml_mm.median()
  sub['rect_median_b_abs_log']=np.abs(np.log(sub.rect_over_I*b/sub.ml_mm))
  sub['ellipse_median_b_abs_log']=np.abs(np.log(sub.ellipse_over_I*b/sub.ml_mm))
  sub['raw_rect_abs_log']=np.abs(np.log(sub.raw_rect_over_I))
  sub['raw_ellipse_abs_log']=np.abs(np.log(sub.raw_rect_over_I*3*np.pi/16))
  measures=['ap_mm','ml_mm','I_mm4','section_shape','rect_over_I','ellipse_over_I','rect_abs_log','ellipse_abs_log','rect_median_b_abs_log','ellipse_median_b_abs_log','raw_fraction','raw_rect_over_I','raw_rect_abs_log','raw_ellipse_abs_log']
  tab.append(dict(code=c,n=len(sub),eligible=len(sub)>=3,**sub[measures].median().to_dict()))
 d=pd.DataFrame(tab)
 return d
def score(df):
 d=summarise(df)
 z=d[d.eligible]
 out=z.select_dtypes('number').median().drop('n').to_dict()
 out.update(n_spines=len(z),n_planes=int(z.n.sum()),B1=(out['rect_over_I']>1.5) if len(z)>=3 else None,B2=(out['ellipse_abs_log']<out['rect_abs_log'])if len(z)>=3 else None)
 return out
def main():
 parts=['D9-D12_S1','sacrum']
 cases=[('B40s',700,.1),('B40s',350,.1),('B40s',1200,.1),('B60s',700,.1),('B60s',350,.1),('B60s',1200,.1),('B40s',700,.2),('B40s',700,.05)]
 tabs=[];sc=[];summ=[]
 for n,(k,th,step)in enumerate(cases):
  data=pd.DataFrame(sum([analyse(part,k,th,step,n==0) for part in parts],[]))
  data['run']=n;tabs.append(data)
  t=summarise(data);t['run']=n;summ.append(t)
  for sel,s in [('all',data),('P',data[data.code.str.startswith('P')]),('Q',data[data.code.str.startswith('Q')])]:
   sc.append(dict(run=n,group=sel,kernel=k,threshold=th,step=step,**score(s)))
  print(n,k,th,step,sc[-3]['n_planes'],round(sc[-3]['rect_over_I'],3),sc[-3]['B1'],sc[-3]['B2'],flush=True)
  if n==0:
   print(t[['code','n','rect_over_I','ellipse_over_I','raw_fraction']].round(3).to_string(index=False),flush=True)
   write('CT_primary',score(data))
 save(pd.concat(tabs),'CT_planes');save(pd.concat(summ),'CT_codes');save(pd.DataFrame(sc),'CT_score')
if __name__=='__main__':main()

