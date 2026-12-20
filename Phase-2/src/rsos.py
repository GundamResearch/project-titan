"""Recover independently auditable vector points, line slopes and table coefficients
from the open licensed version of Molnar et al. 2015, Royal Society Open Science.
Figure 6 and Table 5. Never reassign a specimen using fit quality.
"""
from pathlib import Path
import numpy as np,pandas as pd
import pypdfium2 as pdf,pypdfium2.raw as z,ctypes as ct
import xml.etree.ElementTree as ET
import sys,hashlib
from sections import R,save
def vec(o):
 n=z.FPDFPath_CountSegments(o);m=o.get_matrix()
 x=ct.c_float();y=ct.c_float();v=[]
 for i in range(n):
  s=z.FPDFPath_GetPathSegment(o,i);assert z.FPDFPathSegment_GetPoint(s,x,y)
  v.append(m.on_point(x.value,y.value))
 return np.array(v)
def color(o):
 ar=[ct.c_uint()for _ in range(4)]
 z.FPDFPageObj_GetStrokeColor(o,*ar);return ''.join('%02x'%t.value for t in ar[:3])
def extract(file,xml):
 print('Fig 6 source',hashlib.sha256(file.read_bytes()).hexdigest())
 a=pdf.PdfDocument(file)
 p=a[13]
 r=[o for o in p.get_objects() if o.type==2]
 assert len(r)==443
 colours=['a21d22','4159a8','f89821','118e46','c2996b','1b5f78']
 labels=['whole','skin','viscera','ribs','osteoderms','epaxial']
 tick=lambda i:vec(r[i])[0]
 pts=[];lines=[]
 for i,o in enumerate(r):
  v=vec(o);b=len(v)
  if b not in [13,6]:continue
  xy=(v.min(axis=0)+v.max(axis=0))/2
  if xy[1]<440:continue
  sample=1 if xy[1]>580 else 2
  col=int(np.searchsorted([212.,333.],xy[0]))
  mat=labels[colours.index(color(o))]
  if sample==1:
   ix=[366,275,202][col]
   x=tick(ix)[0];x1=tick(ix+4)[0];xval=100.
   y=tick(372)[1]+tick(ix)[1]-tick(366)[1];ym=2./(tick(376)[1]-tick(372)[1]);yval=0.
  else:
   ix=[8,19,27][col]
   x=tick(ix)[0];x1=tick(ix+5)[0];xval=80.
   y=tick(15)[1];ym=1./(tick(17)[1]-tick(15)[1]);yval=.5
  xm=(80. if sample==1 else 100.)/(x1-x)
  key=dict(specimen=sample,direction=['extension','lateral','ventral'][col],stage=mat,path=i)
  if b==13:
   angle=(xy[0]-x)*xm+xval
   pts.append(dict(**key,angle_deg=angle,deflection_deg=180-angle,moment_Nm=(xy[1]-y)*ym+yval))
  else:
   m=(v[:,1]-y)*ym+yval
   coeff=np.polyfit(180.-(v[:,0]-x)*xm-xval,m,1)
   lines.append(dict(**key,plotted_Nm_deg=coeff[0],xzero_plot_deg=-coeff[1]/coeff[0]))
 pts=pd.DataFrame(pts);lines=pd.DataFrame(lines)
 assert len(lines)==36 and min(lines.plotted_Nm_deg)>0
 tb=next(t for t in ET.parse(xml).iter('table-wrap')if t.get('id','').endswith('TB5'))
 rec=[]
 for stage,row in zip(['whole','skin','viscera','ribs','accessory','paravertebral','epaxial'],list(tb.iter('tr'))[2:]):
  c=[float(''.join(s.itertext()))for s in list(row)[1:]]
  for j,d in enumerate(['extension','lateral','ventral']):
   rec.append(dict(direction=d,stage=stage,mass_kg=c[0],quoted_Nm_deg=c[1+2*j],xzero_quoted=c[2+2*j]))
 return pts,lines,pd.DataFrame(rec)
def main():
 src=R/'work/search' if len(sys.argv)==1 else Path(sys.argv[1])
 dest=R/'data' if len(sys.argv)<=2 else Path(sys.argv[2])
 for t,k in zip(extract(src/'mol15.pdf',src/'mol2.xml'),['fig6_points','fig6_lines','table5']):
  t.to_csv(dest/('RSOS_'+k+'.csv'),index=False,float_format='%.12g',lineterminator='\n')
  print(k,len(t))
if __name__=='__main__':main()
