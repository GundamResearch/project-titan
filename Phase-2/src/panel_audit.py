"""Optional independent illustration audit. Images are read locally from the museum PDF.
The traced seam is a modeling partition and is deliberately not treated as a printed contour.
"""
import sys,hashlib
from pathlib import Path
import numpy as np,pandas as pd
from sections import R,OUT,O,save,write
from scipy.ndimage import maximum_filter,distance_transform_edt
from scipy.stats import theilslopes
import pypdfium2 as pdf
def panel(doc,p,rect):
 page=doc[p-1]
 obj,=list(page.get_objects(filter=[3]))
 im=obj.get_bitmap().to_pil().convert('L')
 assert im.size==(2560,3295)
 x,y,w,h=rect
 return np.asarray(im.crop((x,y,x+w,y+h)))<100
def widths(mask):
 test=[]
 for radius,slope,c in [(145,.63,395),(126,.65,410),(164,.65,410)]:
  for top,bottom in [(200,724),(265,610),(315,560)]:
   q=[]
   for y in range(top,bottom+1):
    row=np.nonzero(mask[y])[0];row=row[np.abs(row-(c+slope*y))<radius]
    if len(row)>2:q.append((y,row.min(),row.max()))
   a=np.asarray(q)
   width=a[:,2]-a[:,1]+1
   mid=a[:,1:].mean(1)
   m,b=np.polyfit(a[:,0],mid,1)
   th=np.arctan(m)
   mt=theilslopes(mid,a[:,0]).slope
   for length in [288,284,292]:
    fac=100./length
    test.append(dict(radius_px=radius,start_y=top,stop_y=bottom,bar_pixels=length,n=len(a),slope=m,x0=b,sheet_angle_deg=np.rad2deg(th),theil_deg=np.degrees(np.arctan(mt)),ap_mm=np.median(width)*fac,p10_mm=np.quantile(width,.1)*fac,p90_mm=np.quantile(width,.9)*fac,perpendicular_mm=np.median(width)*fac*np.cos(th),rms_px=np.std(mid-m*a[:,0])))
 return pd.DataFrame(test)
def check(raw):
 doc=pdf.PdfDocument(raw)
 expected='95ea5575db747f5cedc2018bf5e123b44dcaa1e4e842701812ea50c05f7b009f'
 assert hashlib.sha256(Path(raw).read_bytes()).hexdigest()==expected
 d=R/'data'
 fields=pd.read_csv(d/'panels.csv')
 rows=[];bounds=[]
 for t in fields.itertuples():
  mask=panel(doc,t.pdf_page,[t.crop_left_px,t.crop_top_px,t.crop_width_px,t.crop_height_px])
  bar=t.bar_end_px-t.bar_start_px
  L=(t.base_y_px-t.tip_y_px)*t.mm/bar
  rows.append(dict(specimen=t.label,plate_height_mm=L,text_mm=t.published_mm,relative_difference=L/t.published_mm-1,mm_per_px=t.mm/bar))
  if t.label=='2A-4':continue
  table=pd.read_csv(d/(t.label.replace('-','')+'.csv'))
  dist=distance_transform_edt(~mask)
  for _,v in table.iterrows():
   y=int(v.y_px)
   for k,x in v.iloc[1:].dropna().items():
    if 'inner'in k and 230<=y<=592:continue
    x=int(x)
    bounds.append(dict(panel=t.label,edge=k,y=y,x=x,closest_ink_px=dist[y,x],closest_ink_mm=dist[y,x]*t.mm/bar))
 a=pd.DataFrame(rows)
 b=pd.DataFrame(bounds);s=widths(panel(doc,28,(500,1410,1450,1480)))
 print(a.round(5).to_string(index=False))
 print(s.iloc[0].round(5).to_dict())
 print(b.groupby('panel').closest_ink_mm.agg(['size','median','max']))
 save(a,'Illustration_scale');save(b,'Illustration_marks');save(s,'Illustration_slope')
 print(b.sort_values('closest_ink_px').tail(3).to_string(index=False))
if __name__=='__main__':check(Path(sys.argv[1])if len(sys.argv)>1 else R/'work/search/harris1998.pdf')
