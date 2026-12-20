"""Visualize public surfaces in local inspection only. Axes in the source files are ML, AP, DV."""
from m3_cut import *
def trans(t):
 c=t.bounds.mean(axis=0);c[2]=t.bounds[0,2]
 return (t.vertices-c)/t.extents[2]
def check():
 w=424;h=242
 im=Image.new('RGB',(w*4,h*7),'#e8e6df')
 for i,(n,code,t)in enumerate(objects()):
  if not (t.is_watertight and t.is_winding_consistent):print(code,t.is_watertight,t.is_winding_consistent)
  s=trans(t)
  point=Image.new('RGB',(w-1,h-1),'#102c37')
  d=ImageDraw.Draw(point,'RGBA')
  for j in range(2):
   start=100+200*j
   u=210*s[:,j]+start
   z=230-210*s[:,2]
   d.point([(int(a),int(b))for a,b in zip(u,z)if 1<=a-200*j<200],fill='#e1ece0')
  for j in range(1,10):
   z=230-21*j
   d.line((0,z,w,z),fill=(254,162,37,112));d.text((w-22,z-7),str(j*10),fill='#ffb456')
  d.text((4,1),f'{i+1:02d}   {n}   {code}',fill='#53f4da')
  im.paste(point,(i%4*w,i//4*h))
 im.save(QA/'m3_guides.png')
if __name__=='__main__':check()

