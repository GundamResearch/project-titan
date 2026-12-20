from volume import *
from PIL import ImageFont
def sections(part,drange,trans=(130,395),axis=2,limits=(250,2860),range0=None,zoom=1):
 v,d=load(part)
 n=len(drange);a,b=trans;u0,u1=(0,len(v))if range0 is None else range0
 w=int((u1-u0)*d[0]/d[1]*zoom);h=int((b-a)*zoom+16)
 output=Image.new('RGB',(w,n*h),'#122329')
 draw=ImageDraw.Draw(output)
 for j,i in enumerate(drange):
  ar=(v[u0:u1,a:b,i] if axis==2 else v[u0:u1,i,a:b]).T
  pix=np.clip((ar.astype(float)-limits[0])/(limits[1]-limits[0]),0,1)
  output.paste(Image.fromarray(np.uint8(pix*255)).resize((w,h-16)),(0,j*h+16))
  for tick in range(u0,u1,25):
   draw.text(((tick-u0)*w/(u1-u0),j*h+1),str(tick),fill='#80c9ca')
  draw.text((3,j*h+18),str(i),fill='#ffac35')
  for s in range(a,b,25):draw.text((1,int(j*h+16+(s-a)*zoom)),str(s),fill='#ffac35')
 output.save(WORK/(part+'_cross.png'))
if __name__=='__main__':sections('D9-D12_S1',[320,348,372,390,402,414],(195,345))

