"""Decode fossil DICOM archives in geometric order. No assumption that slice thickness is slice spacing."""
import numpy as np
from pathlib import Path
import pydicom,zipfile,io,json,hashlib,sys,os,time
from archive_ct import CT,items
from collections import defaultdict,Counter
from PIL import Image,ImageDraw
R=Path(__file__).resolve().parents[1]
OUT=Path(os.environ.get('TITAN_OUT',str(R)))
WORK=OUT/'work/ct';WORK.mkdir(exist_ok=True,parents=True)
def load(part):
 v=np.load(WORK/(part+'.npy'),mmap_mode='r')
 h=json.loads((OUT/'results'/('dicom_'+part+'.json')).read_text())
 return v,np.array(h['spacing_zyx_mm'])
def extract(part):
 f=CT/('YPM_57100_'+part+'_CT_DICOM.zip')
 with f.open('rb')as file: assert hashlib.file_digest(file,'md5').hexdigest()==items[part][1]
 z=zipfile.ZipFile(f)
 ids=defaultdict(list);omit=0
 for s in z.namelist():
  if s.endswith('/')or s.startswith('__MACOSX'):continue
  if Path(s).suffix in ('.am','.hx'):omit+=1;continue
  with z.open(s)as b:
   p=pydicom.dcmread(b,stop_before_pixels=True)
  if not hasattr(p,'ImagePositionPatient'):omit+=1;continue
  a=np.array(p.ImageOrientationPatient).reshape(2,3)
  normal=np.cross(*a)
  ids[(p.SeriesInstanceUID,p.ConvolutionKernel)].append((np.dot(normal,p.ImagePositionPatient),s))
 print(part,[(k[-1],len(x))for k,x in ids.items()],flush=True)
 kernel=os.environ.get('TITAN_KERNEL','B40s')
 group,files=max(ids.items(),key=lambda k:(k[0][-1]==kernel,len(k[1])))
 assert group[1]==kernel and len(files)>100
 files=sorted(files);steps=np.diff([i[0]for i in files])
 assert np.min(steps)>0 and np.ptp(steps)<1.e-4,(min(steps),max(steps))
 p0=pydicom.dcmread(io.BytesIO(z.read(files[0][1])))
 dims=(len(files),p0.Rows,p0.Columns)
 b=np.lib.format.open_memmap(WORK/(part+'.npy'),mode='w+',dtype='<i2',shape=dims)
 a=np.array(p0.ImageOrientationPatient).reshape(2,3);normal=np.cross(*a)
 for i,(loc,s) in enumerate(files):
  p=pydicom.dcmread(io.BytesIO(z.read(s)))
  assert np.allclose(p.ImageOrientationPatient,a.ravel()) and np.allclose(p.PixelSpacing,p0.PixelSpacing)
  assert np.allclose(np.array(p.ImagePositionPatient)-p0.ImagePositionPatient,normal*(loc-files[0][0]),atol=.001)
  x=p.pixel_array.astype(np.float32)*p.RescaleSlope+p.RescaleIntercept
  assert np.min(x)>=-32768 and np.max(x)<=32767 and np.all(x==np.round(x))
  b[i]=x
 b.flush()
 meta=dict(archive=f.name,md5=items[part][1],shape_zyx=list(dims),spacing_zyx_mm=[round(float(np.median(steps)),8),*map(float,p0.PixelSpacing)],thickness_mm=float(p0.SliceThickness),direction_zyx=np.stack([normal,a[1],a[0]]).tolist(),origin_mm=list(map(float,p0.ImagePositionPatient)),kernel=group[-1],other_series=len(ids)-1,skipped=omit,range=[int(b.min()),int(b.max())])
 print(meta,flush=True)
 (OUT/'results'/('dicom_'+part+'.json')).write_text(json.dumps(meta,indent=2))
 z.close()
def montage(part):
 v,d=load(part);n=16;w=265
 im=Image.new('RGB',(w*4,w*4),'#050507');dr=ImageDraw.Draw(im)
 for i,k in enumerate(np.round(np.linspace(len(v)*.03,len(v)*.97,n)).astype(int)):
  a=(np.clip((v[k].astype(float)+250)/2250,0,1)*255).astype(np.uint8)
  x=i%4*w;y=i//4*w
  im.paste(Image.fromarray(a).resize((w,w)),(x,y))
  dr.text((x+6,y+6),str(k),fill='#f7ac38')
 im.save(WORK/(part+'_views.png'))
 for ax in [1,2]:
  b=np.max(v,axis=ax)
  g=Image.fromarray(np.uint8(np.clip((b.T.astype(float)-100)/2100,0,1)*255)).resize((int(len(v)*d[0]/d[1]),512))
  g.save(WORK/(part+'_p'+str(ax)+'.png'))
if __name__=='__main__':
 for part in sys.argv[1:]:
  extract(part);montage(part)

