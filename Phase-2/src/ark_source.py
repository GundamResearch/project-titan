"""Download only the needed parts of a CC BY article at NLM. Capped file access.
Original compressed image stream only. No publication photograph is redrawn here.
"""
import os,sys,json,hashlib,time,io,re
from pathlib import Path
import requests
from pypdf import PdfReader
R=Path(__file__).resolve().parents[1]
URL='https://pmc-oa-opendata.s3.amazonaws.com/PMC8542373.1/PMC8542373.1.pdf'
class RangePDF(io.RawIOBase):
 def __init__(self):
  self.length=103165624
  self.ss=requests.Session()
  self.G=65536
  self.blocks={}
  self.where=0;self.bytecount=0;self.hits=0
  self.dir=R/'work/tmp/arkblocks';self.dir.mkdir(parents=True,exist_ok=True)
 def seekable(self):return True
 def readable(self):return True
 def seek(self,n,whence=0):
  self.where=(0,self.where,self.length)[whence]+n
  if self.where<0:raise OSError('negative')
  return self.where
 def tell(self):return self.where
 def block(self,j,last):
  if j in self.blocks:return self.blocks[j]
  f=self.dir/(str(j)+'.bin')
  if f.exists():self.blocks[j]=f.read_bytes();return self.blocks[j]
  end=min(self.length,min(last+1,j+100)*self.G)
  start=j*self.G
  if self.bytecount+end-start>32*1024**2:raise RuntimeError('transfer cap')
  for i in range(3):
   try:
    with self.ss.get(URL,headers={'Range':f'bytes={start}-{end-1}'},timeout=35,stream=True)as r:
     assert r.status_code==206 and r.headers['Content-Range']==f'bytes {start}-{end-1}/{self.length}'
     raw=r.raw.read(end-start);assert len(raw)==end-start
    break
   except Exception as e:
    if i==2:raise
    time.sleep(.75)
  self.bytecount+=len(raw);self.hits+=1
  for x in range(0,len(raw),self.G):
   k=j+x//self.G
   self.blocks[k]=raw[x:x+self.G]
   (self.dir/(str(k)+'.bin')).write_bytes(self.blocks[k])
  return self.blocks[j]
 def read(self,n=-1):
  a=self.where;end=min(self.length,a+n if n>=0 else self.length)
  if end<=a:return b''
  rows=[]
  while a<end:
   i,j=divmod(a,self.G)
   hi=min((i+1)*self.G,end)
   rows.append(self.block(i,(end-1)//self.G)[j:j+hi-a])
   a=hi
  self.where=end
  return b''.join(rows)
def main():
 stream=RangePDF()
 reader=PdfReader(stream)
 print('PAGES',len(reader.pages),stream.bytecount,flush=True)
 for k in [32]:
  page=reader.pages[k-1]
  # Do not decode raster resources to identify a caption.
  s=''.join(page.extract_text().split())
  print(k,s[:24],len(s),stream.bytecount,flush=True)
  if 'Figure18Acrocanthosaurus' in s:
   for name,obj in page['/Resources']['/XObject'].items():
    b=obj.get_object()
    print(name,obj.idnum,b.get('/Width'),b.get('/Height'),b.get('/Filter'),len(b._data),flush=True)
    if b.get('/Width',0)>1500 and abs(b['/Width']/b['/Height']-691/696)<.05:
     q=b._data
     assert str(b['/Filter'])=='/FlateDecode' and str(b['/ColorSpace'])=='/DeviceRGB'
     assert b['/BitsPerComponent']==8 and b['/Width']==2421 and b['/Height']==2437
     from PIL import Image
     rgb=b.get_data()
     dest=R/'work/search/ark18_full.png'
     Image.frombytes('RGB',(b['/Width'],b['/Height']),rgb).save(dest)
     assert Image.open(dest).tobytes()==rgb
     details=dict(source=URL,page=k,object=obj.idnum,doi='10.7717/peerj.12242/fig-18',license='CC BY 4.0',sha256_deflate=hashlib.sha256(q).hexdigest(),sha256_rgb=hashlib.sha256(rgb).hexdigest(),sha256_png=hashlib.sha256(dest.read_bytes()).hexdigest(),compressed_bytes=len(q),px=[b['/Width'],b['/Height']])
     print(details,flush=True)
     (R/'work/search/ark_stream.json').write_text(json.dumps(details,indent=2))
     break
   break
 print(stream.bytecount,stream.hits)
if __name__=='__main__':main()
