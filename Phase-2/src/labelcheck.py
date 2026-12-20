"""Read *data* arrays in deposited Amira label files. No .hx project is executed."""
from sections import *
from archive_ct import CT
import zipfile,hashlib,re
def decode(b):
 head,data=b.split(b'# Data section follows',1)
 data=data.lstrip(b'\r\n')
 assert data[:2]==b'@1'
 data=data[2:].lstrip(b'\r\n')
 counts=re.search(rb'Lattice (\d+) (\d+) (\d+)',head)
 shape=tuple(map(int,counts.groups()))[::-1]
 k=int(re.search(rb'HxByteRLE,(\d+)',head)[1])
 dat=data[:k]
 assert len(dat)==k
 r=bytearray();n=0
 while n<k:
  run=dat[n];n+=1
  if run==0:
   assert n==k
   break
  if run&128:
   size=run&127
   r.extend(dat[n:n+size]);n+=size
  else:
   r.extend(dat[n:n+1]*run);n+=1
 assert len(r)==np.prod(shape)and n==k,(len(r),n,k)
 a=np.frombuffer(r,dtype='u1').reshape(shape)
 return a
def main():
 v,d=one('sacrum','B40s')
 z=zipfile.ZipFile(next(CT.glob('*sacrum*zip')))
 files=[s for s in z.namelist() if s.endswith('.am')]
 arrays=[decode(z.read(s))for s in files]
 a=arrays[0];assert a.shape==v.shape
 vals={int(i):int((a==i).sum())for i in range(4)}
 assert sum(vals.values())==a.size
 y=a!=a[0,0,0]
 info=dict(files=files,payload_sha256=[hashlib.sha256(i).hexdigest()for i in arrays],values=vals,annotated=int(y.sum()),disagreement=int((arrays[0]!=arrays[1]).sum()))
 x=v>700
 assert x.shape==y.shape
 if not y.any():
  info.update(D1="unscorable",reason="empty label volume",mask=int(x.sum()),dice=None,chosen=None,top=None,common=0)
  write("CT_label",info);print("D1 unscorable. Both archives blank:",all(not a.any() for a in arrays))
  return
 den=x.sum()+y.sum()
 choices=list(itertools.product([1,-1],repeat=3))
 def flip(o):return y[tuple(slice(None,None,r)for r in o)]
 def dice(o):return (2.*np.sum(x&flip(o)))/den
 scores={str(o):dice(o)for o in choices}
 best=max(choices,key=lambda o:scores[str(o)])
 w=flip(best)
 info.update(mask=int(x.sum()),dice=scores,chosen=best,top=scores[str(best)],common=int((x&w).sum()))
 print(info)
 write('CT_label',info)
 def view(a):return np.maximum.reduce(a,axis=2).T.astype('u1')
 if not y.any():return
 # RGB maps differences in the 2D silhouettes for legibility
 A=view(x);B=view(w);pic=np.dstack([A*(1-B)*235+A*B*32,A*B*160,B*(1-A)*235+A*B*145])
 Image.fromarray(pic).resize((822,512)).save(OUT/'work/ct/label.png')
if __name__=='__main__':main()

