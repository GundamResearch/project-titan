"""Optional exploratory fragment screen. Public record, CC BY 4.0. No model shipped."""
import requests,numpy as np,hashlib,json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from PIL import Image,ImageDraw
url='https://zenodo.org/api/records/10364321/files/6d5596cc0b8b439ebe406ad473adad3b.glb/content'
def read(i,j):
 with requests.get(url,headers={'Range':f'bytes={i}-{j-1}'},timeout=24,stream=True)as r:
  assert r.status_code==206 and r.headers['content-range']==f'bytes {i}-{j-1}/420100028'
  b=r.raw.read(j-i)
  assert len(b)==j-i
  return b
def main():
 head=read(0,107940)
 js=json.loads(head[20:-8])
 assert len(js['meshes'])==115
 def get(i):
  k=js['meshes'][int(i)]['primitives'][0]['attributes']['POSITION']
  a=js['accessors'][k]
  start=len(head)+js['bufferViews'][a['bufferView']]['byteOffset']+a.get('byteOffset',0)
  stop=start+12*a['count']
  v=read(start,stop)
  pts=np.frombuffer(v,dtype='<f4').reshape(-1,3)
  assert np.allclose(pts.max(0),a['max'])and np.allclose(pts.min(0),a['min'])
  return pts,dict(first_byte=start,end_exclusive=stop,sha256=hashlib.sha256(v).hexdigest(),mesh=int(i),vertices=len(pts))
 p=ThreadPoolExecutor(3)
 rows=list(p.map(get,range(1,115,9)))
 p.shutdown()
 out=Path(__file__).resolve().parents[1]
 (out/'evidence/Peter_ranges.json').write_text(json.dumps(dict(id=10364321,link=url,source=js['asset'],description='13/115 position blocks. Incomplete and not a morphometric sample.',bytes=sum(s['end_exclusive']-s['first_byte']for _,s in rows)+len(head),parts=[z for p,z in rows]),indent=2))
 a=np.concatenate([v for v,_ in rows])
 r=np.array(js['nodes'][0]['matrix']).reshape(4,4)[:3,:3]
 e,U=np.linalg.eigh(np.cov(a.T))
 n=290;im=Image.new('RGB',(n*3,n*2),'#ecede9')
 for j,mat in enumerate([r,U]):
  v=a@mat
  print(j,len(v),np.ptp(v,axis=0))
  v=(v-(v.min(0)+v.max(0))/2)*(.91*n/np.ptp(v,axis=0).max())
  for k,(x,y)in enumerate([(0,1),(2,1),(2,0)]):
   s=np.zeros((n,n),int)
   u,q=np.int32(v[:,[x,y]]*[1,-1]+n*.5).T
   np.add.at(s,(q,u),1)
   im.paste(Image.fromarray(np.uint8(245-np.clip(np.log1p(s)*52,0,217))),(n*k,n*j))
 im.save(out/'work/qa/peter_screen.png')
if __name__=='__main__':main()
