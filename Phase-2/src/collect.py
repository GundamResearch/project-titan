"""Cache public requests, retain unsuccessful search routes and avoid large blind transfers."""
from pathlib import Path
import hashlib,os,requests,json,sys,csv,time,re,datetime as dt
from concurrent.futures import ThreadPoolExecutor
from threading import Lock
log_lock=Lock()
R=Path(__file__).resolve().parents[1]
C=R/'work/search'
LOG=R/'history/retrieval.jsonl'
def now():return dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds')
def sha(b):return hashlib.sha256(b).hexdigest()
def get(k,url,*,max_mb=8,timeout=23,post=None,refresh=False,params=None,headers=None):
 p=C/k
 if p.is_file() and not refresh:return p.read_bytes()
 meta=dict(utc=now(),key=k,requested_url=url,params=params,payload=post)
 try:
  with requests.request('GET' if post is None else 'POST',url,params=params,json=post,timeout=(9,timeout),stream=True,headers={'User-Agent':'TITAN research reference lookup/2.0 (Python requests)','Accept':'*/*',**(headers or {})}) as resp:
   meta.update(status=resp.status_code,url=resp.url.split('?')[0] if '?' in resp.url and url.split('/')[2]!=resp.url.split('/')[2] else resp.url,type=resp.headers.get('Content-Type'),length=resp.headers.get('Content-Length'))
   if resp.status_code!=200:raise RuntimeError('HTTP '+str(resp.status_code))
   if int(resp.headers.get('Content-Length',0))>max_mb*1048576:raise ValueError('declared too large')
   b=bytearray()
   for w in resp.iter_content(1024*32):
    b.extend(w)
    if len(b)>max_mb*1048576:raise ValueError('actual too large')
   if not b:raise ValueError('empty')
   meta.update(sha256=sha(b),size=len(b))
   p.write_bytes(b)
   print(k,len(b),repr(b[:28]),flush=True)
   return bytes(b)
 except Exception as e:
  meta['issue']=str(e)[:190];print(k,meta['issue'],meta.get('length'),flush=True)
  return b''
 finally:
  with log_lock:
   with LOG.open('a',encoding='utf8') as f:f.write(json.dumps(meta,ensure_ascii=False)+'\n')
def batch(routes,parallel=4):
 with ThreadPoolExecutor(parallel) as ex:
  return list(ex.map(lambda pair:get(*pair[:2],**(pair[2] if len(pair)>2 else {})),routes))
if __name__=="__main__":batch(json.loads(sys.stdin.read()))

