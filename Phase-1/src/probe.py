"""First-party metadata collection. Does not inspect outcomes."""
from pathlib import Path
import json,urllib.request as u, urllib.parse as up,concurrent.futures as cf
out=Path('data/raw')
urls={'figshare':'https://api.figshare.com/v2/articles/27283401','dryad':'https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.09kf4g02','datacite_dryad':'https://api.datacite.org/dois/10.5061/dryad.09kf4g02'}
for name,doi in [('dempsey','10.1111/brv.70026'),('corr','10.1002/brv.70118'),('bates12','10.1666/10004.1'),('bates09','10.1371/journal.pone.0004532')]:
 urls[name]='https://api.crossref.org/works/'+doi
def get(item):
 name,url=item;p=out/(name+'.json')
 try:
  if not p.exists():
   b=u.urlopen(u.Request(url,headers={'User-Agent':'TITAN-Research/1.0 (data verification)'}),timeout=25).read()
   json.loads(b);p.write_bytes(b)
  d=json.loads(p.read_bytes());d=d.get('message',d)
  print(name,d.get('title',d.get('data',{}).get('attributes',{}).get('titles')),d.get('license'),d.get('storageSize'))
  if name=='figshare':print(len(d['files']),d['description'][:800],[(f['name'],f['id'],f['size'])for f in d['files']if len(d['files'])<10 or any(s in f['name'].lower()for s in ['acrocanth','allosaur','tyrannos','therop'])])
  if name=='dryad':print(d['_links'],d.get('abstract','')[:300])
 except Exception as e:print(name,repr(e))
if __name__=='__main__':
 with cf.ThreadPoolExecutor(5) as pool:list(pool.map(get,urls.items()))