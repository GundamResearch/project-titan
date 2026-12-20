"""Acquire exact public inputs with checksums. Analyses are offline."""
import hashlib,json,urllib.request as u,concurrent.futures as cf,datetime,sys,time,zipfile,os
from pathlib import Path
root=Path(__file__).resolve().parents[1];raw=root/'data/raw'; manifest=raw/'manifest.json'
def fetch_one(pair):
 name,url=pair
 p=raw/name;p.parent.mkdir(parents=True,exist_ok=True)
 try:
  if not p.exists():
   req=u.Request(url,headers={'User-Agent':'TITAN-research/1.0 Python public scientific data'})
   with u.urlopen(req,timeout=45) as f:
    b=f.read(50000000)
   if name.endswith('.json'): json.loads(b)
   if name.endswith(('.zip','.docx','.xlsx')):assert b[:2]==b'PK',b[:60]
   if name.endswith('.pdf'):assert b[:4]==b'%PDF',b[:60]
   if len(b)>=50000000:raise Exception('size limit')
   p.write_bytes(b)
  b=p.read_bytes()
  d={'url':url,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'obtained_utc':datetime.datetime.fromtimestamp(p.stat().st_mtime,datetime.timezone.utc).isoformat()}
  print(name,len(b),d['sha256'][:12],flush=True)
  return name,d
 except Exception as e: print(name,'failed',str(e),flush=True);return name,None
def collect(urls):
 with cf.ThreadPoolExecutor(max_workers=5) as pool: rs=dict(pool.map(fetch_one,urls.items()))
 m=json.loads(manifest.read_bytes()) if manifest.exists() else {}
 for k,v in rs.items():
  if v:
   if k in m:assert m[k]['sha256']==v['sha256'],k
   else:m[k]=v
 manifest.write_text(json.dumps(dict(sorted(m.items())),indent=2,ensure_ascii=False),encoding='utf8')
if __name__=='__main__':
 import probe
 collect({n+'.json':v for n,v in probe.urls.items()})
 ur={'figshare_datacite.json':'https://api.datacite.org/dois/10.6084/m9.figshare.27283401.v2','dryad_files.json':'https://datadryad.org/api/v2/versions/3769/files','pmc_dempsey.xml':'https://pmc-oa-opendata.s3.amazonaws.com/?list-type=2&prefix=PMC12407065.','pmc_bates09.xml':'https://pmc-oa-opendata.s3.amazonaws.com/?list-type=2&prefix=PMC2639725.'}
 for f in json.loads((raw/'figshare.json').read_bytes())['files']:
  if f['name'] in ['Theropods.zip','Non-Dinosaurs.zip']:ur[f['name']]=f['download_url']
 collect(ur)
 for f in json.loads((raw/'figshare.json').read_bytes())['files']:
  if f['name'] in ur and (raw/f['name']).exists():assert hashlib.md5((raw/f['name']).read_bytes()).hexdigest()==f['computed_md5']
 if (raw/'dryad_files.json').exists():
  files=json.loads((raw/'dryad_files.json').read_bytes())['_embedded']['stash:files']
  print([(f['path'],f['size']) for f in files])
  collect({f['path']:'https://datadryad.org'+f['_links']['stash:download']['href'] for f in files})
 from xml.etree import ElementTree as et
 for q in ('pmc_dempsey.xml','pmc_bates09.xml'):
  if (raw/q).exists():
   paths=[x.text for x in et.parse(raw/q).findall('.//{*}Key')]
   print(paths)
   collect({n.split('/')[-1]:'https://pmc-oa-opendata.s3.amazonaws.com/'+n for n in paths if n.endswith(('.doc','.docx','.xml','.json','.txt','.xlsx'))})
 if (raw/'Theropods.zip').exists():
  with zipfile.ZipFile(raw/'Theropods.zip') as z:print([n for n in z.namelist() if any(x in n.lower()for x in ('acrocanth','allosaurus','tyrannosaur'))][:40])