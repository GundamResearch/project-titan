"""Noncommercial research only. See evidence/Licences.md for acknowledgements and notice."""
from pathlib import Path
import os,requests,hashlib,json,zipfile,sys
M=Path(os.environ.get("TITAN_MODEL_DIR",Path(__file__).resolve().parents[1]/'work/reference'))/'Source'/'M3'
def info(n):
 f=M/('M3_'+str(n)+'.zip')
 url='https://www.morphomuseum.com/specimenfiles/send-file-specimenfile/'+str(n)
 if not f.exists():
  M.mkdir(parents=True,exist_ok=True)
  temp=f.with_suffix('.part')
  with requests.get(url,stream=True,timeout=(12,60))as response:
   response.raise_for_status()
   assert 'zip' in response.headers.get('Content-Type','') and int(response.headers.get('Content-Length','0'))<120_000_000
   with temp.open('wb')as t:
    for data in response.iter_content(262144):
     t.write(data);assert t.tell()<120_000_000
  with zipfile.ZipFile(temp)as z:assert z.testzip() is None
  temp.replace(f)
 with f.open('rb')as h:dig=hashlib.file_digest(h,'sha256').hexdigest()
 return dict(key=n,file=f.name,url=url,sha256=dig,size=f.stat().st_size)
if __name__=='__main__':
 all=[]
 for n in range(44,49):
  try:r=info(n)
  except Exception as e:print(n,type(e).__name__,str(e)[:140],flush=True);continue
  print(n,r['size'],flush=True);all.append(r)
 if '--south' in sys.argv:
  path=Path(__file__).resolve().parents[1]/'data/source/M3_south.json'
  extra=json.loads(path.read_bytes())
  for e in extra:
   r=info(int(e['key']))
   assert r==e,(e['key'],'file changed')
   print(e['key'],r['size'],flush=True)
 if '--record' in sys.argv:
  f=Path(__file__).resolve().parents[1]/'data/source/M3.json'
  f.write_text(json.dumps(all,indent=2))
 else:
  expected=json.loads((Path(__file__).resolve().parents[1]/'data/source/M3.json').read_bytes())
  assert all==expected

