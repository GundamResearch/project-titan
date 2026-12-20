"""Create a dated local, content-addressed checkpoint. It is not a public registration."""
import sys,time,json,hashlib,datetime as dt
from pathlib import Path
R=Path(__file__).resolve().parents[1]
def sha(f):
 with f.open('rb')as s:return hashlib.file_digest(s,'sha256').hexdigest()
def check():
 n=0
 for d in sorted((R/'history').glob('lock_*')):
  info=json.loads((d/'lock.json').read_bytes())
  for f,h in info['files'].items():
   assert sha(d/f)==h,(d,f)
   n+=1
 return n
if __name__=='__main__':
 if len(sys.argv)>1:
  name='lock_'+sys.argv[1]
  d=R/'history'/name;d.mkdir(exist_ok=False)
  info=dict(utc=dt.datetime.now(dt.timezone.utc).isoformat(),files={})
  for f in sys.argv[2:]:
   src=R/f
   dest=d/f
   dest.parent.mkdir(exist_ok=True,parents=True)
   dest.write_bytes(src.read_bytes())
   info['files'][f]=sha(dest)
  (d/'lock.json').write_text(json.dumps(info,indent=2),encoding='utf8')
  print(name,sha(d/'lock.json'))
 print(check(),'verified')

