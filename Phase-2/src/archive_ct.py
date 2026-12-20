"""Retrieve the CC0 YPM 57100 axial CT subset from a public repository. No login or global configuration."""
from pathlib import Path
import os,sys,time,hashlib,json,zipfile,datetime,requests
CT=Path(os.environ.get("TITAN_MODEL_DIR",Path(__file__).resolve().parents[1]/'work/reference'))/'Source'/'YPM57100'
CT.mkdir(exist_ok=True,parents=True)
items={
 'D9-D12_S1':(237893618,'1dd2b17f3bc9dba0ecc53e932c779e49'),
 'sacrum':(305910090,'eda346eb914f94609b21c73cf15dc017'),
 'D4-D8':(242222384,'1b11b18633d04b44d0c3187fac887e2e')
}
def fetch(part):
 name='YPM_57100_'+part+'_CT_DICOM.zip'
 expected,digest=items[part];dest=CT/name
 tmp=CT/(name+'.part')
 if dest.is_file():
  with dest.open('rb')as f:assert hashlib.file_digest(f,'md5').hexdigest()==digest
  print('Verified',dest);return
 for i in range(5):
  uri=['https://zenodo.org/api/records/5018262/files/'+name+'/content','https://zenodo.org/records/5018262/files/'+name+'?download=1'][i%2]
  n=tmp.stat().st_size if tmp.exists() else 0
  if n==expected:break
  try:
   print(datetime.datetime.now(datetime.timezone.utc).isoformat(),uri,'offset',n,flush=True)
   with requests.get(uri,headers={'Range':'bytes='+str(n)+'-'} if n else {},stream=True,timeout=(15,80))as r:
    r.raise_for_status()
    if r.status_code==206:
     assert r.headers.get('Content-Range','').startswith('bytes '+str(n)+'-')
    else:
     assert r.status_code==200
     n=0
    assert int(r.headers.get('Content-Length',expected-n))<=expected-n
    with tmp.open('ab' if n else 'wb')as f:
     for s in r.iter_content(512*1024):
      if n==0 and s[:2]!=b'PK':raise ValueError('not zip')
      f.write(s);n+=len(s)
      assert n<=expected
      if n//(32*1024**2)>(n-len(s))//(32*1024**2):print(n,'bytes',flush=True)
  except Exception as e:
   print(type(e).__name__,str(e)[:120],flush=True)
   if i<4:time.sleep(4*(i+1))
 assert tmp.stat().st_size==expected
 with tmp.open('rb')as f:assert hashlib.file_digest(f,'md5').hexdigest()==digest
 with zipfile.ZipFile(tmp)as z:assert z.testzip()is None
 tmp.replace(dest);print('Verified',part,expected,digest,flush=True)
if __name__=='__main__':
 for folder in sys.argv[1:]or ['D9-D12_S1','sacrum']:fetch(folder)

