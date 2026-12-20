"""Run in an extracted working copy. No installation or network activity."""
import sys,os,subprocess,hashlib,time
from pathlib import Path
D=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError('Please run without -O')
if __name__=='__main__':
 start=time.perf_counter()
 cache=D/'work'
 cache.mkdir(exist_ok=True)
 for k in ['TEMP','TMP','TMPDIR','MPLCONFIGDIR']:os.environ[k]=str(cache)
 os.environ['PYTHONDONTWRITEBYTECODE']='1'
 for row in (D/'INPUTS.sha256').read_text().splitlines():
  digest,key=row.split('  ',1)
  if hashlib.sha256((D/key).read_bytes()).hexdigest()!=digest:raise ValueError(key)
 print('Input and code integrity passed.',flush=True)
 for s in ['assemble','recheck','alternate','analyze','challenge','plots']:
  print('Running',s,flush=True)
  subprocess.run([sys.executable,'-B','-u',str(D/(s+'.py'))],cwd=D,check=True)
 import pandas as pd
 pd.testing.assert_frame_equal(pd.read_csv(D/'corner_summary.csv'),pd.read_csv(D/'expected_corners.csv'),atol=1e-7,rtol=1e-6)
 print('PASS in',round(time.perf_counter()-start,1),'seconds')
