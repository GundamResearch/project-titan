"""Build auditable pre-outcome predictions. No outcome cells used by the estimator."""
from pathlib import Path
import zipfile,io,json,hashlib
import pandas as pd,numpy as np
from paths import *
from axis import *
ARCHIVE=RAW/'41467_2023_37317_MOESM4_ESM.zip'
SPLITS={'birds':(20,33),'crocslizards':(7,17)}
def ext(k,part):
 """Separate columns by purpose before handing them to the estimator. Blank tail rows are missing."""
 with zipfile.ZipFile(ARCHIVE)as z:
  lines=z.read('SupplementaryCode3/CoM_part2'+k+'.csv').decode('utf-8-sig').splitlines()
 n,total=SPLITS[k]
 bird=k=='birds'
 learn=lines[1:n+1] if bird else lines[n+1:total+1]
 test=lines[n+1:total+1] if bird else lines[1:n+1]
 data=learn if part=='train'else test
 use=(lambda c:c=='Taxa' or ('CVHVol' in c if part=='input'else 'SkinVol' in c if part=='score'else True))
 return pd.read_csv(io.StringIO('\n'.join([lines[0],*data])),usecols=use)
def predictions():
 preds=[]
 for k in SPLITS:
  df=ext(k,'train');test=ext(k,'input')
  for seg in ['Head','Torso','Neck']+(['Tail'] if k!='birds' else []):
   h=seg+'_CVHVol';y=seg+'_SkinVol'
   x=df[h].to_numpy();v=df[y].to_numpy();ok=(x>0)&(v>0)
   beta=np.mean(v[ok]/x[ok])
   for _,r in test.iterrows():
    preds.append(dict(transfer='avian'if k=='birds'else 'reptile_to_croc',taxon=r['Taxa'],segment=seg,ntrain=ok.sum(),factor=beta,cvh_m3=r[h],pred_m3=r[h]*beta))
 return pd.DataFrame(preds)
def make(folder):
 folder=Path(folder);folder.mkdir(exist_ok=True,parents=True)
 df=predictions()
 assert len(df)==67
 csvout(df,folder/'B1_volume_predictions.csv')
 b=read_basis()
 ref=[]
 for k in ['sail','fat']:
  q,d=mix(b,*PROFILES[k]);ref.append(dict(endpoint=k,**describe(q)))
 csvout(pd.DataFrame(ref),folder/'B3_published_challenge.csv')
 r=np.random.Generator(np.random.PCG64(1201826))
 # held-back design tests, distinct from the external biological tests
 n=8192
 inputf=pd.DataFrame(dict(engage=r.uniform(.35,.85,n),fraction=r.uniform(.55,.85,n),fill=r.uniform(.4,1,n),Fz_N=-r.uniform(0,6000,n),Fx_N=r.uniform(-4000,4000,n),axis_shift_m=r.uniform(-.035,.035,n),up_mps2=r.uniform(-1.5,2.5,n)))
 csvout(inputf,folder/'S1_inputs.csv')
 return folder
if __name__=='__main__':
 import argparse
 a=argparse.ArgumentParser();a.add_argument('--freeze',action='store_true');args=a.parse_args()
 folder=HIST/'freeze_v1' if args.freeze else OUT/'work/prediction_replay'
 if args.freeze:assert not folder.exists(),'A prior snapshot exists, refusing to overwrite.'
 make(folder)
 if args.freeze:
  texts=[ROOT/'history/00_intake.md',ROOT/'history/01_predictions.md',ROOT/'src/geometry.py',ROOT/'src/axis.py',ROOT/'src/predict.py',ROOT/'src/paths.py']
  for p in texts:(folder/p.name).write_bytes(p.read_bytes())
  manifest={str(p.relative_to(ROOT)):digest(p)for p in [*sorted(folder.glob('*')),ARCHIVE,RAW/'PMC4680616.1.xml',RAW/'PMC2639725.1.xml',RAW/'Theropods.zip',RAW/'BRV-100-1829-s004.xlsx',RAW/'BRV-100-1829-s006.xlsx',DATA/'guide_nodes.csv']}
  save_json(folder/'LOCK.json',dict(locked_utc=utc(),note='Local hash checkpoint, not an external registration',files=manifest))
  print('LOCK',digest(folder/'LOCK.json'))
 else:
  for p in folder.glob('*.csv'):assert digest(p)==digest(ROOT/'history/freeze_v1'/p.name),p
  print('Prediction file hashes agree with local freeze.')
