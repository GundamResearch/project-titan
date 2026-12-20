"""Central paths, deterministic portable exports, and time stamps."""
from pathlib import Path
import os,json,hashlib,datetime
ROOT=Path(__file__).resolve().parents[1]
OUT=Path(os.getenv('TITAN_OUTPUT',ROOT)).resolve()
RAW=ROOT/'data/raw';DATA=OUT/'data/derived';RES=OUT/'results';HIST=OUT/'history';FIG=OUT/'figures'
for d in (OUT,DATA,RES,HIST,FIG,OUT/'work/tmp'):d.mkdir(exist_ok=True,parents=True)
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def save_json(p,x):
 p=Path(p)
 p.parent.mkdir(parents=True,exist_ok=True)
 p.write_text(json.dumps(x,indent=2,ensure_ascii=False,sort_keys=True,allow_nan=False,default=lambda v:v.tolist())+'\n',encoding='utf8')
def csvout(df,path):df.to_csv(path,index=False,float_format='%.13g',lineterminator='\n')
def read_json(p):return json.loads(Path(p).read_bytes())