"""Match the recorded sources and inputs of each reported rerun to this copy.

These are the hashes recorded by the launchers, not a claim that an entire
working directory, operating system or historical machine was immutable.
"""
from pathlib import Path
from datetime import datetime
import hashlib,json,sys
R=Path(__file__).resolve().parents[1]
V=R/'history/verification'
groups={
'core':['20261218T115659567339Z','20261218T124125555843Z'],
'transmission':['support_20261218T130724280400Z','support_20261218T140532911069Z'],
'sacrum':['pelvis_20261218T130922045936Z','pelvis_20261218T140728965084Z'],
'lateral':['angles_20261218T131111894492Z','angles_20261218T140847441275Z'],
'material':['material_20261218T132441392798Z','material_20261218T141434663994Z'],
'interaction':['joint_20261218T140444204485Z','joint_20261218T141840475188Z']}
def check():
 rows=[]
 for label,items in groups.items():
    for k,tag in enumerate(items):
        p=V/tag
        if label=='core':
            q=json.loads((p/'status.json').read_bytes())
            c=json.loads((p/'comparison.json').read_bytes())
            assert q['complete'] and q['config']['accelerate']==bool(k)
            assert c['pass'] and not c['failures'] and c['entries']==24059992 and c['files']==324
            sources={'src/'+key+(''if key.endswith('.h')else '.py'):v for key,v in q['config']['code'].items()}
            sources.update(q['config']['inputs'])
            stages=q['steps']
        else:
            q=json.loads((p/'log.json').read_bytes())
            assert q['completed']
            if label=='transmission':assert q['accelerated']==bool(k)
            if label=='lateral':assert q['full']
            if label=='material':assert 'motion'in q['stages']
            sources=q['sources'];stages=q['stages']
        assert all(v['exit']==0 for v in stages.values())
        for rel,h in sources.items():
            f=(R/rel).resolve()
            assert f.is_relative_to(R)
            with f.open('rb')as g:assert hashlib.file_digest(g,'sha256').hexdigest()==h,(label,rel,tag)
        elapsed=(datetime.fromisoformat(q['finish'])-datetime.fromisoformat(q['start'])).total_seconds()
        print(label,tag,len(stages),'stages',len(sources),'matches',round(elapsed,1),'seconds')
        rows.append(dict(study=label,run=tag,stages=len(stages),matching_hashes=len(sources),seconds=elapsed))
 return rows
if __name__=='__main__':
 if not __debug__:raise RuntimeError('Do not use optimization mode')
 checks=check()
 if '--save'in sys.argv:(R/'history/replay_match.json').write_text(json.dumps(checks,indent=2)+'\n',encoding='utf8')
 print('PASS',len(checks),'completed run records and all tracked files')
