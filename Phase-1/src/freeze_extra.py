"""Create an additional, local-only immutable snapshot by refusing to overwrite any prior folder."""
from paths import *
def freeze(i,items):
 dst=ROOT/'history'/f'freeze_v{i}'
 dst.mkdir(parents=False,exist_ok=False)
 for name in items:
  p=dst/name;p.parent.mkdir(exist_ok=True,parents=True)
  p.write_bytes((ROOT/name).read_bytes())
 save_json(dst/'LOCK.json',dict(utc=utc(),files={name:digest(dst/name)for name in items}))
 print(digest(dst/'LOCK.json'))
if __name__=='__main__':
 import sys
 v=int(sys.argv[1])
 if v==9:freeze(v,['history/11_contact_forecast.md','results/work_resolved.csv','results/gait_preset.json',*['src/'+k+'.py'for k in ['gait','jointwork','coupled','competition','robust_work','contacts']]])
 elif v==10:freeze(v,['history/12_restlength_forecast.md','results/bridge_thresholds.csv','results/edge_breakpoints.csv','data/derived/mount_route.csv','data/derived/outline_jobs.csv','src/bridge.py','src/force_landscape.py','src/acceleration.py','src/silhouette.py'])
 elif v==11:freeze(v,['history/13_mass_forecast.md','results/force_mixtures.csv','results/gait_preset.json','data/derived/axis_basis.npz',*['src/'+k+'.py' for k in ['continuous_work','contact_bound','competition','jointwork','coupled','gait','axis']]])
 elif v==12:freeze(v,['history/14_movement_forecast.md','results/gait_preset.json','src/movement.py','src/parity.py','src/gait.py','src/axis.py','src/jointwork.py','src/competition.py','src/coupled.py'])
 else:raise ValueError(v)
