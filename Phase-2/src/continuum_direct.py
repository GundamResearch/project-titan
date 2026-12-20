"""Direct new patch integrations for every continuous passive reversal witness."""
import json,os,sys
import numpy as np
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor
from continuous_checks import DIR,full_equilibrium
def trial(a):
    q,u,mode=a
    U=float(F(q['U']));V=float(F(u))
    ks=np.r_[0.,1.,np.zeros(7)] if mode=='other' else np.r_[1.,np.zeros(7),1.]if mode=='ends'else np.ones(9)if mode=='uniform'else np.r_[1.,np.zeros(8)]
    dx=list(map(lambda x:float(F(x)),q['p']))
    k=q['k']
    forms=[ks*U,ks*V,np.full(9,sum(ks)*U/9),np.r_[sum(ks)*U,np.zeros(8)],np.r_[np.zeros(8),sum(ks)*U]]
    y=full_equilibrium(dx,0,1,[k]*len(forms),forms)
    diff=np.array([t['work']for t in y[0]])-np.array([t['work']for t in y[1]])
    offset=max(abs(y[i][0]['work']/np.mean(q['W'][i])-1)for i in range(2))
    print(mode,k,U,'differences',diff[:2],'error',offset,flush=True)
    assert offset<1.e-8
    t=dict(mode=mode,k=k,nominal=U,under=V,layout=dx,relative=offset,delta=diff.tolist(),
           alternatives=['counter','lower','uniform_total','first_total','last_total'],heights=y)
    return t
def main():
    get=lambda s:json.loads((DIR/(s+'.json')).read_bytes())
    cases=[(z['counter'],z['exclusion']['U'],'ends')for z in get('joint_continuous')['boxes']]
    d=get('uniform_continuous')
    assert len(cases)==6 and len(d['intervals'])==5
    cases.append((d['counter'],d['intervals'][-1]['hi']['U'],'uniform'))
    if (DIR/'total_continuous.json').exists():
        y=get('total_continuous')
        cases.append((y['counter'],y['upper']['U'],'first'))
    with ProcessPoolExecutor(min(4,int(os.getenv('TITAN_WORKERS','4'))))as pool:
        ans=list(pool.map(trial,cases))
    (DIR/'support_equilibrium.json').write_text(json.dumps(ans,indent=2,allow_nan=False))
if __name__=='__main__':main()

