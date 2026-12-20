"""Group contrasts under common reference geometry, post-audit. No mass fitting."""
import os,json
from fractions import Fraction as F
from pathlib import Path
import numpy as np,pandas as pd
from concurrent.futures import ProcessPoolExecutor
from mass_bounds import unit,anatomy,Two,Net,HI,S,bound,OUT,P,R
from mutual import ranges
from mutual_load import loads
D=OUT/'pathways'
def csvpath(stem,y):
    D.mkdir(exist_ok=True)
    pd.DataFrame(y).to_csv(D/(stem+'.csv'),index=False,lineterminator='\n',float_format='%.15g')
def savepath(stem,y):
    D.mkdir(exist_ok=True)
    (D/(stem+'.json')).write_text(json.dumps(y,indent=2,allow_nan=False,default=lambda o:o.item()),encoding='utf8')
def delta_groups():
    with np.load(R/'data/source/mount_basis.npz')as d:
        q=d['bygroup'][:,:,:10]
        assert np.max(abs(q.sum(1)-d['dist'][:,:10]))<1e-8
        x=d['joints'][:10,0]
    M,U=anatomy()
    change=q[2]-q[0]
    assert np.max(abs(change[[0,3,4],:,:2,0]))<1.e-8
    dm=change[:,:,0,0];df=change[:,:,1,0]
    g=.02*9.80665*(df-dm*x[None,:])
    assert np.max(abs(U[2]-U[0]-g.sum(0)))<1e-8
    assert np.min(g[[1,2]])>0
    assert np.max(abs(g[[0,3,4]]))<1e-8
    u={k:U[0]+g[i]for i,k in [(1,'neck'),(2,'torso')]}
    rows=[dict(cut=j,x=x[j],reference_kg=q[0,:,j,0,0].sum(),heavy_kg=q[2,:,j,0,0].sum(),
        neck_kg=dm[1,j],torso_kg=dm[2,j],extra_kg=dm[:,j].sum(),neck_first=df[1,j],torso_first=df[2,j],
        neck_add_Nm=g[1,j],torso_add_Nm=g[2,j],total_add_Nm=U[2,j]-U[0,j],
        core=U[0,j],light=U[1,j],heavy=U[2,j])for j in range(10)]
    return u,rows
def force_cases(tag):
    u,_=delta_groups()
    masses,ground=anatomy();q,_=unit(tag)
    kw=dict(loads(q))
    for name,key,j,ratio in [('common','common',0,1.),('light','native0',1,1.),('equal_light','equal0',1,masses[1]/masses[0]),('heavy','native1',2,1.),('equal_heavy','equal1',2,masses[2]/masses[0])]:
        field=kw[(key,1)]
        assert np.max(abs(np.array(field[1])-ground[j,1:]/ratio))<1.e-9
        yield dict(case=tag,kind=name,source=key,drive=[ground[0,0],ground[j,0]/ratio],load=field)
    for k,m in u.items():
        yield dict(case=tag,kind=k,source=k,drive=[ground[0,0],m[0]],load=[q['M'],m[1:].tolist()])
def calculate(job):
    tag,kind=job
    q,b=unit(tag)
    d=next(v for v in force_cases(tag)if v['kind']==kind)
    g=Two(q,b,d['load'])
    net=Net(g,[[(HI,HI)],*g.root[1:]])
    d['results']=ranges(net)
    ans={}
    for mode in ('delta','ratio','Ws','Wh'):
        ans[mode]=bound(net,mode,F(1,10**8 if mode=='delta'else 10**6))
    d['opt']=ans
    return d
def write_result(x):
    tag=x['case'];kind=x['kind'];z=x['opt']
    d=dict(case=tag,kind=kind,lo=float(F(z['delta']['lo'])),hi=float(F(z['delta']['hi'])),
        g0=float(F(z['ratio']['lo'])),g1=float(F(z['ratio']['hi'])),
        r0=float(F(z['Ws']['lo'])/F(z['Wh']['hi'])),r1=float(F(z['Ws']['hi'])/F(z['Wh']['lo'])),
        passed=sum(r['verified']==1 for r in x['results']),unresolved=sum(not r['verified'] for r in x['results']))
    print(d,flush=True)
    return d
def main():
    _,g=delta_groups()
    csvpath('increments',g)
    jobs=[(tag,kind)for tag in ('focal','all')for kind in ('neck','torso')]
    with ProcessPoolExecutor(min(4,int(os.environ.get('TITAN_WORKERS','4'))))as pool:
        trials=list(pool.map(calculate,jobs))
    savepath('contrasts',trials)
    csvpath('isolated',[write_result(x)for x in trials])
if __name__=='__main__':main()
