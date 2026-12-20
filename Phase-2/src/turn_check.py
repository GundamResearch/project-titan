"""Direct rotations and work curvature from whole-system solutions.
No stationary-point formula is used to estimate the measured crossing.
"""
from path_check import model,equilibrium,task,chunk,nodes,bars
from body_path import *
from collections import defaultdict
from scipy.optimize import brentq
def ramp(ppm):return [F(9,10)-i*F(int(ppm),10**6)for i in range(9)]
def assemble(samples):
    c=defaultdict(set)
    for d in samples:
        p=nodes(d)
        for f in range(2):
            for j,b in enumerate(bars(d['case'],f)):
                e=c[task(b,d['level'])]
                if j:e.add(p[j-1])
                if j<12:e.add(p[j])
    data={};audit=[]
    with ProcessPoolExecutor(min(4,int(os.environ.get('TITAN_WORKERS','3'))))as ex:
        for k,C,v,record in ex.map(chunk,sorted(c.items())):
            data[k]=(C,{x:j for j,x in enumerate(v)});audit.append(record)
    csvpath('turn_operators',audit)
    return data
def tests():
    a=pd.read_csv(D/'turning.csv')
    for t in a.to_dict('records'):
        for mask,h in [(15,100000),(511,0),(511,100000),(31,95000)]:
            yield dict(case=t['case'],level=t['level'],posterior=t['posterior'],p=ramp(h),mask=mask,
             step=h,scale_ppm=1000000,k=t['k'],curvature=t['curvature'],test='peak')
    for t in pd.read_csv(D/'stress_perturb.csv').to_dict('records'):
        yield dict(case='all',level=t['level'],posterior=t['posterior'],p=ramp(t['step_ppm']),mask=15,
             step=t['step_ppm'],scale_ppm=t['scale_ppm'],k=t['k'],test='perturb',
             lb=t['peak_lo'],ub=t['peak_hi'])
def main():
    seq=list(tests())
    data=assemble(seq)
    setup={tag:next(y for y in force_cases(tag)if y['kind']=='heavy')for tag in ('focal','all')}
    table=[]
    for i,t in enumerate(seq):
        sys=[model(t,f,data)for f in (0,1)]
        d=setup[t['case']];scale=t['scale_ppm']/1e6
        runs=[]
        def run(k):
            c=[equilibrium(d,f,y,k,[1.])for f,y in enumerate(sys)]
            u,v=[x[0].item() for x in c]
            phi,psi=[x[1][0].item()for x in c]
            err=max(x[3]for x in c);balance=max(x[4]for x in c)
            runs.append((err,balance,min(x[2].min()for x in c)))
            return np.array([u-scale*scale*v,abs(phi)-scale*abs(psi),u,scale*scale*v,phi,scale*psi])
        # Equate absolute angles using only the direct solution.
        k=brentq(lambda z:run(z)[1],0.,2e7,xtol=2e-7)
        at=run(k)
        relk=abs(k/t['k']-1)
        def curv(h):
            a,b=run(k-h),run(k+h)
            assert a[0]<at[0]>b[0] and a[1]<0<b[1]
            return (a[0]+b[0]-2*at[0])/(h*h)
        gamma=(4*curv(.0125*k)-curv(.025*k))/3
        assert gamma<0 and relk<1e-6
        err=0.
        if t['test']=='peak':
            err=abs(gamma/t['curvature']-1)
            assert err<1e-5,(t,err,gamma)
        else:
            assert t['lb']-1e-7<at[0]<t['ub']+1e-7
            if t['lb']>0:assert at[0]>0
            if t['ub']<0:assert at[0]<0
        q=np.array(runs)
        table.append(dict(index=i,test=t['test'],case=t['case'],level=t['level'],posterior=t['posterior'],
          mask=t['mask'],step=t['step'],scale_ppm=t['scale_ppm'],k=k,delta=at[0],G=at[2]/at[3],
          theta_short=at[4],theta_tall=at[5],curvature=gamma,curvature_error=err,relative=relk,
          residual=q[:,0].max(),work_balance=q[:,1].max(),min_force=q[:,2].min()))
    csvpath('turn_direct',table)
    v=pd.DataFrame(table)
    print('cases',len(v),'maximum relative errors',v.relative.max(),v.curvature_error.max(),flush=True)
if __name__=='__main__':main()

