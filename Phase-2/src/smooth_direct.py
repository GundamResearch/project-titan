"""Independent verification of a nonmonotone requirement for shared processes."""
from path_check import bars,model,chunk,task,nodes,parameters,correction
from slope_test import *
from smooth_proof import RAMP
from collections import defaultdict
from scipy.linalg import cho_factor,cho_solve
def assemble(samples):
    coords=defaultdict(set)
    for d in samples:
        p=nodes(d)
        for f in (0,1):
            for j,b in enumerate(bars(d['case'],f)):
                z=coords[task(b,d['level'])]
                if j:z.add(p[j-1])
                if j<12:z.add(p[j])
    ops={};qa=[]
    with ProcessPoolExecutor(min(4,int(os.environ.get('TITAN_WORKERS','4'))))as ex:
        for i,(k,c,v,r)in enumerate(ex.map(chunk,sorted(coords.items()))):
            ops[k]=(c,{x:j for j,x in enumerate(v)})
            qa.append(r)
    csvpath('smooth_operators',qa)
    return ops
def calcforces(H,R,M,k):
    q=int(k=='locked')
    L=cho_solve(cho_factor(H),R[:,q:])
    K=R[:,q:].T@L
    if q==0:K[0,0]+=k
    theta=cho_solve(cho_factor((K+K.T)/2),M[q:])
    tension=L@theta
    norm=float(theta@M[q:])
    work=tension@H@tension+(0. if q else k*theta[0]**2)
    residual=max(abs(K@theta-M[q:]).max(),abs(H@tension-R[:,q:]@theta).max())
    assert abs(norm-work)<1.e-8 and norm>0 and residual<1.e-7 and tension.min()>=-1.e-6
    return norm,float(tension.min()),float(abs(np.degrees(theta)).max()),float(residual)
def main():
    v=pd.read_csv(D/'slope_bounds.csv')
    maskdata=v.to_dict('records')
    for r in maskdata:r['p']=RAMP
    ops=assemble(maskdata)
    data={tag:next(t for t in force_cases(tag)if t['kind']=='heavy')for tag in ('focal','all')}
    checks=[]
    for r in maskdata:
        tag,n=r['case'],r['level']
        d=data[tag]
        arms=[np.array([d['drive'][f],*d['load'][f]])for f in [0,1]]
        for label,s in [('worst','near_worst'),('best','near_best'),('tie','tie'),('ordinary','ordinary')]:
            r['posterior']=s
            settings=SUPPORTS[s]
            if isinstance(settings,str):settings=[settings]*2
            co=parameters(d,n,1,*settings)
            systems=[model(r,f,ops) for f in [0,1]]
            ref=sum((1-2*f)*calcforces(*systems[f],np.r_[0.,arms[f][1:]],0.)[0] for f in [0,1])
            assert abs(ref-r['lo'])<1e-8
            stiffness=[(0.,-1),(10000.,-1),(50000.,-1),(500000.,-1),(1500000.,-1),('locked',-1)]
            tight=r['hi']-r['lo']<1.e-7
            if tight and r[label+'_lo_n']==r[label+'_hi_n']:
                for i in range(int(r[label+'_lo_n'])):
                    x,y=sorted([r[label+'_'+z+'_r'+str(i)]for z in ('lo','hi')])
                    if y-x<.01 and x>10:stiffness.extend([(x-5,i),(y+5,i)])
            for k,index in stiffness:
                out=[calcforces(*sys,m,k)for sys,m in zip(systems,arms)]
                delta=out[0][0]-out[1][0]
                expect=ref+float(sum((1-2*f)*correction(*a,k)for f,a in enumerate(co)))
                err=abs(delta-expect)/out[0][0]
                assert err<1.e-8
                checks.append(dict(case=tag,level=n,mask=r['mask'],posterior=label,k=k,root=index,delta=delta,
                    short=out[0][0],tall=out[1][0],error=err,min_N=min(y[1]for y in out),peak_deg=max(y[2]for y in out),
                    residual=max(y[3]for y in out)))
    test=pd.DataFrame(checks)
    selected=test[test.root>=0].groupby(['case','level','mask','posterior','root']).delta
    assert (selected.min()<0).all()and (selected.max()>0).all()
    csvpath('slope_direct',checks)
    print('verified',len(test),len(selected),test.error.max(),test.peak_deg.max())
if __name__=='__main__':main()
