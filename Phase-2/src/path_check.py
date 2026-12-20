"""Fresh 27-node post calculations and simultaneous solution for applied entry moments.
The force-controlled, 12-link solve is independent of the k-elimination proof.
"""
from collections import defaultdict
from chain_test import *
from check_shared import chunk
from pelvic_direct import rows,solve as equilibrium
from tilt import task
import math
def read_data():
    work=json.loads((D/'driven_inputs.json').read_bytes())
    keyed={(d['case'],d['kind']):d for d in work}
    samples=[]
    for r in pd.read_csv(D/'driven_paths.csv').to_dict('records'):
        p=tuple(map(F,r['centers'].split(',')))
        samples.append(dict(case=r['case'],kind=r['kind'],level=1,posterior=r['posterior'],mask=r['mask'],
                  p=p,lo=r['lower'],hi=r['upper'],test='binary',flags=[r[h]for h in CODES]))
    rng=np.random.default_rng(250331)
    for r in json.loads((D/'critical_ranges.json').read_bytes()):
        if r['test']not in ('simple','endpoint','high'):continue
        p=tuple(map(F,r['centers'].split(',')))
        L=r['prefix']if r['test']!='high'else 9
        for mask in range((1<<L)-1,512,1<<L):
            samples.append(dict(case=r['case'],kind='heavy',level=r['level'],posterior='near_worst',
                                mask=mask,p=p,test=r['test'],lo=r['units'],floor=r['signed_floor']))
        if L!=9:
            for _ in range(12):
                prop=np.r_[np.ones(L),rng.random(9-L)]
                samples.append(dict(case=r['case'],kind='heavy',level=r['level'],posterior='near_worst',
                                mask=-1,p=p,test='graded_'+r['test'],lo=r['units'],floor=r['signed_floor'],prop=prop))
    return keyed,samples
def nodes(t):return (.9,.9,.9,*[float(z)for z in t['p']])
@lru_cache(None)
def bars(tag,f):
    return rows(dict(case=tag),f)
def assemble(samples):
    coords=defaultdict(set)
    for d in samples:
        p=nodes(d)
        for f in (0,1):
            for j,b in enumerate(bars(d['case'],f)):
                z=coords[task(b,d['level'])]
                if j:z.add(p[j-1])
                if j<12:z.add(p[j])
    data={};qa=[]
    with ProcessPoolExecutor(min(4,int(os.environ.get('TITAN_WORKERS','4'))))as ex:
        jobs=sorted(coords.items(),key=lambda x:x[0][-1],reverse=True)
        for i,(k,C,v,record)in enumerate(ex.map(chunk,jobs)):
            if i%20==0:print('independent operators',i,len(jobs),flush=True)
            data[k]=(C,{x:j for j,x in enumerate(v)});qa.append(record)
    csvpath('path_operators',qa)
    return data
def model(d,f,ops):
    posts=bars(d['case'],f)
    h=bars(d['case'],1)
    J=np.vstack([proximal(f,d['level'])[2],unit(d['case'])[0]['axes']])
    p=nodes(d)
    directions=[];r=[];lengths=[]
    for i,(u,v,t)in enumerate(zip(posts,posts[1:],p)):
        a=u.at(t,1);b=v.at(t,-1)
        dx,dz=b-a
        dist=math.hypot(dx,dz);q=(b-a)/dist
        directions.append(q)
        w=b-J[i]
        r.append(w[1]*q[0]-w[0]*q[1])
        Lmax=np.linalg.norm(h[i+1].at(.9,-1)-h[i].at(.9,1))
        lengths.append(dist*dist/(EA*Lmax))
    assert min(r)>0
    blocks=[]
    on=d.get('prop',[(d['mask']>>i)&1 for i in range(9)])
    for j,u in enumerate(posts):
        C,I=ops[task(u,d['level'])]
        T=np.zeros((len(C),12))
        if j:
            k=4*I[p[j-1]];T[k:k+2,j-1]=directions[j-1]
        if j<12:
            k=4*I[p[j]]+2;T[k:k+2,j]=-directions[j]
        local=T.T@C@T
        if 3<=j<=11:
            for a,b in ((j-1,j),(j,j-1)):local[a,b]*=on[j-3]
        blocks.append(local)
    key=SUPPORTS[d['posterior']]
    if isinstance(key,tuple):key=key[f]
    first={'clamp':2,'open':2,'tie':0,'ordinary':0,'one':1}[key]
    if key=='tie':lengths[0]=0.
    if key=='clamp':blocks[2]*=0.
    K=np.diag(lengths)+sum(blocks);K=K[first:,first:]
    assert np.linalg.eigvalsh(K)[0]>0
    return K,np.diag(r)[first:,2:]
def main():
    work,samples=read_data();ops=assemble(samples)
    info=[];hi=[];ref={}
    for j,t in enumerate(samples):
        tag,n=t['case'],t['level']
        d=work[tag,t['kind']]
        c=float(t['mask']&1)
        pairkey=SUPPORTS[t['posterior']]
        if isinstance(pairkey,str):pairkey=[pairkey,pairkey]
        p=parameters(d,n,c,*pairkey)
        sol=[model(t,f,ops)for f in [0,1]]
        base=[float(equilibrium(d,f,v,0.,[0.])[0][0])for f,v in enumerate(sol)]
        diff=base[0]-base[1]
        assert diff>=t['lo']/S-1.e-8
        if 'hi'in t:assert diff<=t['hi']/S+1.e-8
        err=0.;maxA=0.;minT=1.e9;stat=[];errs=[];balance=[];mins=1.e8
        for k in [0,2.e4,1.5e5,4.e5,2.e6,'locked']:
            drives=[0.,.8,1.,1.2]
            both=[]
            for f,((a,b,m),mat)in enumerate(zip(p,sol)):
                W,T,L,r,e=equilibrium(d,f,mat,k,drives)
                both.append(W)
                oracle=np.array([base[f]+float(correction(a,b,m*F(str(x)),k if k=='locked'else F(k)))for x in drives])
                assert np.all(W>0)
                err=max(err,float(np.max(abs(oracle/W-1.))))
                maxA=max(maxA,float(np.degrees(abs(T)).max()))
                minT=min(minT,float(L.min()))
                errs.append(r);balance.append(e)
            dif=both[0]-both[1];mins=min(mins,float(dif[2]))
            if 'flags'in t:
                a,b,y,s=t['flags']
                if k==0 and a!=0:assert a*dif[2]>-1.e-8
                if k=='locked'and b!=0:assert b*dif[2]>-1.e-8
                if y==1:assert dif[2]>-1.e-8
                if s==-1:assert dif[2]<1.e-8
            else:
                assert dif[2]>0 and dif[2]>=t['floor']-1.e-8
            if t['test']=='high' or (t['test']=='simple'and t['mask']in [7,15]):
                hi.append(dict(case=tag,level=n,test=t['test'],mask=t['mask'],stiffness=k,
                   Wshort=both[0][2],Wtall=both[1][2],G=both[0][2]/both[1][2],delta=dif[2],low=dif[1],high=dif[3]))
            stat.append(float(dif[2]))
        assert err<1.e-8
        info.append(dict(index=j,case=tag,kind=t['kind'],test=t['test'],level=n,posterior=t['posterior'],mask=t['mask'],
              solves=2*(1+len(drives)*len(stat)),base=diff,zero=stat[0],locked=stat[-1],least_sampled=mins,
              rel=err,angle_deg=maxA,min_force=minT,residual=max(errs),work_balance=max(balance)))
    csvpath('path_direct',info);csvpath('layouts',hi)
    print('PASS',len(info),sum(y['solves']for y in info),max(y['rel']for y in info),max(y['angle_deg']for y in info))
if __name__=='__main__':main()
