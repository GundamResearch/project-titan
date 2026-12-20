"""Fresh elasticity solves and 12-link unilateral equilibrium at variable entry heights.

Build displacements at the band locations by direct quadrature. Test candidate
active contact sets against force balance, gap signs and virtual work before
examining any prediction from the entry-coefficient calculation.
"""
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor
import math,json,sys
import numpy as np,pandas as pd
from junction import J,OUT,jobs,save,EA
from path_drive import SUPPORTS
from check_shared import chunk
from pelvic_bound import tail,Bar
from height_surface import task
from breadth import bars as substituted
from mass_bounds import unit
from dataclasses import replace
from chain_test import force_cases

IDS=['case','AP','mode','kind','pattern','posterior']
def key(d):return tuple(d[k]for k in IDS)
def read():
    cfg={key(d):d for d in json.loads((J/'height_config.json').read_bytes())}
    for r in pd.read_csv(J/'height_grid.csv').to_dict('records'):
        x=cfg[key(r)]
        d=next(t for t in force_cases(r['case'])if t['kind']==r['kind'])
        yield {**r,'route':tuple(map(lambda q:float(F(q)),x['path'])),'mask':x['mask'],'load':d['load'],'drive':d['drive']}
@lru_cache(None)
def bars(case,ap,f):
    q,_=unit(case)
    posts=[Bar(**b)for b in q['bars'][f]]
    if ap=='table':
        v=substituted(case,1,ap,39.)[0][0]
        posts[0]=replace(posts[0],w=v.w,a=v.a)
    pri,_,axes,_=tail([.4,1.][f])
    return pri+posts,np.vstack([axes,q['axes']])
def points(d):
    p=d['p']
    sides=d.get('offset') or (.9 if d['mode']=='D1'else p,.9 if d['mode']=='S1'else p)
    return ((.9,.9),(.9,.9),sides,*[(v,v)for v in d['route']])
def assemble(items,prefix='entry'):
    names=defaultdict(set)
    for d in items:
        L=points(d)
        for f in (0,1):
            for j,u in enumerate(bars(d['case'],d['AP'],f)[0]):
                z=names[task(u,d.get('level',1))]
                if j:z.add(L[j-1][1])
                if j<12:z.add(L[j][0])
    data={};audit=[]
    with ProcessPoolExecutor(jobs())as pool:
        seq=sorted(names.items(),key=lambda item:-(item[0][0]*len(item[1])))
        for l,(k,C,y,meta)in enumerate(pool.map(chunk,seq)):
            data[k]=(C,{x:i for i,x in enumerate(y)})
            audit.append(meta)
            if not l%12:print('quadrature',l,len(names),flush=True)
    save(prefix+'_operators',audit)
    return data
def build(d,f,ops):
    nodes,axes=bars(d['case'],d['AP'],f)
    high,_=bars(d['case'],d['AP'],1)
    L=points(d)
    r=[];lengths=[];directions=[]
    for i,((p,q),u,v)in enumerate(zip(L,nodes,nodes[1:])):
        a=u.at(p,1);b=v.at(q,-1)
        length=math.dist(a,b);n=(b-a)/length
        x,z=b-axes[i]
        arm=z*n[0]-x*n[1]
        assert arm>0
        r.append(arm);directions.append(n)
        ref=math.dist(high[i].at(.90,1),high[i+1].at(.90,-1))
        lengths.append(length**2/(EA*ref))
    s=SUPPORTS[d['posterior']]
    if isinstance(s,tuple):s=s[f]
    if s=='tie':lengths[0]=0.
    C=np.diag(lengths)
    for j,u in enumerate(nodes):
        B,I=ops[task(u,d.get('level',1))]
        G=np.zeros((len(B),12))
        if j:
            k=4*I[L[j-1][1]];G[k:k+2,j-1]=directions[j-1]
        if j<12:
            k=4*I[L[j][0]]+2;G[k:k+2,j]=-directions[j]
        H=G.T@B@G
        if 3<=j<=11 and not (d['mask']>>(j-3))&1:H=np.diag(np.diag(H))
        C+=H
    assert np.linalg.eigvalsh(C)[0]>0
    ref=np.r_[np.zeros(3),d['load'][f]/np.array(r[3:])]
    return C,np.diag(r)[:,2:],ref@C@ref
def solve(d,f,mat,k):
    C,R,base=mat
    moment=np.r_[d['drive'][f],d['load'][f]]
    lock=int(k=='locked');T=np.diag([0. if lock else k]+[0.]*9)
    for label,start in [('pull',0),('local',2),('slack',3)]:
        if k==0 and start==3:continue
        Q=R[start:,lock:]
        H=np.block([[C[start:,start:],-Q],[Q.T,T[lock:,lock:]]])
        rhs=np.r_[np.zeros(12-start),moment[lock:]]
        v=np.linalg.solve(H,rhs)
        force=np.r_[np.zeros(start),v[:12-start]]
        if min(force)<-1e-8:continue
        theta=np.r_[np.zeros(lock),v[12-start:]]
        gap=C@force-R@theta
        if np.any(gap[:start]<-1e-13):continue
        w=theta@moment
        balance=abs(w-force@C@force-theta@T@theta)
        resid=abs((R.T@force+T@theta-moment)[lock:]).max()
        dual=max(np.max(abs(gap[start:])),max(0,-min(gap)))
        assert w>0 and balance<1e-8 and resid<1e-7 and dual<1e-11
        return w,force,theta,balance,resid,dual,label
    raise ValueError((key(d),d['p'],f,k))
def check(d,mats):
    bases=[x[2]for x in mats]
    e=bases[0]-d['weight']*bases[1]
    assert d['low']-5e-8<=e<=d['high']+5.e-8,(key(d),e,d['low'],d['high'])
    ks=[0,5.e4,250000,527490,1.e6,5.e6,'locked']
    for g in 'SH':
        v=d[g+'release']
        if math.isfinite(v):ks.extend([v*.999,v*1.001])
    errors=[];steps=[];equil=[];energy=[];gap=[];tens=[];switch=defaultdict(int);vals=[];angles=[]
    for k in ks:
        W=[]
        for f,p in enumerate('SH'):
            w,u,theta,bal,res,neg,name=solve(d,f,mats[f],k)
            W.append(w);equil.append(res);gap.append(neg);energy.append(bal)
            steps.append(np.degrees(abs(theta)).max());tens.append(u.max())
            switch[p+name]+=1
            a,b,m=[d[p+y]for y in 'abm']
            if k=='locked':
                v=max(-b/a,0.);inc=-min(0.,b)**2/a
            else:
                v=max(0.,(m-k*b)/(1.+k*a))
                inc=a*v*v+2*b*v+k*theta[0]**2
            ref=bases[f]+inc
            errors.append(abs(ref/w-1))
            arm=mats[f][1][2,0]
            angles.append(abs(v-u[2]*arm))
            assert errors[-1]<5e-8 and angles[-1]<2e-5,(key(d),f,d['p'],k,ref,w,errors[-1],angles[-1])
        diff=W[0]-d['weight']*W[1]
        vals.append(diff)
        if k==0:assert diff*d['zero']>=-1.e-7
        if k=='locked':assert diff*d['lock']>=-1.e-7
        if d['every']==1:assert diff>=-1.e-7
        if d['some']==-1:assert diff<=1.e-7
    return dict(zip(IDS,key(d)),p=d['p'],samples=len(ks),base_short=bases[0],base_tall=bases[1],
             low=min(vals),high=max(vals),delta0=vals[0],delta_lock=vals[6],error=max(errors),moment=max(angles),
             max_abs_deg=max(steps),tension=max(tens),energy=max(energy),equilibrium=max(equil),gap=max(gap),
             **{t+u:switch[t+u]for t in 'SH'for u in ('pull','local','slack')})
def main():
    sequence=list(read());print('configurations',len(sequence),flush=True)
    ops=assemble(sequence)
    result=[]
    for j,d in enumerate(sequence):
        mats=[build(d,f,ops)for f in [0,1]]
        result.append(check(d,mats))
        if j%500==0:print('settings',j,flush=True)
    save('entry_direct',result)
if __name__=='__main__':main()
