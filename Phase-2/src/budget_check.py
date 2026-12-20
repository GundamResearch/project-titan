"""Directly vary the diagonal of the entry link, retaining both compliant faces."""
from window_check import *
import math
def first(label,case,level,a,b):
    force=next(y for y in q.force_cases(case)if y['kind']=='heavy')
    return dict(test=label,case=case,level=level,offset=(a,b),p=.9,mode='variable',weight=1.077,AP='mount',
        kind='heavy',posterior='near_worst',pattern='high',load=force['load'],drive=force['drive'],
        route=(.9,)*9,mask=511)
def cases():
    for tag in ('all','focal'):
        for level in (1,2,0):
            for a,b in [(.8,.824),(.8,.823),(.823,.8),(.8,.8),(.811,.817),(.824,.824),(.9,.9),(.754,.71),(.7545,.7095)]:
                yield first('inside'if max(a,b)<=.824 and min(a,b)>=.8 else'contrast',tag,level,a,b)
def length(d,f,a,b):
    u=q.bars(d['case'],'mount',f)[0]
    return math.dist(u[2].at(a,1),u[3].at(b,-1))
def main():
    seq=list(cases());A=q.assemble(seq,'budget');rows=[]
    for d in seq:
        h=[q.build(d,f,A)for f in range(2)]
        ref=length(d,1,.90,.90)
        lens=[length(d,f,*d['offset'])for f in range(2)]
        nominal=lens[1]/ref
        for k in (0,300000,'locked'):
            base=[q.solve(d,f,h[f],k)for f in range(2)]
            for policy,volume in [('fixed',1.),('match',nominal),('less',.95),('more',1.05)]:
                works=[];gain=[];errors=[];err=[];bal=[]
                for f in range(2):
                    C,R,W=h[f]
                    B=C.copy()
                    add=(1/volume-1)*lens[f]**2/(EA*ref)
                    B[2,2]+=add
                    w,u,theta,balance,res,gap,name=q.solve(d,f,(B,R,W),k)
                    err.append(res);bal.append(balance)
                    a=d['weight']**2 if f else 1.
                    works.append(a*w)
                    gain.append(a*(w-base[f][0]))
                    if k==0:
                        expected=add*(d['drive'][f]/R[2,0])**2
                        errors.append(abs(gain[-1]-a*expected))
                diff=works[0]-works[1]
                if d['test']=='inside':
                    if policy in ('fixed','match')or max(d['offset'])<=.823:assert diff>1.e-5
                rows.append(dict(test=d['test'],case=d['case'],level=d['level'],S1=d['offset'][0],D1=d['offset'][1],
                    volume=volume,k=k,policy=policy,Ws=works[0],Wh=works[1],delta=diff,gainS=gain[0],gainH=gain[1],
                    identity=max(errors)if errors else None,balance=max(bal),equilibrium=max(err)))
    assert max(r['identity']or 0. for r in rows)<1.e-9
    print('direct matches',len(rows),flush=True)
    save('budget_direct',rows)
if __name__=='__main__':main()
