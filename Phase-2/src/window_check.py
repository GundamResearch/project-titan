"""Independent samples on and between the boundaries of paired-placement guarantees.
Reassemble posts and solve unilateral equilibrium with no prescribed active set.
"""
import numpy as np,pandas as pd
import itertools,json
import junction_check as q
from junction import J,save,EA
def plans():
    table=pd.read_csv(J/'windows.csv')
    force={tag:next(y for y in q.force_cases(tag)if y['kind']=='heavy')for tag in ['all','focal']}
    def new(key,tag,n,a,b,status,k):
        return dict(test=key,case=tag,level=n,offset=(a,b),p=.9,mode='variable',weight=1.077 if key.startswith('plus')else 1.,
            AP='mount',kind='heavy',posterior='near_worst',pattern='high',load=force[tag]['load'],drive=force[tag]['drive'],
            route=(.9,)*9,mask=511,expected=status,condition=k)
    for t in table.itertuples():
        U=np.linspace(t.a,t.b,5 if t.level==1 else 3)
        pairs=list(itertools.product(U,U))
        for x,y in pairs:
            yield new(t.test,t.case,t.level,x,y,'inside','all')
    for t in pd.read_csv(J/'outside_windows.csv').itertuples():
        yield new(t.test,t.case,1,t.S1,t.D1,'outside',t.condition)
def strain(d,f):
    h,_=q.bars(d['case'],'mount',1)
    a,_=q.bars(d['case'],'mount',f)
    V=[]
    for i,(p,r)in enumerate(q.points(d)):
        length=np.linalg.norm(a[i].at(p,1)-a[i+1].at(r,-1))
        ref=EA*np.linalg.norm(h[i].at(.90,1)-h[i+1].at(.90,-1))
        V.append(length/ref)
    if f==0:V[0]=0.
    return V
def main():
    work=list(plans())
    A=q.assemble(work,'window')
    print('new operators',len(A),len(work),flush=True)
    rows=[]
    for d in work:
        v=[q.build(d,f,A)for f in range(2)]
        sizes=[strain(d,f)for f in range(2)]
        for k in {'zero':[0],'lock':['locked'],'all':[0,20000,250000,520000,3000000,'locked']}[d['condition']]:
            force=[];power=[];ang=[];stre=[];equil=[];dual=[];energy=[];entry=[];state=[]
            for f in range(2):
                w,u,th,bul,err,gap,name=q.solve(d,f,v[f],k)
                weight=d['weight']if f else 1.
                power.append(w*weight*weight);ang.append(max(abs(th))*weight)
                force.append(max(u)*weight);stre.append(max(u*sizes[f])*weight)
                equil.append(err);dual.append(gap);energy.append(bul)
                entry.append(th[0]*weight);state.append(name)
            delta=power[0]-power[1]
            assert delta>=9.99e-6 if d['expected']=='inside'else delta<-1.e-8,(d['case'],d['test'],d['offset'],delta)
            rows.append(dict(test=d['test'],case=d['case'],level=d['level'],expected=d['expected'],S1=d['offset'][0],
                 D1=d['offset'][1],k=k,delta=delta,Wshort=power[0],Wtall=power[1],G=power[0]/power[1],
                 stateS=state[0],stateH=state[1],angleS=entry[0],angleH=entry[1],max_deg=np.degrees(max(ang)),
                 peakN=max(force),link_strain=max(stre),balance=max(energy),equilibrium=max(equil),gap=max(dual)))
    save('window_direct',rows)
    print('direct pairs',len(rows),flush=True)
if __name__=='__main__':main()
