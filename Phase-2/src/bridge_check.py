"""Reassemble 12 paths and explicitly solve the springs at the width-bound witnesses.
Uses the independent sparse 3D assembler and physical moments instead of an entry reduction.
"""
from bridge_width import *
from check_shared import chunk
from pelvic_direct import matrix,solve
from collections import defaultdict
def chosen():
    out=[]
    x=json.loads((D/'breadth_lines.json').read_bytes())
    with np.load(D/'breadth_controls.npz',allow_pickle=False)as data:
        for z in x:
            tag,pos,ap,kind=z['job']
            if pos!=1:continue
            a,b=data['_'.join(map(str,[tag,pos,ap,kind,'under']))]
            i=int(a.argmax())
            loc=list(map(F,z['bounds']['permit']['examples'][str(i)]))
            assert loc[0]==HI
            assert F(int(a[i]),S)==intercept(tag,ap,kind,'min')
            for width in [29.25,39.,48.75]:
                t,q,_=replacement(tag,1,ap,kind,width)
                row=dict(case=tag,AP=ap,load=kind,width=width)
                out.append((row,t(['physical']*2),q,loc))
    return out
def chain(q,f):
    return list(tail([.4,1.][f])[0])+[Bar(**v)for v in q['bars'][f]]
def operators(items):
    jobs=defaultdict(set)
    for _,_,q,loc in items:
        p=[.90]*3+list(map(float,loc))
        for f in (0,1):
            for j,z in enumerate(chain(q,f)):
                if j:jobs[task(z,1)].add(p[j-1])
                if j<12:jobs[task(z,1)].add(p[j])
    data={};audit=[]
    with ProcessPoolExecutor(workers())as pool:
        for k,C,y,meta in pool.map(chunk,sorted(jobs.items())):
            data[k]=(C,{x:i for i,x in enumerate(y)})
            audit.append(meta)
    csv('bridge_checks',audit)
    return data
def coupled(q,f,cp,loc):
    bs=chain(q,f);ht=chain(q,1)
    J=np.vstack([tail(1.)[2],q['axes']])
    p=[.9]*3+list(map(float,loc));r=[];dirs=[];w=[]
    for j,(a,b)in enumerate(zip(bs,bs[1:])):
        z=a.at(p[j],1);u=b.at(p[j],-1)-z;L=np.linalg.norm(u);n=u/L
        V=EA*np.linalg.norm(ht[j].at(.9,1)-ht[j+1].at(.9,-1))
        d=z-J[j]
        r.append(d[1]*n[0]-d[0]*n[1]);dirs.append(n);w.append(L*L/V)
    posts=[]
    for j,b in enumerate(bs):
        C,I=cp[task(b,1)];A=np.zeros((len(C),12))
        if j:
            i=4*I[p[j-1]];A[i:i+2,j-1]=dirs[j-1]
        if j<12:
            i=4*I[p[j]]+2;A[i:i+2,j]=-dirs[j]
        posts.append(A.T@C@A)
    return posts,w,np.array(r)
def direct_system(item,posterior,connected):
    a,b,r=item;x=a.copy()
    if not connected:x[3]=np.diag(np.diag(x[3]))
    return matrix((x,b,r),posterior)
def main():
    entries=chosen()
    v=pd.read_csv(D/'entry_width.csv')
    tested=operators(entries)
    print('new H27 assemblies',len(tested),flush=True)
    stats=[];tally=[]
    for rec,t,q,loc in entries:
        tag,ap,kind,width=rec.values()
        z=v[v.case.eq(tag)&v.AP.eq(ap)&v.load.eq(kind)]
        A=[coupled(q,f,tested,loc)for f in range(2)]
        cfg=dict(load=[u['M']for u in t.duo],drive=[0.,0.])
        raw=[case_point(h,t.b,loc)[f]for f,h in enumerate(t.duo)]
        unforced=np.array(list(map(np.mean,raw)))/S
        for posterior in ['clamp','tie','ordinary','one','open','opposite']:
            u=z[z.posterior.eq(posterior)&z.true3d&z.width_min.eq(width)].iloc[0]
            b=z[z.posterior.eq('bounds')&~z.true3d].iloc[0]
            _,op=source(tag,ap,kind,posterior,'min',width)
            lo,hi=u.max_first,u.min_last
            kk=[0,100000,200000,500000,1000000,2000000,'locked']
            if np.isfinite(lo):kk.append(float(lo)-.2)
            if np.isfinite(hi):kk.append(float(hi)+.2)
            if np.isfinite(b.max_first):kk.append(float(b.max_first)-.2)
            if np.isfinite(b.min_last):kk.append(float(b.min_last)+.2)
            for active in (True,False):
                labels=['clamp','open']if posterior=='opposite'else[posterior]*2
                block=[direct_system(o,vv,active)for o,vv in zip(A,labels)]
                for k in kk:
                    s=[solve(cfg,i,vv,k,[0.])for i,vv in enumerate(block)]
                    W=np.array([g[0].item()for g in s])
                    diff=W[0]-W[1]
                    expected=unforced.copy()
                    if active:
                        for f,h in enumerate(op):expected[f]+=float(width_work(h,F(width),k)-width_work(h,F(width),0))
                    rel=np.max(abs(W/expected-1))
                    assert rel<5.e-8,(rec,rel,k)
                    kn=np.inf if k=='locked'else k
                    ex=0
                    if not active or kn<lo or kn<b.max_first or u.max_constant_negative:ex=-1
                    if active and (kn>hi or kn>b.min_last):ex=1
                    assert ex==0 or ex*diff>0,(rec,k,diff,ex)
                    entry=[g[2][-10,0]for g in s]
                    top=[np.max(abs(g[1]))*180/np.pi for g in s]
                    stats.append(dict(**rec,posterior=posterior,coupled=active,k=k,Wshort=W[0],Wtall=W[1],G=W[0]/W[1],
                                      delta=diff,bound_sign=ex,max_angle_deg=max(top),reaction_short=entry[0],reaction_tall=entry[1],
                                      relative=rel,equilibrium=max(g[3]for g in s),work_balance=max(g[4]for g in s)))
        tally.append(dict(**rec,positions=','.join(map(str,loc)),Wshort=unforced[0],Wtall=unforced[1]))
    csv('bridge_direct',stats);csv('bridge_paths',tally)
    d=pd.DataFrame(stats)
    print(len(d),'checks',d.relative.max(),'max equilibrium error',d.equilibrium.max(),d.work_balance.max(),flush=True)
if __name__=='__main__':main()
