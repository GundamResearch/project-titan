"""One-pixel and row-selection challenges, matched and fixed budgets.
No upstream masks or digital anatomy are inferred by this script. A row is
a horizontal run of pixels recorded in a published mount reconstruction.
"""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from scipy.stats import theilslopes
from pathlib import Path
import json,os,sys,math
import numpy as np,pandas as pd
from prism import Bar,mounting,checks,evaluate_bar,weights
from height_surface import operator,projection,DIR
from two_levels import EA,OUT,R,task
from continuous_dp import F,S,Body,Tiler,Net,certify,HI,LO,poly
from paired import ratio,energy
P=OUT/'probe'
SRC=R/'probe/input'
H=np.arange(2,19)/20.
def write(name,obj):
    (P/name).write_text(json.dumps(obj,indent=2,default=lambda a:a.item(),allow_nan=False),encoding='utf8')
def csv(name,records):
    pd.DataFrame(records).to_csv(P/(name+'.csv'),index=False,lineterminator='\n',float_format='%.14g')
def refit(bars,skip=None):
    t=pd.read_csv(SRC/'mount_pixels.csv')
    fits=pd.read_csv(R/'data/source/mount_sections.csv')
    cal=json.loads((SRC/'mount_calibration.json').read_bytes())
    px=cal['scale_px_per_m'];out=[bars[0]]
    for j in range(1,11):
        q=t.loc[t.guide==j]
        assert len(q)==fits.iloc[j-1].frames and np.all(q.width==q.right-q.left+1)
        if skip is not None:q=q.drop(np.array_split(q.index.to_numpy(),5)[skip])
        r=fits.iloc[j-1]
        s,x,*_=theilslopes((q.left+q.right).to_numpy()*.5,q.y.to_numpy(),method='joint')
        g=replace(bars[j],x=float((x+s*r.base_pixel_y-cal['x_origin'])/px),a=float(q.width.median()/px),slope=float(-s))
        if skip is None:
            assert np.max(np.abs(np.array([g.x,g.a,g.slope])-[bars[j].x,bars[j].a,bars[j].slope]))<1.e-10
        out.append(g)
    return out
def designs():
    bars,v,m=mounting()
    refit(bars)
    cal=json.loads((SRC/'mount_calibration.json').read_bytes())
    px=cal['scale_px_per_m']
    t=pd.read_csv(R/'data/source/mount_sections.csv')
    yield 'trace','reference',0,0,True,bars
    for mode in ['width','tip']:
        for i in range(1,11):
            b=bars[i];w=t.iloc[i-1]
            for k in [-1,1]:
                alt=bars.copy()
                inp={'a':b.a+k/px}if mode=='width'else {'slope':b.slope+k/(px*b.h)}
                alt[i]=replace(b,**inp)
                ok=(w.wq25_px-1.e-7<=alt[i].a*px<=w.wq75_px+1.e-7)
                yield mode+str(i)+'_'+('plus'if k>0 else 'minus'),mode,i,k,ok,alt
    for j in range(5):
        yield 'omit'+str(j+1),'delete',0,j+1,False,refit(bars,j)
    for i in (1,2):
        alt=bars.copy()
        alt[i]=replace(bars[i],a=.060*1277/1090,w=.039*1277/1090)
        yield 'Harris'+str(i),'position',i,0,False,alt
    for name in ('wq25_px','wq75_px'):
        alt=[bars[0]]+[replace(b,a=float(w/px))for b,w in zip(bars[1:],t[name])]
        yield 'quartile'+name[2:4],'quartile',0,int(name[2:4]),True,alt
def margins(bars,v):
    # Non-intersection, exit from each face and a positive arm. Exit
    # numerators are affine and moment numerators quadratic on [0.1,0.9].
    rows=[]
    for f in [.4,1.]:
        B=[b.short(f)for b in bars]
        q=checks(B,v)
        for i,(a,b)in enumerate(zip(B,B[1:])):
            def z(t):
                p=a.at(t,1)
                r=p-(v[i]+v[i+1])*.5
                u=b.at(t,-1)-p
                return r[1]*u[0]-r[0]*u[1],min(u[0]-a.slope*u[1],u[0]-b.slope*u[1]),np.linalg.norm(u)
            l,h=z(.1),z(.9)
            middle=2*z(.5)[0]-.5*(l[0]+h[0])
            m=min(l[0],middle,h[0]) if i else h[0]
            free=min(l[1],h[1]) if i else h[1]
            dist=q.iloc[i].minimum_spacing_m
            rows.append(dict(scale=f,gap=i,sep=dist,outward=free,arm_lower=m/max(l[2],h[2]),valid=bool(min(m,free,dist)>1.e-8)))
    return rows
def plan():
    P.mkdir(exist_ok=True)
    base,v,m=mounting()
    active={};rows=[];geometry=[];audit=[]
    for label,kind,j,k,inside,bars in designs():
        test=margins(bars,v)
        ok=all(z['valid']for z in test)
        for a in test:audit.append(dict(case=label,**a))
        if ok:active[label]=bars[1:]
        rows.append(dict(case=label,kind=kind,site=j,amount=k,inside_IQR=inside,valid=ok,
            min_space_mm=min(a['sep'] for a in test)*1000,min_out_mm=min(a['outward'] for a in test)*1000,
            arm_lower_mm=min(a['arm_lower'] for a in test)*1000,
            max_tip_mm=max(abs(b.at(1.)[0]-u.at(1.)[0])for b,u in zip(bars,base))*1000))
        for i,b in enumerate(bars):geometry.append(dict(case=label,post=i,**vars(b)))
    csv('fit_cases',rows);csv('fit_checks',audit);csv('fit_bars',geometry)
    assert len(rows)==50 and 'trace'in active
    return active
def one(key):
    C,q=operator(key)
    return key,C,q
def req(bars):
    return [[task(t.short(f),1)for t in bars]for f in [.4,1.]]
def assemble(scenarios):
    keys=sorted(set(k for bars in scenarios.values()for row in req(bars)for k in row))
    prior=json.loads((DIR/'independent.json').read_bytes())
    old={tuple(b['key']):b for b in prior['operators']}
    known=[];extra=[];out={}
    with np.load(DIR/'vertical_response.npz',allow_pickle=False)as f:
        for k in keys:
            if k in old:
                row=old[k];out[k]=f['surface'+str(row['i'])]
                known.append(k)
            else:extra.append(k)
    new=[];archive={}
    print('feasible',len(scenarios),'known',len(known),'new',len(extra),flush=True)
    workers=min(4,int(os.environ.get('TITAN_WORKERS','3')))
    if extra:
        with ProcessPoolExecutor(workers)as pool:
            for i,(k,C,q)in enumerate(pool.map(one,extra)):
                out[k]=C;archive['surface'+str(i)]=C
                new.append(dict(key=k,i=i,**q))
                if i%10==0:print('new elasticity',i,flush=True)
    np.savez_compressed(P/'trace_surface.npz',**archive)
    write('trace_operators.json',dict(known=known,new=new))
    return out
def reload():
    out={}
    for name,file,s in [('operators',DIR/'vertical_response.npz',DIR/'independent.json'),('new',P/'trace_surface.npz',P/'trace_operators.json')]:
        with np.load(file,allow_pickle=False)as f:
            for row in json.loads(s.read_bytes())[name]:out[tuple(row['key'])]=f['surface'+str(row['i'])]
    return out
def make(bars,ref=None):
    _,v,m=mounting()
    if ref is None:ref=bars
    V=[float(EA*np.linalg.norm(u.at(.9,1)-b.at(.9,-1)))for u,b in zip(ref,ref[1:])]
    mat=[[dict(vars(t.short(f)))for t in bars]for f in [.4,1.]]
    return dict(axes=((v[1:-1]+v[2:])/2).tolist(),bars=mat,M=(.02*m[1:]).tolist(),V=V,keys=req(bars))
def diag(C,n):
    Q=np.column_stack([projection(n,x)for x in H])
    return Q.T@C@Q
def graph(q,D,f):
    bs=[Bar(**b)for b in q['bars'][f]]
    axes=q['axes'];M=q['M'];V=q['V']
    A=[D[k]for k in q['keys'][f]];d=[];nodes=[];edges=[]
    for i,(a,b,J)in enumerate(zip(bs,bs[1:],axes)):
        p=np.stack([a.at(x,1)for x in H])
        u=np.stack([b.at(x,-1)for x in H])-p;r=p-J
        c=r[:,1]*u[:,0]-r[:,0]*u[:,1]
        assert min(c)>0
        t=u*M[i]/c[:,None]
        g=M[i]**2*(u**2).sum(1)**2/(c*c*V[i])
        if i:
            C=A[i].reshape(len(H),4,len(H),4)[:,:2,:,2:]
            edges.append(-2.*np.einsum('ia,iajb,jb->ij',d[-1],C,t))
        d.append(t)
        for C,offset in [(A[i],2),(A[i+1],0)]:
            B=C.reshape(len(H),4,len(H),4)[:,offset:offset+2,:,offset:offset+2]
            g+=np.einsum('ia,iaib,ib->i',t,B,t)
        nodes.append(g)
    return np.stack(nodes),np.stack(edges),np.ones((len(H),len(H)),dtype=bool)
def minimum(g):
    a,b,_=g
    s=a[0]
    for n,e in zip(a[1:],b):s=n+(s[:,None]+e).min(0)
    return s.min()
def grid(q,D):
    pair=[graph(q,D,f)for f in (0,1)]
    allow=np.ones((9,len(H)),dtype=bool)
    allow[0,:-1]=False
    y,path,a,b,_,err=ratio(*pair,-1,allow)
    cost=[energy(g,[-1]*9)for g in pair]
    x0,x1=map(minimum,pair)
    fixed=[(np.where(allow,u,np.inf),e,v)for u,e,v in pair]
    r0,r1=map(minimum,fixed)
    return dict(G_top=cost[0]/cost[1],G_cap=y,G_opt=x0/x1,G_opt_cap=r0/r1,W_short=a,W_tall=b,
                path='/'.join('%.2f'%x for x in H[path]),residual=err)
def scan(cases,operators):
    D={k:diag(C,(len(C)//4-1)//2)for k,C in operators.items()}
    rows=[]
    for name,bars in cases.items():
        for tag,ref in [('own',None),('frozen',cases['trace'])]:
            a=grid(make(bars,ref),D)
            rows.append(dict(case=name,budget=tag,**a))
    csv('fit_scores',rows)
    assert abs(rows[0]['G_cap']-.9653896343)<1.e-9
    print('grid',len(rows),flush=True)
    return rows
def continuum(q,ops,tol=F(1,10**5)):
    b=[[Body(ops[k],(len(ops[k])//4-1)//2)for k in g]for g in q['keys']]
    t=Tiler(q,b)
    g=Net(t,[[(HI,HI)],*t.root[1:]])
    return certify(g,'cap',tol)
def primary():
    cases=plan()
    ops=reload()if '--reuse'in sys.argv else assemble(cases)
    scan(cases,ops)
if __name__=='__main__':primary()

