"""What reaches a driven entry when the two faces can act independently?
Integer signs on the compactified stiffness domain conditional on saved FE data.
"""
from body_path import *
from pelvic_bound import pair,root_bounds,correction,frac
from math import lcm
from fractions import Fraction as F
import itertools
from functools import lru_cache
K=250000   # only changes parameterization t=k/(k+K)
SUPPORTS=dict(clamp='clamp',tie='tie',ordinary='ordinary',one='one',open='open',
              best=('open','clamp'),worst=('clamp','open'),near_best=('ordinary','tie'),near_worst=('tie','ordinary'))
CODES=('at0','atLock','allK','someK')
def sources():
    contrasts=json.loads((D/'contrasts.json').read_bytes())
    prior=json.loads((P/'load_binary.json').read_bytes())
    mass=json.loads((P/'mass_bounds.json').read_bytes())
    for tag in ('focal','all'):
        for d in force_cases(tag):
            j=d['kind']
            if j in ('neck','torso'):
                s=next(x for x in contrasts if x['case']==tag and x['kind']==j)
                r=s['results']
                assert d['load']==s['load']
                opt=s['opt']['delta']
            else:
                q=next(x for x in prior if x['record']['case']==tag and x['record']['gap']==1 and x['record']['load']==d['source'])
                assert d['load']==q['applied']
                r=q['results']
                opt=next((x['fixed']['delta'] for x in mass if x['case']==tag and x['kind']==j),None)
            assert len(r)==256 and all(m==v['mask']for m,v in enumerate(r))
            if opt:
                w=r[-1]
                l=F(opt['lo'])*S;h=F(opt['hi'])*S
                assert l.denominator==h.denominator==1 and l<=w['upper']and h>=w['lower']
                r[-1]=dict(w,lower=int(l),upper=int(h),positions=opt['points'])
            yield d,r
def combined(p,sharing):
    if sharing:return p
    return [(a,F(0),m)for a,b,m in p]
def polynomial(x,p):
    # Ascending powers of k. Multiply by both positive denominators.
    (a,b,m),(u,v,r)=p
    l=a*m*m+2*b*m;h=u*r*r+2*v*r
    return x+l-h,x*(a+u)+l*u-h*a-b*b+v*v,x*a*u-b*b*u+v*v*a
def compact(x,p):
    c,b,a=polynomial(x,p)
    return c,b*K-2*c,a*K*K-b*K+c
def affine_int(p):
    z=compact(F(),p)
    one=compact(F(1,S),p)
    y=[h-v for h,v in zip(one,z)]
    m=lcm(*[v.denominator for v in [*z,*y]])
    return [(int(v*m),int(h*m))for v,h in zip(z,y)]
def minpos(x,y,z):
    # x+y*t+z*t^2 on [0,1]. Strict inequality at both endpoints.
    if x<=0 or x+y+z<=0:return False
    return not(z>0 and -2*z<y<0)or 4*x*z>y*y
def endpoints(values):
    x,y,z=values
    return [x>0,x+y+z>0,minpos(x,y,z),not minpos(-x,-y,-z)]
def code(ops,lo,hi):
    a=[x+t*lo for x,t in ops];b=[x+t*hi for x,t in ops]
    x,y,z=a;u,v,w=b
    test=[(x>0,u<0),(x+y+z>0,u+v+w<0),
          (minpos(x,y,z),u<0 or u+v+w<0 or (w>0 and -2*w<v<0 and 4*u*w<v*v)),
          (x>0 or x+y+z>0 or (z<0 and 0<y<-2*z and 4*x*z<y*y),minpos(-u,-v,-w))]
    assert not any(a and b for a,b in test)
    return [int(j)-int(l)for j,l in test]
def req(vals):
    if not len(vals):return None,None,None
    must=511
    for m in vals:must &= m
    return min(int(m).bit_count()for m in vals),must,min(vals,key=lambda m:(int(m).bit_count(),m))
def category(tag,kind,sup,table,footer=None):
    for i,measure in enumerate(CODES):
        v=table[:,i]
        ok=np.flatnonzero(v==1).tolist();miss=np.flatnonzero(v==0).tolist()
        l,w,e=req(ok);g,w0,_=req(ok+miss)
        yield dict(case=tag,kind=kind,posterior=sup,measure=measure,
              yes=len(ok),no=int(np.sum(v<0)),unresolved=len(miss),minimum_yes=l,minimum_possible=g,
              needed_yes=w,needed_possible=w0,example=e,full=int(v[511]),D1off=int(v[510]),D2off=int(v[509]),both_off=int(v[508]),none=int(v[0]))
def detail(d,m,sup,v,p,rc):
    val=[F(v[s],S)for s in ['lower','upper']]
    root=[root_bounds(polynomial(x,p)) for x in val]
    a,b=val
    extra={}
    for lab,z in zip(['lo','hi'],root):
        extra[lab+'_count']=len(z)
        for j,w in enumerate(z):
            extra[lab+'_r'+str(j)]=float(sum(w)/2)
    def addition(k):
        return sum((1-2*i)*correction(*q,k)for i,q in enumerate(p))
    return dict(case=d['case'],kind=d['kind'],posterior=sup,mask=m,lo=float(a),hi=float(b),
             zero_lo=float(a+addition(0)),zero_hi=float(b+addition(0)),locked_lo=float(a+addition('locked')),locked_hi=float(b+addition('locked')),
             **dict(zip(CODES,rc)),**extra)
def basic(d,r):
    queue=set()
    for sup,support in SUPPORTS.items():
        p=pair(d,support)
        ops=[affine_int(combined(p,c))for c in (0,1)]
        for m in range(512):
            v=r[m>>1]
            if 0 in code(ops[m&1],v['lower'],v['upper']):queue.add(m>>1)
    return queue
def refine(job):
    from mutual import include,path_coords
    from continuous_dp import calc,trace,update
    d,masks=job
    q,b=unit(d['case'])
    t=Two(q,b,d['load'])
    base=Net(t,[[(HI,HI)],*t.root[1:]])
    out={}
    for mask in masks:
        g=base;best=None;seen=[]
        for step in range(12):
            def sub(z):
                n,e=z
                return n,[a if mask&(1<<j)else np.zeros_like(a)for j,a in enumerate(e)]
            n,e=sub(include(g,-1))
            x=trace(n,e)
            v=calc(n,e,x)
            if best is None or v>best:best,pos=v,path_coords(g,x)
            n,e=sub(include(g))
            limit,values=update(n,e,True)
            seen.append(dict(step=step,counts=g.counts,lo=best,hi=max(limit,best)))
            if limit-best<=int(S*1.e-8):break
            g=g.finer([v-best for v in values])
        else:raise AssertionError(mask)
        out[mask]=dict(lower=best,upper=max(limit,best),positions=[str(a)for a in pos],rounds=seen)
        print(d['case'],d['kind'],mask,len(seen),flush=True)
    return (d['case']+'_'+d['kind'],out)
def main():
    work=list(sources())
    items=[(d,sorted(basic(d,r)))for d,r in work]
    todo=[(d,z)for d,z in items if z]
    print(len(todo),'refinements',flush=True)
    with ProcessPoolExecutor(min(4,int(os.environ.get('TITAN_WORKERS','4'))))as pool:
        refinements=dict(pool.map(refine,todo))
    savepath('driven_refined',refinements)
    summaries=[];detailrows=[];data={};witness=[];inputs=[]
    for d,r in work:
        tag=d['case'];kind=d['kind'];key=tag+'_'+kind
        for j,y in refinements.get(key,{}).items():
            assert y['lower']<=r[j]['upper'] and y['upper']>=r[j]['lower']
            r[j].update(y)
        inputs.append(d)
        for sup,support in SUPPORTS.items():
            p=pair(d,support)
            assert all(a>0 and b<0 and m>0 for a,b,m in p)
            ops=[affine_int(combined(p,c))for c in (0,1)]
            table=np.empty((512,4),dtype=np.int8)
            for m in range(512):
                v=r[m>>1];c=m&1
                rc=code(ops[c],v['lower'],v['upper'])
                table[m]=rc
                if m in (511,510,509,508,0):
                    detailrows.append(detail(d,m,sup,v,combined(p,c),rc))
            stats=list(category(tag,kind,sup,table))
            summaries.extend(stats)
            data[key+'_'+sup]=table
            selected={v['example'] for v in stats if v['example'] is not None}
            for m in sorted({511,510,509,0}|selected):
                v=r[m>>1]
                witness.append(dict(case=tag,kind=kind,posterior=sup,mask=m,centers=','.join(v['positions']),
                  lower=v['lower'],upper=v['upper'],**dict(zip(CODES,table[m].tolist()))))
        print('driven',key,flush=True)
    csvpath('driven_sets',summaries);csvpath('driven_key',detailrows);csvpath('driven_paths',witness)
    np.savez_compressed(D/'driven_flags.npz',**data)
    savepath('driven_inputs',inputs)
if __name__=='__main__':main()

