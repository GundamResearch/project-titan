"""Direct 3-D face response checks of complete, attenuated and split controls.
Reuses the original element assembly at the EXACT heights of each checked
witness. Unlike the search, solve for the coupled tensions and angles.
"""
from mutual_load import base,patterns
from aperture_mech import *
from collections import defaultdict
from fractions import Fraction as F
from forcing import compute as transfer_response
from increment import sample
from forcing import array as combine
from functools import lru_cache
from trace_direct import equilibrium
def examples():
    cases=[]
    x=json.loads((P/'cross_face.json').read_bytes())
    def add(tag,label,load,edge,p,z,expected=None,compare=None):
        coord=list(map(lambda z:float(F(z)),p))
        cases.append(dict(case=tag,condition=label,load=load,gap=edge,positions=coord,cross=z,sign=expected,bounds=compare))
    for tag,v in x.items():
        for name in ['uniform','varying']:
            d=v[name]
            for a,b in [('lower',-1),('high',1)]:
                add(tag,name+'_'+a,'common',1,d['p'],[d[a]/1e6*j for j in d['choice']],b,d['W'] if b>0 else None)
        for a in [-1,1]:
            add(tag,'upper_'+str(a),'common',1,[.90]*9,[v['all_upper_low']+1e-5*a]*8,a)
        minN=min(x['n']for x in v['binary']if x['verified']>0)
        for d in v['binary']:
            if d['verified']<=0 or d['n']!=minN:continue
            add(tag,'sparse_'+str(d['mask']),'common',1,d['positions'],[(d['mask']>>j)&1 for j in range(8)],1)
    for r in json.loads((P/'load_binary.json').read_bytes()):
        d=r['record'];m=d['example'];g=r['results'][m]
        assert g['mask']==m
        add(d['case'],'load'+str(m),d['load'],d['gap'],g['positions'],[(m>>j)&1 for j in range(8)],g['verified'])
    for z in json.loads((P/'remap.json').read_bytes()).values():
        if z['case']not in x or z['level']!=1 or z['budget']!='own':continue
        for span in ('fixed','any'):
            for key,d in z[span].items():
                if key=='any_coupling':continue
                add(z['case'],'remap_'+str(z['shared'])+'_'+span+'_'+key,'common',1,d['rational'],[z['shared']]*8,None,d['W'])
    return cases
def vector(tag,load):
    # Recalculate applied moments on common, reversed and native mass fields.
    q,b=base(tag)
    a,c=patterns()
    w=np.asarray(q['M'])
    if load=='constant':return [np.full(9,w.mean())]*2
    if load=='reverse':return [w[::-1]]*2
    if load=='common':return [w,w]
    k=int(load[-1]);return [w,.02*a[k+1]/(c[k] if load.startswith('equal')else 1.)]
def chunk(task):
    key,coords=task
    h,a,w,s,n=key
    b=Bar(0.,0.,h,a,w,s)
    y=sorted(coords)
    C,g=evaluate_bar(b,n,len(y),[(p-.1,p+.1)for p in y])
    return key,C,y,g
def prepare(samples):
    keys=defaultdict(set)
    for t in samples:
        q,_=base(t['case']);p=t['positions']
        for nodes in q['keys']:
            for j,x in enumerate(nodes):
                if j:keys[x].add(p[j-1])
                if j<9:keys[x].add(p[j])
    rows=[];seen={}
    with ProcessPoolExecutor(min(5,int(os.environ.get('TITAN_WORKERS','4'))))as pool:
        for j,(k,c,y,g) in enumerate(pool.map(chunk,sorted(keys.items()))):
            seen[k]=(c,{p:i for i,p in enumerate(y)})
            rows.append(g)
            if j%10==0:print('new independent shape',j,flush=True)
    csv('direct_operators',rows)
    return seen
def solve(sample,assembly,f):
    q,_=base(sample['case'])
    t=sample['positions']
    bars=[Bar(**r) for r in q['bars'][f]]
    k=q['keys'][f]
    M=vector(sample['case'],sample['load'])[f]
    R=np.zeros((9,9));B=np.zeros((9,9))
    dirs=[]
    for i,(a,b,p) in enumerate(zip(bars,bars[1:],t)):
        x=a.at(p,1);y=b.at(p,-1);d=y-x;L=np.linalg.norm(d);e=d/L
        dirs.append(e)
        J=q['axes'][i]
        R[i,i]=(y[1]-J[1])*e[0]-(y[0]-J[0])*e[1]
        B[i,i]=L**2/q['V'][i]
    for j,key in enumerate(k):
        C,y=assembly[key]
        F0=np.zeros((len(C),9))
        if j>0:
            i=4*y[t[j-1]];F0[i:i+2,j-1]=dirs[j-1]
        if j<9:
            i=4*y[t[j]]+2;F0[i:i+2,j]=-dirs[j]
        a=sample['cross'][j-1]if 0<j<9 else 1.
        # A convex combination of one shared post and two independent copies.
        Z=F0.T@C@F0
        B+=a*Z+(1-a)*np.diag(np.diag(Z))
    Z=np.block([[B,-R],[R.T,np.zeros_like(B)]])
    T=np.r_[np.zeros(9),M]
    sol=np.linalg.solve(Z,T);t,y=sol[:9],sol[9:]
    assert min(t)>0 and np.all(np.diag(R)>0)
    assert max(abs(B@t-R@y))<1.e-9 and max(abs(R.T@t-M))<1.e-7
    work=M@y
    assert abs(work-t@B@t)<1e-9
    return work,float(max(abs(y)))*180/np.pi,float(t.min()),float(t.max())
def test(samples):
    out=[];built=prepare(samples)
    for z in samples:
        a,b=[solve(z,built,f)for f in (0,1)]
        d=a[0]-b[0];err=None
        if z['sign']is not None:assert np.sign(d)==z['sign'],(z,d)
        if z['bounds']is not None:
            err=max(abs(u[0]/np.mean(v)-1)for u,v in zip([a,b],z['bounds']))
            assert err<1e-8
        out.append(dict(case=z['case'],label=z['condition'],load=z['load'],gap=z['gap'],short=a[0],tall=b[0],
              G=a[0]/b[0],delta=d,expected=z['sign'],relative=err,peak_angle_short=a[1],peak_angle_tall=b[1],
              min_force=min(a[2],b[2]),max_force=max(a[3],b[3]),centers='/'.join('%.12g'%p for p in z['positions']),
              coupling='/'.join('%.10g'%p for p in z['cross'])))
    csv('direct_sharing',out)
    print(len(out),'direct',max(x['relative']or 0. for x in out),flush=True)
def stations(case,p,name):
    q,_=base(case);records=[]
    for f in [0,1]:
        B=[Bar(**u) for u in q['bars'][f]]
        forces=[];angles=[]
        for j,(a,b,y)in enumerate(zip(B,B[1:],p)):
            u=a.at(y,1);z=b.at(y,-1)
            v=(z-u)/np.linalg.norm(z-u);r=z-q['axes'][j]
            F0=q['M'][j]/(r[1]*v[0]-r[0]*v[1])
            forces.append(F0);angles.append(np.degrees(np.arctan2(v[1],v[0])))
        for i in range(8):
            records.append(dict(frame=case,height=['short','high'][f],pattern=name,interior=i+1,first_N=forces[i],second_N=forces[i+1],
               ratio=forces[i+1]/forces[i],angle1=angles[i],angle2=angles[i+1]))
    return records
def anatomy():
    rows=[]
    for k,x in json.loads((P/'cross_face.json').read_bytes()).items():
        rows.extend(stations(k,[.90]*9,'upper'))
        rows.extend(stations(k,[float(F(p))for p in x['uniform']['p']],'threshold'))
    f=pd.DataFrame(rows);csv('shared_pulls',rows)
    g=combine(f)
    items=[x for x in sample() if x[0]['n']==76 and x[0]['phase']==0 and x[0]['low'] in [0.,.64]]
    assert len(items)==21
    a=pd.concat([transfer_response(*v,g)for v in items],ignore_index=True)
    a=a[(a['test']=='both')|(a.pattern.eq('upper')&a.test.eq('AP'))]
    for name,d in [('sharing_pairs',['frame','height','pattern','test','interior']),('sharing_groups',['frame','height','pattern','test'])]:
        b=a.groupby(d).agg(n=('V2','size'),successful=('V2','sum'),strong=('V3','sum'),relative=('rel_abs','median'),
          ratio=('Q1','median'),imbalance=('imbalance','median'),noncancelled=('leak','median')).reset_index()
        csv(name,b.to_dict('records'))
    csv('sharing_trials',a.to_dict('records'))
    print('transfer',len(items),len(a),flush=True)
if __name__=='__main__':
    anatomy()
    test(examples())

