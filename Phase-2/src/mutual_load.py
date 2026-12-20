"""Necessary off-blocks under nonuniform, reversed or mass-dependent loading."""
from mutual import *
from sweep import weights as patterns
from bernstein import tile
from functools import lru_cache
def loads(q):
    a,b=patterns()
    a*=.02
    u=q['M']
    assert np.allclose(a[0],u,rtol=1.e-12,atol=0.)
    flat=[float(np.mean(u))]*9
    yield ('common',1),[u,u]
    yield ('common',9),[u,u]
    yield ('reverse',1),[u[::-1],u[::-1]]
    yield ('reverse',9),[u[::-1],u[::-1]]
    yield ('constant',1),[flat,flat]
    for j in range(2):
        yield ('native'+str(j),1),[u,a[j+1].tolist()]
        yield ('equal'+str(j),1),[u,(a[j+1]/b[j]).tolist()]
@lru_cache(None)
def base(tag):
    bars=mounting()[0]
    variant=[fit(bars,i)[0] if tag=='all' or i==1 else bars[i]for i in range(1,11)]
    q=spec(variant,None,1)
    pair=[[block(k)for k in row]for row in q['keys']]
    return q,pair
class Two(Tiler):
    def __init__(self,q,pair,M):
        super().__init__(q,pair)
        self.duo=[dict(q,M=m) for m in M]
    def get(self,i,iv):
        k=(i,*iv)
        if k not in self.cache:
            a,b=self.duo
            x=tile(a,self.b,i,*iv)
            if a['M'][i]!=b['M'][i]:x[1]=tile(b,self.b,i,*iv)[1]
            self.cache[k]=x
        return self.cache[k]
def trial(job):
    tag,setting=job
    q,pair=base(tag)
    m=dict(loads(q))[setting]
    t=Two(q,pair,m)
    name,gap=setting
    pos=t.root.copy();pos[gap-1]=[(HI,HI)]
    g=Net(t,pos)
    out=ranges(g)
    wins=[a for a in out if a['verified']==1]
    lost=[a for a in out if a['verified']==-1]
    unknown=256-len(wins)-len(lost)
    common=[];small=None;witness=None
    if wins:
        h=[w for w in range(8)if all((x['mask']>>w)&1 for x in wins)]
        common=[w+2 for w in h]
        small=min(x['n']for x in wins)
        witness=max((w for w in wins if w['n']==small),key=lambda r:r['lower'])
    if unknown:common=[];small=None
    if name=='common'and gap==1:
        d=json.loads((P/'cross_face.json').read_bytes())[tag]
        assert d['binary']==out
    if witness is None:
        witness=max(out,key=lambda r:r['lower'])
    record=dict(case=tag,load=name,gap=gap,positive=len(wins),negative=len(lost),unresolved=unknown,minimum=small,
                 necessary=','.join(map(str,common)),example=witness['mask'],example_J=witness['lower']/S,best_upper_J=max(w['upper']for w in out)/S)
    print(record,flush=True)
    return dict(record=record,applied=m,results=out)
def main():
    tasks=[(tag,s) for tag in ('focal','all')for s,m in loads(base(tag)[0])]
    out=[]
    with ProcessPoolExecutor(min(5,int(os.environ.get('TITAN_WORKERS','4'))))as pool:
        for y in pool.map(trial,tasks):
            out.append(y)
    csv('load_binary',[y['record']for y in out])
    write('load_binary.json',out)
if __name__=='__main__':main()

