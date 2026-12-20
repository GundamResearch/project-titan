"""All admissible single-pixel, refit and order challenges. S25–28 at reference resolution."""
from plate_trace import *
from bernstein import tile
from functools import lru_cache
import time
@lru_cache(1)
def matrix():return reload()
@lru_cache(72)
def body(key):
    C=matrix()[key]
    return Body(C,(len(C)//4-1)//2)
from collections import OrderedDict
cache=OrderedDict()
class Store(Tiler):
    def get(self,i,iv):
        k=(i,*iv,self.t['V'][i],*self.t['axes'][i],self.t['M'][i],*(a[j]for a in self.t['keys']for j in (i,i+1)),
           *(v for r in self.t['bars']for x in r[i:i+2]for v in x.values()))
        if k in cache:cache.move_to_end(k)
        else:cache[k]=tile(self.t,self.b,i,*iv)
        if len(cache)>2500:cache.popitem(last=False)
        self.cache[(i,*iv)]=cache[k]
        return cache[k]
def work(inp):
    name,bars,ref=inp
    q=make(bars,None)
    data={}
    pair=[[body(k)for k in g]for g in q['keys']]
    for mode,frozen in [('own',None),('frozen',ref)]:
        z=make(bars,frozen)
        if mode=='frozen'and z['V']==q['V']:
            data['frozen']=data['own'];continue
        t=Store(z,pair)
        g=Net(t,[[(HI,HI)],*t.root[1:]])
        tol=F(1,50000)
        out=certify(g,'cap',tol)
        if out['lower']<=1<=out['upper']:out=certify(g,'cap',F(1,10**7))
        data[mode]=out
        del g,t
    return name,data
def main():
    t=time.time()
    cases=plan()
    rows=[];certs={}
    d=P/'trace_bounds.json'
    if '--continue'in sys.argv and d.exists():certs=json.loads(d.read_bytes())
    def checkpoint():
        f=d.with_suffix('.part')
        f.write_text(json.dumps(certs,indent=2,allow_nan=False),encoding='utf8')
        f.replace(d)
    jobs=[(name,bars,cases['trace'])for name,bars in cases.items()if name not in certs]
    with ProcessPoolExecutor(max(1,min(5,int(os.environ.get('TITAN_WORKERS','4')))))as pool:
        for name,value in pool.map(work,jobs):
            certs[name]=value
            print('finished',name,round(time.time()-t,3),[(x['lower'],x['upper'])for x in value.values()],flush=True)
            checkpoint()
    for name in cases:
        for mode,out in certs[name].items():
            rows.append(dict(case=name,budget=mode,lower=out['lower'],upper=out['upper'],
                 witness='/'.join('%.7f'%z for z in out['witness']),refinements=len(out['log'])-1))
    table=pd.read_csv(P/'fit_scores.csv').merge(pd.DataFrame(rows),on=['case','budget'],validate='1:1')
    assert len(table)==len(cases)*2 and (table.G_cap<=table.upper+1e-9).all()
    print(table.groupby('budget').agg({'G_cap':['min','max'],'lower':['min','max'],'upper':['min','max']}))
    csv('trace_summary',table.drop(columns=['residual']).to_dict('records'))
if __name__=='__main__':main()

