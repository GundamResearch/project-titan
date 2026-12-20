"""Same projected ratio, different width scales. Repeat with the two qualified orders."""
from optical import *
from remap import masks_exact
from aperture_mech import load_ops
from trace_bounds import Store
from functools import lru_cache
@lru_cache(1)
def surfaces():
    info=json.loads((P/'photo_operators.json').read_bytes())
    t=load_ops().copy()
    with np.load(P/'photo_surface.npz',allow_pickle=False)as z:
        for row in info['new']:
            k=tuple(row['key'])
            assert k not in t
            t[k]=z['surface'+str(row['i'])]
    return t
@lru_cache(80)
def panel(k):
    mat=surfaces()[k]
    return Body(mat,(len(mat)//4-1)//2)
def calc_task(job):
    name,bs=job
    a=[]
    for tag,ref in [('own',None),('frozen',mounting()[0][1:])]:
        q=make(bs,ref)
        b=[[panel(x)for x in r]for r in q['keys']]
        t=Store(q,b);g=Net(t,[[(HI,HI)],*t.root[1:]])
        y=certify(g,'cap',F(1,10**5))
        out=dict(case=name,budget=tag,cap=y)
        if tag=='own':
            g=Net(t,t.root)
            masks,miss=masks_exact(g)
            out.update(masks=masks,unresolved=miss)
        a.append(out)
        del g,t
    return a
def main():
    d=json.loads((P/'photo_reading.json').read_bytes())
    cases=models(d['central'],d['pitch'])
    cfg=[]
    with ProcessPoolExecutor(min(5,int(os.environ.get('TITAN_WORKERS','4'))))as pool:
        for rows in pool.map(calc_task,cases.items()):
            cfg.extend(rows)
            print(rows[0]['case'],rows[0]['cap']['upper'],len(rows[0]['unresolved']),flush=True)
    write('optical_bounds.json',cfg);r=[]
    for t in cfg:
        q=dict(case=t['case'],budget=t['budget'],L=t['cap']['lower'],U=t['cap']['upper'])
        if 'masks'in t:
            m=t['masks']
            q.update(without=sum(x[1]==1 for x in m[::2]),with1=sum(x[1]==1 for x in m[1::2]),ambiguous=len(t['unresolved']))
        r.append(q)
    csv('optical_summary',r)
if __name__=='__main__':main()

