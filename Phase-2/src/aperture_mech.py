"""Matched intervention on corrected posterior width, retaining both budget conventions."""
from aperture import *
from trace_direct import direct
from continuous_dp import trace,update
from share_bound import coupling_body,free_ends
def spec(bars,ref,level):
    q=make(bars,ref)
    q['keys']=[[(*k[:-1],level) for k in row]for row in q['keys']]
    return q
def schedule(cases):
    ref=mounting()[0][1:]
    for name,bars in cases.items():
        for level in ([1,0,2] if name in ['focal','all']else[1]):
            for mode,budget in [('own',None),('frozen',ref)]:
                yield (name,level,mode),spec(bars,budget,level)
def archive(cases):
    todo=sorted(set(k for _,q in schedule(cases)for row in q['keys']for k in row))
    out={};extra=[];new=[]
    storage={};metadata=json.loads((DIR/'independent.json').read_bytes())
    prior={tuple(g['key']):g for g in metadata['operators']}
    with np.load(DIR/'vertical_response.npz',allow_pickle=False)as f:
        for k in todo:
            if k in prior:out[k]=f['surface'+str(prior[k]['i'])]
            else:extra.append(k)
    print('aperture',len(todo),len(extra),'new',flush=True)
    with ProcessPoolExecutor(min(5,int(os.environ.get('TITAN_WORKERS','4'))))as pool:
        for i,(k,C,row)in enumerate(pool.map(one,extra)):
            out[k]=C;storage['surface'+str(i)]=C
            new.append(dict(key=k,i=i,**row))
            if i%10==0:print('surface',i,flush=True)
    write('aperture_operators.json',dict(needed=todo,new=new))
    np.savez_compressed(P/'aperture_surface.npz',**storage)
    return out
@lru_cache(None)
def load_ops():
    meta=json.loads((P/'aperture_operators.json').read_bytes())
    todo=set(map(tuple,meta['needed']))
    out={}
    for file,info in [(P/'aperture_surface.npz',meta['new']),(DIR/'vertical_response.npz',json.loads((DIR/'independent.json').read_bytes())['operators'])]:
        with np.load(file,allow_pickle=False)as f:
            for t in info:
                k=tuple(t['key'])
                if k in todo:out[k]=f['surface'+str(t['i'])]
    assert set(out)==todo
    return out
def independent(g):
    N,E,_=g
    masks=np.arange(512)
    x=np.where((masks[:,None,None]>>np.arange(9)[None,:,None])&1,N[None,:,:],np.where(np.arange(17)[None,None,:]==16,N[None,:,:],np.inf))
    d=x[:,0,:]
    for j,e in enumerate(E):
        d=x[:,j+1,:]+(d[:,:,None]+e[None,:,:]).min(1)
    return d.min(1)
def masks(pair):
    a,b=map(independent,pair)
    assert min(b)>0 and min(a)>0
    ids=np.arange(512)
    out=dict(ratio=a/b,short=a,tall=b)
    shares=[]
    for x in [a,b]:
        w=[]
        for j in range(9):
            u=1<<j
            v=ids[(ids&u)==0]
            weights=np.array([1/(9*math.comb(8,int(k).bit_count()))for k in v])
            w.append(sum((x[v]-x[v+u])*weights)/(x[0]-x[-1]))
        assert abs(sum(w)-1.)<1e-9
        shares.append(w)
    return out,shares
def prepare(cases,ops):
    data=[];counts=[];permutations=[];arrays={}
    D={k:diag(C,(len(C)//4-1)//2)for k,C in ops.items()}
    for (name,n,mode),q in schedule(cases):
        meta=dict(case=name,level=n,budget=mode)
        a=grid(q,D);pair=[graph(q,D,j)for j in (0,1)]
        vals,shares=masks(pair)
        ratio=vals['ratio']
        assert abs(ratio[-1]-a['G_opt'])<1e-10 and abs(ratio[-2]-a['G_opt_cap'])<1e-10
        row=dict(**meta,**a,without_n=int(np.count_nonzero(ratio[0::2]>1)),with_n=int(np.count_nonzero(ratio[1::2]>1)),
                    max_without=max(ratio[0::2]),min_with=min(ratio[1::2]),Sh1=shares[1][0],Sh12=sum(shares[1][:2]))
        data.append(row)
        for f,w in enumerate(shares):
            for j,u in enumerate(w,1):permutations.append(dict(**meta,form=f,gap=j,share=u))
        for i in range(len(ratio)):counts.append(dict(**meta,mask=i,**{k:v[i]for k,v in vals.items()}))
        for tag,m in zip(('nodes','edges'),(0,1)):
            arrays['%s_%d_%s_%s'%(name,n,mode,tag)]=np.stack([g[m]for g in pair])
        if n==1:print(name,mode,'max G',round(row['G_cap'],5),'top',round(row['G_top'],5),'opt',round(row['G_opt'],5),'cap-opt',round(row['G_opt_cap'],5),row['without_n'],row['with_n'],flush=True)
    csv('aperture_grid',data);csv('aperture_masks',counts);csv('aperture_shares',permutations)
    np.savez_compressed(P/'aperture_energy.npz',**arrays)
def primary():
    cases=generate()
    op=load_ops()if '--reuse'in sys.argv else archive(cases)
    prepare(cases,op)
    direct(cases,op,pd.read_csv(P/'aperture_grid.csv'),'aperture',mounting()[0][1:])
if __name__=='__main__':primary()

