"""Fresh direct equilibrium at X1 grid optima, continuous witnesses and mesh changes."""
from exchange import *
from trace_direct import assembly,equilibrium
from check_shared import chunk
from continuous_dp import trace
def index(job):
    return tuple(job[k]for k in ['case','AP','partner','width','adjust'])
def at(model,f,option,d,idx):
    key=model['keys'][f][1]
    if option:return equilibrium(model,f,d,idx)
    corr=d[key].copy();p=np.arange(len(corr))%4<2
    corr[p[:,None]!=p[None,:]]=0.
    return equilibrium(model,f,{**d,key:corr},idx)
def check_grid(loaded,table,d):
    out=[]
    for _,r in table.iterrows():
        q=loaded[index(r)]
        if r.budget=='fixed':q=dict(q,V=base(r['case'])[0]['V'])
        def read(s):
            p=np.rint(np.array(list(map(float,s.split('/'))))*20).astype(int)-2
            assert p[0]==16
            return [at(q,f,r.paired,d,p)for f in range(2)]
        a,b=read(r['where']);c,h=read(r.where_ratio)
        assert abs(c/h-r.Gmax_grid)<1.e-7
        assert a-b<=r.delta_hi+1.e-7
        if not r.refined:assert a-b>=r.delta_lo-1.e-7
        out.append(dict(row_id=int(r.name),delta=a-b,delta_ratio_opt=c-h,ratio=c/h,err_ratio=abs(c/h-r.Gmax_grid),
                        short=a,tall=b,refined=r.refined))
    csv('exchange_check',out)
    print('grid',len(out),max(v['err_ratio']for v in out),flush=True)
def fresh(model,point):
    mats={};paths=[]
    for f,z in enumerate(model['keys']):
        bs=[Bar(**t)for t in model['bars'][f]]
        y=np.zeros((9,9));r=np.zeros((9,9));vec=[]
        for j,(a,b,p,J)in enumerate(zip(bs,bs[1:],point,model['axes'])):
            u=a.at(p,1);v=b.at(p,-1);t=v-u;L=np.linalg.norm(t)
            y[j,j]=L*L/model['V'][j];e=t/L
            r[j,j]=e[0]*(v[1]-J[1])-e[1]*(v[0]-J[0]);vec.append(e)
        for j,k in enumerate(z):
            p=point[max(0,j-1):min(j+1,9)]
            _,C,xx,g=chunk((k,set(p)))
            w=np.zeros((len(C),9))
            if j:
                i=4*xx.index(point[j-1]);w[i:i+2,j-1]=vec[j-1]
            if j<9:
                i=4*xx.index(point[j])+2;w[i:i+2,j]=-vec[j]
            y+=w.T@C@w
        M=np.array(model['M'])
        u=np.linalg.solve(np.block([[y,-r],[r,np.zeros_like(r)]]),np.r_[np.zeros(9),M])
        assert u[:9].min()>0 
        paths.append(M@u[9:])
    return paths
def extra(loaded,table):
    out=[]
    for i,r in table[table.refined].iterrows():
        assert r.paired
        q=loaded[index(r)]
        if r.budget=='fixed':q=dict(q,V=base(r['case'])[0]['V'])
        b=[[arrays(k)[0]for k in row]for row in q['keys']]
        t=Tiler(q,b);g=Net(t,[[(HI,HI)],*t.root[1:]])
        d=certify(g,'delta',F(1,10**7))
        s,h=fresh(q,d['witness'])
        e=max(abs(a/np.mean(b)-1)for a,b in zip([s,h],d['W']))
        assert e<1e-8 and s-h>0 and s-h>r.delta_lo-1.e-7
        out.append(dict(row_id=i,ratio_grid=r.Gmax_grid,continuous_point=s/h,short=s,tall=h,
                        direct_difference=s-h,relative=e,lower=d['lower'],upper=d['upper'],witness=','.join(d['rational'])))
    csv('exchange_refined',out)
def primary():
    for r,q in plans():
        if not r['valid'] or r['AP']!='table'or r['width']!=39 or r['adjust']=='raw':continue
        for lev in [0,1,2]:
            z=dict(q,V=base(r['case'])[0]['V'],keys=[[(*k[:-1],lev)for k in row]for row in q['keys']])
            yield r,z,lev
def crossmesh(seq,mat):
    out=[]
    for r,q,lev in seq:
        a,b=[graph(q,mat,f)for f in range(2)]
        n=a[0]-b[0];n[0,:-1]=-1.e8
        p=trace(n,a[1]-b[1])
        allow=np.ones((9,len(H)),bool);allow[0,:-1]=False
        peak,x,short,tall,_,_=ratio(a,b,-1,allow)
        z=energy(a,p)-energy(b,p)
        out.append(dict(case=r['case'],partner=r['partner'],order=r['order'],level=lev,
                        Gmax=peak,delta=z,sign=int(np.sign(z))))
    g=pd.DataFrame(out)
    assert g.groupby(['case','partner','order']).sign.nunique().max()==1
    csv('exchange_mesh',out)
    print('mesh span',g.groupby(['case','partner','order']).Gmax.apply(lambda z:z.max()-z.min()).max(),flush=True)
def main():
    loaded={index(m):q for m,q in plans()if m['valid']}
    table=pd.read_csv(D/'exchange.csv');seq=list(primary())
    keys=sorted({k for q in [*loaded.values(),*[p[1]for p in seq]]for row in q['keys']for k in row})
    mat={};audit=[]
    with ProcessPoolExecutor(workers())as pool:
        for j,(k,x,w)in enumerate(pool.map(assembly,keys)):
            mat[k]=x;audit.append(w)
            if j%40==0:print(j,len(keys),flush=True)
    csv('exchange_operator_checks',audit)
    check_grid(loaded,table,mat)
    crossmesh(seq,mat);extra(loaded,table)
if __name__=='__main__':main()
