"""Common fractional routes and a nested-domain control on the same absolute patches."""
from allocation import *
from sweep import raw
from localize import one_position,free
def nestsolve(c):
 h,a,w,s,n=c
 m=17;hs=candidate(m)
 mult=int(np.ceil(h/[.025,.015,.012][n]/5.))
 pair=[]
 for factor,count in [(.4,2),(1.,5)]:
  spec=[((z-.1)*.4/factor,(z+.1)*.4/factor)for z in hs]
  C,u=evaluate_bar(Bar(0.,0.,h*factor,a,w,s),n,m,spec,count*mult)
  pair.append(C)
 A,B=pair
 eigen=np.linalg.eigvalsh(A-B)
 assert eigen[0]>-1.e-8*np.abs(A).max()
 return dict(short=A.tolist(),high=B.tolist(),least=eigen[0],scale=np.abs(A).max(),largest=eigen[-1],height=h,AP=a,ML=w,slope=s,level=n,count=mult)
def nested():
 plan=[(0,0),(0,1),(0,2),(22,1),(36,1),(30,1)]
 todo=sorted(set(task(t,n)for j,n in plan for t in structure()[0][j][3:]))
 items=batch(nestsolve,todo,'nested',5)
 hv=dict(zip(todo,items))
 save(pd.DataFrame([{k:v for k,v in r.items()if k not in ['short','high']}for r in items]),'nested_post')
 rows=[]
 for j,n in plan:
  pair=[]
  for tag in ['short','high']:
   mat={task(t.short(.4),n)+(17,):np.array(hv[task(t,n)][tag])for t in structure()[0][j][3:]}
   pair.append(system(j,n,.4,17,mat))
  top=raw(j)[1][0]['L'][3:]
  q=[fixed(t,candidate(17),EA*top)for t in pair]
  x,y=[optimize(u)for u in q]
  w,v=x[0],y[0]
  a,b=[one_position(u['Q'])for u in q]
  assert min(a/b)>1.-1.e-8
  phi=np.linalg.eigvalsh(q[0]['C']-q[1]['C'])
  rows.append(dict(frame=j,level=n,upper=w['upper']/v['upper'],single=w['one']/v['one'],split=w['split']/v['split'],
   least=phi.min(),largest=phi.max(),min_subsets=(a/b).min(),max_subsets=(a/b).max(),
   G_low_policy=w['split']/transfer(q[1],x[2])[0],
   G_high_policy=transfer(q[0],y[2])[0]/v['split']))
 d=pd.DataFrame(rows);save(d,'nested')
 print(d.round(7).to_string(index=False))
if __name__=='__main__'and '--nest'in sys.argv:
 nested()
 sys.exit(0)

def table(Q,hs,smooth):
 m=len(hs);sites=np.arange(9)*m
 nodes=Q.diagonal().reshape(9,m)
 edges=np.stack([2.*Q[i:i+m,i+m:i+2*m]for i in sites[:-1]])
 legal=abs(hs[:,None]-hs[None,:])<=smooth+1.e-9
 return nodes,edges,legal
def energy(graph,path):
 a,b,ok=graph
 return a[np.arange(9),path].sum()+b[np.arange(8),path[:-1],path[1:]].sum()
def ratio(A,B,sign,allowed):
 r=1.
 valid=(A[2]&B[2])
 for it in range(80):
  local=np.where(allowed,(A[0]-r*B[0])*sign,inf)
  adjacent=np.where(valid[None],(A[1]-r*B[1])*sign,inf)
  cost=local[0]
  trace=[]
  for t,x in enumerate(adjacent):
   y=cost[:,None]+x
   cost=local[t+1]+y.min(axis=0);trace.append(y.argmin(axis=0))
  i=[cost.argmin()]
  for back in trace[::-1]:i.append(back[i[-1]])
  path=np.array(i[::-1])
  a=energy(A,path);b=energy(B,path)
  assert b>0 and a>0 and np.isfinite(cost.min())
  if abs(cost.min())<1.e-11*max(a,b):return a/b,path,a,b,it+1,abs(cost.min())
  r=a/b
 raise RuntimeError('ratio residual')
def pairtest(d1,d2,smooth,layout='full'):
 hs=d1['hs'];G=[table(d['Q'],hs,smooth)for d in (d1,d2)]
 allowed=np.ones((9,len(hs)),dtype=bool)
 if layout=='first':allowed[1:,:-1]=False
 if layout=='except':allowed[0,:-1]=False
 p=allowed[0].astype('int64')
 for row in allowed[1:]:p=(p@G[0][2])*row
 row=dict(permitted=int(p.sum()));err=0.
 for tag,op in [('min',1),('max',-1)]:
  r,z,a,b,n,e=ratio(*G,op,allowed)
  row.update({tag:r,tag+'_choices':'/'.join('%.3f'%k for k in hs[z]),tag+'_short':a,tag+'_high':b,tag+'_iterations':n,tag+'_zero':e})
  if len(hs)==2:
   X=np.eye(2)[free.astype(int)].reshape(512,-1)
   answers=((X@d1['Q'])*X).sum(1)/((X@d2['Q'])*X).sum(1)
   use=np.all(allowed[np.arange(9)[None,:],free.astype(int)],axis=1)&np.all(abs(np.diff(hs[free.astype(int)],axis=1))<=smooth+1.e-9,axis=1)
   assert p.sum()==use.sum()
   err=max(err,abs(r-(answers[use]*op).min()*op))
 row['exact_error']=err
 assert err<1.e-9
 return row
def layouts():
 out=[];constant=[]
 q=build(schedules())
 for j,n,m in schedules():
  a,b=[system(j,n,f,m,q)for f in (.4,1.)]
  root=EA*b['L'][:,-1]
  for budget,bv in [('reference',root),('flat',np.full(9,root.mean())),('symmetric',EA*(a['L'][:,-1]+b['L'][:,-1])*.5),('pitch',np.diff(mounting()[1][1:,0]))]:
   bv=bv*root.sum()/bv.sum()if budget=='pitch'else bv
   for h in ([.5,.9],candidate(m),*[candidate(m)[candidate(m)>=v-1.e-9]for v in (.4,.5,.7,.8)]):
    prob=[fixed(d,h,bv)for d in (a,b)]
    if len(h)==m:
     ws,wh=[uniform(t['Q'])for t in prob]
     for z,s,t in zip(h,ws,wh):constant.append(dict(frame=j,level=n,grid=m,method=budget,center=z,Ws=s,Wh=t,G=s/t))
    for layout,sm in [('full',1.),('full',.10),('full',0.),('first',1.),('except',1.)]:
     out.append(dict(frame=j,level=n,grid=m,method=budget,floor=h[0],options=len(h),scope=layout,change=sm,**pairtest(*prob,sm,layout)))
 a=pd.DataFrame(out)
 save(a,'paired_extremes');save(pd.DataFrame(constant),'paired_constant')
 x=a.query("frame==0 and level==1 and grid==17 and method=='reference'")
 t=x.query('options==17')
 v=t.query("scope=='full' and change==0").iloc[0]
 y=t.query("scope=='first'").iloc[0]
 z=x.query("scope=='full' and change==.1 and options==3").iloc[0]
 result=dict(C1=bool(v['min']<1<v['max']),C2=bool(y['max']>1),C3=bool(z['min']<1),
  iter_max=int(a[['min_iterations','max_iterations']].max().max()),max_error=a.exact_error.max(),max_zero=max(a.min_zero.max(),a.max_zero.max()))
 print(result)
 print(x.query('options==17 or options==3')[['scope','floor','change','min','max','permitted']].round(5).to_string(index=False))
 (PROD/'paired_score.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':layouts()
