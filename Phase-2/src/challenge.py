"""Threats to inference. Does the observation follow the load, the cut or the posture?"""
from localize import *
from prism import checks
from two_levels import structure
from transfer import PITCH
from scipy.linalg import block_diag
from pathlib import Path
def variations():
 a,v,m=structure()
 for j in [0,22,36,30,-1]:
  if j==-1:orig=[replace(t,slope=0.)for t in a[0][3:]]
  else:orig=a[j][3:]
  for tag,k in [('trace_dims',-1),('text',0),('table',1)]:
   for change in (['both','AP_only','double_width']if k>=0 else ['none']):
    bars=orig.copy()
    if k>=0:
     t=bars[k]
     width={'both':.039*1277/1090,'AP_only':t.w,'double_width':2*.039*1277/1090}[change]
     bars[k]=replace(t,a=.060*1277/1090,w=width)
    # Guide 1 is the last dorsal proxy next to the unforced entry.
    gap=inf;ok=True
    for f in [1.,.4]:
     _,xy,_=mounting()
     ps=[a[0][2].short(f)]+[t.short(f)for t in bars]
     c=checks(ps,xy)
     gap=min(gap,c.minimum_spacing_m.min());ok=ok and c.valid.all()
    info=dict(frame=j,order=tag,profile=change,width=bars[k].w if k>=0 else np.nan,
     min_height=.394*1277/1090 if k>=0 else np.nan,
     assigned_length=bars[k].h*(1.+bars[k].slope**2)**.5 if k>=0 else np.nan,
     free_gap=gap,admissible=ok)
    yield info,bars
def prepare():
 sets=list(variations())
 todo=sorted(set(task(t.short(f),1)+(17,)for meta,bs in sets if meta['admissible']for t in bs for f in (.4,1.)))
 got=batch(assemble,todo,'distributed',5)
 return sets,{k:np.array(d['C'])for k,d in zip(todo,got)}
def score(d):
 w=one_position(d['Q'])
 s=values(w)
 return w,s
def serialize(info,a,b):
 w,l=score(a);v,h=score(b)
 g=w/v
 i=h.argmax()+1
 return dict(**info,upper=g[0],first=g[1],except_first=g[510],all_free=g[-1],n_high=int((g>1.).sum()),without=int((g[~free[:,0]]>1).sum()),
  with_first=int((g[free[:,0]]>1).sum()),min_with=g[free[:,0]].min(),max_without=g[~free[:,0]].max(),
  high_peak=i,high_first=h[0]/h.sum(),high_pair=h[:2].sum()/h.sum(),high_last=h[-1]/h.sum(),high_ends=(h[0]+h[-1])/h.sum(),
  **{'effect'+str(j+1):x for j,x in enumerate(h)})
def width_test():
 sets,q=prepare()
 output=[];qa=[];base=None
 for info,bars in sets:
  qa.append(info)
  if not info['admissible']:continue
  a,b=[system(0,1,f,17,q,bars)for f in [.4,1.]]
  info.update(exit=min(a['exit'].min(),b['exit'].min()),arm=min(a['r'].min(),b['r'].min()))
  if info['frame']==0 and info['profile']=='none':base=a,b
  for ctrl in ['matched','same_area','matched_per_form']:
   pair=[]
   for t in (a,b):
    z=fixed(t,b['grid'],EA*(t if ctrl=='matched_per_form'else b)['L'][:,-1])
    if ctrl=='same_area':
     z['Q']=z['C']+np.diag((z['solo']**2*z['L']/EA).ravel())
    pair.append(z)
   output.append(serialize(dict(**info,control=ctrl),*pair))
 save(pd.DataFrame(qa),'posterior_checks');save(pd.DataFrame(output),'posterior_dims')
 return base
def moments(a,b):
 orders=[]
 for j in range(9):orders.append(('cyclic'+str(j),np.roll(a['moment'],j)))
 orders.append(('reversed',a['moment'][::-1]));orders.append(('flat',np.full(9,a['moment'].mean())))
 out=[]
 for key,mom in orders:
  m=[fixed({**t,'moment':mom},b['grid'],EA*b['L'][:,-1])for t in (a,b)]
  out.append(serialize(dict(mode=key),*m))
 data=pd.DataFrame(out);save(data,'edge_load')
 return data
def subchain(Q,start,stop):
 m=len(Q)//9
 ids=np.arange(m*start,m*stop)
 j=stop-start
 cost=Q[np.ix_(ids,ids)]
 # Embed the subchain in a zero inactive suffix. Zeros preserve all order averages.
 T=np.zeros_like(Q)
 T[:len(ids),:len(ids)]=cost
 return dict(Q=T)
def cut_test(a,b):
 aa,bb=[fixed(t,b['grid'],EA*b['L'][:,-1])for t in (a,b)]
 out=[]
 for l in range(5):
  for r in range(l+5,10):
   w=serialize(dict(start=l+1,stop=r),*[subchain(t['Q'],l,r)for t in (aa,bb)])
   h=np.array([w['effect'+str(k+1)]for k in range(r-l)])
   w.update(physical_peak=w['high_peak']+l,ends=(h[0]+h[-1])/h.sum(),tail=h[-1]/h.sum())
   out.append(w)
 d=pd.DataFrame(out);save(d,'edge_cut')
 return d
def uniform_beam():
 # Synthetic repeated post fixes pitch, dimensions and pose. Work matrix from real FE kernel.
 m=17
 v,x,w=structure()
 p=Bar(0.,.420,.5,.088,.04,0.)
 z=np.array([.1,.420-.290])
 span=.170
 out=[]
 for f in (.4,1.):
  C=np.array(assemble(task(p.short(f),1)+(m,))['C'])
  a=np.zeros((9*m,10*4*m))
  j=np.arange(9*m);a[j,4*j+2]=-1.;a[j,(j+m)*4]=1.
  B=a@block_diag(*([C]*10))@a.T
  L=np.full((9,m),span-p.a)
  r=.290+candidate(m)[None,:]*p.h*f+np.zeros_like(L)
  out.append(dict(r=r,L=L,B=B,grid=candidate(m)))
 rows=[]
 for name,y in [('original',w),('reversed',w[::-1]),('flat',w*0+w.mean())]:
  probs=[fixed({**t,'moment':y},candidate(m),EA*L[:,0])for t in out]
  rows.append(serialize(dict(mode=name),*probs))
 a=pd.DataFrame(rows)
 one=a.filter(regex='effect').to_numpy()
 assert np.max(abs(one[0]-one[1,::-1]))<1.e-7 and np.max(abs(one[2]-one[2,::-1]))<1.e-7
 save(a,'edge_uniform')
 return a
if __name__=='__main__':
 a,b=width_test()
 x=moments(a,b);m=uniform_beam()
 p=cut_test(a,b);d=p[p.stop==9]
 print(x[['mode','high_peak','high_first','high_last','high_ends']].round(4).to_string(index=False))
 print(d[['start','physical_peak','high_first','tail','ends']].round(4).to_string(index=False))
 record=dict(B1=bool(x.iloc[-2].high_peak==9),B2=bool(x.iloc[-1].high_ends>=.50),B3=bool((d.start==d.physical_peak).sum()>=4),
  followed=int((d.start==d.physical_peak).sum()),flat_share=x.iloc[-1].high_ends,reverse_peak=int(x.iloc[-2].high_peak))
 print(record)
 (PROD/'edge_score.json').write_text(json.dumps(record,indent=2))

