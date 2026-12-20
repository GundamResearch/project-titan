"""A deliberately simplified, scale-bar-based paired test solid with a zero-width virtual cut."""
from iso3 import *
@lru_cache(None)
def read():return pd.read_csv(R/'data/2A8.csv')
BANDS=dict(middle=(410,530),higher=(260,380),lower=(510,630))
LEVELS=[(9,3,26),(16,5,16),(24,7,10),(34,9,7)]
def branch_data(side,lines,offset=0.):
 df=read().dropna(subset=['left_outer'if not side else 'right_outer'])
 lo,hi=['left_outer','left_inner']if not side else ['right_inner','right_outer']
 x=np.interp(lines,df.y_px,df[lo]);y=np.interp(lines,df.y_px,df[hi])
 mask=(lines>=230)&(lines<=592)
 if offset:(x if side else y)[mask]+=offset*np.sin(np.pi*(lines[mask]-230)/(592-230))
 return x,y
def geometry(n=1,root=720,width=40.,vertical=1.,bond=1.,offset=0.,scale=214.,order=1):
 nx,ny,dz=LEVELS[n]
 if order==2:
  nx,ny,dz=[(5,1,32),(8,2,20),(12,3,14),(16,3,11)][n]
  nx*=2;ny*=2
 sy=.100/scale
 xyz=[];blocks=[];foot=[];join={};links=[];grids=[]
 xi,yi=np.linspace(0,1,nx+1)[:,None,None],np.linspace(-.5,.5,ny+1)[None,:,None]
 around=[p for pair in BANDS.values() for p in pair]
 span=362*bond
 for side in [0,1]:
  top=200 if side==0 else 120
  h=layers([t for t in list(read().y_px)+around+[root] if top<=t<=root],dz)[::-1]
  if order==2:h=np.sort(np.r_[h,.5*(h[1:]+h[:-1])])[::-1]
  lo,hi=branch_data(side,h,offset)
  x=(lo+xi*(hi-lo)-550)*sy
  y=yi*width*.001
  z=(root-h)*sy*vertical
  loc=np.stack(np.broadcast_arrays(x,y,z),axis=-1)
  inds=np.full(loc.shape[:3],-1,dtype='i')
  for k,v in enumerate(h):
   if bond>0 and abs(v-411)<=span/2+1.e-7:
    if side:inds[0,:,k]=join[round(v,7)]
  mask=inds<0;inds[mask]=len(xyz)+np.arange(mask.sum())
  xyz.extend(loc[mask])
  if side==0:
   for k,v in enumerate(h):
    if bond>0 and abs(v-411)<=span/2+1.e-7:join[round(v,7)]=inds[-1,:,k]
  else:
   assert np.max(abs(loc-np.array(xyz)[inds]))<1.e-10
  foot.append(inds[:,:,0].ravel())
  if order==1:blocks.append(elements(inds))
  else:
   blocks.append(np.column_stack([inds[i:i+nx-1:2,j:j+ny-1:2,k:k+len(h)-2:2].ravel()for k in range(3) for j in range(3)for i in range(3)]))
  grids.append((h,inds))
 xyz=np.array(xyz);cells=np.vstack(blocks)
 F=np.zeros((len(xyz),3,2*len(BANDS)))
 for side,(h,inds) in enumerate(grids):
  w=np.ones(ny+1);w[1:-1]=2
  if order==2:w[1::2]=4
  w/=w.sum()
  edge=inds[-1 if side else 0]
  for j,(a,b)in enumerate(BANDS.values()):
   dof=2*j+side
   for k in range(0,len(h)-order,order):
    if h[k]>b+1.e-8 or h[k+order]<a-1.e-8:continue
    for m,q in enumerate(([.5,.5]if order==1 else [1./6,4./6,1./6])):
     F[edge[:,k+m],0,dof]+=w*(2*side-1)*(h[k]-h[k+order])*q/(b-a)
   assert np.isclose(F[:,0,dof].sum(),2*side-1)
   assert np.isclose(abs(xyz[:,2]@F[:,0,dof]),(root-.5*(a+b))*sy*vertical)
 return xyz,cells,F,foot
def process(case,order=1,assembler=elastic):
 n,root,width,v,bond,offset,scale=case
 xyz,cells,F,base=geometry(*case,order=order)
 C,U,H,X,s=response(xyz,cells,F,base,assembler=assembler)
 s.update(level=n,root=root,width_mm=width,vertical=v,bond=bond,seam=offset,scale=scale)
 out=[]
 for b,band in enumerate(BANDS):
  for side in (0,1):
   j=b*2+side;other=1-side
   h=np.arange(other*3,other*3+3)
   g=U[h,j]
   Z=H[h][:,h]
   c=C[j,j]
   def relaxed(choice):
    if not bond:return c
    z=np.ix_(choice,choice)
    return c+g[choice]@np.linalg.solve(Z[z],g[choice])
   x=relaxed([0,1,2]);rot=relaxed([2]);slide=relaxed([0])
   assert np.all(np.array([x,rot,slide])/c>=1-1.e-7)
   loadz=abs(F[:,0,j]@xyz[:,2])
   m=g[2]-(X[other,0]-X[side,0])*g[1]
   M=loadz*(2*side-1)
   assert abs(U[side*3+2,j]+m+M)<1e-7
   out.append(dict(**s,band=band,side='R'if side else'L',fixed=c,rotfree=rot,slide=slide,release_z=relaxed([1]),only_vertical=relaxed([0,2]),only_horizontal=relaxed([1,2]),only_rotation=relaxed([0,1]),floating=x,far_shear=-g[0]/(2*side-1),far_vertical=g[1],far_moment=-m/M,couple=(X[other,0]-X[side,0])*g[1]/M,local_torque=-g[2]/M,load_height=loadz,energy_pair=1+2*C[b*2,b*2+1]/(C[b*2,b*2]+C[b*2+1,b*2+1])))
 print(case,len(cells),round(out[0]['fixed']*1e9,3),flush=True)
 return out
def calculate(case):return process(case)
def cases(pilot=False):
 def z(n=1,root=720,w=40.,v=1.,bond=1.,offset=0.,scale=214.):
  return (n,root,w,v,bond,offset,scale)
 allcases=[]
 for joint in [0.,1.]:
  for n in ([0]if pilot else [0,1,2,3]):
   for v in [1.,.4]:allcases.append(z(n=n,v=v,bond=joint))
  if pilot:continue
  for w,r,v in product([20.,40.,60.],[665,720,760],[1.,.4]):
   allcases.append(z(w=w,root=r,v=v,bond=joint))
  for scale in [206.,222.]:allcases.append(z(scale=scale,bond=joint))
  for offset in [-42.,42.]:allcases.append(z(offset=offset,bond=joint))
 if not pilot:
  for bond in [.10,.25,.50,.75]:allcases.append(z(bond=bond))
 return list(dict.fromkeys(allcases))
def compare(df):
 eq=['level','root','width_mm','vertical','seam','scale','side','band']
 cols=['fixed','rotfree','slide','release_z','only_vertical','only_horizontal','only_rotation','floating','volume_m3']
 z=df.query("bond==0")[eq+cols].set_index(eq)
 assert z.index.is_unique
 g=df.query("bond>0").join(z.add_suffix('_slit'),on=eq)
 for s in cols:g[s+'_fraction']=g[s]/g[s+'_slit']
 assert np.allclose(g.volume_m3_fraction,1.,atol=1.e-10,rtol=0.)
 assert g.fixed_fraction.max()<1.0000001
 return g
def main():
 pilot='--pilot'in sys.argv
 records=batch(calculate,cases(pilot),'paired_bases',4)
 d=pd.DataFrame([r for row in records for r in row]);q=compare(d)
 sel=q.query('vertical==1 and width_mm==40 and root==720 and bond==1 and scale==214 and seam==0 and band=="middle"')
 cols=['level','side','fixed_fraction','rotfree_fraction','floating_fraction','far_shear','far_moment','couple','energy_pair']
 print(sel[cols].round(4).to_string(index=False))
 if pilot:return
 save(d,'K_fragment');save(q,'K_matched')
 main=sel[sel.level==2]
 assert len(main)==2
 write('K_score',dict(K=bool(main.fixed_fraction.max()<=.90),n=len(d),states=len(records),mesh=2,max_volume_delta=abs(q.volume_m3_fraction-1).max(),fixed=main.fixed_fraction.tolist(),float=main.floating_fraction.tolist(),reaction=main.far_moment.tolist(),couple=main.couple.tolist()))
if __name__=='__main__':main()
