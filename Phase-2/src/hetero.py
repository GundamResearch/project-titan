"""Inhomogeneous test solids. Cross-specimen sensitivity only, not histological inference."""
from fragment import *
from identified import new_chain,prep,coeff,crossing,wval,INF
# A continuous exterior before the mathematical slit. The root planes are cuts, not shell faces.
def material(case):
 n,r,depth,ratio,tip,strip,bond=case
 total=[0.,0.,0.]
 def local(x,weights):
  a=x[:,0]*2140+550
  h=720-x[:,2]/r*2140
  left=branch_data(0,h)
  right=branch_data(1,h)
  wall=np.where(h<230,
       np.minimum(a-np.where(a<575,left[0],right[0]),np.where(a<575,left[1],right[1])-a),
       np.minimum(a-left[0],right[1]-a))
  mask=h>=592
  inner=np.where(a<549,left[1]-a,a-right[0])
  wall=np.where(mask,np.minimum(wall,inner),wall)
  # Proxy distances to nearest transverse face or AP margin, measured along those axes.
  ml=20.-abs(x[:,1])*1000
  shell=np.minimum(ml,wall/2.14)<depth*(1+tip*np.clip((530.-h)/300.,0.,1.))
  # Also cover the two cropped tips, excluding the cut bases.
  shell|=(h-np.where(a<575,200,120))*r/2.14<depth
  j=(abs(a-left[1])/2.14<5.)&(h>=230)&(h<=592)
  total[0]+=weights[~shell].sum()
  total[1]+=weights[j].sum()
  y=np.where(shell,1.,ratio)*np.where(j,strip,1.)
  total[2]+=weights@y
  return y
 def assembly(x,c,nu):return elastic(x,c,nu,local)
 result=process((n,720,40.,r,bond,0.,214.),assembler=assembly)
 for s in result:
  vol=s['volume_m3']
  s.update(shell_mm=depth,core_ratio=ratio,extra_tip=tip,strip=strip,core_volume=total[0]/vol,strip_volume=total[1]/vol,weighted_modulus=total[2]/vol)
 return result
def cases():
 motifs=[(0.,1.,0.,1.),(0.,1.,0.,.1),(0.,1.,0.,.01),(0.,1.,0.,.001)]
 motifs+=[(d,c,0.,1.) for d,c in product([3.,6.,10.],[.01,.1,.4])]
 motifs.extend([(6.,.1,1.,1.),(6.,.1,0.,.01)])
 out=[(1,v,*m,b)for m,v,b in product(motifs,[1.,.4],[0.,1.])]
 out.extend([(2,v,*m,b)for m,v,b in product([motifs[i]for i in [0,3,4,8,13,14]],[1.,.4],[0.,1.])])
 return out
def main():
 records=batch(material,cases(),'material',4)
 d=pd.DataFrame([v for rs in records for v in rs]);save(d,'K_material')
 ix=['level','vertical','band','side','shell_mm','core_ratio','extra_tip','strip']
 a=d[d.bond==0].set_index(ix)
 b=d[d.bond==1].set_index(ix)
 z=b.join(a[['fixed','floating','core_volume','weighted_modulus']].add_suffix('_slit')).reset_index()
 for k in ['core_volume','weighted_modulus']:
  assert np.allclose(z[k],z[k+'_slit'],atol=1e-11,rtol=0.)
 z['gain_local']=1-z.fixed/z.fixed_slit
 z['gain_free']=1-z.floating/z.floating_slit
 assert z.gain_local.min()>-1.e-8
 save(z,'K_core_effect')
 ps=list(map(prep,new_chain()))
 y=[]
 for t,g in z.groupby([k for k in ix if k!='vertical']):
  a=g.set_index('vertical')
  res={}
  for j,col in enumerate(['fixed','fixed_slit']):
   c,h=[coeff(p,limit='two',attached=x)for p,x in zip(ps,a.loc[[.4,1.],col])]
   res[col+'_k']=crossing(c,h)[0];res[col+'_locked']=wval(c,INF)/wval(h,INF)
  y.append({**dict(zip([k for k in ix if k!='vertical'],t)),**res,'diff':res['fixed_locked']-res['fixed_slit_locked']})
 q=pd.DataFrame(y);save(q,'K_core_transmission')
 print(z.query("level==2 and vertical==1 and band=='middle'")[['side','shell_mm','core_ratio','extra_tip','strip','core_volume','gain_local','gain_free']].round(5).to_string(index=False))
if __name__=='__main__':main()
