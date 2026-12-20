"""Biplanar fragment scenarios from Fig. 21 A and B. Never infer a complete post height.
Lengths in metres. The artificial prismatic extension is below the cropped window.
"""
from iso3 import *
from quadratic import quadratic
bands={'upper':(150,270),'mid':(450,570),'lower':(575,695)}
@lru_cache(None)
def datum():return pd.read_csv(R/'data/2A3.csv')
def shape(z,width_ratio=1.,offset=0.,scale=305.,taper=True):
 df=datum()
 def at(col,b=0.):return np.interp(z+b,df.y_px,df[col])
 l=at('A_left');r=at('A_right')
 b=(at('B_right',offset)-at('B_left',offset))*width_ratio
 f=.100/scale
 x=f*((r+l)/2-313) if taper else np.zeros_like(z)
 return x,.5*(r-l)*f,.5*b*f
def model(n=1,profile='ellipse',base=0,width=1.,offset=0.,scale=305.,bend=True):
 nx,ny,dz=[(3,2,50),(5,3,33),(7,4,24),(9,5,18)][n];nx*=2;ny*=2
 h=layers(list(datum().y_px)+[p for v in bands.values()for p in v]+[940+base*.01*scale],dz)[::-1]
 h=np.sort(np.r_[h,.5*(h[:-1]+h[1:])])[::-1]
 x,a,b=shape(h,width,offset,scale,bend)
 xi=np.linspace(-1,1,nx+1)[:,None,None];yi=np.linspace(-1,1,ny+1)[None,:,None]
 if profile=='ellipse':X=x+a*xi*np.sqrt(1-.5*yi**2);Y=b*yi*np.sqrt(1-.5*xi**2)
 elif profile=='rect':X=x+a*xi;Y=b*yi
 else:raise KeyError(profile)
 Z=.100*(h[0]-h)/scale
 v=np.stack(np.broadcast_arrays(X,Y,Z),axis=-1);xyz=v.reshape(-1,3)
 g=np.arange(len(xyz)).reshape(v.shape[:3])
 c=np.column_stack([g[i:i+nx-1:2,j:j+ny-1:2,k:k+len(h)-2:2].ravel()for k in range(3)for j in range(3)for i in range(3)])
 foot=[g[:,:,0].ravel()]
 F=np.zeros((len(xyz),3,len(bands)*6));w=np.ones(ny+1);w[1:-1]=2;w[1::2]=4;w/=w.sum()
 for side in (0,1):
  end=g[-1 if side else 0]
  for j,(bot,top)in enumerate(bands.values()):
   for k in range(0,len(h)-2,2):
    if h[k]>top+1e-7 or h[k+2]<bot-1e-7:continue
    for v,t in enumerate([1.,4.,1.]):
     f=w*t*(h[k]-h[k+2])/(6.*(top-bot))
     for q in range(3):F[end[:,k+v],q,6*j+side*3+q]+=f
   assert abs((F[:,0,6*j+side*3]@xyz[:,2])-(h[0]-.5*(bot+top))*.100/scale)<1.e-10
 assert np.allclose(F.sum(0),np.tile(np.eye(3),(1,len(bands)*2)))
 return xyz,c,F,foot
def calculate(case):
 n,p,b,w,o,s,t=case
 xyz,c,F,feet=model(*case)
 C,T,H,X,stats=response(xyz,c,F,feet,assembler=quadratic)
 stats.update(level=n,profile=p,extension_mm=b,width_scale=w,registration=o,scale=s,curvature=t,height=xyz[:,2].max())
 for k in range(3):
  for j in range(3):
   i=6*k;l=6*j+3
   a,d=C[i,i],C[l,l]
   pref=f'{list(bands)[k]}_{list(bands)[j]}'
   stats.update({pref:1-2*C[i,l]/(a+d),pref+'_best':1-C[i,l]/np.sqrt(a*d)})
 for k,name in enumerate(bands):
  i=6*k;l=i+3
  P=C[i:i+6,i:i+6]
  stats.update(matrix_out(P,prefix=name+'_port'))
  stats[name+'_L']=C[i,i];stats[name+'_R']=C[l,l]
  def ratio(y):
   y=np.array(y)
   return y@P@y/(y[:3]@P[:3,:3]@y[:3]+y[3:]@P[3:,3:]@y[3:])
  for j in [.5,.75,.9]:
   stats[name+'_balance_'+str(int(100*j))]=np.mean([ratio([-1,0,0,j,0,0]),ratio([-j,0,0,1,0,0])])
  for angle in [5,10,20]:
   q=np.tan(np.deg2rad(angle))
   stats[name+'_ML_'+str(angle)]=np.mean([ratio([-1,q*f,0,1,q*f,0])for f in [-1,1]])
   stats[name+'_twist_'+str(angle)]=np.mean([ratio([-1,q*f,0,1,-q*f,0])for f in [-1,1]])
 print(case,len(c),round(stats['mid_mid'],4),flush=True)
 return stats
def cases():
 a=[]
 for p,b in product(['ellipse','rect'],[0,100,250]):
  for n in [0,1,2,3]:a.append((n,p,b,1.,0.,305.,True))
  for w,o in product([.75,1.,1.25],[-40.,0.,40.]):a.append((1,p,b,w,o,305.,True))
  a.append((1,p,b,1.,0.,94500/297,True));a.append((1,p,b,1.,0.,305.,False))
 return list(dict.fromkeys(a))
def main():
 a=cases()
 if '--pilot'in sys.argv:a=a[:2]
 d=pd.DataFrame(batch(calculate,a,'isolated',4))
 x=d.query("level==1 and width_scale==1 and registration==0 and scale==305 and curvature==True")
 print(x[['profile','extension_mm','mid_mid','upper_upper','lower_lower','mid_upper','mid_balance_75','mid_ML_10']].round(4).to_string(index=False))
 if '--pilot'not in sys.argv:save(d,'L_2A3')
if __name__=='__main__':main()
