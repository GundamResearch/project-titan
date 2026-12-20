"""Portable binary64 reference for the complete static sensitivity design."""
from global_scan import *
class Portable:
 def __init__(self,b,block=8192):
  self.geometry=pack_geom(b);self.block=block
  self.samples=0
 def run(self,x):
  start=time.perf_counter()
  assert x.ndim==2 and x.shape[0]==16
  y=np.concatenate([self.blocksolve(x[:,i:i+self.block])for i in range(0,x.shape[1],self.block)],axis=1)
  self.samples+=x.shape[1]
  return y,time.perf_counter()-start
 def blocksolve(self,z):
  eta,fill,fraction,shift,tilt,scale,down,fx,acc,angle,lf,strain,base,ap,width,ridge=z
  angle=angle*(np.pi/180)
  gravity=acc+9.80665
  invZ=6.e-6/(ap*ap*width*.70)
  invA=1.e-6/(ap*width*.70)
  peakL=peakH=mL=mH=bL=bH=rootB=stress=0.
  mx=np.maximum
  for i,a in enumerate(self.geometry):
   dx,dz=a[0],a[1]
   l1=(a[2]-shift)*fraction
   l2=(a[3]-shift)*fraction
   h1=l1+a[4]*np.minimum(1.,eta*(1.+tilt*a[6]))
   h2=l2+a[5]*np.minimum(1.,eta*(1.+tilt*a[7]))
   ms=(a[8]+(scale-1.)*a[9])*gravity+(a[12]-shift)*fx+a[13]*down
   mh=ms+(ridge*a[10]+fill*a[11])*gravity
   xl=2*mx(ms,0)/(l1+l2);xh=2*mx(mh,0)/(h1+h2)
   sl=(dz+l2-l1)/dx;sh=(dz+h2-h1)/dx
   tl=xl*np.sqrt(1.+sl*sl);th=xh*np.sqrt(1.+sh*sh)
   peakL=mx(peakL,tl);peakH=mx(peakH,th)
   mL=mL+mx(tl*dx*lf,ms*angle/strain)
   mH=mH+mx(th*dx*lf,mh*angle/strain)
   if i:
    dm=np.abs(xh-prevH);rb=dm*(h1-base*(a[2]-shift))
    bH=mx(bH,dm*h1);bL=mx(bL,np.abs(xl-prevL)*l1)
    rootB=mx(rootB,rb)
    stress=mx(stress,rb*invZ+np.abs(xh*sh-prevZ)*invA)
   prevL=xl;prevH=xh;prevZ=xh*sh
  return np.vstack([peakH/peakL,mH/mL,bH/bL,stress,rootB,peakH,(mL-mH)*(1060./300000.)])
def main():
 b=read_basis()
 runner=Portable(b)
 x=sample(8,284328)[0]
 exact=np.array([reference(b,q) for q in x.T]).T
 cpu=runner.run(x)[0]
 np.testing.assert_allclose(cpu,exact,rtol=1e-11,atol=1e-8)
 err=compare('NumPy_vs_cross_products',cpu,exact)
 t0=time.perf_counter()
 sensitivity(b,runner,17,8)
 save_json(OUT/'portable.json',dict(samples=runner.samples-256,total_s=time.perf_counter()-t0,reference=err))
if __name__=='__main__':main()
