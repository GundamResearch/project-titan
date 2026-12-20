/* TITAN. Constant geometry shared across intact presacral joints.
 Inputs scaled before entry. All outputs have a separate contiguous column.
 Both implementations explicitly use square roots and division, no fast-math. */
#ifdef __CUDACC_RTC__
#ifdef SINGLE
typedef float R;
#define SQ(x) sqrtf(x)
#define MX(a,b) fmaxf((a),(b))
#define ABS(x) fabsf(x)
#else
typedef double R;
#define SQ(x) sqrt(x)
#define MX(a,b) fmax((a),(b))
#define ABS(x) fabs(x)
#endif
#define V R
#define IN(j) x[(j)*n+idx]
#define STORE(j,y) out[(j)*n+idx]=(y)
#define VEC(a) ((R)(a))
#define KVAL(j) (geom[(i)*20+(j)])
extern "C" __global__ void scan(const R* __restrict__ x,const R* __restrict__ geom,R* __restrict__ out,int n){
 int idx=threadIdx.x+blockDim.x*blockIdx.x;
 if(idx>=n)return;
#else
typedef double R;
typedef double V __attribute__((ext_vector_type(8)));
typedef double U __attribute__((ext_vector_type(8),aligned(1)));
#define IN(j) (*(const U*)(x+(j)*n+idx))
#define STORE(j,y) *(U*)(out+(j)*n+idx)=(y)
#define VEC(a) ((V)((R)(a)))
#define KVAL(j) VEC(geom[(i)*20+(j)])
#define SQ(a) __builtin_elementwise_sqrt(a)
#define MX(a,b) ((a)>(b)?(a):(b))
#define ABS(a) __builtin_elementwise_abs(a)
__declspec(dllexport) int scan512(const R* __restrict x,const R* __restrict geom,R* __restrict out,int n,int start,int end){
 if((end-start)%8 || end>n || start<0)return -1;
 for(int idx=start;idx<end;idx+=8){
#endif
 const V zero=VEC(0.),one=VEC(1.),two=VEC(2.);
 const V eta=IN(0),fill=IN(1),fraction=IN(2),shift=IN(3),tilt=IN(4),head=IN(5)-one;
 const V down=IN(6),fx=IN(7),gravity=IN(8)+VEC(9.80665),angle=IN(9)*VEC(0.017453292519943295);
 const V lf=IN(10),strain=IN(11),base=IN(12),ap=IN(13),width=IN(14),ridge=IN(15);
 V prevL=zero,prevH=zero,prevZ=zero,peakL=zero,peakH=zero,mL=zero,mH=zero,bL=zero,bH=zero,rootB=zero,stress=zero,peakAngle=zero;
 const V invZ=VEC(6.e-6)/(ap*ap*width*VEC(.70)),invA=VEC(1.e-6)/(ap*width*VEC(.70));
 for(int i=0;i<21;i++){
  const V dx=KVAL(0),dz=KVAL(1),l1=(KVAL(2)-shift)*fraction,l2=(KVAL(3)-shift)*fraction;
  const V u1=eta*(one+tilt*KVAL(6)),u2=eta*(one+tilt*KVAL(7));
  const V h1=l1+KVAL(4)*(-MX(-one,-u1)),h2=l2+KVAL(5)*(-MX(-one,-u2));
  const V ms=(KVAL(8)+head*KVAL(9))*gravity+(KVAL(12)-shift)*fx+KVAL(13)*down;
  const V mh=ms+(ridge*KVAL(10)+fill*KVAL(11))*gravity;
  const V xl=two*MX(ms,zero)/(l1+l2),xh=two*MX(mh,zero)/(h1+h2);
  const V sl=(dz+l2-l1)/dx,sh=(dz+h2-h1)/dx;
  const V tl=xl*SQ(one+sl*sl),th=xh*SQ(one+sh*sh);
  peakL=MX(peakL,tl);peakH=MX(peakH,th);
  mL+=MX(tl*dx*lf,ms*angle/strain);
  mH+=MX(th*dx*lf,mh*angle/strain);
  if(i>0){
   const V dm=ABS(xh-prevH);
   const V rb=dm*(h1-base*(KVAL(2)-shift));
   bH=MX(bH,dm*h1);bL=MX(bL,ABS(xl-prevL)*l1);
   rootB=MX(rootB,rb);
   const V s=rb*invZ+ABS(xh*sh-prevZ)*invA;
   stress=MX(stress,s);
  }
  prevL=xl;prevH=xh;prevZ=xh*sh;
 }
 STORE(0,peakH/peakL);STORE(1,mH/mL);STORE(2,bH/bL);
 STORE(3,stress);STORE(4,rootB);STORE(5,peakH);
 STORE(6,(mL-mH)*VEC(1060./300000.));
#ifndef __CUDACC_RTC__
 }
 return (end-start)/8;
#endif
}