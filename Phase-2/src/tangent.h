/* TITAN II, elastic work under one prescribed pattern. C and NVRTC interface after TITAN I. */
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
#define KVAL(j) (geom[12*(i)+(j)])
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
#define KVAL(j) VEC(geom[12*(i)+(j)])
#define SQ(a) __builtin_elementwise_sqrt(a)
#define MX(a,b) ((a)>(b)?(a):(b))
#define ABS(a) __builtin_elementwise_abs(a)
__declspec(dllexport) int scan512(const R* __restrict x,const R* __restrict geom,R* __restrict out,int n,int start,int end){
 if((end-start)%8 || end>n || start<0)return -1;
 for(int idx=start;idx<end;idx+=8){
#endif
 const V zero=VEC(0.),one=VEC(1.),two=VEC(2.);
 const V share=IN(0),last=IN(1),base=IN(2),pre=IN(3),post=IN(4),kd=IN(5),ks=IN(6);
 const V sc=IN(7),tc=IN(8),alt=IN(9),head=IN(10),flat=IN(11),fill=IN(12),blend=IN(13),dc=IN(14),prox=IN(15);
 V lo=zero,lowOrd=zero,lowPeak=zero;
 for(int s=0;s<2;s++){
  const V ea=base*(one+blend*(VEC(geom[144*s+8])-one));
  V diag[12],off[12],arm[12],t[12],m[12];
  V den0=zero,den1=zero,ord0=zero,ord1=zero,den2=zero,ord2=zero;
  for(int j=0;j<12;j++){
   int i=12*s+j;
   V l=KVAL(0),r=KVAL(1);
   arm[j]=r;
   V ls=j<3?sc:(j==3?dc:tc);
   V rs=j<2?sc:(j==2?dc:tc);
   V corr=j<2?prox:(j==2?last:share);
   off[j]=KVAL(4)*rs*corr;
   V c=KVAL(2)*ls+KVAL(3)*rs;
   V modulation=(one+(j%2?alt:-alt))*(j==3?one+head:one);
   V gr=(one-flat)*KVAL(5)+flat*KVAL(9);
   V native=(one-fill)*((one-flat)*KVAL(6)+flat*KVAL(10))+fill*((one-flat)*KVAL(7)+flat*KVAL(11));
   t[j]=gr*modulation/r;
   m[j]=native*modulation/r;
   if(j==0){den0=c+r*r/ks;ord0=den0+l/(ea*post);}
   if(j==1){
    V k=c+l/(ea*post)+r*r/ks;
    den1=k-off[0]*off[0]/den0;
    ord1=k-off[0]*off[0]/ord0;
   }
   if(j==2){
    V k=c+l/(ea*pre)+r*r/kd;
    den2=k-off[1]*off[1]/den1;
    ord2=k-off[1]*off[1]/ord1;
   }
   diag[j]=c+l/ea;
  }
  V rb=off[2]*off[2]/den2;
  V ro=off[2]*off[2]/ord2;
  diag[3]-=rb;
  V W=zero,actual=zero,peak=zero,maxStrain=zero;
  for(int j=3;j<12;j++){
   V u=diag[j]*t[j],v=diag[j]*m[j];
   if(j>3){u+=off[j-1]*t[j-1];v+=off[j-1]*m[j-1];}
   if(j<11){u+=off[j]*t[j+1];v+=off[j]*m[j+1];}
   W+=u*t[j];actual+=v*m[j];peak=MX(peak,ABS(u/arm[j]));maxStrain=MX(maxStrain,t[j]/ea);
  }
  V t2=-off[2]*t[3]/den2;
  V t1=-off[1]*t2/den1;
  maxStrain=MX(maxStrain,t2/(ea*pre));maxStrain=MX(maxStrain,t1/(ea*post));
  V ordinary=W+t[3]*t[3]*(rb-ro);
  if(!s){lo=W;lowOrd=ordinary;lowPeak=peak;}
  else{
   V mass=(one-fill)*VEC(geom[288])+fill*VEC(geom[289]);
   STORE(0,lo/W);STORE(1,lo/actual);STORE(2,lo/actual*mass*mass);
   STORE(3,peak/lowPeak);STORE(4,lowOrd/ordinary);
   STORE(5,maxStrain);STORE(6,peak);STORE(7,rb*t[3]*t[3]/W);
  }
 }
#ifndef __CUDACC_RTC__
 }
 return (end-start)/8;
#endif
}
