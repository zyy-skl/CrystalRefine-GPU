// XtalRefine 0.14.0-beta.1. FP64 summation over complete conventional symmetry operations,
// register-slimmed shared-atom-tiled column-major Jacobian, 7-slice balanced radix-256 Ozaki INT8 Tensor Core
// exact FP64 normal equations, GPU-resident weights/stats/restraint merge, cooperative panel Cholesky & covariance,
// GPU 3D FFT + 26-neighbour peak extraction + float32 CCP4 cast, and direct-Fourier peak Newton refinement.
// These kernels use Ampere-or-later cp.async and INT8 MMA. The compile-time
// check prevents accidentally bundling a cubin for the compiler's default SM.
#if defined(__CUDA_ARCH__) && defined(XTR_TARGET_SM) && __CUDA_ARCH__ != (10 * XTR_TARGET_SM)
#error NVRTC architecture differs from the requested XtalRefine kernel target
#endif
extern "C" __global__ void evaluate_general_v10(
 int nr,int na,int np,int ne,int ns,int derivatives,double scale,int exti_index,double exti_x,
 const double* refs,const double* ext_g,const double* atoms,const int* isotropic,
 const int* elements,const int* starts,const int* parameter,const double* coefficient,
 const double* scattering,const double* reciprocal,const double* symmetry,const double* fab,double* result,double* jac)
{
 int r=blockIdx.x*blockDim.x+threadIdx.x;if(r>=nr)return;
 const double pi=3.1415926535897932384626433832795;
 double hv[3]={refs[r*4],refs[r*4+1],refs[r*4+2]},ss=refs[r*4+3],fr=(fab!=0)?fab[r*2]:0.0,fi=(fab!=0)?fab[r*2+1]:0.0;
 if(derivatives)for(int j=0;j<np;j++)jac[r*np+j]=0;
 double f2=0,gh=0,invSqrtU=1.0,invU32=1.0,s2=2.0*scale*scale;
 for(int pass=0;pass<(derivatives?2:1);pass++){
  if(pass==1){
   f2=fr*fr+fi*fi;
   if(exti_index>=0){gh=ext_g[r];double c=gh*exti_x,u=1.0+c*f2;invSqrtU=1.0/sqrt(u);invU32=invSqrtU/u;s2=2.0*scale*scale*(1.0+0.5*c*f2)*invU32;}
  }
  for(int a=0;a<na;a++){
   const double* p=atoms+a*10;int e=elements[a];double f=scattering[(r*ne+e)*2],g=scattering[(r*ne+e)*2+1];double dr[10]={0},di[10]={0};
   for(int op=0;op<ns;op++){
    const double* sy=symmetry+op*12;
    double q[3]={hv[0]*sy[0]+hv[1]*sy[3]+hv[2]*sy[6],
                 hv[0]*sy[1]+hv[1]*sy[4]+hv[2]*sy[7],
                 hv[0]*sy[2]+hv[1]*sy[5]+hv[2]*sy[8]};
    double h=q[0]*reciprocal[0],k=q[1]*reciprocal[1],l=q[2]*reciprocal[2];
    double uc[6]={h*h,k*k,l*l,2*k*l,2*h*l,2*h*k},u=0;for(int j=0;j<6;j++)u+=uc[j]*p[j+4];
    double dw=isotropic[a]?exp(-8*pi*pi*p[4]*ss):exp(-2*pi*pi*u);
    double phase=2*pi*(q[0]*p[0]+q[1]*p[1]+q[2]*p[2]+hv[0]*sy[9]+hv[1]*sy[10]+hv[2]*sy[11]);
    double c=cos(phase),s=sin(phase),br=dw*(f*c-g*s),bi=dw*(f*s+g*c),ar=p[3]*br,ai=p[3]*bi;
    if(pass==0){fr+=ar;fi+=ai;continue;}
    for(int j=0;j<3;j++){dr[j]+=-2*pi*q[j]*ai;di[j]+=2*pi*q[j]*ar;}dr[3]+=br;di[3]+=bi;
    for(int j=0;j<6;j++){double z=isotropic[a]?(j==0?-8*pi*pi*ss:0):-2*pi*pi*uc[j];dr[j+4]+=z*ar;di[j+4]+=z*ai;}
   }
   if(pass==1)for(int j=0;j<10;j++)for(int v=starts[a*10+j];v<starts[a*10+j+1];v++)jac[r*np+parameter[v]]+=s2*(fr*dr[j]+fi*di[j])*coefficient[v];
  }
 }
 f2=fr*fr+fi*fi;
 if(exti_index>=0){
  gh=ext_g[r];double c=gh*exti_x,u=1.0+c*f2;invSqrtU=1.0/sqrt(u);invU32=invSqrtU/u;
  result[r*3]=fr;result[r*3+1]=fi;result[r*3+2]=scale*scale*f2*invSqrtU;
  if(derivatives){jac[r*np]+=2.0*scale*f2*invSqrtU;jac[r*np+exti_index]+=-0.5*scale*scale*gh*f2*f2*invU32;}
 }else{
  result[r*3]=fr;result[r*3+1]=fi;result[r*3+2]=scale*scale*f2;
  if(derivatives)jac[r*np]+=2.0*scale*f2;
 }
}

template<int Block>
__device__ __forceinline__ void eval_trial_core(
 int nr,int na,int ne,int nFold,int centricPair,double latWeight,double scale,int exti_index,double exti_x,
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms,
 const int* __restrict__ isotropic,const int* __restrict__ elements,
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry,
 const double* __restrict__ fab,double* __restrict__ result,int cacheRows,double* __restrict__ phaseCache)
{
 __shared__ double sh_sym[48*12];
 __shared__ double sh_rec[3];
 __shared__ double sh_atoms[32*10];
 __shared__ int sh_iso[32];
 __shared__ int sh_ele[32];
 __shared__ short4 sh_qt24[24][64];
 int tid=threadIdx.x;
 int cachedSym=(nFold<=48)?(nFold*12):0;
 for(int i=tid;i<cachedSym;i+=Block)sh_sym[i]=symmetry[i];
 if(tid<3)sh_rec[tid]=reciprocal[tid];
 __syncthreads();
 const double* symSrc=(nFold<=48)?sh_sym:symmetry;
 int r=blockIdx.x*Block+tid;
 bool active=(r<nr);
 const double two_pi=6.283185307179586476925286766559;
 const double minus_two_pi2=-19.739208802178717237668981999752;
 const double minus_eight_pi2=-78.956835208714868950675927999008;
 const double inv24=1.0/24.0;
 double hv0=0.0,hv1=0.0,hv2=0.0,ss=0.0,fr=0.0,fi=0.0;
 if(active){
  hv0=refs[r*4];hv1=refs[r*4+1];hv2=refs[r*4+2];ss=refs[r*4+3];
  if(fab!=0){fr=fab[r*2];fi=fab[r*2+1];}
 }
 double iso_z=minus_eight_pi2*ss;
 double rec0=sh_rec[0],rec1=sh_rec[1],rec2=sh_rec[2];
 double wCentric=2.0*latWeight;

 // The Ozaki pack space is dead between the solve and the next Jacobian.
 // Snapshot the exact packed input along with a bounded prefix of exp/sincos.
 if(cacheRows>0)for(int t=r;t<na*10;t+=gridDim.x*Block)phaseCache[t]=atoms[t];
 if(nFold<=4){
  double cq0[4],cq1[4],cq2[4],cuc0[4],cuc1[4],cuc2[4],cuc3[4],cuc4[4],cuc5[4],ctsh[4];
  if(active){
   #pragma unroll
   for(int k=0;k<4;k++){
    if(k<nFold){
     const double* sy=symSrc+k*12;
     double q0=fma(hv0,sy[0],fma(hv1,sy[3],hv2*sy[6]));
     double q1=fma(hv0,sy[1],fma(hv1,sy[4],hv2*sy[7]));
     double q2=fma(hv0,sy[2],fma(hv1,sy[5],hv2*sy[8]));
     cq0[k]=q0;cq1[k]=q1;cq2[k]=q2;
     double h=q0*rec0,kk=q1*rec1,l=q2*rec2;
     cuc0[k]=h*h;cuc1[k]=kk*kk;cuc2[k]=l*l;cuc3[k]=2.0*kk*l;cuc4[k]=2.0*h*l;cuc5[k]=2.0*h*kk;
     ctsh[k]=fma(hv0,sy[9],fma(hv1,sy[10],hv2*sy[11]));
    }
   }
  }
  for(int a0=0;a0<na;a0+=32){
   int tileNa=(na-a0<32)?(na-a0):32;
   for(int t=tid;t<tileNa*10;t+=Block)sh_atoms[t]=atoms[a0*10+t];
   if(tid<tileNa){sh_iso[tid]=isotropic[a0+tid];sh_ele[tid]=elements[a0+tid];}
   __syncthreads();
   if(active){
    for(int la=0;la<tileNa;la++){
     const double* p=sh_atoms+la*10;
     double p0=p[0],p1=p[1],p2=p[2],p3=p[3],p4=p[4];
     int iso=sh_iso[la],e=sh_ele[la];
     double f=scattering[(r*ne+e)*2],g=scattering[(r*ne+e)*2+1];
     double iso_dw=iso?exp(iso_z*p4):0.0;
     double p5=iso?0.0:p[5],p6=iso?0.0:p[6],p7=iso?0.0:p[7],p8=iso?0.0:p[8],p9=iso?0.0:p[9];
     double csum=0.0,ssum=0.0;
     #pragma unroll
     for(int k=0;k<4;k++){
      if(k<nFold){
       double dw=iso?iso_dw:exp(minus_two_pi2*fma(cuc0[k],p4,fma(cuc1[k],p5,fma(cuc2[k],p6,fma(cuc3[k],p7,fma(cuc4[k],p8,cuc5[k]*p9))))));
       double phase=two_pi*fma(cq0[k],p0,fma(cq1[k],p1,fma(cq2[k],p2,ctsh[k])));
       double s,c;sincos(phase,&s,&c);
       if(r<cacheRows){
        size_t off=10*na+(size_t)((a0+la)*nFold+k)*3*cacheRows+r;
        phaseCache[off]=dw;phaseCache[off+cacheRows]=s;phaseCache[off+2*cacheRows]=c;
       }
       if(centricPair){
        csum=fma(dw,c,csum);
       }else{
        csum=fma(dw,c,csum);
        ssum=fma(dw,s,ssum);
       }
      }
     }
     if(centricPair){
      double dp=p3*wCentric*csum;
      fr=fma(dp,f,fr);
      fi=fma(dp,g,fi);
     }else{
      double dp=p3*latWeight;
      fr=fma(dp,fma(f,csum,-g*ssum),fr);
      fi=fma(dp,fma(f,ssum,g*csum),fi);
     }
    }
   }
   __syncthreads();
  }
 }else{
  bool useQt24=false;
  if(active){
   useQt24=(nFold<=24&&hv0==rint(hv0)&&hv1==rint(hv1)&&hv2==rint(hv2)&&fabs(hv0)<400.0&&fabs(hv1)<400.0&&fabs(hv2)<400.0);
   if(useQt24){
    int ih=(int)hv0,ik=(int)hv1,il=(int)hv2;
    for(int op=0;op<nFold;op++){
     const double* sy=symSrc+op*12;
     int q0=ih*(int)rint(sy[0])+ik*(int)rint(sy[3])+il*(int)rint(sy[6]);
     int q1=ih*(int)rint(sy[1])+ik*(int)rint(sy[4])+il*(int)rint(sy[7]);
     int q2=ih*(int)rint(sy[2])+ik*(int)rint(sy[5])+il*(int)rint(sy[8]);
     int t24=ih*(int)rint(sy[9]*24.0)+ik*(int)rint(sy[10]*24.0)+il*(int)rint(sy[11]*24.0);
     sh_qt24[op][tid]=make_short4((short)q0,(short)q1,(short)q2,(short)t24);
    }
   }
  }
  for(int a0=0;a0<na;a0+=32){
   int tileNa=(na-a0<32)?(na-a0):32;
   for(int t=tid;t<tileNa*10;t+=Block)sh_atoms[t]=atoms[a0*10+t];
   if(tid<tileNa){sh_iso[tid]=isotropic[a0+tid];sh_ele[tid]=elements[a0+tid];}
   __syncthreads();
   if(active){
    for(int la=0;la<tileNa;la++){
     const double* p=sh_atoms+la*10;
     double p0=p[0],p1=p[1],p2=p[2],p3=p[3],p4=p[4];
     int iso=sh_iso[la],e=sh_ele[la];
     double f=scattering[(r*ne+e)*2],g=scattering[(r*ne+e)*2+1];
     double iso_dw=iso?exp(iso_z*p4):0.0;
     double p5=iso?0.0:p[5],p6=iso?0.0:p[6],p7=iso?0.0:p[7],p8=iso?0.0:p[8],p9=iso?0.0:p[9];
     double csum=0.0,ssum=0.0;
     for(int op=0;op<nFold;op++){
      double q0,q1,q2,tsh;
      if(useQt24){
       short4 qt=sh_qt24[op][tid];
       q0=(double)qt.x;q1=(double)qt.y;q2=(double)qt.z;tsh=(double)qt.w*inv24;
      }else{
       const double* sy=symSrc+op*12;
       q0=fma(hv0,sy[0],fma(hv1,sy[3],hv2*sy[6]));
       q1=fma(hv0,sy[1],fma(hv1,sy[4],hv2*sy[7]));
       q2=fma(hv0,sy[2],fma(hv1,sy[5],hv2*sy[8]));
       tsh=fma(hv0,sy[9],fma(hv1,sy[10],hv2*sy[11]));
      }
      double dw;
      if(iso){
       dw=iso_dw;
      }else{
       double h=q0*rec0,kk=q1*rec1,l=q2*rec2;
       dw=exp(minus_two_pi2*fma(h*h,p4,fma(kk*kk,p5,fma(l*l,p6,fma(2.0*kk*l,p7,fma(2.0*h*l,p8,(2.0*h*kk)*p9))))));
      }
      double phase=two_pi*fma(q0,p0,fma(q1,p1,fma(q2,p2,tsh)));
      double s,c;sincos(phase,&s,&c);
      if(centricPair){
       csum=fma(dw,c,csum);
      }else{
       csum=fma(dw,c,csum);
       ssum=fma(dw,s,ssum);
      }
     }
     if(centricPair){
      double dp=p3*wCentric*csum;
      fr=fma(dp,f,fr);
      fi=fma(dp,g,fi);
     }else{
      double dp=p3*latWeight;
      fr=fma(dp,fma(f,csum,-g*ssum),fr);
      fi=fma(dp,fma(f,ssum,g*csum),fi);
     }
    }
   }
   __syncthreads();
  }
 }
 if(active){
  double f2=fma(fr,fr,fi*fi);
  result[r*3]=fr;result[r*3+1]=fi;
  if(exti_index>=0){
   double u=fma(ext_g[r]*exti_x,f2,1.0);
   result[r*3+2]=scale*scale*f2/sqrt(u);
  }else{
   result[r*3+2]=scale*scale*f2;
  }
 }
}

extern "C" __global__ __launch_bounds__(64, 3) void evaluate_noderiv_v15(
 int nr,int na,int ne,int nFold,int centricPair,double latWeight,double scale,int exti_index,double exti_x,
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms,
 const int* __restrict__ isotropic,const int* __restrict__ elements,
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry,
 const double* __restrict__ fab,double* __restrict__ result,int cacheRows,double* __restrict__ phaseCache)
{
 eval_trial_core<64>(nr,na,ne,nFold,centricPair,latWeight,scale,exti_index,exti_x,refs,ext_g,atoms,isotropic,elements,scattering,reciprocal,symmetry,fab,result,cacheRows,phaseCache);
}

#define XTR_TRIAL(NAME,F,C,BLOCK) \
extern "C" __global__ __launch_bounds__(BLOCK, 3) void NAME( \
 int nr,int na,int ne,int nFold,int centricPair,double latWeight,double scale,int exti_index,double exti_x, \
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms, \
 const int* __restrict__ isotropic,const int* __restrict__ elements, \
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry, \
 const double* __restrict__ fab,double* __restrict__ result,int cacheRows,double* __restrict__ phaseCache) \
{ \
 eval_trial_core<BLOCK>(nr,na,ne,F,C,latWeight,scale,exti_index,exti_x,refs,ext_g,atoms,isotropic,elements,scattering,reciprocal,symmetry,fab,result,cacheRows,phaseCache); \
}
XTR_TRIAL(trial_10_v23,1,0,128)
XTR_TRIAL(trial_11_v23,1,1,128)
XTR_TRIAL(trial_20_v23,2,0,128)
XTR_TRIAL(trial_21_v23,2,1,128)
XTR_TRIAL(trial32_10_v24,1,0,32)
XTR_TRIAL(trial32_11_v24,1,1,32)
XTR_TRIAL(trial32_20_v24,2,0,32)
XTR_TRIAL(trial32_21_v24,2,1,32)
XTR_TRIAL(trial_40_v23,4,0,128)
XTR_TRIAL(trial_41_v23,4,1,128)
#undef XTR_TRIAL

extern "C" __global__ __launch_bounds__(64, 3) void evaluate_invtwin_noderiv_v15(
 int nr,int na,int ne,int nFold,double latWeight,double scale,double flack_x,int exti_index,double exti_x,
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms,
 const int* __restrict__ isotropic,const int* __restrict__ elements,
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry,
 const double* __restrict__ fab,double* __restrict__ res_plus,double* __restrict__ res_minus,
 double* __restrict__ single_int,double* __restrict__ inv_int)
{
 __shared__ double sh_sym[48*12];
 __shared__ double sh_rec[3];
 __shared__ double sh_atoms[32*10];
 __shared__ int sh_iso[32];
 __shared__ int sh_ele[32];
 __shared__ short4 sh_qt24[24][64];
 int tid=threadIdx.x;
 int cachedSym=(nFold<=48)?(nFold*12):0;
 for(int i=tid;i<cachedSym;i+=64)sh_sym[i]=symmetry[i];
 if(tid<3)sh_rec[tid]=reciprocal[tid];
 __syncthreads();
 const double* symSrc=(nFold<=48)?sh_sym:symmetry;
 int r=blockIdx.x*64+tid;
 bool active=(r<nr);
 const double two_pi=6.283185307179586476925286766559;
 const double minus_two_pi2=-19.739208802178717237668981999752;
 const double minus_eight_pi2=-78.956835208714868950675927999008;
 const double inv24=1.0/24.0;
 double hv0=0.0,hv1=0.0,hv2=0.0,ss=0.0;
 double fr_p=0.0,fi_p=0.0,fr_m=0.0,fi_m=0.0;
 if(active){
  hv0=refs[r*4];hv1=refs[r*4+1];hv2=refs[r*4+2];ss=refs[r*4+3];
  if(fab!=0){fr_p=fab[r*2];fi_p=fab[r*2+1];fr_m=fr_p;fi_m=fi_p;}
 }
 double iso_z=minus_eight_pi2*ss;
 double rec0=sh_rec[0],rec1=sh_rec[1],rec2=sh_rec[2];

 if(nFold<=4){
  double cq0[4],cq1[4],cq2[4],cuc0[4],cuc1[4],cuc2[4],cuc3[4],cuc4[4],cuc5[4],ctsh[4];
  if(active){
   #pragma unroll
   for(int k=0;k<4;k++){
    if(k<nFold){
     const double* sy=symSrc+k*12;
     double q0=fma(hv0,sy[0],fma(hv1,sy[3],hv2*sy[6]));
     double q1=fma(hv0,sy[1],fma(hv1,sy[4],hv2*sy[7]));
     double q2=fma(hv0,sy[2],fma(hv1,sy[5],hv2*sy[8]));
     cq0[k]=q0;cq1[k]=q1;cq2[k]=q2;
     double h=q0*rec0,kk=q1*rec1,l=q2*rec2;
     cuc0[k]=h*h;cuc1[k]=kk*kk;cuc2[k]=l*l;cuc3[k]=2.0*kk*l;cuc4[k]=2.0*h*l;cuc5[k]=2.0*h*kk;
     ctsh[k]=fma(hv0,sy[9],fma(hv1,sy[10],hv2*sy[11]));
    }
   }
  }
  for(int a0=0;a0<na;a0+=32){
   int tileNa=(na-a0<32)?(na-a0):32;
   for(int t=tid;t<tileNa*10;t+=64)sh_atoms[t]=atoms[a0*10+t];
   if(tid<tileNa){sh_iso[tid]=isotropic[a0+tid];sh_ele[tid]=elements[a0+tid];}
   __syncthreads();
   if(active){
    for(int la=0;la<tileNa;la++){
     const double* p=sh_atoms+la*10;
     double p0=p[0],p1=p[1],p2=p[2],p3=p[3],p4=p[4];
     int iso=sh_iso[la],e=sh_ele[la];
     double f=scattering[(r*ne+e)*2],g=scattering[(r*ne+e)*2+1];
     double iso_dw=iso?exp(iso_z*p4):0.0;
     double p5=iso?0.0:p[5],p6=iso?0.0:p[6],p7=iso?0.0:p[7],p8=iso?0.0:p[8],p9=iso?0.0:p[9];
     double csum=0.0,ssum=0.0;
     #pragma unroll
     for(int k=0;k<4;k++){
      if(k<nFold){
       double dw=iso?iso_dw:exp(minus_two_pi2*fma(cuc0[k],p4,fma(cuc1[k],p5,fma(cuc2[k],p6,fma(cuc3[k],p7,fma(cuc4[k],p8,cuc5[k]*p9))))));
       double phase=two_pi*fma(cq0[k],p0,fma(cq1[k],p1,fma(cq2[k],p2,ctsh[k])));
       double s,c;sincos(phase,&s,&c);
       csum=fma(dw,c,csum);
       ssum=fma(dw,s,ssum);
      }
     }
     double dp=p3*latWeight;
     double fc=f*csum,fs=f*ssum,gc=g*csum,gs=g*ssum;
     fr_p=fma(dp,fc-gs,fr_p);fi_p=fma(dp,fs+gc,fi_p);
     fr_m=fma(dp,fc+gs,fr_m);fi_m=fma(dp,fs-gc,fi_m);
    }
   }
   __syncthreads();
  }
 }else{
  bool useQt24=false;
  if(active){
   useQt24=(nFold<=24&&hv0==rint(hv0)&&hv1==rint(hv1)&&hv2==rint(hv2)&&fabs(hv0)<400.0&&fabs(hv1)<400.0&&fabs(hv2)<400.0);
   if(useQt24){
    int ih=(int)hv0,ik=(int)hv1,il=(int)hv2;
    for(int op=0;op<nFold;op++){
     const double* sy=symSrc+op*12;
     int q0=ih*(int)rint(sy[0])+ik*(int)rint(sy[3])+il*(int)rint(sy[6]);
     int q1=ih*(int)rint(sy[1])+ik*(int)rint(sy[4])+il*(int)rint(sy[7]);
     int q2=ih*(int)rint(sy[2])+ik*(int)rint(sy[5])+il*(int)rint(sy[8]);
     int t24=ih*(int)rint(sy[9]*24.0)+ik*(int)rint(sy[10]*24.0)+il*(int)rint(sy[11]*24.0);
     sh_qt24[op][tid]=make_short4((short)q0,(short)q1,(short)q2,(short)t24);
    }
   }
  }
  for(int a0=0;a0<na;a0+=32){
   int tileNa=(na-a0<32)?(na-a0):32;
   for(int t=tid;t<tileNa*10;t+=64)sh_atoms[t]=atoms[a0*10+t];
   if(tid<tileNa){sh_iso[tid]=isotropic[a0+tid];sh_ele[tid]=elements[a0+tid];}
   __syncthreads();
   if(active){
    for(int la=0;la<tileNa;la++){
     const double* p=sh_atoms+la*10;
     double p0=p[0],p1=p[1],p2=p[2],p3=p[3],p4=p[4];
     int iso=sh_iso[la],e=sh_ele[la];
     double f=scattering[(r*ne+e)*2],g=scattering[(r*ne+e)*2+1];
     double iso_dw=iso?exp(iso_z*p4):0.0;
     double p5=iso?0.0:p[5],p6=iso?0.0:p[6],p7=iso?0.0:p[7],p8=iso?0.0:p[8],p9=iso?0.0:p[9];
     double csum=0.0,ssum=0.0;
     for(int op=0;op<nFold;op++){
      double q0,q1,q2,tsh;
      if(useQt24){
       short4 qt=sh_qt24[op][tid];
       q0=(double)qt.x;q1=(double)qt.y;q2=(double)qt.z;tsh=(double)qt.w*inv24;
      }else{
       const double* sy=symSrc+op*12;
       q0=fma(hv0,sy[0],fma(hv1,sy[3],hv2*sy[6]));
       q1=fma(hv0,sy[1],fma(hv1,sy[4],hv2*sy[7]));
       q2=fma(hv0,sy[2],fma(hv1,sy[5],hv2*sy[8]));
       tsh=fma(hv0,sy[9],fma(hv1,sy[10],hv2*sy[11]));
      }
      double dw;
      if(iso){
       dw=iso_dw;
      }else{
       double h=q0*rec0,kk=q1*rec1,l=q2*rec2;
       dw=exp(minus_two_pi2*fma(h*h,p4,fma(kk*kk,p5,fma(l*l,p6,fma(2.0*kk*l,p7,fma(2.0*h*l,p8,(2.0*h*kk)*p9))))));
      }
      double phase=two_pi*fma(q0,p0,fma(q1,p1,fma(q2,p2,tsh)));
      double s,c;sincos(phase,&s,&c);
      csum=fma(dw,c,csum);
      ssum=fma(dw,s,ssum);
     }
     double dp=p3*latWeight;
     double fc=f*csum,fs=f*ssum,gc=g*csum,gs=g*ssum;
     fr_p=fma(dp,fc-gs,fr_p);fi_p=fma(dp,fs+gc,fi_p);
     fr_m=fma(dp,fc+gs,fr_m);fi_m=fma(dp,fs-gc,fi_m);
    }
   }
   __syncthreads();
  }
 }
 if(active){
  double f2_p=fma(fr_p,fr_p,fi_p*fi_p);
  double f2_m=fma(fr_m,fr_m,fi_m*fi_m);
  double k2=scale*scale,ip,im;
  if(exti_index>=0){
   double c=ext_g[r]*exti_x;
   ip=k2*f2_p/sqrt(fma(c,f2_p,1.0));
   im=k2*f2_m/sqrt(fma(c,f2_m,1.0));
  }else{
   ip=k2*f2_p;
   im=k2*f2_m;
  }
  single_int[r]=ip;
  inv_int[r]=im;
  res_plus[r*3]=fr_p;res_plus[r*3+1]=fi_p;res_plus[r*3+2]=(1.0-flack_x)*ip+flack_x*im;
  res_minus[r*3]=fr_m;res_minus[r*3+1]=fi_m;res_minus[r*3+2]=im;
 }
}

// Common free anisotropic sites write XYZ and six ADP columns once,
// with a fixed occupancy. Verify every dependency, including the
// first-write flags. Any accumulation or constraint takes the general
// path. Classification is once per atom and 128-reflection block.
__device__ __forceinline__ int direct_site_base(
 const int *starts, const int *parameter, const double *coefficient){
 int s0=starts[0];
 if(starts[10]!=s0+9||starts[3]!=starts[4])return -1;
 int p=parameter[s0];
 if((p&0x40000000)!=0)return -1;
 bool simple=true;
 #pragma unroll
 for(int j=0;j<9;j++){
  int slot=j<3?j:j+1;
  simple&=starts[slot]==s0+j&&parameter[s0+j]==p+j&&coefficient[s0+j]==1.0;
 }
 return simple?p:-1;
}

template<bool WindowWeights>
__device__ __forceinline__ void eval_gradient_core(
 int nr,int na,int np,int ne,int nFold,int centricPair,int realOnly,double latWeight,double scale,int exti_index,double exti_x,
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms,
 const int* __restrict__ isotropic,const int* __restrict__ elements,
 const int* __restrict__ starts,const int* __restrict__ parameter,const double* __restrict__ coefficient,
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry,
 const double* __restrict__ fab,double* __restrict__ result,double* __restrict__ jac_col,double* __restrict__ jac_fi_col,int cacheRows,const double* __restrict__ phaseCache)
{
 __shared__ double sh_sym[4*12];
 __shared__ double sh_rec[3];
 __shared__ double sh_atoms[32*10];
 __shared__ int sh_iso[32],sh_direct[32];
 __shared__ int sh_ele[32],sh_match[32];
 __shared__ int sh_starts[32*10+1];
 __shared__ int sh_param[512];
 __shared__ double sh_coef[512];

 int tid=threadIdx.x;
 int cachedSym=(nFold<=4)?(nFold*12):48;
 for(int i=tid;i<cachedSym;i+=128)sh_sym[i]=symmetry[i];
 if(tid<3)sh_rec[tid]=reciprocal[tid];
 __syncthreads();

 int r=(int)blockIdx.x*128+tid;
 bool active=(r<nr);
 double2 fg0,fg1;
 if(active){
   fg0=((const double2*)scattering)[r*ne]; if(ne>1)fg1=((const double2*)scattering)[r*ne+1];
 }
 const double two_pi=6.283185307179586476925286766559;
 const double minus_two_pi2=-19.739208802178717237668981999752;
 const double minus_eight_pi2=-78.956835208714868950675927999008;
 double hv0=0.0,hv1=0.0,hv2=0.0,ss=0.0,fr=0.0,fi=0.0;
 if(active){
  hv0=refs[r*4];hv1=refs[r*4+1];hv2=refs[r*4+2];ss=refs[r*4+3];
  if(fab!=0){fr=fab[r*2];fi=fab[r*2+1];}
 }
 size_t nrs=(size_t)nr;
 double frW=fr,fiW=fi;
 double iso_z=minus_eight_pi2*ss;
 double rec0=sh_rec[0],rec1=sh_rec[1],rec2=sh_rec[2];
 double wCentric=2.0*latWeight;

 // Reuse the six metric products for all anisotropic atoms of a reflection.
 double cq0[4],cq1[4],cq2[4],ctsh[4],u0[4],u1[4],u2[4],u3[4],u4[4],u5[4];
 if(active){
  #pragma unroll
  for(int k=0;k<4;k++){
   if(k<nFold){
    const double* sy=sh_sym+k*12;
    cq0[k]=fma(hv0,sy[0],fma(hv1,sy[3],hv2*sy[6]));
    cq1[k]=fma(hv0,sy[1],fma(hv1,sy[4],hv2*sy[7]));
    cq2[k]=fma(hv0,sy[2],fma(hv1,sy[5],hv2*sy[8]));
    ctsh[k]=fma(hv0,sy[9],fma(hv1,sy[10],hv2*sy[11]));
    double h=cq0[k]*rec0,kk=cq1[k]*rec1,l=cq2[k]*rec2;
    u0[k]=h*h;u1[k]=kk*kk;u2[k]=l*l;u3[k]=2.0*kk*l;u4[k]=2.0*h*l;u5[k]=2.0*h*kk;
   }
  }
 }

 for(int a0=0;a0<na;a0+=32){
  int tileNa=(na-a0<32)?(na-a0):32;
  for(int t=tid;t<tileNa*10;t+=128)sh_atoms[t]=atoms[a0*10+t];
  for(int t=tid;t<=tileNa*10;t+=128)sh_starts[t]=starts[a0*10+t];
  if(tid<tileNa){sh_iso[tid]=isotropic[a0+tid];sh_ele[tid]=elements[a0+tid];}
  __syncthreads();
  // Compare all atom fields bitwise. A rejected trial or re-idealised
  // hydrogen may have different coordinates even with the same model.
  if(cacheRows>0&&tid<tileNa){
   bool match=true;
   #pragma unroll
   for(int j=0;j<10;j++)
    match&=__double_as_longlong(sh_atoms[tid*10+j])==__double_as_longlong(phaseCache[(a0+tid)*10+j]);
   sh_match[tid]=match;
  }
  if(tid<tileNa)sh_direct[tid]=sh_iso[tid]?-1:direct_site_base(sh_starts+tid*10,parameter,coefficient);
  int depBase=sh_starts[0];
  int depCount=sh_starts[tileNa*10]-depBase;
  bool cachedDep=(depCount<=512);
  if(cachedDep){
   for(int t=tid;t<depCount;t+=128){
    sh_param[t]=parameter[depBase+t];
    sh_coef[t]=coefficient[depBase+t];
   }
  }
  __syncthreads();
  if(active){
   for(int la=0;la<tileNa;la++){
    const double* p=sh_atoms+la*10;
    double p0=p[0],p1=p[1],p2=p[2],p3=p[3],p4=p[4];
    int iso=sh_iso[la],e=sh_ele[la];
    double2 pairFG=e==0?fg0:e==1?fg1:((const double2*)scattering)[r*ne+e];double f=pairFG.x,g=pairFG.y;
    bool reuse=(r<cacheRows&&sh_match[la]);
    double iso_dw=(iso&&!reuse)?exp(iso_z*p4):0.0;
    double p5=iso?0.0:p[5],p6=iso?0.0:p[6],p7=iso?0.0:p[7],p8=iso?0.0:p[8],p9=iso?0.0:p[9];
    double csum=0.0,ssum=0.0;
    double gc[10]={0,0,0,0,0,0,0,0,0,0};
    double gs[10]={0,0,0,0,0,0,0,0,0,0};
    #pragma unroll
    for(int op=0;op<4;op++){
     if(op<nFold){
      double q0=cq0[op],q1=cq1[op],q2=cq2[op],tsh=ctsh[op];
      double dw;
      double s,c;
      if(reuse){
       size_t off=10*na+(size_t)((a0+la)*nFold+op)*3*cacheRows+r;
       dw=phaseCache[off];s=phaseCache[off+cacheRows];c=phaseCache[off+2*cacheRows];
      }else{
       if(iso){
        dw=iso_dw;
       }else{
        dw=exp(minus_two_pi2*fma(u0[op],p4,fma(u1[op],p5,fma(u2[op],p6,fma(u3[op],p7,fma(u4[op],p8,u5[op]*p9))))));
       }
       double phase=two_pi*fma(q0,p0,fma(q1,p1,fma(q2,p2,tsh)));
       sincos(phase,&s,&c);
      }
      if(WindowWeights){
       csum=fma(dw,c,csum);
       if(!centricPair)ssum=fma(dw,s,ssum);
      }
      if(centricPair){
       double wdw=wCentric*dw;
       double wc=wdw*c;
       gc[3]+=wc;
       double ws_m2pi=(-two_pi)*(p3*wdw*s);
       gc[0]=fma(q0,ws_m2pi,gc[0]);
       gc[1]=fma(q1,ws_m2pi,gc[1]);
       gc[2]=fma(q2,ws_m2pi,gc[2]);
       if(!iso){
        double m_wc=minus_two_pi2*(p3*wc);
        gc[4]=fma(u0[op],m_wc,gc[4]);
        gc[5]=fma(u1[op],m_wc,gc[5]);
        gc[6]=fma(u2[op],m_wc,gc[6]);
        gc[7]=fma(u3[op],m_wc,gc[7]);
        gc[8]=fma(u4[op],m_wc,gc[8]);
        gc[9]=fma(u5[op],m_wc,gc[9]);
       }
      }else{
       double wdw=latWeight*dw;
       double wc=wdw*c,ws=wdw*s;
       gc[3]+=wc;gs[3]+=ws;
       double m2pi_ws=(-two_pi)*(p3*ws),p2pi_wc=two_pi*(p3*wc);
       gc[0]=fma(q0,m2pi_ws,gc[0]);gs[0]=fma(q0,p2pi_wc,gs[0]);
       gc[1]=fma(q1,m2pi_ws,gc[1]);gs[1]=fma(q1,p2pi_wc,gs[1]);
       gc[2]=fma(q2,m2pi_ws,gc[2]);gs[2]=fma(q2,p2pi_wc,gs[2]);
       if(!iso){
        double m_wc=minus_two_pi2*(p3*wc),m_ws=minus_two_pi2*(p3*ws);
        double uc0=u0[op],uc1=u1[op],uc2=u2[op],uc3=u3[op],uc4=u4[op],uc5=u5[op];
        gc[4]=fma(uc0,m_wc,gc[4]);gs[4]=fma(uc0,m_ws,gs[4]);
        gc[5]=fma(uc1,m_wc,gc[5]);gs[5]=fma(uc1,m_ws,gs[5]);
        gc[6]=fma(uc2,m_wc,gc[6]);gs[6]=fma(uc2,m_ws,gs[6]);
        gc[7]=fma(uc3,m_wc,gc[7]);gs[7]=fma(uc3,m_ws,gs[7]);
        gc[8]=fma(uc4,m_wc,gc[8]);gs[8]=fma(uc4,m_ws,gs[8]);
        gc[9]=fma(uc5,m_wc,gc[9]);gs[9]=fma(uc5,m_ws,gs[9]);
       }
      }
     }
    }
    if(iso){
     double izp=iso_z*p3;
     gc[4]=izp*gc[3];
     if(!centricPair)gs[4]=izp*gs[3];
    }
    if(centricPair){
     fr=fma(p3*gc[3],f,fr);
     fi=fma(p3*gc[3],g,fi);
    }else{
     fr=fma(p3,fma(f,gc[3],-g*gs[3]),fr);
     fi=fma(p3,fma(f,gs[3],g*gc[3]),fi);
    }
    // Use exactly the no-derivative recurrence for weights while retaining
    // the original derivative recurrence for the Jacobian. Share sincos, dw and loads.
    if(WindowWeights){
     if(centricPair){
      double dp=p3*wCentric*csum;
      frW=fma(dp,f,frW);fiW=fma(dp,g,fiW);
     }else{
      double dp=p3*latWeight;
      frW=fma(dp,fma(f,csum,-g*ssum),frW);
      fiW=fma(dp,fma(f,ssum,g*csum),fiW);
     }
    }
    if(sh_direct[la]>=0){
     size_t col0=(size_t)sh_direct[la]*nrs+(size_t)r;
     #pragma unroll
     for(int k=0;k<9;k++){
      int j=k<3?k:k+1;
      size_t idx=col0+(size_t)k*nrs;
      jac_col[idx]=centricPair?(f*gc[j]):fma(f,gc[j],-g*gs[j]);
      if(!realOnly)jac_fi_col[idx]=centricPair?(g*gc[j]):fma(f,gs[j],g*gc[j]);
     }
     continue;
    }
    #pragma unroll
    for(int j=0;j<10;j++){
     if(!iso||j<5){
      int s0=sh_starts[la*10+j],s1=sh_starts[la*10+j+1];
      if(s0<s1){
       double drj=centricPair?(f*gc[j]):fma(f,gc[j],-g*gs[j]);
       if(realOnly){
        for(int v=s0;v<s1;v++){
         int pv=cachedDep?sh_param[v-depBase]:parameter[v];
         double cv=cachedDep?sh_coef[v-depBase]:coefficient[v];
         size_t idx=(size_t)(pv&0x3FFFFFFF)*nrs+(size_t)r;
         jac_col[idx]=((pv&0x40000000)==0)?(drj*cv):fma(drj,cv,jac_col[idx]);
        }
       }else{
        double dij=centricPair?(g*gc[j]):fma(f,gs[j],g*gc[j]);
        for(int v=s0;v<s1;v++){
         int pv=cachedDep?sh_param[v-depBase]:parameter[v];
         double cv=cachedDep?sh_coef[v-depBase]:coefficient[v];
         size_t idx=(size_t)(pv&0x3FFFFFFF)*nrs+(size_t)r;
         if((pv&0x40000000)==0){
          jac_col[idx]=drj*cv;
          jac_fi_col[idx]=dij*cv;
         }else{
          jac_col[idx]=fma(drj,cv,jac_col[idx]);
          jac_fi_col[idx]=fma(dij,cv,jac_fi_col[idx]);
         }
        }
       }
      }
     }
    }
   }
  }
  __syncthreads();
 }

 if(active){
  double f2=WindowWeights?fma(frW,frW,fiW*fiW):fma(fr,fr,fi*fi);
  result[r*3]=fr;result[r*3+1]=fi;
  if(exti_index>=0){
   double u=fma(ext_g[r]*exti_x,f2,1.0);
   result[r*3+2]=scale*scale*f2/sqrt(u);
  }else{
   result[r*3+2]=scale*scale*f2;
  }
 }
}

extern "C" __global__ __launch_bounds__(128, 3) void evaluate_colmajor_v15(
 int nr,int na,int np,int ne,int nFold,int centricPair,int realOnly,double latWeight,double scale,int exti_index,double exti_x,
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms,
 const int* __restrict__ isotropic,const int* __restrict__ elements,
 const int* __restrict__ starts,const int* __restrict__ parameter,const double* __restrict__ coefficient,
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry,
 const double* __restrict__ fab,double* __restrict__ result,double* __restrict__ jac_col,double* __restrict__ jac_fi_col,int cacheRows,const double* __restrict__ phaseCache)
{
 eval_gradient_core<false>(nr,na,np,ne,nFold,centricPair,realOnly,latWeight,scale,exti_index,exti_x,refs,ext_g,atoms,isotropic,elements,starts,parameter,coefficient,scattering,reciprocal,symmetry,fab,result,jac_col,jac_fi_col,cacheRows,phaseCache);
}

extern "C" __global__ __launch_bounds__(128, 3) void evaluate_weighted_v22(
 int nr,int na,int np,int ne,int nFold,int centricPair,int realOnly,double latWeight,double scale,int exti_index,double exti_x,
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms,
 const int* __restrict__ isotropic,const int* __restrict__ elements,
 const int* __restrict__ starts,const int* __restrict__ parameter,const double* __restrict__ coefficient,
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry,
 const double* __restrict__ fab,double* __restrict__ result,double* __restrict__ jac_col,double* __restrict__ jac_fi_col,int cacheRows,const double* __restrict__ phaseCache)
{
 eval_gradient_core<true>(nr,na,np,ne,nFold,centricPair,realOnly,latWeight,scale,exti_index,exti_x,refs,ext_g,atoms,isotropic,elements,starts,parameter,coefficient,scattering,reciprocal,symmetry,fab,result,jac_col,jac_fi_col,cacheRows,phaseCache);
}

#define XTR_JAC(NAME,F,C,WIN) \
extern "C" __global__ __launch_bounds__(128, 3) void NAME( \
 int nr,int na,int np,int ne,int nFold,int centricPair,int realOnly,double latWeight,double scale,int exti_index,double exti_x, \
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms, \
 const int* __restrict__ isotropic,const int* __restrict__ elements, \
 const int* __restrict__ starts,const int* __restrict__ parameter,const double* __restrict__ coefficient, \
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry, \
 const double* __restrict__ fab,double* __restrict__ result,double* __restrict__ jac_col,double* __restrict__ jac_fi_col,int cacheRows,const double* __restrict__ phaseCache) \
{ \
 eval_gradient_core<WIN>(nr,na,np,ne,F,C,realOnly,latWeight,scale,exti_index,exti_x,refs,ext_g,atoms,isotropic,elements,starts,parameter,coefficient,scattering,reciprocal,symmetry,fab,result,jac_col,jac_fi_col,cacheRows,phaseCache); \
}
XTR_JAC(jac_100_v23,1,0,false)
XTR_JAC(jac_101_v23,1,0,true)
XTR_JAC(jac_110_v23,1,1,false)
XTR_JAC(jac_111_v23,1,1,true)
XTR_JAC(jac_200_v23,2,0,false)
XTR_JAC(jac_201_v23,2,0,true)
XTR_JAC(jac_210_v23,2,1,false)
XTR_JAC(jac_211_v23,2,1,true)
XTR_JAC(jac_400_v23,4,0,false)
XTR_JAC(jac_401_v23,4,0,true)
XTR_JAC(jac_410_v23,4,1,false)
XTR_JAC(jac_411_v23,4,1,true)
#undef XTR_JAC

template<bool WindowWeights>
__device__ __forceinline__ void eval_gradient_highsym_core(
 int nr,int na,int np,int ne,int nFold,int centricPair,int realOnly,double latWeight,double scale,int exti_index,double exti_x,
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms,
 const int* __restrict__ isotropic,const int* __restrict__ elements,
 const int* __restrict__ starts,const int* __restrict__ parameter,const double* __restrict__ coefficient,
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry,
 const double* __restrict__ fab,double* __restrict__ result,double* __restrict__ jac_col,double* __restrict__ jac_fi_col)
{
 __shared__ double sh_sym[48*12];
 __shared__ double sh_rec[3];
 __shared__ double sh_atoms[32*10];
 __shared__ int sh_iso[32],sh_direct[32];
 __shared__ int sh_ele[32];
 __shared__ int sh_starts[32*10+1];
 __shared__ int sh_param[512];
 __shared__ double sh_coef[512];
 __shared__ short4 sh_qt24[24][128];

 int tid=threadIdx.x;
 int cachedSym=(nFold<=48)?(nFold*12):0;
 for(int i=tid;i<cachedSym;i+=128)sh_sym[i]=symmetry[i];
 if(tid<3)sh_rec[tid]=reciprocal[tid];
 __syncthreads();
 const double* symSrc=(nFold<=48)?sh_sym:symmetry;

 int r=(int)blockIdx.x*128+tid;
 bool active=(r<nr);
 const double two_pi=6.283185307179586476925286766559;
 const double minus_two_pi2=-19.739208802178717237668981999752;
 const double minus_eight_pi2=-78.956835208714868950675927999008;
 double hv0=0.0,hv1=0.0,hv2=0.0,ss=0.0,fr=0.0,fi=0.0;
 bool useQt24=false;
 if(active){
  hv0=refs[r*4];hv1=refs[r*4+1];hv2=refs[r*4+2];ss=refs[r*4+3];
  if(fab!=0){fr=fab[r*2];fi=fab[r*2+1];}
  useQt24=(nFold<=24&&hv0==rint(hv0)&&hv1==rint(hv1)&&hv2==rint(hv2)&&fabs(hv0)<400.0&&fabs(hv1)<400.0&&fabs(hv2)<400.0);
  if(useQt24){
   int ih=(int)hv0,ik=(int)hv1,il=(int)hv2;
   for(int op=0;op<nFold;op++){
    const double* sy=symSrc+op*12;
    int q0=ih*(int)rint(sy[0])+ik*(int)rint(sy[3])+il*(int)rint(sy[6]);
    int q1=ih*(int)rint(sy[1])+ik*(int)rint(sy[4])+il*(int)rint(sy[7]);
    int q2=ih*(int)rint(sy[2])+ik*(int)rint(sy[5])+il*(int)rint(sy[8]);
    int t24=ih*(int)rint(sy[9]*24.0)+ik*(int)rint(sy[10]*24.0)+il*(int)rint(sy[11]*24.0);
    sh_qt24[op][tid]=make_short4((short)q0,(short)q1,(short)q2,(short)t24);
   }
  }
 }
 size_t nrs=(size_t)nr;
 double frW=fr,fiW=fi;
 double iso_z=minus_eight_pi2*ss;
 double rec0=sh_rec[0],rec1=sh_rec[1],rec2=sh_rec[2];
 double wCentric=2.0*latWeight;
 const double inv24=1.0/24.0;

 for(int a0=0;a0<na;a0+=32){
  int tileNa=(na-a0<32)?(na-a0):32;
  for(int t=tid;t<tileNa*10;t+=128)sh_atoms[t]=atoms[a0*10+t];
  for(int t=tid;t<=tileNa*10;t+=128)sh_starts[t]=starts[a0*10+t];
  if(tid<tileNa){sh_iso[tid]=isotropic[a0+tid];sh_ele[tid]=elements[a0+tid];}
  __syncthreads();
  if(tid<tileNa)sh_direct[tid]=sh_iso[tid]?-1:direct_site_base(sh_starts+tid*10,parameter,coefficient);
  int depBase=sh_starts[0];
  int depCount=sh_starts[tileNa*10]-depBase;
  bool cachedDep=(depCount<=512);
  if(cachedDep){
   for(int t=tid;t<depCount;t+=128){
    sh_param[t]=parameter[depBase+t];
    sh_coef[t]=coefficient[depBase+t];
   }
  }
  __syncthreads();
  if(active){
   for(int la=0;la<tileNa;la++){
    const double* p=sh_atoms+la*10;
    double p0=p[0],p1=p[1],p2=p[2],p3=p[3],p4=p[4];
    int iso=sh_iso[la],e=sh_ele[la];
    double f=scattering[(r*ne+e)*2],g=scattering[(r*ne+e)*2+1];
    double iso_dw=iso?exp(iso_z*p4):0.0;
    double p5=iso?0.0:p[5],p6=iso?0.0:p[6],p7=iso?0.0:p[7],p8=iso?0.0:p[8],p9=iso?0.0:p[9];
    double csum=0.0,ssum=0.0;
    double gc[10]={0,0,0,0,0,0,0,0,0,0};
    double gs[10]={0,0,0,0,0,0,0,0,0,0};
    for(int op=0;op<nFold;op++){
     double q0,q1,q2,tsh;
     if(useQt24){
      short4 qt=sh_qt24[op][tid];
      q0=(double)qt.x;q1=(double)qt.y;q2=(double)qt.z;tsh=(double)qt.w*inv24;
     }else{
      const double* sy=symSrc+op*12;
      q0=fma(hv0,sy[0],fma(hv1,sy[3],hv2*sy[6]));
      q1=fma(hv0,sy[1],fma(hv1,sy[4],hv2*sy[7]));
      q2=fma(hv0,sy[2],fma(hv1,sy[5],hv2*sy[8]));
      tsh=fma(hv0,sy[9],fma(hv1,sy[10],hv2*sy[11]));
     }
     double h=0.0,kk=0.0,l=0.0,dw;
     if(iso){
      dw=iso_dw;
     }else{
      h=q0*rec0;kk=q1*rec1;l=q2*rec2;
      dw=exp(minus_two_pi2*fma(h*h,p4,fma(kk*kk,p5,fma(l*l,p6,fma(2.0*kk*l,p7,fma(2.0*h*l,p8,(2.0*h*kk)*p9))))));
     }
     double phase=two_pi*fma(q0,p0,fma(q1,p1,fma(q2,p2,tsh)));
     double s,c;sincos(phase,&s,&c);
      if(WindowWeights){
       csum=fma(dw,c,csum);
       if(!centricPair)ssum=fma(dw,s,ssum);
      }
     if(centricPair){
      double wdw=wCentric*dw;
      double wc=wdw*c;
      gc[3]+=wc;
      double ws_m2pi=(-two_pi)*(p3*wdw*s);
      gc[0]=fma(q0,ws_m2pi,gc[0]);
      gc[1]=fma(q1,ws_m2pi,gc[1]);
      gc[2]=fma(q2,ws_m2pi,gc[2]);
      if(!iso){
       double m_wc=minus_two_pi2*(p3*wc);
       gc[4]=fma(h*h,m_wc,gc[4]);
       gc[5]=fma(kk*kk,m_wc,gc[5]);
       gc[6]=fma(l*l,m_wc,gc[6]);
       gc[7]=fma(2.0*kk*l,m_wc,gc[7]);
       gc[8]=fma(2.0*h*l,m_wc,gc[8]);
       gc[9]=fma(2.0*h*kk,m_wc,gc[9]);
      }
     }else{
      double wdw=latWeight*dw;
      double wc=wdw*c,ws=wdw*s;
      gc[3]+=wc;gs[3]+=ws;
      double m2pi_ws=(-two_pi)*(p3*ws),p2pi_wc=two_pi*(p3*wc);
      gc[0]=fma(q0,m2pi_ws,gc[0]);gs[0]=fma(q0,p2pi_wc,gs[0]);
      gc[1]=fma(q1,m2pi_ws,gc[1]);gs[1]=fma(q1,p2pi_wc,gs[1]);
      gc[2]=fma(q2,m2pi_ws,gc[2]);gs[2]=fma(q2,p2pi_wc,gs[2]);
      if(!iso){
       double m_wc=minus_two_pi2*(p3*wc),m_ws=minus_two_pi2*(p3*ws);
       double uc0=h*h,uc1=kk*kk,uc2=l*l,uc3=2.0*kk*l,uc4=2.0*h*l,uc5=2.0*h*kk;
       gc[4]=fma(uc0,m_wc,gc[4]);gs[4]=fma(uc0,m_ws,gs[4]);
       gc[5]=fma(uc1,m_wc,gc[5]);gs[5]=fma(uc1,m_ws,gs[5]);
       gc[6]=fma(uc2,m_wc,gc[6]);gs[6]=fma(uc2,m_ws,gs[6]);
       gc[7]=fma(uc3,m_wc,gc[7]);gs[7]=fma(uc3,m_ws,gs[7]);
       gc[8]=fma(uc4,m_wc,gc[8]);gs[8]=fma(uc4,m_ws,gs[8]);
       gc[9]=fma(uc5,m_wc,gc[9]);gs[9]=fma(uc5,m_ws,gs[9]);
      }
     }
    }
    if(iso){
     double izp=iso_z*p3;
     gc[4]=izp*gc[3];
     if(!centricPair)gs[4]=izp*gs[3];
    }
    if(centricPair){
     fr=fma(p3*gc[3],f,fr);
     fi=fma(p3*gc[3],g,fi);
    }else{
     fr=fma(p3,fma(f,gc[3],-g*gs[3]),fr);
     fi=fma(p3,fma(f,gs[3],g*gc[3]),fi);
    }
    // Use exactly the no-derivative recurrence for weights while retaining
    // the original derivative recurrence for the Jacobian. Share sincos, dw and loads.
    if(WindowWeights){
     if(centricPair){
      double dp=p3*wCentric*csum;
      frW=fma(dp,f,frW);fiW=fma(dp,g,fiW);
     }else{
      double dp=p3*latWeight;
      frW=fma(dp,fma(f,csum,-g*ssum),frW);
      fiW=fma(dp,fma(f,ssum,g*csum),fiW);
     }
    }
    if(sh_direct[la]>=0){
     size_t col0=(size_t)sh_direct[la]*nrs+(size_t)r;
     #pragma unroll
     for(int k=0;k<9;k++){
      int j=k<3?k:k+1;
      size_t idx=col0+(size_t)k*nrs;
      jac_col[idx]=centricPair?(f*gc[j]):fma(f,gc[j],-g*gs[j]);
      if(!realOnly)jac_fi_col[idx]=centricPair?(g*gc[j]):fma(f,gs[j],g*gc[j]);
     }
     continue;
    }
    #pragma unroll
    for(int j=0;j<10;j++){
     if(!iso||j<5){
      int s0=sh_starts[la*10+j],s1=sh_starts[la*10+j+1];
      if(s0<s1){
       double drj=centricPair?(f*gc[j]):fma(f,gc[j],-g*gs[j]);
       if(realOnly){
        for(int v=s0;v<s1;v++){
         int pv=cachedDep?sh_param[v-depBase]:parameter[v];
         double cv=cachedDep?sh_coef[v-depBase]:coefficient[v];
         size_t idx=(size_t)(pv&0x3FFFFFFF)*nrs+(size_t)r;
         jac_col[idx]=((pv&0x40000000)==0)?(drj*cv):fma(drj,cv,jac_col[idx]);
        }
       }else{
        double dij=centricPair?(g*gc[j]):fma(f,gs[j],g*gc[j]);
        for(int v=s0;v<s1;v++){
         int pv=cachedDep?sh_param[v-depBase]:parameter[v];
         double cv=cachedDep?sh_coef[v-depBase]:coefficient[v];
         size_t idx=(size_t)(pv&0x3FFFFFFF)*nrs+(size_t)r;
         if((pv&0x40000000)==0){
          jac_col[idx]=drj*cv;
          jac_fi_col[idx]=dij*cv;
         }else{
          jac_col[idx]=fma(drj,cv,jac_col[idx]);
          jac_fi_col[idx]=fma(dij,cv,jac_fi_col[idx]);
         }
        }
       }
      }
     }
    }
   }
  }
  __syncthreads();
 }

 if(active){
  double f2=WindowWeights?fma(frW,frW,fiW*fiW):fma(fr,fr,fi*fi);
  result[r*3]=fr;result[r*3+1]=fi;
  if(exti_index>=0){
   double u=fma(ext_g[r]*exti_x,f2,1.0);
   result[r*3+2]=scale*scale*f2/sqrt(u);
  }else{
   result[r*3+2]=scale*scale*f2;
  }
 }
}

extern "C" __global__ __launch_bounds__(128, 2) void evaluate_colmajor_highsym_v15(
 int nr,int na,int np,int ne,int nFold,int centricPair,int realOnly,double latWeight,double scale,int exti_index,double exti_x,
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms,
 const int* __restrict__ isotropic,const int* __restrict__ elements,
 const int* __restrict__ starts,const int* __restrict__ parameter,const double* __restrict__ coefficient,
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry,
 const double* __restrict__ fab,double* __restrict__ result,double* __restrict__ jac_col,double* __restrict__ jac_fi_col)
{
 eval_gradient_highsym_core<false>(nr,na,np,ne,nFold,centricPair,realOnly,latWeight,scale,exti_index,exti_x,refs,ext_g,atoms,isotropic,elements,starts,parameter,coefficient,scattering,reciprocal,symmetry,fab,result,jac_col,jac_fi_col);
}

extern "C" __global__ __launch_bounds__(128, 2) void evaluate_weighted_highsym_v22(
 int nr,int na,int np,int ne,int nFold,int centricPair,int realOnly,double latWeight,double scale,int exti_index,double exti_x,
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms,
 const int* __restrict__ isotropic,const int* __restrict__ elements,
 const int* __restrict__ starts,const int* __restrict__ parameter,const double* __restrict__ coefficient,
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry,
 const double* __restrict__ fab,double* __restrict__ result,double* __restrict__ jac_col,double* __restrict__ jac_fi_col)
{
 eval_gradient_highsym_core<true>(nr,na,np,ne,nFold,centricPair,realOnly,latWeight,scale,exti_index,exti_x,refs,ext_g,atoms,isotropic,elements,starts,parameter,coefficient,scattering,reciprocal,symmetry,fab,result,jac_col,jac_fi_col);
}

template<bool TrialWeights>
__device__ __forceinline__ void inv_generic_jac25(
 int nr,int na,int np,int ne,int nFold,double latWeight,double scale,double flack_x,int exti_index,double exti_x,
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms,
 const int* __restrict__ isotropic,const int* __restrict__ elements,
 const int* __restrict__ starts,const int* __restrict__ parameter,const double* __restrict__ coefficient,
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry,
 const double* __restrict__ fab,double* __restrict__ res_plus,double* __restrict__ res_minus,
 double* __restrict__ single_int,double* __restrict__ inv_int,
 double* __restrict__ jac_plus_r,double* __restrict__ jac_plus_i,
 double* __restrict__ jac_minus_r,double* __restrict__ jac_minus_i)
{
 __shared__ double sh_sym[48*12];
 __shared__ double sh_rec[3];
 __shared__ double sh_atoms[32*10];
 __shared__ int sh_iso[32],sh_direct[32];
 __shared__ int sh_ele[32];
 __shared__ int sh_starts[32*10+1];
 __shared__ int sh_param[512];
 __shared__ double sh_coef[512];
 __shared__ short4 sh_qt24[24][128];

 int tid=threadIdx.x;
 int cachedSym=(nFold<=48)?(nFold*12):0;
 for(int i=tid;i<cachedSym;i+=128)sh_sym[i]=symmetry[i];
 if(tid<3)sh_rec[tid]=reciprocal[tid];
 __syncthreads();
 const double* symSrc=(nFold<=48)?sh_sym:symmetry;

 int r=(int)blockIdx.x*128+tid;
 bool active=(r<nr);
 const double two_pi=6.283185307179586476925286766559;
 const double minus_two_pi2=-19.739208802178717237668981999752;
 const double minus_eight_pi2=-78.956835208714868950675927999008;
 double hv0=0.0,hv1=0.0,hv2=0.0,ss=0.0;
 double fr_p=0.0,fi_p=0.0,fr_m=0.0,fi_m=0.0;
 bool useQt24=false;
 if(active){
  hv0=refs[r*4];hv1=refs[r*4+1];hv2=refs[r*4+2];ss=refs[r*4+3];
  if(fab!=0){fr_p=fab[r*2];fi_p=fab[r*2+1];fr_m=fr_p;fi_m=fi_p;}
  useQt24=(nFold<=24&&hv0==rint(hv0)&&hv1==rint(hv1)&&hv2==rint(hv2)&&fabs(hv0)<400.0&&fabs(hv1)<400.0&&fabs(hv2)<400.0);
  if(useQt24){
   int ih=(int)hv0,ik=(int)hv1,il=(int)hv2;
   for(int op=0;op<nFold;op++){
    const double* sy=symSrc+op*12;
    int q0=ih*(int)rint(sy[0])+ik*(int)rint(sy[3])+il*(int)rint(sy[6]);
    int q1=ih*(int)rint(sy[1])+ik*(int)rint(sy[4])+il*(int)rint(sy[7]);
    int q2=ih*(int)rint(sy[2])+ik*(int)rint(sy[5])+il*(int)rint(sy[8]);
    int t24=ih*(int)rint(sy[9]*24.0)+ik*(int)rint(sy[10]*24.0)+il*(int)rint(sy[11]*24.0);
    sh_qt24[op][tid]=make_short4((short)q0,(short)q1,(short)q2,(short)t24);
   }
  }
 }
 // Preserve both accumulation orders. The read-only trial path weights
 // (dw*c) before multiplying by the lattice factor. Derivatives do not.
 double wrp=fr_p,wip=fi_p,wrm=fr_m,wim=fi_m;
 size_t nrs=(size_t)nr;
 double iso_z=minus_eight_pi2*ss;
 double rec0=sh_rec[0],rec1=sh_rec[1],rec2=sh_rec[2];
 const double inv24=1.0/24.0;

 for(int a0=0;a0<na;a0+=32){
  int tileNa=(na-a0<32)?(na-a0):32;
  for(int t=tid;t<tileNa*10;t+=128)sh_atoms[t]=atoms[a0*10+t];
  for(int t=tid;t<=tileNa*10;t+=128)sh_starts[t]=starts[a0*10+t];
  if(tid<tileNa){sh_iso[tid]=isotropic[a0+tid];sh_ele[tid]=elements[a0+tid];}
  __syncthreads();
  if(tid<tileNa)sh_direct[tid]=sh_iso[tid]?-1:direct_site_base(sh_starts+tid*10,parameter,coefficient);
  int depBase=sh_starts[0];
  int depCount=sh_starts[tileNa*10]-depBase;
  bool cachedDep=(depCount<=512);
  if(cachedDep){
   for(int t=tid;t<depCount;t+=128){
    sh_param[t]=parameter[depBase+t];
    sh_coef[t]=coefficient[depBase+t];
   }
  }
  __syncthreads();
  if(active){
   for(int la=0;la<tileNa;la++){
    const double* p=sh_atoms+la*10;
    double p0=p[0],p1=p[1],p2=p[2],p3=p[3],p4=p[4];
    int iso=sh_iso[la],e=sh_ele[la];
    double f=scattering[(r*ne+e)*2],g=scattering[(r*ne+e)*2+1];
    double iso_dw=iso?exp(iso_z*p4):0.0;
    double p5=iso?0.0:p[5],p6=iso?0.0:p[6],p7=iso?0.0:p[7],p8=iso?0.0:p[8],p9=iso?0.0:p[9];
    double wcSum=0.0,wsSum=0.0;
    double gc[10]={0,0,0,0,0,0,0,0,0,0};
    double gs[10]={0,0,0,0,0,0,0,0,0,0};
    for(int op=0;op<nFold;op++){
     double q0,q1,q2,tsh;
     if(useQt24){
      short4 qt=sh_qt24[op][tid];
      q0=(double)qt.x;q1=(double)qt.y;q2=(double)qt.z;tsh=(double)qt.w*inv24;
     }else{
      const double* sy=symSrc+op*12;
      q0=fma(hv0,sy[0],fma(hv1,sy[3],hv2*sy[6]));
      q1=fma(hv0,sy[1],fma(hv1,sy[4],hv2*sy[7]));
      q2=fma(hv0,sy[2],fma(hv1,sy[5],hv2*sy[8]));
      tsh=fma(hv0,sy[9],fma(hv1,sy[10],hv2*sy[11]));
     }
     double h=0.0,kk=0.0,l=0.0,dw;
     if(iso){
      dw=iso_dw;
     }else{
      h=q0*rec0;kk=q1*rec1;l=q2*rec2;
      dw=exp(minus_two_pi2*fma(h*h,p4,fma(kk*kk,p5,fma(l*l,p6,fma(2.0*kk*l,p7,fma(2.0*h*l,p8,(2.0*h*kk)*p9))))));
     }
     double phase=two_pi*fma(q0,p0,fma(q1,p1,fma(q2,p2,tsh)));
     double s,c;sincos(phase,&s,&c);
     if(TrialWeights){wcSum=fma(dw,c,wcSum);wsSum=fma(dw,s,wsSum);}
     double wdw=latWeight*dw;
     double wc=wdw*c,ws=wdw*s;
     gc[3]+=wc;gs[3]+=ws;
     double m2pi_ws=(-two_pi)*(p3*ws),p2pi_wc=two_pi*(p3*wc);
     gc[0]=fma(q0,m2pi_ws,gc[0]);gs[0]=fma(q0,p2pi_wc,gs[0]);
     gc[1]=fma(q1,m2pi_ws,gc[1]);gs[1]=fma(q1,p2pi_wc,gs[1]);
     gc[2]=fma(q2,m2pi_ws,gc[2]);gs[2]=fma(q2,p2pi_wc,gs[2]);
     if(!iso){
      double m_wc=minus_two_pi2*(p3*wc),m_ws=minus_two_pi2*(p3*ws);
      double uc0=h*h,uc1=kk*kk,uc2=l*l,uc3=2.0*kk*l,uc4=2.0*h*l,uc5=2.0*h*kk;
      gc[4]=fma(uc0,m_wc,gc[4]);gs[4]=fma(uc0,m_ws,gs[4]);
      gc[5]=fma(uc1,m_wc,gc[5]);gs[5]=fma(uc1,m_ws,gs[5]);
      gc[6]=fma(uc2,m_wc,gc[6]);gs[6]=fma(uc2,m_ws,gs[6]);
      gc[7]=fma(uc3,m_wc,gc[7]);gs[7]=fma(uc3,m_ws,gs[7]);
      gc[8]=fma(uc4,m_wc,gc[8]);gs[8]=fma(uc4,m_ws,gs[8]);
      gc[9]=fma(uc5,m_wc,gc[9]);gs[9]=fma(uc5,m_ws,gs[9]);
     }
    }
    if(iso){
     double izp=iso_z*p3;
     gc[4]=izp*gc[3];gs[4]=izp*gs[3];
    }
    if(TrialWeights){
     double dp=p3*latWeight;
     double fc=f*wcSum,fs=f*wsSum,gf=g*wcSum,gsn=g*wsSum;
     wrp=fma(dp,fc-gsn,wrp);wip=fma(dp,fs+gf,wip);
     wrm=fma(dp,fc+gsn,wrm);wim=fma(dp,fs-gf,wim);
    }
    double fc3=f*gc[3],fs3=f*gs[3],gc3=g*gc[3],gs3=g*gs[3];
    fr_p=fma(p3,fc3-gs3,fr_p);fi_p=fma(p3,fs3+gc3,fi_p);
    fr_m=fma(p3,fc3+gs3,fr_m);fi_m=fma(p3,fs3-gc3,fi_m);
    if(sh_direct[la]>=0){
     size_t col0=(size_t)sh_direct[la]*nrs+(size_t)r;
     #pragma unroll
     for(int k=0;k<9;k++){
      int j=k<3?k:k+1;
      size_t idx=col0+(size_t)k*nrs;
      double fcj=f*gc[j],fsj=f*gs[j],gcj=g*gc[j],gsj=g*gs[j];
      jac_plus_r[idx]=fcj-gsj;jac_plus_i[idx]=fsj+gcj;
      jac_minus_r[idx]=fcj+gsj;jac_minus_i[idx]=fsj-gcj;
     }
     continue;
    }
    #pragma unroll
    for(int j=0;j<10;j++){
     if(!iso||j<5){
      int s0=sh_starts[la*10+j],s1=sh_starts[la*10+j+1];
      if(s0<s1){
       double fcj=f*gc[j],fsj=f*gs[j],gcj=g*gc[j],gsj=g*gs[j];
       double dr_p=fcj-gsj,di_p=fsj+gcj;
       double dr_m=fcj+gsj,di_m=fsj-gcj;
       for(int v=s0;v<s1;v++){
        int pv=cachedDep?sh_param[v-depBase]:parameter[v];
        double cv=cachedDep?sh_coef[v-depBase]:coefficient[v];
        size_t idx=(size_t)(pv&0x3FFFFFFF)*nrs+(size_t)r;
        if((pv&0x40000000)==0){
         jac_plus_r[idx]=dr_p*cv;jac_plus_i[idx]=di_p*cv;
         jac_minus_r[idx]=dr_m*cv;jac_minus_i[idx]=di_m*cv;
        }else{
         jac_plus_r[idx]=fma(dr_p,cv,jac_plus_r[idx]);
         jac_plus_i[idx]=fma(di_p,cv,jac_plus_i[idx]);
         jac_minus_r[idx]=fma(dr_m,cv,jac_minus_r[idx]);
         jac_minus_i[idx]=fma(di_m,cv,jac_minus_i[idx]);
        }
       }
      }
     }
    }
   }
  }
  __syncthreads();
 }

 if(active){
  double f2_p=fma(fr_p,fr_p,fi_p*fi_p);
  double f2_m=fma(fr_m,fr_m,fi_m*fi_m);
  double k2=scale*scale,ip,im;
  if(exti_index>=0){
   double c=ext_g[r]*exti_x;
   ip=k2*f2_p/sqrt(fma(c,f2_p,1.0));
   im=k2*f2_m/sqrt(fma(c,f2_m,1.0));
  }else{
   ip=k2*f2_p;
   im=k2*f2_m;
  }
  single_int[r]=ip;
  inv_int[r]=im;
  res_plus[r*3]=fr_p;res_plus[r*3+1]=fi_p;res_plus[r*3+2]=(1.0-flack_x)*ip+flack_x*im;
  res_minus[r*3]=fr_m;res_minus[r*3+1]=fi_m;res_minus[r*3+2]=im;
  if(TrialWeights){
   // In this no-EXTI variant only, inv_int already holds im. The third
   // minus slot is unused by finalize and acts as the weight input.
   double wp=k2*fma(wrp,wrp,wip*wip),wm=k2*fma(wrm,wrm,wim*wim);
   res_minus[r*3+2]=(1.0-flack_x)*wp+flack_x*wm;
  }
 }
}
extern "C" __global__ __launch_bounds__(128, 2) void evaluate_invtwin_colmajor_v15(
 int nr,int na,int np,int ne,int nFold,double latWeight,double scale,double flack_x,int exti_index,double exti_x,
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms,
 const int* __restrict__ isotropic,const int* __restrict__ elements,
 const int* __restrict__ starts,const int* __restrict__ parameter,const double* __restrict__ coefficient,
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry,
 const double* __restrict__ fab,double* __restrict__ res_plus,double* __restrict__ res_minus,
 double* __restrict__ single_int,double* __restrict__ inv_int,
 double* __restrict__ jac_plus_r,double* __restrict__ jac_plus_i,
 double* __restrict__ jac_minus_r,double* __restrict__ jac_minus_i)
{
 inv_generic_jac25<false>(nr,na,np,ne,nFold,latWeight,scale,flack_x,exti_index,exti_x,refs,ext_g,atoms,isotropic,elements,starts,parameter,coefficient,scattering,reciprocal,symmetry,fab,res_plus,res_minus,single_int,inv_int,jac_plus_r,jac_plus_i,jac_minus_r,jac_minus_i);
}
extern "C" __global__ __launch_bounds__(128, 2) void win_inv_jac0_v25(
 int nr,int na,int np,int ne,int nFold,double latWeight,double scale,double flack_x,int exti_index,double exti_x,
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms,
 const int* __restrict__ isotropic,const int* __restrict__ elements,
 const int* __restrict__ starts,const int* __restrict__ parameter,const double* __restrict__ coefficient,
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry,
 const double* __restrict__ fab,double* __restrict__ res_plus,double* __restrict__ res_minus,
 double* __restrict__ single_int,double* __restrict__ inv_int,
 double* __restrict__ jac_plus_r,double* __restrict__ jac_plus_i,
 double* __restrict__ jac_minus_r,double* __restrict__ jac_minus_i)
{
 inv_generic_jac25<true>(nr,na,np,ne,nFold,latWeight,scale,flack_x,exti_index,exti_x,refs,ext_g,atoms,isotropic,elements,starts,parameter,coefficient,scattering,reciprocal,symmetry,fab,res_plus,res_minus,single_int,inv_int,jac_plus_r,jac_plus_i,jac_minus_r,jac_minus_i);
}


extern "C" __global__ void finalize_combine_invtwin_v15(
 int nr,int np,int flack_index,double x,double scale,int exti_index,double exti_x,
 const double* __restrict__ ext_g,const double* __restrict__ res_plus,const double* __restrict__ res_minus,
 const double* __restrict__ single_int,const double* __restrict__ inv_int,
 double* __restrict__ jac_plus_r,const double* __restrict__ jac_plus_i,
 const double* __restrict__ jac_minus_r,const double* __restrict__ jac_minus_i)
{
 int r=(int)blockIdx.x*128+(int)threadIdx.x;
 if(r>=nr)return;
 int p0=(int)blockIdx.y*16;
 int pEnd=p0+16;if(pEnd>np)pEnd=np;
 size_t nrs=(size_t)nr;
 double fr_p=res_plus[r*3],fi_p=res_plus[r*3+1];
 double fr_m=res_minus[r*3],fi_m=res_minus[r*3+1];
 double f2_p=fma(fr_p,fr_p,fi_p*fi_p);
 double f2_m=fma(fr_m,fr_m,fi_m*fi_m);
 double gh=0.0,invSqrtU_p=1.0,invU32_p=1.0,s2_p=2.0*scale*scale;
 double invSqrtU_m=1.0,invU32_m=1.0,s2_m=2.0*scale*scale;
 if(exti_index>=0){
  gh=ext_g[r];
  double c=gh*exti_x;
  double u_p=fma(c,f2_p,1.0);
  invSqrtU_p=1.0/sqrt(u_p);invU32_p=invSqrtU_p/u_p;
  s2_p=2.0*scale*scale*fma(0.5*c,f2_p,1.0)*invU32_p;
  double u_m=fma(c,f2_m,1.0);
  invSqrtU_m=1.0/sqrt(u_m);invU32_m=invSqrtU_m/u_m;
  s2_m=2.0*scale*scale*fma(0.5*c,f2_m,1.0)*invU32_m;
 }
 double wPlus=1.0-x;
 for(int p=p0;p<pEnd;p++){
  size_t idx=(size_t)p*nrs+(size_t)r;
  if(p==flack_index){
   jac_plus_r[idx]=inv_int[r]-single_int[r];
   continue;
  }
  double dfr_p=jac_plus_r[idx],dfi_p=jac_plus_i[idx];
  double dfr_m=jac_minus_r[idx],dfi_m=jac_minus_i[idx];
  double jp=s2_p*fma(fr_p,dfr_p,fi_p*dfi_p);
  double jm=s2_m*fma(fr_m,dfr_m,fi_m*dfi_m);
  if(p==0){
   jp=(exti_index>=0)?fma(2.0*scale*invSqrtU_p,f2_p,jp):fma(2.0*scale,f2_p,jp);
   jm=(exti_index>=0)?fma(2.0*scale*invSqrtU_m,f2_m,jm):fma(2.0*scale,f2_m,jm);
  }else if(p==exti_index){
   double eg=-0.5*scale*scale*gh;
   jp=fma(eg*invU32_p,f2_p*f2_p,jp);
   jm=fma(eg*invU32_m,f2_m*f2_m,jm);
  }
  jac_plus_r[idx]=fma(wPlus,jp,x*jm);
 }
}

extern "C" __global__ void finalize_jac_col_v13(
 int nr,int np,int realOnly,double scale,int exti_index,double exti_x,
 const double* __restrict__ ext_g,const double* __restrict__ result,
 double* __restrict__ jac_col,const double* __restrict__ jac_fi_col)
{
 int r=blockIdx.x*128+threadIdx.x;
 if(r>=nr)return;
 int p0=blockIdx.y*16;
 int pEnd=p0+16;if(pEnd>np)pEnd=np;
 size_t nrs=(size_t)nr;
 double fr=result[r*3],fi=result[r*3+1];
 double f2=fma(fr,fr,fi*fi);
 double gh=0.0,invSqrtU=1.0,invU32=1.0,s2=2.0*scale*scale;
 if(exti_index>=0){
  gh=ext_g[r];
  double c=gh*exti_x;
  double u=fma(c,f2,1.0);
  invSqrtU=1.0/sqrt(u);
  invU32=invSqrtU/u;
  s2=2.0*scale*scale*fma(0.5*c,f2,1.0)*invU32;
 }
 if(realOnly){
  double sfr=s2*fr;
  for(int p=p0;p<pEnd;p++){
   size_t idx=(size_t)p*nrs+(size_t)r;
   double dfr=jac_col[idx];
   if(p==0){
    double base=sfr*dfr;
    jac_col[idx]=(exti_index>=0)?fma(2.0*scale*invSqrtU,f2,base):fma(2.0*scale,f2,base);
   }else if(p==exti_index){
    jac_col[idx]=fma(-0.5*scale*scale*gh*invU32,f2*f2,sfr*dfr);
   }else if(dfr!=0.0){
    jac_col[idx]=sfr*dfr;
   }
  }
 }else{
  for(int p=p0;p<pEnd;p++){
   size_t idx=(size_t)p*nrs+(size_t)r;
   double dfr=jac_col[idx],dfi=jac_fi_col[idx];
   if(p==0){
    double base=s2*fma(fr,dfr,fi*dfi);
    jac_col[idx]=(exti_index>=0)?fma(2.0*scale*invSqrtU,f2,base):fma(2.0*scale,f2,base);
   }else if(p==exti_index){
    double base=s2*fma(fr,dfr,fi*dfi);
    jac_col[idx]=fma(-0.5*scale*scale*gh*invU32,f2*f2,base);
   }else if(dfr!=0.0||dfi!=0.0){
    jac_col[idx]=s2*fma(fr,dfr,fi*dfi);
   }
  }
 }
}

extern "C" __global__ void combine_twin_v12(
 int nr,int np,int flack_index,double x,int derivatives,
 double* res_plus,const double* res_minus,double* jac_plus,const double* jac_minus,
 double* single_int,double* inv_int)
{
 int r=blockIdx.x*blockDim.x+threadIdx.x;
 if(r>=nr)return;
 double fp=res_plus[r*3+2],fm=res_minus[r*3+2];
 single_int[r]=fp;
 inv_int[r]=fm;
 res_plus[r*3+2]=(1.0-x)*fp+x*fm;
 if(derivatives){
  size_t nrs=(size_t)nr;
  for(int p=0;p<np;p++){
   size_t idx=(size_t)p*nrs+(size_t)r;
   jac_plus[idx]=(p==flack_index)?(fm-fp):((1.0-x)*jac_plus[idx]+x*jac_minus[idx]);
  }
 }
}

extern "C" __global__ void combine_multitwin_jac_v13(
 int nr,int n_sub,int np,int sub_base,double scale,int exti_index,double exti_x,
 const int* __restrict__ obs_starts,const int* __restrict__ sub_domains,
 const double* __restrict__ sub_refs,const double* __restrict__ ext_g,const double* __restrict__ dom_weights,
 const double* __restrict__ sub_result,const double* __restrict__ sub_jac_col,double* __restrict__ jac_col)
{
 int r=(int)blockIdx.x*128+(int)threadIdx.x;
 if(r>=nr)return;
 int p0=(int)blockIdx.y*16;
 int pEnd=p0+16;if(pEnd>np)pEnd=np;
 int s0=obs_starts[r]-sub_base,s1=obs_starts[r+1]-sub_base;
 double k2=scale*scale,dIdF2=k2;
 if(exti_index>=0){
  double uf2=0.0;
  for(int s=s0;s<s1;s++){
   if(sub_refs[s*4]==0.0&&sub_refs[s*4+1]==0.0&&sub_refs[s*4+2]==0.0)continue;
   uf2+=dom_weights[sub_domains[s]]*sub_result[s*3+2];
  }
  double c=ext_g[r]*exti_x,u=1.0+c*uf2,invSqrtU=rsqrt(u);
  dIdF2=k2*(1.0+0.5*c*uf2)*(invSqrtU/u);
 }
 size_t nrs=(size_t)nr,nsubs=(size_t)n_sub;
 for(int p=p0;p<pEnd;p++){
  double acc=0.0;
  for(int s=s0;s<s1;s++){
   if(sub_refs[s*4]==0.0&&sub_refs[s*4+1]==0.0&&sub_refs[s*4+2]==0.0)continue;
   double wd=dom_weights[sub_domains[s]];
   acc+=wd*sub_jac_col[(size_t)p*nsubs+(size_t)s];
  }
  jac_col[(size_t)p*nrs+(size_t)r]=dIdF2*acc;
 }
}

extern "C" __global__ void combine_multitwin_int_v13(
 int nr,int sub_base,int is_hklf5,int n_basf,int derivatives,double scale,int exti_index,double exti_x,
 const int* __restrict__ obs_starts,const int* __restrict__ sub_domains,const int* __restrict__ basf_param_idx,
 const double* __restrict__ sub_refs,const double* __restrict__ ext_g,const double* __restrict__ dom_weights,
 const double* __restrict__ sub_result,
 double* __restrict__ out_result,double* __restrict__ out_unext_f2,double* __restrict__ jac_col)
{
 int r=(int)blockIdx.x*128+(int)threadIdx.x;
 if(r>=nr)return;
 int s0=obs_starts[r]-sub_base,s1=obs_starts[r+1]-sub_base;
 int sPrim=is_hklf5?(s1-1):s0;
 bool primZero=(sub_refs[sPrim*4]==0.0&&sub_refs[sPrim*4+1]==0.0&&sub_refs[sPrim*4+2]==0.0);
 out_result[r*3]=primZero?0.0:sub_result[sPrim*3];
 out_result[r*3+1]=primZero?0.0:sub_result[sPrim*3+1];
 double domF2[16];
 #pragma unroll
 for(int d=0;d<16;d++)domF2[d]=0.0;
 double uf2=0.0;
 for(int s=s0;s<s1;s++){
  if(sub_refs[s*4]==0.0&&sub_refs[s*4+1]==0.0&&sub_refs[s*4+2]==0.0)continue;
  int dom=sub_domains[s];
  double sf2=sub_result[s*3+2];
  uf2+=dom_weights[dom]*sf2;
  if(dom>=0&&dom<16)domF2[dom]+=sf2;
 }
 out_unext_f2[r]=uf2;
 double k2=scale*scale;
 if(exti_index>=0){
  double gh=ext_g[r],c=gh*exti_x,u=1.0+c*uf2,invSqrtU=rsqrt(u),invU32=invSqrtU/u;
  out_result[r*3+2]=k2*uf2*invSqrtU;
  if(derivatives){
   size_t nrs=(size_t)nr;
   jac_col[(size_t)r]=2.0*scale*uf2*invSqrtU;
   jac_col[(size_t)exti_index*nrs+(size_t)r]=-0.5*k2*gh*uf2*uf2*invU32;
   double dIdF2=k2*(1.0+0.5*c*uf2)*invU32;
   double d0=domF2[0];
   for(int b=0;b<n_basf;b++){
    int pIdx=basf_param_idx[b];
    jac_col[(size_t)pIdx*nrs+(size_t)r]=dIdF2*(domF2[b+1]-d0);
   }
  }
 }else{
  out_result[r*3+2]=k2*uf2;
  if(derivatives){
   size_t nrs=(size_t)nr;
   jac_col[(size_t)r]=2.0*scale*uf2;
   double d0=domF2[0];
   for(int b=0;b<n_basf;b++){
    int pIdx=basf_param_idx[b];
    jac_col[(size_t)pIdx*nrs+(size_t)r]=k2*(domF2[b+1]-d0);
   }
  }
 }
}

extern "C" __global__ void transpose_col_to_row_v12(
 int nr,int np,const double* jac_col,double* jac_row)
{
 __shared__ double tile[32][33];
 int r0=blockIdx.x*32,p0=blockIdx.y*32;
 int tx=threadIdx.x,ty=threadIdx.y;
 int r=r0+tx;
 size_t nrs=(size_t)nr,nps=(size_t)np;
 for(int j=0;j<32;j+=8){
  int p=p0+ty+j;
  tile[ty+j][tx]=(r<nr&&p<np)?jac_col[(size_t)p*nrs+(size_t)r]:0.0;
 }
 __syncthreads();
 int pOut=p0+tx;
 for(int j=0;j<32;j+=8){
  int rOut=r0+ty+j;
  if(rOut<nr&&pOut<np)jac_row[(size_t)rOut*nps+(size_t)pOut]=tile[tx][ty+j];
 }
}

// GPU-resident reflection weights, weighted residuals, and 8-scalar Statistics reduction (mode=0: compute weights+wres+stats; mode=1: trial stats with fixed weights)
extern "C" __global__ void eval_weights_stats_v13(
 int nr,int mode,int twin,double xf,double scale,int exti_index,double exti_x,double wa,double wb,
 const double* __restrict__ obs_sig_use,const double* __restrict__ ext_g,
 const double* __restrict__ res_plus,const double* __restrict__ res_minus,
 double* __restrict__ weights,double* __restrict__ weighted_res,double* __restrict__ block_stats)
{
 __shared__ double sRed[8][256];
 int tid=threadIdx.x;
 double s=0.0,allS=0.0,denom=0.0,numR=0.0,denR=0.0,numObs=0.0,denObs=0.0,bad=0.0;
 double k2=scale*scale;
 bool hasExti=(exti_index>=0&&exti_x>0.0);
 for(int r=(int)blockIdx.x*256+tid;r<nr;r+=(int)gridDim.x*256){
  double obs=obs_sig_use[r*3],sig=obs_sig_use[r*3+1];
  bool use=(obs_sig_use[r*3+2]>0.5);
  double calc=res_plus[r*3+2];
  double eh=1.0;
  if(exti_index>=0){
   double pr=res_plus[r*3],pi=res_plus[r*3+1];
   double f2=fma(pr,pr,pi*pi);
   if(twin==1){
    double mr=res_minus[r*3],mi=res_minus[r*3+1];
    f2=(1.0-xf)*f2+xf*fma(mr,mr,mi*mi);
   }else if(twin==2){
    f2=res_minus[r];
   }
   bool ok=false;
   if(f2>1e-30&&k2>1e-30){
    double etry=calc/(k2*f2);
    if(etry>1e-12&&etry<=1e6&&!isnan(etry)&&!isinf(etry)){eh=etry;ok=true;}
   }
   if(!ok){
    eh=(exti_x>0.0)?(1.0/sqrt(1.0+ext_g[r]*exti_x*(f2>0.0?f2:0.0))):1.0;
   }
  }
  double p=((obs>0.0?obs:0.0)+2.0*calc)/3.0;
  double k2Eff=(exti_index<0)?k2:(k2*eh);
  double diagW=1.0/(sig*sig+wa*wa*p*p+wb*k2Eff*p);
  if(!(diagW>0.0)||isnan(diagW)||isinf(diagW))bad+=1.0;
  double w;
  if(mode==0){
   w=use?diagW:0.0;
   weights[r]=w;
   weighted_res[r]=w*(obs-calc);
  }else{
   w=weights[r];
   if(use&&w>0.0)diagW=w;
   if(!(calc>=0.0)||isnan(calc)||isinf(calc))bad+=1.0;
  }
  double delta=obs-calc;
  s=fma(w,delta*delta,s);
  allS=fma(diagW,delta*delta,allS);
  denom=fma(diagW,obs*obs,denom);
  double fo=(obs>0.0)?sqrt(obs):0.0;
  double fc=(calc>0.0)?sqrt(calc):0.0;
  if(hasExti){
   double invSqrtE=1.0/sqrt(eh);
   fo*=invSqrtE;fc*=invSqrtE;
  }
  double ad=fabs(fo-fc);
  numR+=ad;denR+=fo;
  if(obs>2.0*sig){numObs+=ad;denObs+=fo;}
 }
 sRed[0][tid]=s;sRed[1][tid]=allS;sRed[2][tid]=denom;sRed[3][tid]=numR;
 sRed[4][tid]=denR;sRed[5][tid]=numObs;sRed[6][tid]=denObs;sRed[7][tid]=bad;
 __syncthreads();
 for(int st=128;st>0;st>>=1){
  if(tid<st){
   #pragma unroll
   for(int k=0;k<8;k++)sRed[k][tid]+=sRed[k][tid+st];
  }
  __syncthreads();
 }
 if(tid<8)block_stats[(int)blockIdx.x*8+tid]=sRed[tid][0];
}

extern "C" __global__ void reduce_stats8_v13(int numBlocks,const double* block_stats,double* out_stats){
 int tid=threadIdx.x;
 if(tid>=8)return;
 double sum=0.0;
 for(int b=0;b<numBlocks;b++)sum+=block_stats[b*8+tid];
 out_stats[tid]=sum;
}

extern "C" __global__ void zero_untouched_cols_v14(
 int nr,int numCols,int realOnly,const int* __restrict__ cols,
 double* __restrict__ jac_col,double* __restrict__ jac_fi_col)
{
 int r=(int)blockIdx.x*256+(int)threadIdx.x;
 int cIdx=(int)blockIdx.y;
 if(r>=nr||cIdx>=numCols)return;
 int p=cols[cIdx];
 size_t idx=(size_t)p*(size_t)nr+(size_t)r;
 jac_col[idx]=0.0;
 if(!realOnly)jac_fi_col[idx]=0.0;
}

extern "C" __global__ void precompute_jac_factors_v14(
 int nr,double scale,int exti_index,double exti_x,
 const double* __restrict__ ext_g,const double* __restrict__ result,
 const double* __restrict__ weights,double* __restrict__ fac4,double* __restrict__ sqrt_w)
{
 int r=(int)blockIdx.x*256+(int)threadIdx.x;
 if(r>=nr)return;
 double fr=result[r*3],fi=result[r*3+1];
 double f2=fma(fr,fr,fi*fi);
 double s2=2.0*scale*scale;
 double dScale=2.0*scale*f2;
 double dExti=0.0;
 if(exti_index>=0){
  double gh=ext_g[r];
  double c=gh*exti_x;
  double u=fma(c,f2,1.0);
  double invSqrtU=1.0/sqrt(u);
  double invU32=invSqrtU/u;
  s2=2.0*scale*scale*fma(0.5*c,f2,1.0)*invU32;
  dScale=2.0*scale*invSqrtU*f2;
  dExti=-0.5*scale*scale*gh*invU32*(f2*f2);
 }
 fac4[r*4]=s2*fr;
 fac4[r*4+1]=s2*fi;
 fac4[r*4+2]=dScale;
 fac4[r*4+3]=dExti;
 double w=weights[r];
 sqrt_w[r]=(w>0.0)?sqrt(w):0.0;
}

extern "C" __global__ void prep_ozaki7_scales_rhs_fused_v14(
 int nr,int np,int realOnly,int exti_index,
 const double* __restrict__ dfr_col,const double* __restrict__ dfi_col,
 const double* __restrict__ fac4,const double* __restrict__ sqrt_w,const double* __restrict__ weighted_res,
 double* __restrict__ col_scale,int* __restrict__ col_ref_exp,double* __restrict__ rhs)
{
 __shared__ int smax_exp[256];
 __shared__ double srhs[256];
 int p=(int)blockIdx.x;
 if(p>=np)return;
 int tid=threadIdx.x;
 size_t nrs=(size_t)nr;
 const double* colR=dfr_col+(size_t)p*nrs;
 const double* colI=realOnly?0:(dfi_col+(size_t)p*nrs);
 int local_max_exp=-2000;
 double local_rhs=0.0;
 for(int r=tid;r<nr;r+=256){
  double dfr=colR[r];
  double jr=realOnly?(fac4[r*4]*dfr):fma(fac4[r*4],dfr,fac4[r*4+1]*colI[r]);
  if(p==0)jr+=fac4[r*4+2];
  else if(p==exti_index)jr+=fac4[r*4+3];
  local_rhs=fma(weighted_res[r],jr,local_rhs);
  double sw=sqrt_w[r];
  if(sw>0.0){
   double v=jr*sw;
   long long bits=__double_as_longlong(v);
   int bExp=(int)((bits>>52)&0x7FFLL);
   if(bExp>0&&bExp<2047){
    int e=bExp-1023;
    if(e>local_max_exp)local_max_exp=e;
   }
  }
 }
 smax_exp[tid]=local_max_exp;
 srhs[tid]=local_rhs;
 __syncthreads();
 for(int s=128;s>0;s>>=1){
  if(tid<s){
   if(smax_exp[tid+s]>smax_exp[tid])smax_exp[tid]=smax_exp[tid+s];
   srhs[tid]+=srhs[tid+s];
  }
  __syncthreads();
 }
 if(tid==0){
  int maxExp=smax_exp[0];
  bool allZero=(maxExp<=-1500);
  int refExp=allZero?-2000:(maxExp+3);
  col_scale[p]=allZero?0.0:ldexp(1.0,refExp);
  col_ref_exp[p]=refExp;
  rhs[p]=srhs[0];
 }
}

extern "C" __global__ void pack_ozaki7_coalesced_fused_v14(
 int nr,int np,int kTiles,int realOnly,int exti_index,
 const double* __restrict__ dfr_col,const double* __restrict__ dfi_col,
 const double* __restrict__ fac4,const double* __restrict__ sqrt_w,
 const int* __restrict__ col_ref_exp,int2* __restrict__ packed_s8)
{
 __shared__ double sVal[32][33];
 __shared__ double sFac[32][4];
 __shared__ double sSw[32];
 __shared__ int sRefExp[32];

 int p0=(int)blockIdx.x*32;
 int kt=(int)blockIdx.y;
 if(p0>=np||kt>=kTiles)return;
 int tid=threadIdx.x; // 128 threads = 4 warps
 int warpId=tid>>5;   // 0..3
 int lane=tid&31;     // 0..31
 int rGlob=kt*32+lane;

 if(warpId==0){
  if(rGlob<nr){
   sFac[lane][0]=fac4[rGlob*4];
   sFac[lane][1]=fac4[rGlob*4+1];
   sFac[lane][2]=fac4[rGlob*4+2];
   sFac[lane][3]=fac4[rGlob*4+3];
   sSw[lane]=sqrt_w[rGlob];
  }else{
   sFac[lane][0]=0.0;sFac[lane][1]=0.0;sFac[lane][2]=0.0;sFac[lane][3]=0.0;
   sSw[lane]=0.0;
  }
 }else if(warpId==1){
  int p=p0+lane;
  sRefExp[lane]=(p<np)?col_ref_exp[p]:-2000;
 }
 __syncthreads();

 size_t nrs=(size_t)nr;
 double sw=sSw[lane];
 for(int lp=warpId;lp<32;lp+=4){
  int p=p0+lp;
  double v=0.0;
  if(p<np&&rGlob<nr&&sw>0.0&&sRefExp[lp]>-1500){
   double dfr=dfr_col[(size_t)p*nrs+(size_t)rGlob];
   double jr=realOnly?(sFac[lane][0]*dfr):fma(sFac[lane][0],dfr,sFac[lane][1]*dfi_col[(size_t)p*nrs+(size_t)rGlob]);
   if(p==0)jr+=sFac[lane][2];
   else if(p==exti_index)jr+=sFac[lane][3];
   v=jr*sw;
  }
  sVal[lp][lane]=v;
 }
 __syncthreads();

 int lpOut=tid>>2;   // 0..31
 int sub=tid&3;      // 0..3
 int pOut=p0+lpOut;
 if(pOut>=np)return;
 int refExp=sRefExp[lpOut];
 bool allZero=(refExp<=-1500);
 unsigned int w0[7]={0,0,0,0,0,0,0};
 unsigned int w1[7]={0,0,0,0,0,0,0};
 if(!allZero){
  int rLocalBase=sub*8;
  unsigned int lo[8],hi[8];
  #pragma unroll
  for(int b=0;b<8;b++){
   double v=sVal[lpOut][rLocalBase+b];
   // Each nonzero finite column uses refExp=max(unbiased exponent)+3.
   // Scale the 53-bit significand by 2^(sh+1) first. Preserve the guard
   // bit so adding one and shifting implements ties away from zero.
   long long bits=__double_as_longlong(v);
   int bExp=(int)((bits>>52)&0x7ffLL);
   int sh=4+(bExp-1023)-refExp;
   unsigned long long sig=(1ULL<<52)|((unsigned long long)bits&0xfffffffffffffULL);
   int rsh=min(63,max(0,1-sh));
   long long M=(long long)((((sig<<2)>>rsh)+1ULL)>>1);
   if(bExp==0)M=0;
   if(sh>1&&bExp>0)M=sh<64?(long long)(sig<<sh):0LL;
   if(bits<0)M=-M;
   // Adding 0x80 to every byte propagates exactly the signed-digit
   // carry to its neighbour. XOR off each bias after this one addition.
   const unsigned long long bias=0x0080808080808080ULL;
   unsigned long long digits=((unsigned long long)M+bias)^bias;
   lo[b]=(unsigned int)digits;
   hi[b]=(unsigned int)(digits>>32);
  }
  // Transpose four adjacent 7-byte digits at once. The two intermediate
  // interleaves keep their original order within each signed INT8 plane.
  #pragma unroll
  for(int q=0;q<2;q++){
   int j=q*4;
   #pragma unroll
   for(int h=0;h<2;h++){
    unsigned a=h?hi[j]:lo[j],b=h?hi[j+1]:lo[j+1];
    unsigned c=h?hi[j+2]:lo[j+2],d=h?hi[j+3]:lo[j+3];
    #pragma unroll
    for(int t=0;t<2;t++){
     unsigned ab=__byte_perm(a,b,t?0x7362:0x5140);
     unsigned cd=__byte_perm(c,d,t?0x7362:0x5140);
     int k=6-h*4-t*2;
     unsigned even=__byte_perm(ab,cd,0x5410);
     unsigned odd=__byte_perm(ab,cd,0x7632);
     if(q==0){w0[k]=even;if(k)w0[k-1]=odd;}
     else{w1[k]=even;if(k)w1[k-1]=odd;}
    }
   }
  }
 }
 size_t slicePitchInt2=(size_t)np*4ULL;
 size_t baseIdx=(size_t)kt*7ULL*slicePitchInt2+(size_t)pOut*4ULL+(size_t)sub;
 #pragma unroll
 for(int s=0;s<7;s++){
  int2 pair;pair.x=(int)w0[s];pair.y=(int)w1[s];
  packed_s8[baseIdx+(size_t)s*slicePitchInt2]=pair;
 }
}

extern "C" __global__ void prep_ozaki7_rhs_fused_v14(
 int nr,int np,int kTiles,int realOnly,int exti_index,
 const double* __restrict__ dfr_col,const double* __restrict__ dfi_col,
 const double* __restrict__ fac4,const double* __restrict__ sqrt_w,const double* __restrict__ weighted_res,
 double* __restrict__ col_scale,int2* __restrict__ packed_s8,double* __restrict__ rhs)
{
 __shared__ int smax_exp[256];
 __shared__ double srhs[256];
 int p=blockIdx.x;
 if(p>=np)return;
 int tid=threadIdx.x;
 size_t nrs=(size_t)nr;
 const double* colR=dfr_col+(size_t)p*nrs;
 const double* colI=realOnly?0:(dfi_col+(size_t)p*nrs);
 int local_max_exp=-2000;
 double local_rhs=0.0;
 for(int r=tid;r<nr;r+=256){
  double dfr=colR[r];
  double jr=realOnly?(fac4[r*4]*dfr):fma(fac4[r*4],dfr,fac4[r*4+1]*colI[r]);
  if(p==0)jr+=fac4[r*4+2];
  else if(p==exti_index)jr+=fac4[r*4+3];
  local_rhs=fma(weighted_res[r],jr,local_rhs);
  double sw=sqrt_w[r];
  if(sw>0.0){
   double v=jr*sw;
   long long bits=__double_as_longlong(v);
   int bExp=(int)((bits>>52)&0x7FFLL);
   if(bExp>0&&bExp<2047){
    int e=bExp-1023;
    if(e>local_max_exp)local_max_exp=e;
   }
  }
 }
 smax_exp[tid]=local_max_exp;
 srhs[tid]=local_rhs;
 __syncthreads();
 for(int s=128;s>0;s>>=1){
  if(tid<s){
   if(smax_exp[tid+s]>smax_exp[tid])smax_exp[tid]=smax_exp[tid+s];
   srhs[tid]+=srhs[tid+s];
  }
  __syncthreads();
 }
 int maxExp=smax_exp[0];
 bool allZero=(maxExp<=-1500);
 int refExp=allZero?0:(maxExp+3);
 if(tid==0){
  col_scale[p]=allZero?0.0:ldexp(1.0,refExp);
  rhs[p]=srhs[0];
 }

 size_t slicePitchInt2=(size_t)np*4ULL;
 size_t ktPitchInt2=7ULL*slicePitchInt2;
 int sub=tid&3;
 for(int kt=(tid>>2);kt<kTiles;kt+=64){
  int rBase=kt*32+sub*8;
  unsigned int w0[7]={0,0,0,0,0,0,0};
  unsigned int w1[7]={0,0,0,0,0,0,0};
  if(!allZero){
   #pragma unroll
   for(int b=0;b<8;b++){
    int r=rBase+b;
    long long M=0;
    if(r<nr){
     double sw=sqrt_w[r];
     if(sw>0.0){
      double dfr=colR[r];
      double jr=realOnly?(fac4[r*4]*dfr):fma(fac4[r*4],dfr,fac4[r*4+1]*colI[r]);
      if(p==0)jr+=fac4[r*4+2];
      else if(p==exti_index)jr+=fac4[r*4+3];
      double v=jr*sw;
      long long bits=__double_as_longlong(v);
      int bExp=(int)((bits>>52)&0x7FFLL);
      if(bExp>0){
       int e=bExp-1023;
       long long sig=(1LL<<52)|(bits&0xFFFFFFFFFFFFFLL);
       int sh=4+e-refExp;
       if(sh>=0)M=sig<<sh;
       else if(sh>-60){
        int rsh=-sh;
        M=(sig+(1LL<<(rsh-1)))>>rsh;
       }
       if(bits<0)M=-M;
      }
     }
    }
    // Adding 0x80 to every byte propagates exactly the signed-digit
    // carry to its neighbour. XOR off each bias after this one addition.
    const unsigned long long bias=0x0080808080808080ULL;
    unsigned long long digits=((unsigned long long)M+bias)^bias;
    #pragma unroll
    for(int s=6;s>=0;s--){
     unsigned int byteVal=(unsigned int)((digits>>(8*(6-s)))&0xffULL);
     if(b<4)w0[s]|=byteVal<<(b*8);
     else   w1[s]|=byteVal<<((b-4)*8);
    }
   }
  }
  size_t baseIdx=(size_t)kt*ktPitchInt2+(size_t)p*4ULL+(size_t)sub;
  #pragma unroll
  for(int s=0;s<7;s++){
   int2 pair;pair.x=(int)w0[s];pair.y=(int)w1[s];
   packed_s8[baseIdx+(size_t)s*slicePitchInt2]=pair;
  }
 }
}

extern "C" __global__ void precompute_sqrtw_v15(
 int nr,const double* __restrict__ weights,double* __restrict__ sqrt_w)
{
 int r=(int)blockIdx.x*256+(int)threadIdx.x;
 if(r>=nr)return;
 double w=weights[r];
 sqrt_w[r]=(w>0.0)?sqrt(w):0.0;
}

extern "C" __global__ void prep_ozaki7_scales_jac_v15(
 int nr,int np,const double* __restrict__ jac_col,
 const double* __restrict__ sqrt_w,const double* __restrict__ weighted_res,
 double* __restrict__ col_scale,int* __restrict__ col_ref_exp,double* __restrict__ rhs)
{
 __shared__ int smax_exp[256];
 __shared__ double srhs[256];
 int p=(int)blockIdx.x;
 if(p>=np)return;
 int tid=threadIdx.x;
 const double* col=jac_col+(size_t)p*(size_t)nr;
 int local_max_exp=-2000;
 double local_rhs=0.0;
 for(int r=tid;r<nr;r+=256){
  double jr=col[r];
  local_rhs=fma(weighted_res[r],jr,local_rhs);
  double sw=sqrt_w[r];
  if(sw>0.0){
   double v=jr*sw;
   long long bits=__double_as_longlong(v);
   int bExp=(int)((bits>>52)&0x7FFLL);
   if(bExp>0&&bExp<2047){
    int e=bExp-1023;
    if(e>local_max_exp)local_max_exp=e;
   }
  }
 }
 smax_exp[tid]=local_max_exp;
 srhs[tid]=local_rhs;
 __syncthreads();
 for(int s=128;s>0;s>>=1){
  if(tid<s){
   if(smax_exp[tid+s]>smax_exp[tid])smax_exp[tid]=smax_exp[tid+s];
   srhs[tid]+=srhs[tid+s];
  }
  __syncthreads();
 }
 if(tid==0){
  int maxExp=smax_exp[0];
  bool allZero=(maxExp<=-1500);
  int refExp=allZero?-2000:(maxExp+3);
  col_scale[p]=allZero?0.0:ldexp(1.0,refExp);
  col_ref_exp[p]=refExp;
  rhs[p]=srhs[0];
 }
}

extern "C" __global__ void pack_ozaki7_coalesced_jac_v15(
 int nr,int np,int kTiles,const double* __restrict__ jac_col,
 const double* __restrict__ sqrt_w,const int* __restrict__ col_ref_exp,
 int2* __restrict__ packed_s8)
{
 __shared__ double sVal[32][33];
 __shared__ double sSw[32];
 __shared__ int sRefExp[32];

 // Group adjacent K tiles to share cache lines and page translations.
 int row=(int)blockIdx.y;
 int slab=row&~(8-1);
 int q=(row-slab)*(int)gridDim.x+(int)blockIdx.x;
 int col=slab+8<=kTiles?q/8:(int)blockIdx.x;
 int kt=slab+8<=kTiles?slab+q%8:row;
 int p0=col*32;
 if(p0>=np||kt>=kTiles)return;
 int tid=threadIdx.x;
 int warpId=tid>>5;
 int lane=tid&31;
 int rGlob=kt*32+lane;

 if(warpId==0){
  sSw[lane]=(rGlob<nr)?sqrt_w[rGlob]:0.0;
 }else if(warpId==1){
  int p=p0+lane;
  sRefExp[lane]=(p<np)?col_ref_exp[p]:-2000;
 }
 __syncthreads();

 size_t nrs=(size_t)nr;
 double sw=sSw[lane];
 for(int lp=warpId;lp<32;lp+=4){
  int p=p0+lp;
  double v=(p<np&&rGlob<nr&&sw>0.0&&sRefExp[lp]>-1500)?(jac_col[(size_t)p*nrs+(size_t)rGlob]*sw):0.0;
  sVal[lp][lane]=v;
 }
 __syncthreads();

 int lpOut=tid>>2;
 int sub=tid&3;
 int pOut=p0+lpOut;
 if(pOut>=np)return;
 int refExp=sRefExp[lpOut];
 bool allZero=(refExp<=-1500);
 unsigned int w0[7]={0,0,0,0,0,0,0};
 unsigned int w1[7]={0,0,0,0,0,0,0};
 if(!allZero){
  int rLocalBase=sub*8;
  unsigned int lo[8],hi[8];
  #pragma unroll
  for(int b=0;b<8;b++){
   double v=sVal[lpOut][rLocalBase+b];
   // Each nonzero finite column uses refExp=max(unbiased exponent)+3.
   // Scale the 53-bit significand by 2^(sh+1) first. Preserve the guard
   // bit so adding one and shifting implements ties away from zero.
   long long bits=__double_as_longlong(v);
   int bExp=(int)((bits>>52)&0x7ffLL);
   int sh=4+(bExp-1023)-refExp;
   unsigned long long sig=(1ULL<<52)|((unsigned long long)bits&0xfffffffffffffULL);
   int rsh=min(63,max(0,1-sh));
   long long M=(long long)((((sig<<2)>>rsh)+1ULL)>>1);
   if(bExp==0)M=0;
   if(sh>1&&bExp>0)M=sh<64?(long long)(sig<<sh):0LL;
   if(bits<0)M=-M;
   // Adding 0x80 to every byte propagates exactly the signed-digit
   // carry to its neighbour. XOR off each bias after this one addition.
   const unsigned long long bias=0x0080808080808080ULL;
   unsigned long long digits=((unsigned long long)M+bias)^bias;
   lo[b]=(unsigned int)digits;
   hi[b]=(unsigned int)(digits>>32);
  }
  // Transpose four adjacent 7-byte digits at once. The two intermediate
  // interleaves keep their original order within each signed INT8 plane.
  #pragma unroll
  for(int q=0;q<2;q++){
   int j=q*4;
   #pragma unroll
   for(int h=0;h<2;h++){
    unsigned a=h?hi[j]:lo[j],b=h?hi[j+1]:lo[j+1];
    unsigned c=h?hi[j+2]:lo[j+2],d=h?hi[j+3]:lo[j+3];
    #pragma unroll
    for(int t=0;t<2;t++){
     unsigned ab=__byte_perm(a,b,t?0x7362:0x5140);
     unsigned cd=__byte_perm(c,d,t?0x7362:0x5140);
     int k=6-h*4-t*2;
     unsigned even=__byte_perm(ab,cd,0x5410);
     unsigned odd=__byte_perm(ab,cd,0x7632);
     if(q==0){w0[k]=even;if(k)w0[k-1]=odd;}
     else{w1[k]=even;if(k)w1[k-1]=odd;}
    }
   }
  }
 }
 size_t slicePitchInt2=(size_t)np*4ULL;
 size_t baseIdx=(size_t)kt*7ULL*slicePitchInt2+(size_t)pOut*4ULL+(size_t)sub;
 #pragma unroll
 for(int s=0;s<7;s++){
  int2 pair;pair.x=(int)w0[s];pair.y=(int)w1[s];
  packed_s8[baseIdx+(size_t)s*slicePitchInt2]=pair;
 }
}

// Copy four 8x8 panels of raw 16-bit pairs. Each lane receives the
// same 4-byte words as scalar loads with (lane>>2,lane&3) addressing.
__device__ __forceinline__ void load_s8_panel(const int* src,int& a,int& b,int& c,int& d){
 unsigned addr=(unsigned)__cvta_generic_to_shared(src);
 asm volatile("ldmatrix.sync.aligned.m8n8.x4.shared.b16 {%0,%1,%2,%3}, [%4];"
              : "=r"(a),"=r"(b),"=r"(c),"=r"(d) : "r"(addr));
}

__device__ __forceinline__ void mma_s8_16x8x32(
 int& d0,int& d1,int& d2,int& d3,
 int a0,int a1,int a2,int a3,
 int b0,int b1)
{
 asm volatile(
  "mma.sync.aligned.m16n8k32.row.col.s32.s8.s8.s32 "
  "{%0, %1, %2, %3}, {%4, %5, %6, %7}, {%8, %9}, {%0, %1, %2, %3};"
  : "+r"(d0), "+r"(d1), "+r"(d2), "+r"(d3)
  : "r"(a0), "r"(a1), "r"(a2), "r"(a3), "r"(b0), "r"(b1)
 );
}

__device__ __forceinline__ void cp_async16_cg(void* smemDst,const void* gmemSrc){
 asm volatile(
  "{ .reg .u64 u64addr;\n"
  "  .reg .u32 u32addr;\n"
  "  cvta.to.shared.u64 u64addr, %0;\n"
  "  cvt.u32.u64 u32addr, u64addr;\n"
  "  cp.async.cg.shared.global [u32addr], [%1], 16;\n"
  "}"
  :: "l"(smemDst), "l"(gmemSrc) : "memory");
}

__device__ __forceinline__ void cp_async_commit(){
 asm volatile("cp.async.commit_group;\n" ::: "memory");
}

__device__ __forceinline__ void cp_async_wait_one(){
 asm volatile("cp.async.wait_group 1;\n" ::: "memory");
}

__device__ __forceinline__ void cp_async_wait_zero(){
 asm volatile("cp.async.wait_group 0;\n" ::: "memory");
}

__device__ __forceinline__ void cp_async_wait_all(){
 asm volatile("cp.async.commit_group;\ncp.async.wait_group 0;\n" ::: "memory");
}

// Reconstruct one Ozaki-7 dot product in the v22 rounding order.
__device__ __forceinline__ double ozaki7_result(const int (&a)[7],int span)
{
 const double wBand[7]={
  1.52587890625e-05,
  5.9604644775390625e-08,
  2.3283064365386962890625e-10,
  9.094947017729282379150390625e-13,
  3.552713678800500929355621337890625e-15,
  1.387778780781445675529539585113525390625e-17,
  5.42101086242752217003726400434970855712890625e-20
 };

 // Four low-order slices have a common exact 2^-64 factor.
 // d=6..4 span at most 31+16+2 bits and are exact in binary64.
 // Including d=3 still fits int64. The single nearest-even
 // conversion therefore rounds at exactly the original place.
 long long lo=(long long)a[5]*256LL+a[6];
 long long hi=(long long)a[3]*256LL+a[4];
 // Bound |band d| <= (d+1)*ktSpan*32*128^2. For <=254 tiles
 // d3..6 fit in 53 bits. For 255/256 they fit in 54 bits: if
 // needed, round once to an even multiple of 2, including negatives.
 // d2..6 fit in 61 bits; convert once at the original d2 FMA rounding point.
 long long tail=hi*65536LL+lo;
 if(span>=255 && (tail>=9007199254740992LL || tail<=-9007199254740992LL))
  tail=(tail+((tail&2LL)>>1))&~1LL;
 double sum=__ll2double_rn(tail+(long long)a[2]*4294967296LL)*wBand[6];
 #pragma unroll
 for(int d=1;d>=0;d--)sum=fma((double)a[d],wBand[d],sum);
 return sum;
}

// 3-stage cp.async, XOR-swizzled ([3][7][64][8], 84 KiB dynamic smem),
// INT8 Tensor Core Ozaki-7 dsyrk.
// Guaranteed ktSpan <= 256 -> max int32 band sum < 9.4e8 < INT32_MAX (no fsum[16] registers needed!).
extern "C" __global__ __launch_bounds__(512) void dsyrk_ozaki7_tc32_v22(
 int ktWindowStart,int ktWindowEnd,int np,int splitK,int accFlags,
 const int4* __restrict__ packed_s8,const double* __restrict__ col_scale,
 double* __restrict__ h_partial,double* __restrict__ h)
{
 int tileIdx=(int)blockIdx.x;
 int sk=(int)blockIdx.y;
 int by=(int)((sqrt(8.0*(double)tileIdx+1.0)-1.0)*0.5);
 while((by+1)*(by+2)<=2*tileIdx)by++;
 while(by*(by+1)>2*tileIdx)by--;
 int bx=tileIdx-(by*(by+1))/2;

 // Traverse the lower triangle in eight-row bands. In the
 // rectangular part of each band adjacent CTAs share column tiles,
 // and eight row tiles stay hot while the columns advance. The
 // remaining diagonal subtriangle has at most 36 CTAs.
 int rowBase=by&~7;
 int height=min(8,((np+63)>>6)-rowBase);
 int local=tileIdx-(rowBase*(rowBase+1))/2;
 if(local<rowBase*height){
  int col=local/height;
  bx=col;
  by=rowBase+local-col*height;
 }else{
  local-=rowBase*height;
  int offset=0;
  while(local>offset){offset++;local-=offset;}
  by=rowBase+offset;
  bx=rowBase+local;
 }

 int winSpan=ktWindowEnd-ktWindowStart;
 int ktChunk=(winSpan+splitK-1)/splitK;
 int ktStart=ktWindowStart+sk*ktChunk;
 int ktEnd=ktStart+ktChunk;
 if(ktEnd>ktWindowEnd)ktEnd=ktWindowEnd;

 int tid=threadIdx.x;
 int warpId=tid>>5;
 int lane=tid&31;
 int warpM=(warpId>>2)*16;
 int warpN=(warpId&3)*16;
 bool diagTile=(bx==by);
 bool activeWarp=!(diagTile&&warpN>warpM);

 extern __shared__ __align__(16) int smem_ozaki[];
 int (*As)[7][64][8]=(int (*)[7][64][8])smem_ozaki;
 int (*Bs)[7][64][8]=(int (*)[7][64][8])(smem_ozaki+3*7*64*8);

 int i0=by*64,j0=bx*64;
 size_t slicePitchInt4=(size_t)np*2ULL;
 size_t ktPitchInt4=7ULL*slicePitchInt4;

 // Each warp needs 16 row and 16 column scales. Issue one contiguous
 // half-warp load per panel before the K loop. Clamped lanes only
 // represent out-of-bounds rows or columns that are never stored.
 double cs0=col_scale[min(np-1,(lane<16?i0+warpM:j0+warpN)+(lane&15))];
 int acc[8][7];
 #pragma unroll
 for(int m=0;m<8;m++){
  #pragma unroll
  for(int d=0;d<7;d++)acc[m][d]=0;
 }

 int grp=lane>>2;
 int t4=lane&3;
 // Lanes 0..15 address the first 16-byte halves of the 16 rows,
 // lanes 16..31 their second halves, under the cp.async XOR layout.
 int lrow=lane&15;
 int lcol=(lrow&4)^((lane>>2)&4);

 int halfId=(tid>>7)&1;
 int subTid=tid&127;
 int rLoad=subTid>>1;
 int cLoad=subTid&1;
 int oLoad=(cLoad<<2)^(rLoad&4);
 int rowIdx=(halfId==0?i0:j0)+rLoad;
 // 16 warps cover 16x16 each. The first eight issue async copies for all.
 // On diagonal tiles both operands read the A stages.
 int parity=tid>>8;
 bool validRow=(rowIdx<np);
 int (*Sdst)[7][64][8]=(halfId==0)?As:Bs;

 if(ktStart<ktEnd){
  // Three 28 KiB stages. Prime two groups before iterating, then
  // wait for the older one. At each barrier all warps are finished
  // with the previous read stage, now safe to recycle for kt+2.
  if(!validRow&&parity==0){
   #pragma unroll
   for(int stg=0;stg<3;stg++){
    #pragma unroll
    for(int s=0;s<7;s++){
     Sdst[stg][s][rLoad][oLoad]=0;Sdst[stg][s][rLoad][oLoad+1]=0;
     Sdst[stg][s][rLoad][oLoad+2]=0;Sdst[stg][s][rLoad][oLoad+3]=0;
    }
   }
  }
  size_t rOff=(size_t)ktStart*ktPitchInt4+(size_t)rowIdx*2ULL+(size_t)cLoad;
  #pragma unroll
  for(int preload=0;preload<2;preload++){
   if(parity==0&&(!diagTile||!halfId)&&validRow&&ktStart+preload<ktEnd){
    #pragma unroll
    for(int s=0;s<7;s++)cp_async16_cg(&Sdst[preload][s][rLoad][oLoad],&packed_s8[rOff+(size_t)s*slicePitchInt4]);
   }
   cp_async_commit();
   rOff+=ktPitchInt4;
  }

  int cur=0,fill=2;
  // Repeat the three-stage rotation while keeping the short tail.
  #pragma unroll 3
  for(int kt=ktStart;kt<ktEnd;kt++){
   cp_async_wait_one();
   __syncthreads();
   if(parity==0&&(!diagTile||!halfId)&&validRow&&kt+2<ktEnd){
    #pragma unroll
    for(int s=0;s<7;s++)cp_async16_cg(&Sdst[fill][s][rLoad][oLoad],&packed_s8[rOff+(size_t)s*slicePitchInt4]);
   }
   cp_async_commit();
   rOff+=ktPitchInt4;
   if(activeWarp){
    int (*Acur)[64][8]=As[cur];
    int (*Bcur)[64][8]=diagTile?As[cur]:Bs[cur];
    // Swap lane bits 3 and 4 for B. LDMATRIX x4 now returns
    // both halves of each MMA B operand in adjacent registers.
    int brow=(lane&7)|((lane>>1)&8);
    int bcol=(brow&4)^((lane>>1)&4);
    int a0[7],a1[7],a2[7],a3[7];
    #pragma unroll
    for(int s=0;s<7;s++){
     load_s8_panel(&Acur[s][warpM+lrow][lcol],a0[s],a1[s],a2[s],a3[s]);
    }
    #pragma unroll
    for(int sb=0;sb<7;sb++){
     int b00,b01,b10,b11;
     load_s8_panel(&Bcur[sb][warpN+brow][bcol],b00,b01,b10,b11);
     #pragma unroll
     for(int sa=0;sa<7-sb;sa++){
      int band=sa+sb;
      mma_s8_16x8x32(acc[0][band],acc[1][band],acc[2][band],acc[3][band],a0[sa],a1[sa],a2[sa],a3[sa],b00,b01);
      mma_s8_16x8x32(acc[4][band],acc[5][band],acc[6][band],acc[7][band],a0[sa],a1[sa],a2[sa],a3[sa],b10,b11);
     }
    }
   }
   fill=cur;
   cur=cur==2?0:cur+1;
  }
 }

 if(!activeWarp)return;
 int accumulate=accFlags&1;
 int writeUpper=(accFlags>>1)&1;
 double* dst=(splitK>1)?(h_partial+(size_t)sk*(size_t)np*(size_t)np):h;
 int rBase=i0+warpM+grp;
 int cBase=j0+warpN+t4*2;
 double sr[2],sc[4];
 #pragma unroll
 for(int i=0;i<2;i++)sr[i]=__shfl_sync(0xffffffff,cs0,grp+i*8);
 #pragma unroll
 for(int i=0;i<4;i++)sc[i]=__shfl_sync(0xffffffff,cs0,16+t4*2+(i&1)+(i>>1)*8);
 // Accumulating a non-final window only touches the lower tile.
 // For an interior off-diagonal tile every element has c < r.
 if(accumulate&&!writeUpper&&!diagTile&&i0+64<=np){
  #pragma unroll
  for(int cs=0;cs<2;cs++){
   #pragma unroll
   for(int sm=0;sm<4;sm++){
    int m=cs*4+sm;
    int r=rBase+((sm>=2)?8:0);
    int c=cBase+cs*8+(sm&1);
    double sum=ozaki7_result(acc[m],ktEnd-ktStart);
    double v=sum*(sr[sm>>1]*sc[cs*2+(sm&1)]);
    size_t idxRC=(size_t)r*(size_t)np+(size_t)c;
    dst[idxRC]+=v;
   }
  }
  return;
 }
 #pragma unroll
 for(int cs=0;cs<2;cs++){
  #pragma unroll
  for(int sm=0;sm<4;sm++){
   int m=cs*4+sm;
   int r=rBase+((sm>=2)?8:0);
   int c=cBase+cs*8+(sm&1);
   if(r<np&&c<np&&c<=r){
    double sum=ozaki7_result(acc[m],ktEnd-ktStart);
    double v=sum*(sr[sm>>1]*sc[cs*2+(sm&1)]);
    size_t idxRC=(size_t)r*(size_t)np+(size_t)c;
    double nv=accumulate?dst[idxRC]+v:v;
    dst[idxRC]=nv;
    if(writeUpper&&splitK==1&&c<r)dst[(size_t)c*(size_t)np+(size_t)r]=nv;
   }
  }
 }
}

// 32x64 output tile with two 21 KiB stages and eight warps. Split
// each 64x64 tile into two independent row halves. The upper half
// of an incomplete final block row can be empty, so skip it early.
// INT8 Tensor Core Ozaki-7 dsyrk.
// Guaranteed ktSpan <= 256 -> max int32 band sum < 9.4e8 < INT32_MAX (no fsum[16] registers needed!).
extern "C" __global__ __launch_bounds__(256,2) void dsyrk_ozaki7_tc32_narrow_v25(
 int ktWindowStart,int ktWindowEnd,int np,int splitK,int accFlags,
 const int4* __restrict__ packed_s8,const double* __restrict__ col_scale,
 double* __restrict__ h_partial,double* __restrict__ h)
{
 int tileIdx=(int)blockIdx.x>>1;
 int subRow=(blockIdx.x&1)*32;
 int sk=(int)blockIdx.y;
 int by=(int)((sqrt(8.0*(double)tileIdx+1.0)-1.0)*0.5);
 while((by+1)*(by+2)<=2*tileIdx)by++;
 while(by*(by+1)>2*tileIdx)by--;
 int bx=tileIdx-(by*(by+1))/2;

 // Traverse the lower triangle in eight-row bands. In the
 // rectangular part of each band adjacent CTAs share column tiles,
 // and eight row tiles stay hot while the columns advance. The
 // remaining diagonal subtriangle has at most 36 CTAs.
 int rowBase=by&~7;
 int height=min(8,((np+63)>>6)-rowBase);
 int local=tileIdx-(rowBase*(rowBase+1))/2;
 if(local<rowBase*height){
  int col=local/height;
  bx=col;
  by=rowBase+local-col*height;
 }else{
  local-=rowBase*height;
  int offset=0;
  while(local>offset){offset++;local-=offset;}
  by=rowBase+offset;
  bx=rowBase+local;
 }

 int winSpan=ktWindowEnd-ktWindowStart;
 int ktChunk=(winSpan+splitK-1)/splitK;
 int ktStart=ktWindowStart+sk*ktChunk;
 int ktEnd=ktStart+ktChunk;
 if(ktEnd>ktWindowEnd)ktEnd=ktWindowEnd;

 int tid=threadIdx.x;
 int warpId=tid>>5;
 int lane=tid&31;
 int warpM=(warpId>>2)*16;
 int warpN=(warpId&3)*16;
 bool diagTile=(bx==by);

 extern __shared__ __align__(16) int smem_ozaki[];
 int (*As)[7][32][8]=(int (*)[7][32][8])smem_ozaki;
 int (*Bs)[7][64][8]=(int (*)[7][64][8])(smem_ozaki+2*7*32*8);

 int i0=by*64+subRow,j0=bx*64;
 if(i0>=np)return;
 size_t slicePitchInt4=(size_t)np*2ULL;
 size_t ktPitchInt4=7ULL*slicePitchInt4;

 // Each warp needs 16 row and 16 column scales. Issue one contiguous
 // half-warp load per panel before the K loop. Clamped lanes only
 // represent out-of-bounds rows or columns that are never stored.
 double cs0=col_scale[min(np-1,(lane<16?i0+warpM:j0+warpN)+(lane&15))];
 int acc[8][7];
 #pragma unroll
 for(int m=0;m<8;m++){
  #pragma unroll
  for(int d=0;d<7;d++)acc[m][d]=0;
 }

 int grp=lane>>2;
 int t4=lane&3;
 // Lanes 0..15 address the first 16-byte halves of the 16 rows,
 // lanes 16..31 their second halves, under the cp.async XOR layout.
 int lrow=lane&15;
 int lcol=(lrow&4)^((lane>>2)&4);

 int halfId=(tid>>7)&1;
 int subTid=tid&127;
 int rLoad=subTid>>1;
 int cLoad=subTid&1;
 int oLoad=(cLoad<<2)^(rLoad&4);
 int rowIdx=(halfId==0?i0:j0)+rLoad;
 // Lanes 0..63 load the 32-row A panel. 128..255 load the 64-row
 // B panel. Clamped rows never reach an in-bounds output.
 int skipPanel=tid>=64&&tid<128;

 int *Sdst=smem_ozaki+(halfId?2*7*32*8:0)+rLoad*8+oLoad;
 int stride=halfId?64*8:32*8;

 if(ktStart<ktEnd){
  // Prime the current stage. After wait and synchronization the
  // previous stage has been fully consumed and is available for kt+1.
  size_t rOff=(size_t)ktStart*ktPitchInt4+(size_t)min(rowIdx,np-1)*2ULL+(size_t)cLoad;
  #pragma unroll
  for(int preload=0;preload<1;preload++){
   if(skipPanel==0&&ktStart+preload<ktEnd){
    #pragma unroll
    for(int s=0;s<7;s++)cp_async16_cg(Sdst+(preload*7+s)*stride,&packed_s8[rOff+(size_t)s*slicePitchInt4]);
   }
   cp_async_commit();
   rOff+=ktPitchInt4;
  }

  int cur=0,fill=1;
  // Repeat the two-stage rotation while keeping the short tail.
  #pragma unroll 2
  for(int kt=ktStart;kt<ktEnd;kt++){
   cp_async_wait_zero();
   __syncthreads();
   if(skipPanel==0&&kt+1<ktEnd){
    #pragma unroll
    for(int s=0;s<7;s++)cp_async16_cg(Sdst+(fill*7+s)*stride,&packed_s8[rOff+(size_t)s*slicePitchInt4]);
   }
   cp_async_commit();
   rOff+=ktPitchInt4;
   // Uniform LDMATRIX/MMA issue across all warps including diagonal
   // tiles. Clamped reads are valid. The c<=r store guard below
   // suppresses unused upper entries, including all mirror writes.
   {
    int (*Acur)[32][8]=As[cur];
    int (*Bcur)[64][8]=Bs[cur];
    // Swap lane bits 3 and 4 for B. LDMATRIX x4 now returns
    // both halves of each MMA B operand in adjacent registers.
    int brow=(lane&7)|((lane>>1)&8);
    int bcol=(brow&4)^((lane>>1)&4);
    int a0[7],a1[7],a2[7],a3[7];
    #pragma unroll
    for(int s=0;s<7;s++){
     load_s8_panel(&Acur[s][warpM+lrow][lcol],a0[s],a1[s],a2[s],a3[s]);
    }
    #pragma unroll
    for(int sb=0;sb<7;sb++){
     int b00,b01,b10,b11;
     load_s8_panel(&Bcur[sb][warpN+brow][bcol],b00,b01,b10,b11);
     #pragma unroll
     for(int sa=0;sa<7-sb;sa++){
      int band=sa+sb;
      mma_s8_16x8x32(acc[0][band],acc[1][band],acc[2][band],acc[3][band],a0[sa],a1[sa],a2[sa],a3[sa],b00,b01);
      mma_s8_16x8x32(acc[4][band],acc[5][band],acc[6][band],acc[7][band],a0[sa],a1[sa],a2[sa],a3[sa],b10,b11);
     }
    }
   }
   fill=cur;
   cur=cur^1;
  }
 }

 
 int accumulate=accFlags&1;
 int writeUpper=(accFlags>>1)&1;
 double* dst=(splitK>1)?(h_partial+(size_t)sk*(size_t)np*(size_t)np):h;
 int rBase=i0+warpM+grp;
 int cBase=j0+warpN+t4*2;
 double sr[2],sc[4];
 #pragma unroll
 for(int i=0;i<2;i++)sr[i]=__shfl_sync(0xffffffff,cs0,grp+i*8);
 #pragma unroll
 for(int i=0;i<4;i++)sc[i]=__shfl_sync(0xffffffff,cs0,16+t4*2+(i&1)+(i>>1)*8);
 // Accumulating a non-final window only touches the lower tile.
 // For an interior off-diagonal tile every element has c < r.
 if(accumulate&&!writeUpper&&!diagTile&&i0+32<=np){
  #pragma unroll
  for(int cs=0;cs<2;cs++){
   #pragma unroll
   for(int sm=0;sm<4;sm++){
    int m=cs*4+sm;
    int r=rBase+((sm>=2)?8:0);
    int c=cBase+cs*8+(sm&1);
    double sum=ozaki7_result(acc[m],ktEnd-ktStart);
    double v=sum*(sr[sm>>1]*sc[cs*2+(sm&1)]);
    size_t idxRC=(size_t)r*(size_t)np+(size_t)c;
    dst[idxRC]+=v;
   }
  }
  return;
 }
 #pragma unroll
 for(int cs=0;cs<2;cs++){
  #pragma unroll
  for(int sm=0;sm<4;sm++){
   int m=cs*4+sm;
   int r=rBase+((sm>=2)?8:0);
   int c=cBase+cs*8+(sm&1);
   if(r<np&&c<np&&c<=r){
    double sum=ozaki7_result(acc[m],ktEnd-ktStart);
    double v=sum*(sr[sm>>1]*sc[cs*2+(sm&1)]);
    size_t idxRC=(size_t)r*(size_t)np+(size_t)c;
    double nv=accumulate?dst[idxRC]+v:v;
    dst[idxRC]=nv;
    if(writeUpper&&splitK==1&&c<r)dst[(size_t)c*(size_t)np+(size_t)r]=nv;
   }
  }
 }
}

extern "C" __global__ void normal_reduce_splitk_v12(
 int np,int splitK,const double* h_partial,double* h)
{
 int idx=blockIdx.x*blockDim.x+threadIdx.x;
 int total=np*np;
 size_t stride=(size_t)total;
 for(int t=idx;t<total;t+=gridDim.x*blockDim.x){
  int i=t/np,j=t-i*np;
  if(j>i)continue;
  double sum=0.0;
  for(int s=0;s<splitK;s++)sum+=h_partial[(size_t)s*stride+(size_t)t];
  h[t]=sum;
  if(j<i)h[j*np+i]=sum;
 }
}

extern "C" __global__ void copy_normal_rhs_v13(
 int n,const double* h_src,const double* rhs_src,const double* restr_rhs,double* h_dst,double* b_dst)
{
 int idx=blockIdx.x*blockDim.x+threadIdx.x;
 int total=n*n;
 for(int t=idx;t<total;t+=gridDim.x*blockDim.x)h_dst[t]=h_src[t];
 for(int i=idx;i<n;i+=gridDim.x*blockDim.x)b_dst[i]=rhs_src[i]+restr_rhs[i];
}

extern "C" __global__ void add_sparse_restraints_v13(
 int nnz,const int* restr_idx,const double* restr_val,double* h_dst)
{
 int k=blockIdx.x*blockDim.x+threadIdx.x;
 if(k<nnz)h_dst[restr_idx[k]]+=restr_val[k];
}

extern "C" __global__ void add_vec_inplace_v16(
 int n,const double* __restrict__ src,double* __restrict__ dst)
{
 int i=(int)blockIdx.x*256+(int)threadIdx.x;
 if(i<n)dst[i]+=src[i];
}

extern "C" __global__ void project_exti_v13(
 int n,int extIdx,double damping,double fixedExtStep,
 const double* h_src,const double* b_src,double* h_proj,double* b_proj)
{
 int idx=blockIdx.x*blockDim.x+threadIdx.x;
 int total=n*n;
 double diagExt=h_src[extIdx*n+extIdx];
 if(diagExt<1.0)diagExt=1.0;
 for(int t=idx;t<total;t+=gridDim.x*blockDim.x){
  int r=t/n,c=t-r*n;
  if(r==extIdx&&c==extIdx)h_proj[t]=diagExt;
  else if(r==extIdx||c==extIdx)h_proj[t]=0.0;
  else h_proj[t]=h_src[t];
 }
 for(int j=idx;j<n;j+=gridDim.x*blockDim.x){
  if(j==extIdx)b_proj[j]=(1.0+damping)*diagExt*fixedExtStep;
  else b_proj[j]=b_src[j]-h_src[j*n+extIdx]*fixedExtStep;
 }
}

extern "C" __global__ void cholesky_prepare_v12(
 int n,double damping,const double* h,double* a,double* d,int* status)
{
 int idx=blockIdx.x*blockDim.x+threadIdx.x;
 if(idx==0)*status=0;
 int total=n*n;
 for(int t=idx;t<total;t+=gridDim.x*blockDim.x){
  int i=t/n,j=t-i*n;
  if(j<=i){
   double hii=h[i*n+i],hjj=h[j*n+j];
   double di=sqrt(hii>1e-30?hii:1e-30),dj=sqrt(hjj>1e-30?hjj:1e-30);
   if(j==0)d[i]=di;
   double v=h[t]/(di*dj)+(i==j?damping:0.0);
   a[t]=v;
   if(j<i)a[j*n+i]=v;
  }
 }
}

extern "C" __global__ void cholesky_panel_v12(
 int n,int k0,int jb,double* a,int* status)
{
 if(*status!=0)return;
 __shared__ double diag[32][33];
 __shared__ int fail;
 int tid=threadIdx.x;
 if(tid==0)fail=0;
 for(int t=tid;t<jb*jb;t+=blockDim.x){
  int r=t/jb,c=t-r*jb;
  diag[r][c]=a[(k0+r)*n+(k0+c)];
 }
 __syncthreads();
 for(int p=0;p<jb;p++){
  if(tid==0){
   double v=diag[p][p];
   for(int k=0;k<p;k++)v=fma(-diag[p][k],diag[p][k],v);
   if(!(v>1e-14)||isnan(v)||isinf(v)){fail=1;*status=1;}
   else diag[p][p]=sqrt(v);
  }
  __syncthreads();
  if(fail)return;
  int r=p+1+tid;
  if(r<jb){
   double v=diag[r][p];
   for(int k=0;k<p;k++)v=fma(-diag[r][k],diag[p][k],v);
   diag[r][p]=v/diag[p][p];
  }
  __syncthreads();
 }
 for(int t=tid;t<jb*jb;t+=blockDim.x){
  int r=t/jb,c=t-r*jb;
  if(c<=r){
   double v=diag[r][c];
   a[(k0+r)*n+(k0+c)]=v;
   if(c<r)a[(k0+c)*n+(k0+r)]=v;
  }
 }
}

extern "C" __global__ void cholesky_trsm_v12(
 int n,int k0,int jb,double* a,const int* status)
{
 if(*status!=0)return;
 __shared__ double sDiag[32][33];
 __shared__ double sRow[32][33];
 int tid=threadIdx.x;
 for(int t=tid;t<1024;t+=32){
  int r=t>>5,c=t&31;
  sDiag[r][c]=(r<jb&&c<=r)?a[(k0+r)*n+(k0+c)]:0.0;
 }
 __syncthreads();
 int i=k0+jb+(int)blockIdx.x*32+tid;
 if(i>=n)return;
 for(int p=0;p<jb;p++)sRow[tid][p]=a[i*n+(k0+p)];
 for(int p=0;p<jb;p++){
  double v=sRow[tid][p];
  for(int k=0;k<p;k++)v=fma(-sRow[tid][k],sDiag[p][k],v);
  v/=sDiag[p][p];
  sRow[tid][p]=v;
  a[i*n+(k0+p)]=v;
  a[(k0+p)*n+i]=v;
 }
}

extern "C" __global__ void cholesky_trailing_v12(
 int n,int k0,int jb,double* a,const int* status)
{
 if(*status!=0)return;
 int tileIdx=blockIdx.x;
 int by=(int)((sqrt(8.0*(double)tileIdx+1.0)-1.0)*0.5);
 while((by+1)*(by+2)<=2*tileIdx)by++;
 while(by*(by+1)>2*tileIdx)by--;
 int bx=tileIdx-(by*(by+1))/2;

 __shared__ double sLi[32][33];
 __shared__ double sLj[32][33];
 int tx=threadIdx.x,ty=threadIdx.y;
 int tid=ty*16+tx;
 int base=k0+jb;
 int iBase=base+by*32,jBase=base+bx*32;
 for(int t=tid;t<1024;t+=256){
  int r=t>>5,c=t&31;
  sLi[r][c]=(c<jb&&(iBase+r)<n)?a[(iBase+r)*n+(k0+c)]:0.0;
  sLj[r][c]=(c<jb&&(jBase+r)<n)?a[(jBase+r)*n+(k0+c)]:0.0;
 }
 __syncthreads();
 for(int di=0;di<2;di++){
  int lr=ty*2+di,i=iBase+lr;
  if(i>=n)continue;
  for(int dj=0;dj<2;dj++){
   int lc=tx*2+dj,j=jBase+lc;
   if(j>=n||j>i)continue;
   double v=a[i*n+j];
   #pragma unroll
   for(int k=0;k<32;k++){
    if(k<jb)v=fma(-sLi[lr][k],sLj[lc][k],v);
   }
   a[i*n+j]=v;
  }
 }
}

extern "C" __global__ void cholesky_solve_vec_v12(
 int n,const double* a,const double* d,const double* b,double* workY,double* delta,const int* status)
{
 __shared__ double sY[4096];
 int tid=threadIdx.x;
 if(*status!=0){
  if(tid==0)delta[n]=1.0;
  return;
 }
 double* y=(n<=4096)?sY:workY;
 for(int i=tid;i<n;i+=256)y[i]=b[i]/d[i];
 __syncthreads();
 for(int j=0;j<n;j++){
  double yj=y[j]/a[(size_t)j*(size_t)n+(size_t)j];
  if(tid==0)y[j]=yj;
  const double* uRow=a+(size_t)j*(size_t)n;
  for(int i=j+1+tid;i<n;i+=256)y[i]=fma(-uRow[i],yj,y[i]);
  __syncthreads();
 }
 for(int j=n-1;j>=0;j--){
  double zj=y[j]/a[(size_t)j*(size_t)n+(size_t)j];
  if(tid==0)y[j]=zj;
  const double* lRow=a+(size_t)j*(size_t)n;
  for(int i=tid;i<j;i+=256)y[i]=fma(-lRow[i],zj,y[i]);
  __syncthreads();
 }
 for(int i=tid;i<n;i+=256)delta[i]=y[i]/d[i];
 if(tid==0)delta[n]=0.0;
}

extern "C" __global__ void prep_ozaki7_submatrix_v14(
 int numRows,int numCols,int kTiles,int strideN,int rowOff,int colOff,int isUpperTri,
 const double* __restrict__ mat,double* __restrict__ row_scale,int2* __restrict__ packed_s8,const int* __restrict__ status)
{
 if(status!=0&&*status!=0)return;
 __shared__ int smax_exp[256];
 int p=(int)blockIdx.x;
 if(p>=numRows)return;
 int tid=threadIdx.x;
 int gRow=rowOff+p;
 const double* rowPtr=mat+(size_t)gRow*(size_t)strideN+(size_t)colOff;
 int local_max_exp=-2000;
 for(int c=tid;c<numCols;c+=256){
  if(isUpperTri&&(colOff+c)<gRow)continue;
  double v=rowPtr[c];
  long long bits=__double_as_longlong(v);
  int bExp=(int)((bits>>52)&0x7FFLL);
  if(bExp>0&&bExp<2047){
   int e=bExp-1023;
   if(e>local_max_exp)local_max_exp=e;
  }
 }
 smax_exp[tid]=local_max_exp;
 __syncthreads();
 for(int s=128;s>0;s>>=1){
  if(tid<s){if(smax_exp[tid+s]>smax_exp[tid])smax_exp[tid]=smax_exp[tid+s];}
  __syncthreads();
 }
 int maxExp=smax_exp[0];
 bool allZero=(maxExp<=-1500);
 int refExp=allZero?0:(maxExp+3);
 if(tid==0)row_scale[p]=allZero?0.0:ldexp(1.0,refExp);

 size_t slicePitchInt2=(size_t)numRows*4ULL;
 size_t ktPitchInt2=7ULL*slicePitchInt2;
 int sub=tid&3;
 for(int kt=(tid>>2);kt<kTiles;kt+=64){
  int cBase=kt*32+sub*8;
  unsigned int w0[7]={0,0,0,0,0,0,0};
  unsigned int w1[7]={0,0,0,0,0,0,0};
  if(!allZero){
   #pragma unroll
   for(int b=0;b<8;b++){
    int c=cBase+b;
    long long M=0;
    if(c<numCols&&!(isUpperTri&&(colOff+c)<gRow)){
     double v=rowPtr[c];
     long long bits=__double_as_longlong(v);
     int bExp=(int)((bits>>52)&0x7FFLL);
     if(bExp>0){
      int e=bExp-1023;
      long long sig=(1LL<<52)|(bits&0xFFFFFFFFFFFFFLL);
      int sh=4+e-refExp;
      if(sh>=0)M=sig<<sh;
      else if(sh>-60){
       int rsh=-sh;
       M=(sig+(1LL<<(rsh-1)))>>rsh;
      }
      if(bits<0)M=-M;
     }
    }
    // Adding 0x80 to every byte propagates exactly the signed-digit
    // carry to its neighbour. XOR off each bias after this one addition.
    const unsigned long long bias=0x0080808080808080ULL;
    unsigned long long digits=((unsigned long long)M+bias)^bias;
    #pragma unroll
    for(int s=6;s>=0;s--){
     unsigned int byteVal=(unsigned int)((digits>>(8*(6-s)))&0xffULL);
     if(b<4)w0[s]|=byteVal<<(b*8);
     else   w1[s]|=byteVal<<((b-4)*8);
    }
   }
  }
  size_t baseIdx=(size_t)kt*ktPitchInt2+(size_t)p*4ULL+(size_t)sub;
  #pragma unroll
  for(int s=0;s<7;s++){
   int2 pair;pair.x=(int)w0[s];pair.y=(int)w1[s];
   packed_s8[baseIdx+(size_t)s*slicePitchInt2]=pair;
  }
 }
}

extern "C" __global__ __launch_bounds__(256) void dsyrk_ozaki7_acc_tc32_v15(
 int kTiles,int numRows,int strideN,int baseOff,double alpha,
 const int4* __restrict__ packed_s8,const double* __restrict__ row_scale,
 double* __restrict__ dstMat,const int* __restrict__ status)
{
 if(status!=0&&*status!=0)return;
 int tileIdx=(int)blockIdx.x;
 int by=(int)((sqrt(8.0*(double)tileIdx+1.0)-1.0)*0.5);
 while((by+1)*(by+2)<=2*tileIdx)by++;
 while(by*(by+1)>2*tileIdx)by--;
 int bx=tileIdx-(by*(by+1))/2;

 int tid=threadIdx.x;
 int warpId=tid>>5;
 int lane=tid&31;
 int warpM=(warpId>>1)*16;
 int warpN=(warpId&1)*32;
 bool diagTile=(bx==by);
 bool activeWarp=!(diagTile&&warpN>warpM);

 extern __shared__ __align__(16) int smem_ozaki[];
 int (*As)[7][64][8]=(int (*)[7][64][8])smem_ozaki;
 int (*Bs)[7][64][8]=(int (*)[7][64][8])(smem_ozaki+2*7*64*8);

 int i0=by*64,j0=bx*64;
 size_t slicePitchInt4=(size_t)numRows*2ULL;
 size_t ktPitchInt4=7ULL*slicePitchInt4;

 int acc[16][7];
 #pragma unroll
 for(int m=0;m<16;m++){
  #pragma unroll
  for(int d=0;d<7;d++)acc[m][d]=0;
 }

 int grp=lane>>2;
 int t4=lane&3;
 // Lanes 0..15 address the first 16-byte halves of the 16 rows,
 // lanes 16..31 their second halves, under the cp.async XOR layout.
 int lrow=lane&15;
 int lcol=(lrow&4)^((lane>>2)&4);

 int halfId=tid>>7;
 int subTid=tid&127;
 int rLoad=subTid>>1;
 int cLoad=subTid&1;
 int oLoad=(cLoad<<2)^(rLoad&4);
 int rowIdx=(halfId==0?i0:j0)+rLoad;

 int (*Sdst)[7][64][8]=(halfId==0)?As:Bs;

 if(kTiles>0){
  // Fill the final partial panel from an in-range row. A duplicated
  // row contributes only to outputs rejected by the bounds check.
  size_t rOff=(size_t)min(rowIdx,numRows-1)*2ULL+(size_t)cLoad;
  if(!diagTile||halfId==0){
   #pragma unroll
   for(int s=0;s<7;s++)cp_async16_cg(&Sdst[0][s][rLoad][oLoad],&packed_s8[rOff+(size_t)s*slicePitchInt4]);
  }
  cp_async_commit();
  int cur=0;
  for(int kt=0;kt<kTiles;kt++){
   int nxt=cur^1;
   // One tile is in flight. This barrier synchronizes consumption of
   // the new stage and makes the previous read stage safe to reuse.
   cp_async_wait_zero();
   __syncthreads();
   if(kt+1<kTiles){
    rOff+=ktPitchInt4;
    if(!diagTile||halfId==0){
     #pragma unroll
     for(int s=0;s<7;s++)cp_async16_cg(&Sdst[nxt][s][rLoad][oLoad],&packed_s8[rOff+(size_t)s*slicePitchInt4]);
    }
    cp_async_commit();
   }

   if(activeWarp){
    int (*Acur)[64][8]=As[cur];
    int (*Bcur)[64][8]=diagTile?As[cur]:Bs[cur];
    // B uses the same lane permutation as the normal-matrix kernel.
    int brow=(lane&7)|((lane>>1)&8);
    int bcol=(brow&4)^((lane>>1)&4);
    int a0[7],a1[7],a2[7],a3[7];
    #pragma unroll
    for(int s=0;s<7;s++){
     load_s8_panel(&Acur[s][warpM+lrow][lcol],a0[s],a1[s],a2[s],a3[s]);
    }
    #pragma unroll
    for(int sb=0;sb<7;sb++){
     int b00,b01,b10,b11,b20,b21,b30,b31;
     load_s8_panel(&Bcur[sb][warpN+brow][bcol],b00,b01,b10,b11);
     load_s8_panel(&Bcur[sb][warpN+16+brow][bcol],b20,b21,b30,b31);
     #pragma unroll
     for(int sa=0;sa<7-sb;sa++){
      int band=sa+sb;
      mma_s8_16x8x32(acc[0][band],acc[1][band],acc[2][band],acc[3][band],a0[sa],a1[sa],a2[sa],a3[sa],b00,b01);
      mma_s8_16x8x32(acc[4][band],acc[5][band],acc[6][band],acc[7][band],a0[sa],a1[sa],a2[sa],a3[sa],b10,b11);
      mma_s8_16x8x32(acc[8][band],acc[9][band],acc[10][band],acc[11][band],a0[sa],a1[sa],a2[sa],a3[sa],b20,b21);
      mma_s8_16x8x32(acc[12][band],acc[13][band],acc[14][band],acc[15][band],a0[sa],a1[sa],a2[sa],a3[sa],b30,b31);
     }
    }
   }
   cur=nxt;
  }
 }

 if(!activeWarp)return;
 int rBase=i0+warpM+grp;
 int cBase=j0+warpN+t4*2;
 #pragma unroll
 for(int cs=0;cs<4;cs++){
  #pragma unroll
  for(int sm=0;sm<4;sm++){
   int m=cs*4+sm;
   int r=rBase+((sm>=2)?8:0);
   int c=cBase+cs*8+(sm&1);
   if(r<numRows&&c<numRows&&c<=r){
    double sum=ozaki7_result(acc[m],kTiles);
    double v=alpha*sum*(row_scale[r]*row_scale[c]);
    dstMat[(size_t)(baseOff+r)*(size_t)strideN+(size_t)(baseOff+c)]+=v;
   }
  }
 }
}

extern "C" __global__ void tri_inv_diag32_v14(
 int n,const double* __restrict__ a,double* __restrict__ u,const int* __restrict__ status)
{
 if(status!=0&&*status!=0)return;
 __shared__ double sR[32][33];
 __shared__ double sU[32][33];
 int k0=(int)blockIdx.x*32;
 if(k0>=n)return;
 int jb=(n-k0<32)?(n-k0):32;
 int tid=threadIdx.x;
 for(int r=0;r<32;r++){
  sR[r][tid]=(r<jb&&tid<jb&&tid>=r)?a[(size_t)(k0+r)*(size_t)n+(size_t)(k0+tid)]:0.0;
  sU[r][tid]=0.0;
 }
 __syncthreads();
 if(tid<jb){
  sU[tid][tid]=1.0/sR[tid][tid];
  for(int r=tid-1;r>=0;r--){
   double sum=0.0;
   for(int k=r+1;k<=tid;k++)sum=fma(sR[r][k],sU[k][tid],sum);
   sU[r][tid]=-sum/sR[r][r];
  }
 }
 __syncthreads();
 for(int r=0;r<jb;r++){
  if(tid<jb&&tid>=r)u[(size_t)(k0+r)*(size_t)n+(size_t)(k0+tid)]=sU[r][tid];
 }
}

extern "C" __global__ void tri_inv_gemm32_v14(
 int n,int step,int mode,const double* __restrict__ a,double* __restrict__ u,double* __restrict__ tmp,const int* __restrict__ status)
{
 if(status!=0&&*status!=0)return;
 int pair=(int)blockIdx.z;
 int k0=pair*2*step;
 int k1=k0+step;
 if(k1>=n)return;
 int mLen=step;
 int nLen=(n-k1<step)?(n-k1):step;
 int bx=(int)blockIdx.x,by=(int)blockIdx.y;
 if(bx*32>=nLen||by*32>=mLen)return;

 __shared__ double sA[32][33];
 __shared__ double sB[32][33];
 int tx=threadIdx.x,ty=threadIdx.y;
 int tid=ty*16+tx;
 int ktStart=(mode==0)?0:by;
 int ktEnd=(mode==0)?(bx+1):((mLen+31)/32);
 int kDim=(mode==0)?nLen:mLen;

 double c00=0.0,c01=0.0,c10=0.0,c11=0.0;
 for(int kt=ktStart;kt<ktEnd;kt++){
  for(int t=tid;t<1024;t+=256){
   int r=t>>5,c=t&31;
   int ar=by*32+r,ac=kt*32+c;
   int br=kt*32+r,bc=bx*32+c;
   if(mode==0){
    sA[r][c]=(ar<mLen&&ac<kDim)?a[(size_t)(k0+ar)*(size_t)n+(size_t)(k1+ac)]:0.0;
    sB[r][c]=(br<kDim&&bc<nLen&&bc>=br)?u[(size_t)(k1+br)*(size_t)n+(size_t)(k1+bc)]:0.0;
   }else{
    sA[r][c]=(ar<mLen&&ac<kDim&&ac>=ar)?u[(size_t)(k0+ar)*(size_t)n+(size_t)(k0+ac)]:0.0;
    sB[r][c]=(br<kDim&&bc<nLen)?tmp[(size_t)(k0+br)*(size_t)n+(size_t)(k1+bc)]:0.0;
   }
  }
  __syncthreads();
  int r0=ty*2,c0=tx*2;
  #pragma unroll
  for(int k=0;k<32;k++){
   double a0=sA[r0][k],a1=sA[r0+1][k];
   double b0=sB[k][c0],b1=sB[k][c0+1];
   c00=fma(a0,b0,c00);c01=fma(a0,b1,c01);
   c10=fma(a1,b0,c10);c11=fma(a1,b1,c11);
  }
  __syncthreads();
 }
 double vals[4]={c00,c01,c10,c11};
 for(int dr=0;dr<2;dr++){
  int gr=by*32+ty*2+dr;
  if(gr>=mLen)continue;
  for(int dc=0;dc<2;dc++){
   int gc=bx*32+tx*2+dc;
   if(gc>=nLen)continue;
   double v=vals[dr*2+dc];
   size_t idx=(size_t)(k0+gr)*(size_t)n+(size_t)(k1+gc);
   if(mode==0)tmp[idx]=v;
   else u[idx]=-v;
  }
 }
}

extern "C" __global__ void scale_covariance_v14(
 int n,double variance,const double* __restrict__ d,double* __restrict__ cov,const int* __restrict__ status)
{
 if(status!=0&&*status!=0)return;
 size_t total=(size_t)n*(size_t)n;
 size_t idx=(size_t)blockIdx.x*(size_t)blockDim.x+(size_t)threadIdx.x;
 size_t stride=(size_t)gridDim.x*(size_t)blockDim.x;
 for(size_t t=idx;t<total;t+=stride){
  int i=(int)(t/(size_t)n),j=(int)(t-(size_t)i*(size_t)n);
  if(j<=i){
   double v=cov[t]*(variance/(d[i]*d[j]));
   cov[t]=v;
   if(j<i)cov[(size_t)j*(size_t)n+(size_t)i]=v;
  }
 }
}

extern "C" __global__ void covariance_cols_v12(
 int n,double variance,const double* a,const double* d,double* temp,double* cov,const int* status)
{
 if(*status!=0)return;
 __shared__ double ssum[16][9];
 int tx=threadIdx.x,ty=threadIdx.y;
 int col0=blockIdx.x*8;
 int col=col0+tx;
 bool valid=(col<n);
 for(int i=col0;i<n;i++){
  double part=0.0;
  if(valid&&i>col){
   const double* row=a+i*n;
   for(int j=col+ty;j<i;j+=16)part=fma(-row[j],temp[j*n+col],part);
  }
  ssum[ty][tx]=part;
  __syncthreads();
  if(ty<8)ssum[ty][tx]+=ssum[ty+8][tx];
  __syncthreads();
  if(ty<4)ssum[ty][tx]+=ssum[ty+4][tx];
  __syncthreads();
  if(ty<2)ssum[ty][tx]+=ssum[ty+2][tx];
  __syncthreads();
  if(valid&&ty==0){
   if(i<col)temp[i*n+col]=0.0;
   else if(i==col)temp[i*n+col]=(1.0/d[col])/a[i*n+i];
   else temp[i*n+col]=(ssum[0][tx]+ssum[1][tx])/a[i*n+i];
  }
  __syncthreads();
 }
 for(int i=n-1;i>=0;i--){
  double part=0.0;
  if(valid){
   const double* row=a+i*n;
   for(int j=i+1+ty;j<n;j+=16)part=fma(-row[j],cov[j*n+col],part);
  }
  ssum[ty][tx]=part;
  __syncthreads();
  if(ty<8)ssum[ty][tx]+=ssum[ty+8][tx];
  __syncthreads();
  if(ty<4)ssum[ty][tx]+=ssum[ty+4][tx];
  __syncthreads();
  if(ty<2)ssum[ty][tx]+=ssum[ty+2][tx];
  __syncthreads();
  if(valid&&ty==0){
   double rhs=(i>=col)?temp[i*n+col]:0.0;
   cov[i*n+col]=(rhs+ssum[0][tx]+ssum[1][tx])/a[i*n+i];
  }
  __syncthreads();
 }
 if(valid){
  for(int i=ty;i<n;i+=16)cov[i*n+col]=(cov[i*n+col]/d[i])*variance;
 }
}

extern "C" __global__ void refine_peaks_v12(
 int num_peaks,int num_coeffs,int nx,int ny,int nz,double volume,
 const double* coeffs,const double* starts,double* out_peaks)
{
 __shared__ double pos[3];
 __shared__ int stop_flag;
 __shared__ double red[9][256];
 int p=blockIdx.x;
 if(p>=num_peaks)return;
 int tid=threadIdx.x;
 int bdim=(int)blockDim.x;
 if(tid==0){
  pos[0]=starts[p*3];
  pos[1]=starts[p*3+1];
  pos[2]=starts[p*3+2];
  stop_flag=0;
 }
 __syncthreads();

 const double two_pi=6.283185307179586476925286766559;
 const double four_pi=12.566370614359172953850573533118;
 const double minus_eight_pi2=-78.956835208714868950675927999008;
 const float two_pif=6.283185307f;
 const float four_pif=12.566370614f;
 const float minus_eight_pi2f=-78.95683521f;
 double max_dx=1.5/(double)nx,max_dy=1.5/(double)ny,max_dz=1.5/(double)nz;

 if(num_coeffs>=4096){
  for(int it=0;it<5;it++){
   float xf=(float)pos[0],yf=(float)pos[1],zf=(float)pos[2];
   double g0=0,g1=0,g2=0,h0=0,h1=0,h2=0,h3=0,h4=0,h5=0;
   for(int c=tid;c<num_coeffs;c+=bdim){
    const double* cf=coeffs+c*5;
    float ch=(float)cf[0],ck=(float)cf[1],cl=(float)cf[2],cre=(float)cf[3],cim=(float)cf[4];
    float cyc=fmaf(ch,xf,fmaf(ck,yf,cl*zf));
    cyc-=rintf(cyc);
    float s,co;
    sincosf(two_pif*cyc,&s,&co);
    float v=fmaf(cre,co,cim*s);
    float d=four_pif*fmaf(-cre,s,cim*co);
    float dd=minus_eight_pi2f*v;
    g0+=(double)(d*ch);g1+=(double)(d*ck);g2+=(double)(d*cl);
    h0+=(double)(dd*ch*ch);h1+=(double)(dd*ck*ck);h2+=(double)(dd*cl*cl);
    h3+=(double)(dd*ch*ck);h4+=(double)(dd*ch*cl);h5+=(double)(dd*ck*cl);
   }
   red[0][tid]=g0;red[1][tid]=g1;red[2][tid]=g2;
   red[3][tid]=h0;red[4][tid]=h1;red[5][tid]=h2;
   red[6][tid]=h3;red[7][tid]=h4;red[8][tid]=h5;
   __syncthreads();
   for(int s=bdim>>1;s>0;s>>=1){
    if(tid<s){
     for(int k=0;k<9;k++)red[k][tid]+=red[k][tid+s];
    }
    __syncthreads();
   }
   if(tid==0){
    double rg0=red[0][0],rg1=red[1][0],rg2=red[2][0];
    double rh0=red[3][0],rh1=red[4][0],rh2=red[5][0],rh3=red[6][0],rh4=red[7][0],rh5=red[8][0];
    double det=rh0*rh1*rh2+2.0*rh3*rh4*rh5-rh0*rh5*rh5-rh1*rh4*rh4-rh2*rh3*rh3;
    if(fabs(det)<1e-20){
     stop_flag=2;
    }else{
     double dx=-((rh1*rh2-rh5*rh5)*rg0+(rh4*rh5-rh3*rh2)*rg1+(rh3*rh5-rh4*rh1)*rg2)/det;
     double dy=-((rh4*rh5-rh3*rh2)*rg0+(rh0*rh2-rh4*rh4)*rg1+(rh3*rh4-rh0*rh5)*rg2)/det;
     double dz=-((rh3*rh5-rh4*rh1)*rg0+(rh3*rh4-rh0*rh5)*rg1+(rh0*rh1-rh3*rh3)*rg2)/det;
     if(fabs(dx)>max_dx||fabs(dy)>max_dy||fabs(dz)>max_dz){
      stop_flag=2;
     }else{
      pos[0]+=dx;pos[1]+=dy;pos[2]+=dz;
      if(fabs(dx)+fabs(dy)+fabs(dz)<2e-6)stop_flag=1;
     }
    }
   }
   __syncthreads();
   if(stop_flag)break;
  }
  if(tid==0&&stop_flag==1)stop_flag=0;
  __syncthreads();
 }

 int maxFp64It=(num_coeffs>=4096)?4:8;
 if(!stop_flag){
  for(int it=0;it<maxFp64It;it++){
   double x=pos[0],y=pos[1],z=pos[2];
   double g0=0,g1=0,g2=0,h0=0,h1=0,h2=0,h3=0,h4=0,h5=0;
   for(int c=tid;c<num_coeffs;c+=bdim){
    const double* cf=coeffs+c*5;
    double ch=cf[0],ck=cf[1],cl=cf[2],cre=cf[3],cim=cf[4];
    double ph=two_pi*fma(ch,x,fma(ck,y,cl*z));
    double s,co;
    sincos(ph,&s,&co);
    double v=fma(cre,co,cim*s);
    double d=four_pi*fma(-cre,s,cim*co);
    double dd=minus_eight_pi2*v;
    g0=fma(d,ch,g0);g1=fma(d,ck,g1);g2=fma(d,cl,g2);
    h0=fma(dd,ch*ch,h0);h1=fma(dd,ck*ck,h1);h2=fma(dd,cl*cl,h2);
    h3=fma(dd,ch*ck,h3);h4=fma(dd,ch*cl,h4);h5=fma(dd,ck*cl,h5);
   }
   red[0][tid]=g0;red[1][tid]=g1;red[2][tid]=g2;
   red[3][tid]=h0;red[4][tid]=h1;red[5][tid]=h2;
   red[6][tid]=h3;red[7][tid]=h4;red[8][tid]=h5;
   __syncthreads();
   for(int s=bdim>>1;s>0;s>>=1){
    if(tid<s){
     for(int k=0;k<9;k++)red[k][tid]+=red[k][tid+s];
    }
    __syncthreads();
   }
   if(tid==0){
    double rg0=red[0][0],rg1=red[1][0],rg2=red[2][0];
    double rh0=red[3][0],rh1=red[4][0],rh2=red[5][0],rh3=red[6][0],rh4=red[7][0],rh5=red[8][0];
    double det=rh0*rh1*rh2+2.0*rh3*rh4*rh5-rh0*rh5*rh5-rh1*rh4*rh4-rh2*rh3*rh3;
    if(fabs(det)<1e-20){
     stop_flag=1;
    }else{
     double dx=-((rh1*rh2-rh5*rh5)*rg0+(rh4*rh5-rh3*rh2)*rg1+(rh3*rh5-rh4*rh1)*rg2)/det;
     double dy=-((rh4*rh5-rh3*rh2)*rg0+(rh0*rh2-rh4*rh4)*rg1+(rh3*rh4-rh0*rh5)*rg2)/det;
     double dz=-((rh3*rh5-rh4*rh1)*rg0+(rh3*rh4-rh0*rh5)*rg1+(rh0*rh1-rh3*rh3)*rg2)/det;
     if(fabs(dx)>max_dx||fabs(dy)>max_dy||fabs(dz)>max_dz){
      stop_flag=1;
     }else{
      pos[0]+=dx;pos[1]+=dy;pos[2]+=dz;
      if(fabs(dx)+fabs(dy)+fabs(dz)<1e-9)stop_flag=1;
     }
    }
   }
   __syncthreads();
   if(stop_flag)break;
  }
 }
 if(tid==0){
  pos[0]-=floor(pos[0]);
  pos[1]-=floor(pos[1]);
  pos[2]-=floor(pos[2]);
 }
 __syncthreads();
 double fx=pos[0],fy=pos[1],fz=pos[2],sum=0.0;
 for(int c=tid;c<num_coeffs;c+=bdim){
  const double* cf=coeffs+c*5;
  double ph=two_pi*fma(cf[0],fx,fma(cf[1],fy,cf[2]*fz));
  double s,co;
  sincos(ph,&s,&co);
  sum+=2.0*fma(cf[3],co,cf[4]*s);
 }
 red[0][tid]=sum;
 __syncthreads();
 for(int s=bdim>>1;s>0;s>>=1){
  if(tid<s)red[0][tid]+=red[0][tid+s];
  __syncthreads();
 }
 if(tid==0){
  out_peaks[p*4]=fx;
  out_peaks[p*4+1]=fy;
  out_peaks[p*4+2]=fz;
  out_peaks[p*4+3]=red[0][0]/volume;
 }
}

__device__ __forceinline__ void coop_grid_sync(int* syncBuf,int numBlocks,int& gen){
 __syncthreads();
 if(threadIdx.x==0){
  int target=gen+1;
  int prev;
  asm volatile("atom.global.acq_rel.gpu.add.s32 %0, [%1], 1;" : "=r"(prev) : "l"(&syncBuf[0]) : "memory");
  if(prev+1==numBlocks){
   syncBuf[0]=0;
   asm volatile("st.global.release.gpu.s32 [%0], %1;" :: "l"(&syncBuf[1]), "r"(target) : "memory");
  }else{
   int cur;
   asm volatile("ld.global.acquire.gpu.s32 %0, [%1];" : "=r"(cur) : "l"(&syncBuf[1]) : "memory");
   while(cur!=target){
    asm volatile("ld.global.acquire.gpu.s32 %0, [%1];" : "=r"(cur) : "l"(&syncBuf[1]) : "memory");
   }
  }
  gen=target;
 }
 __syncthreads();
}

extern "C" __global__ void cholesky_panel64_v14(
 int n,int k0,int jb,double* __restrict__ a,int* __restrict__ status)
{
 if(*status!=0)return;
 __shared__ double sDiag[64*65];
 __shared__ int sFail;
 int tid=threadIdx.x;
 if(tid==0)sFail=0;
 for(int t=tid;t<jb*jb;t+=256){
  int r=t/jb,c=t-r*jb;
  sDiag[r*65+c]=a[(size_t)(k0+r)*(size_t)n+(size_t)(k0+c)];
 }
 __syncthreads();
 for(int p=0;p<jb;p++){
  if(tid==0){
   double v=sDiag[p*65+p];
   if(!(v>1e-14)||isnan(v)||isinf(v)){sFail=1;*status=1;}
   else{double lpp=sqrt(v);sDiag[p*65+p]=lpp;sDiag[p*65+64]=1.0/lpp;}
  }
  __syncthreads();
  if(sFail)return;
  double invLpp=sDiag[p*65+64];
  int rScale=p+1+tid;
  if(rScale<jb)sDiag[rScale*65+p]*=invLpp;
  __syncthreads();
  int remP=jb-1-p;
  int totP=remP*remP;
  for(int t=tid;t<totP;t+=256){
   int dr=t/remP,dc=t-dr*remP;
   if(dc<=dr){
    int rr=p+1+dr,cc=p+1+dc;
    sDiag[rr*65+cc]=fma(-sDiag[rr*65+p],sDiag[cc*65+p],sDiag[rr*65+cc]);
   }
  }
  __syncthreads();
 }
 for(int t=tid;t<jb*jb;t+=256){
  int r=t/jb,c=t-r*jb;
  if(c<=r){
   double v=sDiag[r*65+c];
   a[(size_t)(k0+r)*(size_t)n+(size_t)(k0+c)]=v;
   if(c<r)a[(size_t)(k0+c)*(size_t)n+(size_t)(k0+r)]=v;
  }
 }
}

extern "C" __global__ void cholesky_trsm64_v14(
 int n,int k0,int jb,double* __restrict__ a,const int* __restrict__ status)
{
 if(*status!=0)return;
 __shared__ double sDiag[64][65];
 int tid=threadIdx.x;
 for(int t=tid;t<4096;t+=64){
  int r=t>>6,c=t&63;
  if(r<jb&&c<r)sDiag[r][c]=a[(size_t)(k0+r)*(size_t)n+(size_t)(k0+c)];
  else if(r<jb&&c==r)sDiag[r][c]=1.0/a[(size_t)(k0+r)*(size_t)n+(size_t)(k0+r)];
  else sDiag[r][c]=0.0;
 }
 __syncthreads();
 int i=k0+jb+(int)blockIdx.x*64+tid;
 if(i>=n)return;
 double rRow[64];
 const double* rowIn=a+(size_t)i*(size_t)n+(size_t)k0;
 for(int p=0;p<jb;p++)rRow[p]=rowIn[p];
 for(int p=0;p<jb;p++){
  double v=rRow[p];
  for(int k=0;k<p;k++)v=fma(-rRow[k],sDiag[p][k],v);
  v*=sDiag[p][p];
  rRow[p]=v;
  a[(size_t)i*(size_t)n+(size_t)(k0+p)]=v;
  a[(size_t)(k0+p)*(size_t)n+(size_t)i]=v;
 }
}

extern "C" __global__ void cholesky_strip64_v14(
 int n,int sk0,int sb,int colLimit,double* __restrict__ a,const int* __restrict__ status)
{
 if(*status!=0)return;
 int bx=(int)blockIdx.x,by=(int)blockIdx.y;
 if(by<bx)return;
 __shared__ double sLi[32][65];
 __shared__ double sLj[32][65];
 int tx=threadIdx.x,ty=threadIdx.y;
 int tid=ty*16+tx;
 int base=sk0+sb;
 int iBase=base+by*32,jBase=base+bx*32;
 for(int t=tid;t<2048;t+=256){
  int r=t>>6,c=t&63;
  sLi[r][c]=(c<sb&&(iBase+r)<n)?a[(size_t)(iBase+r)*(size_t)n+(size_t)(sk0+c)]:0.0;
  sLj[r][c]=(c<sb&&(jBase+r)<colLimit)?a[(size_t)(jBase+r)*(size_t)n+(size_t)(sk0+c)]:0.0;
 }
 __syncthreads();
 for(int di=0;di<2;di++){
  int lr=ty*2+di,i=iBase+lr;
  if(i>=n)continue;
  for(int dj=0;dj<2;dj++){
   int lc=tx*2+dj,j=jBase+lc;
   if(j>=colLimit||j>i)continue;
   double v=a[(size_t)i*(size_t)n+(size_t)j];
   for(int k=0;k<sb;k++)v=fma(-sLi[lr][k],sLj[lc][k],v);
   a[(size_t)i*(size_t)n+(size_t)j]=v;
  }
 }
}

extern "C" __global__ void cholesky_solve_vec_coop_v14(
 int n,const double* __restrict__ a,const double* __restrict__ d,const double* __restrict__ b,
 double* __restrict__ workY,double* __restrict__ delta,const int* __restrict__ status,int* __restrict__ syncBuf)
{
 __shared__ double sYk[128];
 __shared__ double sInv[128];
 __shared__ int sGen;
 int tid=threadIdx.x;
 int nb=gridDim.x;
 if(tid==0){
  int g0;
  asm volatile("ld.global.acquire.gpu.s32 %0, [%1];" : "=r"(g0) : "l"(&syncBuf[1]) : "memory");
  sGen=g0;
 }
 __syncthreads();
 if(*status!=0){
  if(blockIdx.x==0&&tid==0)delta[n]=1.0;
  return;
 }
 double* invDiag=workY+n;
 int gtid=(int)blockIdx.x*256+tid;
 int gstride=nb*256;
 for(int i=gtid;i<n;i+=gstride){
  workY[i]=b[i]/d[i];
  invDiag[i]=1.0/a[(size_t)i*(size_t)n+(size_t)i];
 }
 coop_grid_sync(syncBuf,nb,sGen);

 for(int k0=0;k0<n;k0+=128){
  int jb=(n-k0<128)?(n-k0):128;
  if(blockIdx.x==0){
   if(tid<jb){sYk[tid]=workY[k0+tid];sInv[tid]=invDiag[k0+tid];}
   __syncthreads();
   for(int p=0;p<jb;p++){
    if(tid==0)sYk[p]*=sInv[p];
    __syncthreads();
    int r=p+1+tid;
    if(r<jb)sYk[r]=fma(-a[(size_t)(k0+r)*(size_t)n+(size_t)(k0+p)],sYk[p],sYk[r]);
    __syncthreads();
   }
   if(tid<jb)workY[k0+tid]=sYk[tid];
  }
  coop_grid_sync(syncBuf,nb,sGen);
  if(k0+jb<n){
   if(tid<jb)sYk[tid]=workY[k0+tid];
   __syncthreads();
   for(int i=k0+jb+gtid;i<n;i+=gstride){
    const double* row=a+(size_t)i*(size_t)n+(size_t)k0;
    double acc=0.0;
    for(int c=0;c<jb;c++)acc=fma(row[c],sYk[c],acc);
    workY[i]-=acc;
   }
   coop_grid_sync(syncBuf,nb,sGen);
  }
 }

 int lastK0=((n-1)/128)*128;
 for(int k0=lastK0;k0>=0;k0-=128){
  int jb=(n-k0<128)?(n-k0):128;
  if(blockIdx.x==0){
   if(tid<jb){sYk[tid]=workY[k0+tid];sInv[tid]=invDiag[k0+tid];}
   __syncthreads();
   for(int p=jb-1;p>=0;p--){
    if(tid==0)sYk[p]*=sInv[p];
    __syncthreads();
    if(tid<p)sYk[tid]=fma(-a[(size_t)(k0+tid)*(size_t)n+(size_t)(k0+p)],sYk[p],sYk[tid]);
    __syncthreads();
   }
   if(tid<jb)workY[k0+tid]=sYk[tid];
  }
  coop_grid_sync(syncBuf,nb,sGen);
  if(k0>0){
   if(tid<jb)sYk[tid]=workY[k0+tid];
   __syncthreads();
   for(int i=gtid;i<k0;i+=gstride){
    const double* row=a+(size_t)i*(size_t)n+(size_t)k0;
    double acc=0.0;
    for(int c=0;c<jb;c++)acc=fma(row[c],sYk[c],acc);
    workY[i]-=acc;
   }
   coop_grid_sync(syncBuf,nb,sGen);
  }
 }

 for(int i=gtid;i<n;i+=gstride)delta[i]=workY[i]/d[i];
 if(blockIdx.x==0&&tid==0)delta[n]=0.0;
}

extern "C" __global__ void cholesky_panel256_trsm_coop_v14(
 int n,int k0,int jb,double* a,int* status,int* syncBuf)
{
 __shared__ double sWork[2112];
 __shared__ int sGen;
 __shared__ int sFail;
 int tid=threadIdx.x;
 int nb=gridDim.x;
 if(tid==0){
  int g0;
  asm volatile("ld.global.acquire.gpu.s32 %0, [%1];" : "=r"(g0) : "l"(&syncBuf[1]) : "memory");
  sGen=g0;
 }
 __syncthreads();
 if(*status!=0)return;

 double* sDiag=sWork;
 double* sRow=sWork+1056;
 double* sLi=sWork;
 double* sLj=sWork+1056;

 for(int sub=0;sub<jb;sub+=32){
  int sb=(jb-sub<32)?(jb-sub):32;
  int sk0=k0+sub;
  if(blockIdx.x==0){
   if(tid==0)sFail=0;
   for(int t=tid;t<sb*sb;t+=256){
    int r=t/sb,c=t-r*sb;
    sDiag[r*33+c]=a[(size_t)(sk0+r)*(size_t)n+(size_t)(sk0+c)];
   }
   __syncthreads();
   for(int p=0;p<sb;p++){
    if(tid==0){
     double v=sDiag[p*33+p];
     if(!(v>1e-14)||isnan(v)||isinf(v)){sFail=1;*status=1;}
     else{double lpp=sqrt(v);sDiag[p*33+p]=lpp;sDiag[p*33+32]=1.0/lpp;}
    }
    __syncthreads();
    if(sFail)break;
    double invLpp=sDiag[p*33+32];
    int rScale=p+1+tid;
    if(rScale<sb)sDiag[rScale*33+p]*=invLpp;
    __syncthreads();
    int remP=sb-1-p;
    int totP=remP*remP;
    for(int t=tid;t<totP;t+=256){
     int dr=t/remP,dc=t-dr*remP;
     if(dc<=dr){
      int rr=p+1+dr,cc=p+1+dc;
      sDiag[rr*33+cc]=fma(-sDiag[rr*33+p],sDiag[cc*33+p],sDiag[rr*33+cc]);
     }
    }
    __syncthreads();
   }
   if(!sFail){
    for(int t=tid;t<sb*sb;t+=256){
     int r=t/sb,c=t-r*sb;
     if(c<=r){
      double v=sDiag[r*33+c];
      a[(size_t)(sk0+r)*(size_t)n+(size_t)(sk0+c)]=v;
      if(c<r)a[(size_t)(sk0+c)*(size_t)n+(size_t)(sk0+r)]=v;
     }
    }
   }
  }
  coop_grid_sync(syncBuf,nb,sGen);
  if(*status!=0)return;

  int remAll=n-(sk0+sb);
  if(remAll>0){
   for(int t=tid;t<1024;t+=256){
    int r=t>>5,c=t&31;
    if(r<sb&&c<r)sDiag[r*33+c]=a[(size_t)(sk0+r)*(size_t)n+(size_t)(sk0+c)];
    else if(r<sb&&c==r)sDiag[r*33+c]=1.0/a[(size_t)(sk0+r)*(size_t)n+(size_t)(sk0+r)];
    else sDiag[r*33+c]=0.0;
   }
   __syncthreads();
   int rtx=tid&31,rty=tid>>5;
   for(int rowBase=sk0+sb+(int)blockIdx.x*32;rowBase<n;rowBase+=nb*32){
    int i=rowBase+rtx;
    bool validRow=(i<n);
    for(int c=rty;c<sb;c+=8)sRow[rtx*33+c]=validRow?a[(size_t)i*(size_t)n+(size_t)(sk0+c)]:0.0;
    __syncthreads();
    for(int p=0;p<sb;p++){
     if(rty==0&&validRow)sRow[rtx*33+p]*=sDiag[p*33+p];
     __syncthreads();
     if(validRow){
      double lp=sRow[rtx*33+p];
      for(int c=p+1+rty;c<sb;c+=8)sRow[rtx*33+c]=fma(-lp,sDiag[c*33+p],sRow[rtx*33+c]);
     }
     __syncthreads();
    }
    if(validRow){
     for(int c=rty;c<sb;c+=8){
      double v=sRow[rtx*33+c];
      a[(size_t)i*(size_t)n+(size_t)(sk0+c)]=v;
      a[(size_t)(sk0+c)*(size_t)n+(size_t)i]=v;
     }
    }
    __syncthreads();
   }
   coop_grid_sync(syncBuf,nb,sGen);

   int remPanelCols=jb-(sub+sb);
   if(remPanelCols>0){
    int colTiles=(remPanelCols+31)/32;
    int rowTiles=(remAll+31)/32;
    int totalStrip=rowTiles*colTiles;
    int tx=tid&15,ty=tid>>4;
    int base=sk0+sb;
    int colLimit=k0+jb;
    for(int stripIdx=(int)blockIdx.x;stripIdx<totalStrip;stripIdx+=nb){
     int by=stripIdx/colTiles;
     int bx=stripIdx-by*colTiles;
     if(by>=bx){
      int iBase=base+by*32,jBase=base+bx*32;
      for(int t=tid;t<1024;t+=256){
       int r=t>>5,c=t&31;
       sLi[r*33+c]=(c<sb&&(iBase+r)<n)?a[(size_t)(iBase+r)*(size_t)n+(size_t)(sk0+c)]:0.0;
       sLj[r*33+c]=(c<sb&&(jBase+r)<colLimit)?a[(size_t)(jBase+r)*(size_t)n+(size_t)(sk0+c)]:0.0;
      }
      __syncthreads();
      for(int di=0;di<2;di++){
       int lr=ty*2+di,i=iBase+lr;
       if(i<n){
        for(int dj=0;dj<2;dj++){
         int lc=tx*2+dj,j=jBase+lc;
         if(j<colLimit&&j<=i){
          double v=a[(size_t)i*(size_t)n+(size_t)j];
          #pragma unroll
          for(int k=0;k<32;k++){
           if(k<sb)v=fma(-sLi[lr*33+k],sLj[lc*33+k],v);
          }
          a[(size_t)i*(size_t)n+(size_t)j]=v;
         }
        }
       }
      }
      __syncthreads();
     }
    }
    coop_grid_sync(syncBuf,nb,sGen);
   }
  }
 }
}

extern "C" __global__ __launch_bounds__(256, 1) void cholesky_coop_solve_v15(
 int n,double damping,const double* __restrict__ h,double* __restrict__ a,double* __restrict__ d,
 const double* __restrict__ b,double* __restrict__ workY,double* __restrict__ delta,
 int* __restrict__ status,int* __restrict__ syncBuf,int doSolve)
{
 __shared__ double sLi[64][33];
 __shared__ double sLj[64][33];
 __shared__ int sGen;
 __shared__ int sFail;
 int tid=threadIdx.x;
 int nb=(int)gridDim.x;
 if(tid==0){
  int g0;
  asm volatile("ld.global.acquire.gpu.s32 %0, [%1];" : "=r"(g0) : "l"(&syncBuf[1]) : "memory");
  sGen=g0;
  if(blockIdx.x==0)*status=0;
 }
 __syncthreads();

 int gtid=(int)blockIdx.x*256+tid;
 int gstride=nb*256;
 size_t ns=(size_t)n;
 for(int i=gtid;i<n;i+=gstride){
  double hii=h[(size_t)i*ns+(size_t)i];
  d[i]=sqrt(hii>1e-30?hii:1e-30);
 }
 coop_grid_sync(syncBuf,nb,sGen);

 size_t total=ns*ns;
 for(size_t t=(size_t)gtid;t<total;t+=(size_t)gstride){
  int i=(int)(t/ns),j=(int)(t-(size_t)i*ns);
  if(j<=i){
   double v=h[t]/(d[i]*d[j])+(i==j?damping:0.0);
   a[t]=v;
   if(j<i)a[(size_t)j*ns+(size_t)i]=v;
  }
 }
 coop_grid_sync(syncBuf,nb,sGen);

 double* sDiag=&sLi[0][0];
 double* sRow=&sLj[0][0];

 for(int k0=0;k0<n;k0+=64){
  int jb=(n-k0<64)?(n-k0):64;
  for(int sub=0;sub<jb;sub+=32){
   int sb=(jb-sub<32)?(jb-sub):32;
   int sk0=k0+sub;
   if(blockIdx.x==0){
    if(tid==0)sFail=0;
    for(int t=tid;t<sb*sb;t+=256){
     int r=t/sb,c=t-r*sb;
     sDiag[r*33+c]=a[(size_t)(sk0+r)*ns+(size_t)(sk0+c)];
    }
    __syncthreads();
    for(int p=0;p<sb;p++){
     // The scaling warp broadcasts the reciprocal before releasing
     // the other warps. Preserve the original FP64 pivot threshold.
     if(tid<32){
      double invLpp=0.0;
      if(tid==0){
       double v=sDiag[p*33+p];
       if(!(v>1e-14)||isnan(v)||isinf(v)){sFail=1;*status=1;}
       else{double lpp=sqrt(v);sDiag[p*33+p]=lpp;invLpp=1.0/lpp;}
      }
      invLpp=__shfl_sync(0xffffffffu,invLpp,0);
      int rScale=p+1+tid;
      if(rScale<sb&&invLpp!=0.0)sDiag[rScale*33+p]*=invLpp;
     }
     __syncthreads();
     if(sFail)break;
     // Fixed 32-wide tile mapping avoids division by the changing
     // trailing dimension. Each lane updates one column within a row.
     int cc=p+1+(tid&31);
     for(int rr=p+1+(tid>>5);rr<sb;rr+=8){
      if(cc<=rr)sDiag[rr*33+cc]=fma(-sDiag[rr*33+p],sDiag[cc*33+p],sDiag[rr*33+cc]);
     }
     __syncthreads();
    }
    if(!sFail){
     for(int t=tid;t<sb*sb;t+=256){
      int r=t/sb,c=t-r*sb;
      if(c<=r){
       double v=sDiag[r*33+c];
       a[(size_t)(sk0+r)*ns+(size_t)(sk0+c)]=v;
       if(c<r)a[(size_t)(sk0+c)*ns+(size_t)(sk0+r)]=v;
      }
     }
    }
   }
   coop_grid_sync(syncBuf,nb,sGen);
   if(*status!=0){
    if(doSolve&&blockIdx.x==0&&tid==0)delta[n]=1.0;
    return;
   }

   int remAll=n-(sk0+sb);
   if(remAll>0){
    for(int t=tid;t<1024;t+=256){
     int r=t>>5,c=t&31;
     if(r<sb&&c<r)sDiag[r*33+c]=a[(size_t)(sk0+r)*ns+(size_t)(sk0+c)];
     else if(r<sb&&c==r)sDiag[r*33+c]=1.0/a[(size_t)(sk0+r)*ns+(size_t)(sk0+r)];
     else sDiag[r*33+c]=0.0;
    }
    __syncthreads();
    // Every active warp owns complete rows of the 32-column panel.
    // remAll>0 implies a full subpanel. Broadcast the new multiplier
    // within a row; each element sees the same increasing p sequence.
    const int lane=tid&31,warp=tid>>5;
    for(int i=sk0+sb+(int)blockIdx.x*8+warp;i<n;i+=nb*8){
     double value=a[(size_t)i*ns+(size_t)(sk0+lane)];
     #pragma unroll
     for(int p=0;p<32;p++){
      double coeff=sDiag[lane*33+p];
      if(lane==p)value*=coeff;
      double lp=__shfl_sync(0xffffffffu,value,p);
      if(lane>p)value=fma(-lp,coeff,value);
     }
     a[(size_t)i*ns+(size_t)(sk0+lane)]=value;
     a[(size_t)(sk0+lane)*ns+(size_t)i]=value;
    }
    coop_grid_sync(syncBuf,nb,sGen);

    int remPanelCols=jb-(sub+sb);
    if(remPanelCols>0){
     int rowTiles=(remAll+31)/32;
     int tx=tid&15,ty=tid>>4;
     int base=sk0+sb;
     int colLimit=k0+jb;
     for(int by=(int)blockIdx.x;by<rowTiles;by+=nb){
      int iBase=base+by*32,jBase=base;
      for(int t=tid;t<1024;t+=256){
       int r=t>>5,c=t&31;
       sLi[r][c]=(c<sb&&(iBase+r)<n)?a[(size_t)(iBase+r)*ns+(size_t)(sk0+c)]:0.0;
       sLj[r][c]=(c<sb&&(jBase+r)<colLimit)?a[(size_t)(jBase+r)*ns+(size_t)(sk0+c)]:0.0;
      }
      __syncthreads();
      for(int di=0;di<2;di++){
       int lr=ty*2+di,i=iBase+lr;
       if(i<n){
        for(int dj=0;dj<2;dj++){
         int lc=tx*2+dj,j=jBase+lc;
         if(j<colLimit&&j<=i){
          double v=a[(size_t)i*ns+(size_t)j];
          #pragma unroll
          for(int k=0;k<32;k++){
           if(k<sb)v=fma(-sLi[lr][k],sLj[lc][k],v);
          }
          a[(size_t)i*ns+(size_t)j]=v;
         }
        }
       }
      }
      __syncthreads();
     }
     coop_grid_sync(syncBuf,nb,sGen);
    }
   }
  }

  int rem=n-(k0+jb);
  if(rem>0){
   int tb=(rem+63)/64;
   int numTiles=(tb*(tb+1))/2;
   int tx=tid&15,ty=tid>>4;
   int r0=ty*4,c0=tx*4;
   int lCol=tid&31,lRow0=tid>>5;
   int base=k0+jb;
   for(int tileIdx=(int)blockIdx.x;tileIdx<numTiles;tileIdx+=nb){
    int by=(int)((sqrt(8.0*(double)tileIdx+1.0)-1.0)*0.5);
    while((by+1)*(by+2)<=2*tileIdx)by++;
    while(by*(by+1)>2*tileIdx)by--;
    int bx=tileIdx-(by*(by+1))/2;
    bool diag=(bx==by);
    bool activeSub=!(diag&&c0>r0+3);
    int iBase=base+by*64,jBase=base+bx*64;

    double c[4][4];
    #pragma unroll
    for(int di=0;di<4;di++){
     int i=iBase+r0+di;
     #pragma unroll
     for(int dj=0;dj<4;dj++){
      int j=jBase+c0+dj;
      c[di][dj]=(activeSub&&i<n&&j<n&&j<=i)?a[(size_t)i*ns+(size_t)j]:0.0;
     }
    }

    for(int ks=0;ks<jb;ks+=32){
     int kb=(jb-ks<32)?(jb-ks):32;
     int kCol=k0+ks+lCol;
     bool validK=(lCol<kb);
     #pragma unroll
     for(int m=0;m<8;m++){
      int rr=lRow0+m*8;
      sLi[rr][lCol]=(validK&&(iBase+rr)<n)?a[(size_t)(iBase+rr)*ns+(size_t)kCol]:0.0;
      if(!diag)sLj[rr][lCol]=(validK&&(jBase+rr)<n)?a[(size_t)(jBase+rr)*ns+(size_t)kCol]:0.0;
     }
     __syncthreads();
     if(activeSub){
      double (*Bptr)[33]=diag?sLi:sLj;
      if(kb==32){
       #pragma unroll
       for(int k=0;k<32;k++){
        double ra0=sLi[r0][k],ra1=sLi[r0+1][k],ra2=sLi[r0+2][k],ra3=sLi[r0+3][k];
        double rb0=Bptr[c0][k],rb1=Bptr[c0+1][k],rb2=Bptr[c0+2][k],rb3=Bptr[c0+3][k];
        c[0][0]=fma(-ra0,rb0,c[0][0]);c[0][1]=fma(-ra0,rb1,c[0][1]);c[0][2]=fma(-ra0,rb2,c[0][2]);c[0][3]=fma(-ra0,rb3,c[0][3]);
        c[1][0]=fma(-ra1,rb0,c[1][0]);c[1][1]=fma(-ra1,rb1,c[1][1]);c[1][2]=fma(-ra1,rb2,c[1][2]);c[1][3]=fma(-ra1,rb3,c[1][3]);
        c[2][0]=fma(-ra2,rb0,c[2][0]);c[2][1]=fma(-ra2,rb1,c[2][1]);c[2][2]=fma(-ra2,rb2,c[2][2]);c[2][3]=fma(-ra2,rb3,c[2][3]);
        c[3][0]=fma(-ra3,rb0,c[3][0]);c[3][1]=fma(-ra3,rb1,c[3][1]);c[3][2]=fma(-ra3,rb2,c[3][2]);c[3][3]=fma(-ra3,rb3,c[3][3]);
       }
      }else{
       for(int k=0;k<kb;k++){
        double ra0=sLi[r0][k],ra1=sLi[r0+1][k],ra2=sLi[r0+2][k],ra3=sLi[r0+3][k];
        double rb0=Bptr[c0][k],rb1=Bptr[c0+1][k],rb2=Bptr[c0+2][k],rb3=Bptr[c0+3][k];
        c[0][0]=fma(-ra0,rb0,c[0][0]);c[0][1]=fma(-ra0,rb1,c[0][1]);c[0][2]=fma(-ra0,rb2,c[0][2]);c[0][3]=fma(-ra0,rb3,c[0][3]);
        c[1][0]=fma(-ra1,rb0,c[1][0]);c[1][1]=fma(-ra1,rb1,c[1][1]);c[1][2]=fma(-ra1,rb2,c[1][2]);c[1][3]=fma(-ra1,rb3,c[1][3]);
        c[2][0]=fma(-ra2,rb0,c[2][0]);c[2][1]=fma(-ra2,rb1,c[2][1]);c[2][2]=fma(-ra2,rb2,c[2][2]);c[2][3]=fma(-ra2,rb3,c[2][3]);
        c[3][0]=fma(-ra3,rb0,c[3][0]);c[3][1]=fma(-ra3,rb1,c[3][1]);c[3][2]=fma(-ra3,rb2,c[3][2]);c[3][3]=fma(-ra3,rb3,c[3][3]);
       }
      }
     }
     __syncthreads();
    }

    if(activeSub){
     #pragma unroll
     for(int di=0;di<4;di++){
      int i=iBase+r0+di;
      if(i<n){
       #pragma unroll
       for(int dj=0;dj<4;dj++){
        int j=jBase+c0+dj;
        if(j<n&&j<=i)a[(size_t)i*ns+(size_t)j]=c[di][dj];
       }
      }
     }
    }
   }
   coop_grid_sync(syncBuf,nb,sGen);
  }
 }

 if(doSolve){
  double* sYk=&sLi[0][0];
  double* invDiag=workY+n;
  for(int i=gtid;i<n;i+=gstride){
   workY[i]=b[i]/d[i];
   invDiag[i]=1.0/a[(size_t)i*ns+(size_t)i];
  }
  coop_grid_sync(syncBuf,nb,sGen);

  // Both triangles store the same factor. Use contiguous reads from
  // its mirrored row in the forward pass. Preserve the 128-entry solve
  // segments and the order of explicit FP64 FMAs across each segment.
  for(int k0=0;k0<n;k0+=128){
   int jb=(n-k0<128)?(n-k0):128;
   // Each lane owns its element for the entire segment. Publish
   // its pivot once; the remaining entries need one barrier per p.
   if(blockIdx.x==0){
    double y=tid<jb?workY[k0+tid]:0.0;
    double inv=tid<jb?invDiag[k0+tid]:0.0;
    // Prefetch a short series of columns for this lane.
    for(int start=0;start<jb;start+=8){
     int len=(jb-start<8)?(jb-start):8;
     double coef[8];
     #pragma unroll
     for(int c=0;c<8;c++){
      int p=start+c;
      coef[c]=(c<len&&tid<jb&&tid>p)?a[(size_t)(k0+p)*ns+(size_t)(k0+tid)]:0.0;
     }
     #pragma unroll
     for(int c=0;c<8;c++){
      if(c<len){
       int p=start+c;
       if(tid==p){y*=inv;sYk[p]=y;}
       __syncthreads();
       if(tid<jb&&tid>p)y=fma(-coef[c],sYk[p],y);
      }
     }
    }
    if(tid<jb)workY[k0+tid]=y;
   }
   coop_grid_sync(syncBuf,nb,sGen);
   if(k0+jb<n){
    if(tid<jb)sYk[tid]=workY[k0+tid];
    __syncthreads();
    for(int i=k0+jb+gtid;i<n;i+=gstride){
     const double* row=a+(size_t)i*ns+(size_t)k0;
     double acc=0.0;
     for(int c=0;c<jb;c++)acc=fma(row[c],sYk[c],acc);
     workY[i]-=acc;
    }
    coop_grid_sync(syncBuf,nb,sGen);
   }
  }

  int lastK0=((n-1)/128)*128;
  for(int k0=lastK0;k0>=0;k0-=128){
   int jb=(n-k0<128)?(n-k0):128;
   // Each lane owns its element for the entire segment. Publish
   // its pivot once; the remaining entries need one barrier per p.
   if(blockIdx.x==0){
    double y=tid<jb?workY[k0+tid]:0.0;
    double inv=tid<jb?invDiag[k0+tid]:0.0;
    // Prefetch a short series of columns for this lane.
    for(int start=0;start<jb;start+=8){
     int len=(jb-start<8)?(jb-start):8;
     double coef[8];
     #pragma unroll
     for(int c=0;c<8;c++){
      int p=jb-1-start-c;
      coef[c]=(c<len&&tid<jb&&tid<p)?a[(size_t)(k0+p)*ns+(size_t)(k0+tid)]:0.0;
     }
     #pragma unroll
     for(int c=0;c<8;c++){
      if(c<len){
       int p=jb-1-start-c;
       if(tid==p){y*=inv;sYk[p]=y;}
       __syncthreads();
       if(tid<jb&&tid<p)y=fma(-coef[c],sYk[p],y);
      }
     }
    }
    if(tid<jb)workY[k0+tid]=y;
   }
   coop_grid_sync(syncBuf,nb,sGen);
   if(k0>0){
    if(tid<jb)sYk[tid]=workY[k0+tid];
    __syncthreads();
    for(int i=gtid;i<k0;i+=gstride){
     const double* row=a+(size_t)i*ns+(size_t)k0;
     double acc=0.0;
     for(int c=0;c<jb;c++)acc=fma(row[c],sYk[c],acc);
     workY[i]-=acc;
    }
    coop_grid_sync(syncBuf,nb,sGen);
   }
  }

  for(int i=gtid;i<n;i+=gstride)delta[i]=workY[i]/d[i];
  if(blockIdx.x==0&&tid==0)delta[n]=0.0;
 }
}

extern "C" __global__ void fft_axis_v19(
 int nx,int ny,int nz,int axis,double scaleOut,double* re,double* im,int logBatch)
{
 // Batched Y/Z lines use adjacent x lanes to coalesce strided
 // reads/writes. Each butterfly acts on one line, with the same
 // bit reversal, twiddles and FP64 operations as a single line.
 int n=(axis==0)?nx:((axis==1)?ny:nz);
 int stride=(axis==0)?1:((axis==1)?nx:(nx*ny));
 int batch=1<<logBatch;
 int sub=threadIdx.x&(batch-1);
 int line=(int)blockIdx.x*batch+sub;
 int start=(axis==0)?(line*nx):((axis==1)?((line/nx)*nx*ny+(line%nx)):line);
 int tid=threadIdx.x>>logBatch;
 int width=blockDim.x>>logBatch;
 extern __shared__ double fftScratch[];
 double* sRe=fftScratch+sub;
 double* sIm=sRe+n*batch;
 double* sTwRe=fftScratch+2*n*batch;
 double* sTwIm=sTwRe+(n>>1);
 int bits=0;
 for(int tmp=n;tmp>1;tmp>>=1)bits++;
 int nonZero=0;
 int shift=32-bits;
 for(int j=tid;j<n;j+=width){
  int idx=start+j*stride;
  double rv=re[idx],iv=im[idx];
  if(rv!=0.0||iv!=0.0)nonZero=1;
  unsigned int rev=(bits>0)?(__brev((unsigned int)j)>>shift):0u;
  sRe[rev*batch]=rv;
  sIm[rev*batch]=iv;
 }
 if(!__syncthreads_or(nonZero))return;
 int halfN=n>>1;
 const double minus_two_pi=-6.283185307179586476925286766559;
 double baseAngle=minus_two_pi/(double)n;
 for(int k=threadIdx.x;k<halfN;k+=(int)blockDim.x){
  double s,c;
  sincos(baseAngle*(double)k,&s,&c);
  sTwRe[k]=c;
  sTwIm[k]=s;
 }
 __syncthreads();
 int step=halfN;
 for(int half=1;half<n;half<<=1,step>>=1){
  for(int t=tid;t<halfN;t+=width){
   int j=t&(half-1);
   int a=((t-j)<<1)+j;
   int b=a+half;
   int tw=j*step;
   double c=sTwRe[tw],s=sTwIm[tw];
   double rb=sRe[b*batch],ib=sIm[b*batch];
   double tr=fma(c,rb,-s*ib),ti=fma(c,ib,s*rb);
   double ra=sRe[a*batch],ia=sIm[a*batch];
   sRe[b*batch]=ra-tr;sIm[b*batch]=ia-ti;
   sRe[a*batch]=ra+tr;sIm[a*batch]=ia+ti;
  }
  __syncthreads();
 }
 if(axis<2){
  for(int j=tid;j<n;j+=width){
   int idx=start+j*stride;
   re[idx]=sRe[j*batch];
   im[idx]=sIm[j*batch];
  }
 }else{
  for(int j=tid;j<n;j+=width){
   re[start+j*stride]=sRe[j*batch]*scaleOut;
  }
 }
}

extern "C" __global__ void scatter_fft_coeffs_v12(
 int nc,int nx,int ny,int nz,const double* coeffs,double* re,double* im)
{
 int i=blockIdx.x*blockDim.x+threadIdx.x;
 if(i>=nc)return;
 const double* c=coeffs+i*5;
 int h=(int)c[0],k=(int)c[1],l=(int)c[2];
 double cre=c[3],cim=c[4];
 int ax=h&(nx-1),ay=k&(ny-1),az=l&(nz-1);
 int bx=(-h)&(nx-1),by=(-k)&(ny-1),bz=(-l)&(nz-1);
 int ia=(az*ny+ay)*nx+ax;
 int ib=(bz*ny+by)*nx+bx;
 re[ia]=cre;im[ia]=cim;
 re[ib]=cre;im[ib]=-cim;
}

extern "C" __global__ void map_stats_cast_v13(
 int total,const double* __restrict__ re,float* __restrict__ out_floats,
 double* __restrict__ blk_sq,double* __restrict__ blk_max,int* __restrict__ blk_maxi,
 double* __restrict__ blk_min,int* __restrict__ blk_mini)
{
 __shared__ double sSq[256],sMax[256],sMin[256];
 __shared__ int sMaxI[256],sMinI[256];
 int tid=threadIdx.x;
 double lSq=0.0,lMax=-1e300,lMin=1e300;
 int lMaxI=0,lMinI=0;
 for(int i=(int)blockIdx.x*256+tid;i<total;i+=(int)gridDim.x*256){
  double v=re[i];
  if(out_floats!=0)out_floats[i]=(float)v;
  lSq=fma(v,v,lSq);
  if(v>lMax){lMax=v;lMaxI=i;}
  if(v<lMin){lMin=v;lMinI=i;}
 }
 sSq[tid]=lSq;sMax[tid]=lMax;sMaxI[tid]=lMaxI;sMin[tid]=lMin;sMinI[tid]=lMinI;
 __syncthreads();
 for(int s=128;s>0;s>>=1){
  if(tid<s){
   sSq[tid]+=sSq[tid+s];
   if(sMax[tid+s]>sMax[tid]||(sMax[tid+s]==sMax[tid]&&sMaxI[tid+s]<sMaxI[tid])){sMax[tid]=sMax[tid+s];sMaxI[tid]=sMaxI[tid+s];}
   if(sMin[tid+s]<sMin[tid]||(sMin[tid+s]==sMin[tid]&&sMinI[tid+s]<sMinI[tid])){sMin[tid]=sMin[tid+s];sMinI[tid]=sMinI[tid+s];}
  }
  __syncthreads();
 }
 if(tid==0){
  int b=(int)blockIdx.x;
  blk_sq[b]=sSq[0];blk_max[b]=sMax[0];blk_maxi[b]=sMaxI[0];blk_min[b]=sMin[0];blk_mini[b]=sMinI[0];
 }
}

extern "C" __global__ void map_peaks26_v13(
 int nx,int ny,int nz,int max_cand,const double* __restrict__ re,
 int* __restrict__ cand_count,double* __restrict__ cand_out)
{
 int total=nx*ny*nz,nxy=nx*ny;
 int idx=blockIdx.x*blockDim.x+threadIdx.x;
 for(int i=idx;i<total;i+=gridDim.x*blockDim.x){
  double v=re[i];
  if(v==0.0)continue;
  int z=i/nxy,rem=i-z*nxy;
  int y=rem/nx,x=rem-y*nx;
  int zPrev=((z==0)?(nz-1):(z-1))*nxy,zCur=z*nxy,zNext=((z==nz-1)?0:(z+1))*nxy;
  int yPrev=((y==0)?(ny-1):(y-1))*nx,yCur=y*nx,yNext=((y==ny-1)?0:(y+1))*nx;
  int xPrev=(x==0)?nx-1:x-1,xNext=(x==nx-1)?0:x+1;
  // The same signed seed pool supplies global extrema and both FMAP modes.
  const double sign=v>0.0?1.0:-1.0, height=fabs(v);
  if(sign*re[zCur+yCur+xPrev]>=height||sign*re[zCur+yCur+xNext]>=height||
     sign*re[zCur+yPrev+x]>=height||sign*re[zCur+yNext+x]>=height||
     sign*re[zPrev+yCur+x]>=height||sign*re[zNext+yCur+x]>=height)continue;
  bool keep=true;
  for(int dz=-1;dz<=1&&keep;dz++)for(int dy=-1;dy<=1&&keep;dy++){
   if(dz==0&&dy==0)continue;
   int row=(dz<0?zPrev:dz==0?zCur:zNext)+(dy<0?yPrev:dy==0?yCur:yNext);
   if(sign*re[row+xPrev]>=height||sign*re[row+xNext]>=height||
      (dy!=0&&dz!=0&&sign*re[row+x]>=height))keep=false;
  }
  if(!keep)continue;
  int slot=atomicAdd(cand_count,1);
  if(slot<max_cand){
   int o=slot*4;
   cand_out[o]=(double)x/(double)nx;
   cand_out[o+1]=(double)y/(double)ny;
   cand_out[o+2]=(double)z/(double)nz;
   cand_out[o+3]=v;
  }
 }
}

extern "C" __global__ void preboost_clock_v12(int iters,double* scratch){
 float f0=(float)(blockIdx.x*blockDim.x+threadIdx.x)*1e-6f+1.0001f;
 float f1=0.9999f,f2=1.0002f,f3=0.9998f;
 for(int i=0;i<iters;i++){
  f0=fmaf(f0,f1,1e-5f);f1=fmaf(f1,f2,-1e-5f);
  f2=fmaf(f2,f3,1e-5f);f3=fmaf(f3,f0,-1e-5f);
 }
 if(f0==-123456.0f&&threadIdx.x==0)scratch[blockIdx.x]=(double)(f0+f1+f2+f3);
}

// The original windowed path reports F^2 calculated on the derivative path.
// Weight and Jacobian recurrences differ by rounding for some space groups.
extern "C" __global__ void restore_window_f2_v22(int nr,double scale,double *result){
 int r=(int)blockIdx.x*256+threadIdx.x;
 if(r>=nr)return;
 double fr=result[3*r],fi=result[3*r+1];
 result[3*r+2]=scale*scale*fma(fr,fr,fi*fi);
}

// v13.25. Small fixed symmetry counts in the inversion-twin path.
template<int Fold, bool TrialWeights=false>
__device__ __forceinline__ void inv_jac_v25(
 int nr,int na,int np,int ne,int nFold,double latWeight,double scale,double flack_x,int exti_index,double exti_x,
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms,
 const int* __restrict__ isotropic,const int* __restrict__ elements,
 const int* __restrict__ starts,const int* __restrict__ parameter,const double* __restrict__ coefficient,
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry,
 const double* __restrict__ fab,double* __restrict__ res_plus,double* __restrict__ res_minus,
 double* __restrict__ single_int,double* __restrict__ inv_int,
 double* __restrict__ jac_plus_r,double* __restrict__ jac_plus_i,
 double* __restrict__ jac_minus_r,double* __restrict__ jac_minus_i)
{
 __shared__ double sh_sym[Fold*12];
 __shared__ double sh_rec[3];
 __shared__ double sh_atoms[32*10];
 __shared__ int sh_iso[32],sh_direct[32];
 __shared__ int sh_ele[32];
 __shared__ int sh_starts[32*10+1];
 __shared__ int sh_param[512];
 __shared__ double sh_coef[512];


 int tid=threadIdx.x;
 int cachedSym=(Fold<=48)?(Fold*12):0;
 for(int i=tid;i<cachedSym;i+=128)sh_sym[i]=symmetry[i];
 if(tid<3)sh_rec[tid]=reciprocal[tid];
 __syncthreads();
 const double* symSrc=(Fold<=48)?sh_sym:symmetry;

 int r=(int)blockIdx.x*128+tid;
 bool active=(r<nr);
 const double two_pi=6.283185307179586476925286766559;
 const double minus_two_pi2=-19.739208802178717237668981999752;
 const double minus_eight_pi2=-78.956835208714868950675927999008;
 double hv0=0.0,hv1=0.0,hv2=0.0,ss=0.0;
 double fr_p=0.0,fi_p=0.0,fr_m=0.0,fi_m=0.0;
 bool useQt24=false;
 if(active){
  hv0=refs[r*4];hv1=refs[r*4+1];hv2=refs[r*4+2];ss=refs[r*4+3];
  if(fab!=0){fr_p=fab[r*2];fi_p=fab[r*2+1];fr_m=fr_p;fi_m=fi_p;}
  useQt24=(Fold<=24&&hv0==rint(hv0)&&hv1==rint(hv1)&&hv2==rint(hv2)&&fabs(hv0)<400.0&&fabs(hv1)<400.0&&fabs(hv2)<400.0);
 }
 double Q0[Fold],Q1[Fold],Q2[Fold],TS[Fold];
 double U0[Fold],U1[Fold],U2[Fold],U3[Fold],U4[Fold],U5[Fold];
 // Preserve both accumulation orders. The read-only trial path weights
 // (dw*c) before multiplying by the lattice factor. Derivatives do not.
 double wrp=fr_p,wip=fi_p,wrm=fr_m,wim=fi_m;
 size_t nrs=(size_t)nr;
 double iso_z=minus_eight_pi2*ss;
 double rec0=sh_rec[0],rec1=sh_rec[1],rec2=sh_rec[2];
 const double inv24=1.0/24.0;

 // Preserve the exact integer t/24 conversion used by the original path.
 // Compute the geometry once per reflection, outside the atom loop.
 if(active){
  #pragma unroll
  for(int op=0;op<Fold;op++){
   double q0,q1,q2,tsh;
   const double* sy=symSrc+op*12;
   if(useQt24){
    int ih=(int)hv0,ik=(int)hv1,il=(int)hv2;
    int iq0=ih*(int)rint(sy[0])+ik*(int)rint(sy[3])+il*(int)rint(sy[6]);
    int iq1=ih*(int)rint(sy[1])+ik*(int)rint(sy[4])+il*(int)rint(sy[7]);
    int iq2=ih*(int)rint(sy[2])+ik*(int)rint(sy[5])+il*(int)rint(sy[8]);
    int t24=ih*(int)rint(sy[9]*24.0)+ik*(int)rint(sy[10]*24.0)+il*(int)rint(sy[11]*24.0);
    q0=(double)(short)iq0;q1=(double)(short)iq1;q2=(double)(short)iq2;tsh=(double)(short)t24*inv24;
   }else{
      q0=fma(hv0,sy[0],fma(hv1,sy[3],hv2*sy[6]));
      q1=fma(hv0,sy[1],fma(hv1,sy[4],hv2*sy[7]));
      q2=fma(hv0,sy[2],fma(hv1,sy[5],hv2*sy[8]));
      tsh=fma(hv0,sy[9],fma(hv1,sy[10],hv2*sy[11]));
   }
   Q0[op]=q0;Q1[op]=q1;Q2[op]=q2;TS[op]=tsh;
   double h=q0*rec0,kk=q1*rec1,l=q2*rec2;
   U0[op]=h*h;U1[op]=kk*kk;U2[op]=l*l;U3[op]=2.0*kk*l;U4[op]=2.0*h*l;U5[op]=2.0*h*kk;
  }
 }
 for(int a0=0;a0<na;a0+=32){
  int tileNa=(na-a0<32)?(na-a0):32;
  for(int t=tid;t<tileNa*10;t+=128)sh_atoms[t]=atoms[a0*10+t];
  for(int t=tid;t<=tileNa*10;t+=128)sh_starts[t]=starts[a0*10+t];
  if(tid<tileNa){sh_iso[tid]=isotropic[a0+tid];sh_ele[tid]=elements[a0+tid];}
  __syncthreads();
  if(tid<tileNa)sh_direct[tid]=sh_iso[tid]?-1:direct_site_base(sh_starts+tid*10,parameter,coefficient);
  int depBase=sh_starts[0];
  int depCount=sh_starts[tileNa*10]-depBase;
  bool cachedDep=(depCount<=512);
  if(cachedDep){
   for(int t=tid;t<depCount;t+=128){
    sh_param[t]=parameter[depBase+t];
    sh_coef[t]=coefficient[depBase+t];
   }
  }
  __syncthreads();
  if(active){
   for(int la=0;la<tileNa;la++){
    const double* p=sh_atoms+la*10;
    double p0=p[0],p1=p[1],p2=p[2],p3=p[3],p4=p[4];
    int iso=sh_iso[la],e=sh_ele[la];
    double f=scattering[(r*ne+e)*2],g=scattering[(r*ne+e)*2+1];
    double iso_dw=iso?exp(iso_z*p4):0.0;
    double p5=iso?0.0:p[5],p6=iso?0.0:p[6],p7=iso?0.0:p[7],p8=iso?0.0:p[8],p9=iso?0.0:p[9];
    double wcSum=0.0,wsSum=0.0;
    double gc[10]={0,0,0,0,0,0,0,0,0,0};
    double gs[10]={0,0,0,0,0,0,0,0,0,0};
    #pragma unroll
    for(int op=0;op<Fold;op++){
     double q0=Q0[op],q1=Q1[op],q2=Q2[op],tsh=TS[op];
     double dw;
     if(iso){
      dw=iso_dw;
     }else{
      dw=exp(minus_two_pi2*fma(U0[op],p4,fma(U1[op],p5,fma(U2[op],p6,fma(U3[op],p7,fma(U4[op],p8,(U5[op])*p9))))));
     }
     double phase=two_pi*fma(q0,p0,fma(q1,p1,fma(q2,p2,tsh)));
     double s,c;sincos(phase,&s,&c);
     if(TrialWeights){wcSum=fma(dw,c,wcSum);wsSum=fma(dw,s,wsSum);}
     double wdw=latWeight*dw;
     double wc=wdw*c,ws=wdw*s;
     gc[3]+=wc;gs[3]+=ws;
     double m2pi_ws=(-two_pi)*(p3*ws),p2pi_wc=two_pi*(p3*wc);
     gc[0]=fma(q0,m2pi_ws,gc[0]);gs[0]=fma(q0,p2pi_wc,gs[0]);
     gc[1]=fma(q1,m2pi_ws,gc[1]);gs[1]=fma(q1,p2pi_wc,gs[1]);
     gc[2]=fma(q2,m2pi_ws,gc[2]);gs[2]=fma(q2,p2pi_wc,gs[2]);
     if(!iso){
      double m_wc=minus_two_pi2*(p3*wc),m_ws=minus_two_pi2*(p3*ws);
      double uc0=U0[op],uc1=U1[op],uc2=U2[op],uc3=U3[op],uc4=U4[op],uc5=U5[op];
      gc[4]=fma(uc0,m_wc,gc[4]);gs[4]=fma(uc0,m_ws,gs[4]);
      gc[5]=fma(uc1,m_wc,gc[5]);gs[5]=fma(uc1,m_ws,gs[5]);
      gc[6]=fma(uc2,m_wc,gc[6]);gs[6]=fma(uc2,m_ws,gs[6]);
      gc[7]=fma(uc3,m_wc,gc[7]);gs[7]=fma(uc3,m_ws,gs[7]);
      gc[8]=fma(uc4,m_wc,gc[8]);gs[8]=fma(uc4,m_ws,gs[8]);
      gc[9]=fma(uc5,m_wc,gc[9]);gs[9]=fma(uc5,m_ws,gs[9]);
     }
    }
    if(iso){
     double izp=iso_z*p3;
     gc[4]=izp*gc[3];gs[4]=izp*gs[3];
    }
    if(TrialWeights){
     double dp=p3*latWeight;
     double fc=f*wcSum,fs=f*wsSum,gf=g*wcSum,gsn=g*wsSum;
     wrp=fma(dp,fc-gsn,wrp);wip=fma(dp,fs+gf,wip);
     wrm=fma(dp,fc+gsn,wrm);wim=fma(dp,fs-gf,wim);
    }
    double fc3=f*gc[3],fs3=f*gs[3],gc3=g*gc[3],gs3=g*gs[3];
    fr_p=fma(p3,fc3-gs3,fr_p);fi_p=fma(p3,fs3+gc3,fi_p);
    fr_m=fma(p3,fc3+gs3,fr_m);fi_m=fma(p3,fs3-gc3,fi_m);
    if(sh_direct[la]>=0){
     size_t col0=(size_t)sh_direct[la]*nrs+(size_t)r;
     #pragma unroll
     for(int k=0;k<9;k++){
      int j=k<3?k:k+1;
      size_t idx=col0+(size_t)k*nrs;
      double fcj=f*gc[j],fsj=f*gs[j],gcj=g*gc[j],gsj=g*gs[j];
      jac_plus_r[idx]=fcj-gsj;jac_plus_i[idx]=fsj+gcj;
      jac_minus_r[idx]=fcj+gsj;jac_minus_i[idx]=fsj-gcj;
     }
     continue;
    }
    #pragma unroll
    for(int j=0;j<10;j++){
     if(!iso||j<5){
      int s0=sh_starts[la*10+j],s1=sh_starts[la*10+j+1];
      if(s0<s1){
       double fcj=f*gc[j],fsj=f*gs[j],gcj=g*gc[j],gsj=g*gs[j];
       double dr_p=fcj-gsj,di_p=fsj+gcj;
       double dr_m=fcj+gsj,di_m=fsj-gcj;
       for(int v=s0;v<s1;v++){
        int pv=cachedDep?sh_param[v-depBase]:parameter[v];
        double cv=cachedDep?sh_coef[v-depBase]:coefficient[v];
        size_t idx=(size_t)(pv&0x3FFFFFFF)*nrs+(size_t)r;
        if((pv&0x40000000)==0){
         jac_plus_r[idx]=dr_p*cv;jac_plus_i[idx]=di_p*cv;
         jac_minus_r[idx]=dr_m*cv;jac_minus_i[idx]=di_m*cv;
        }else{
         jac_plus_r[idx]=fma(dr_p,cv,jac_plus_r[idx]);
         jac_plus_i[idx]=fma(di_p,cv,jac_plus_i[idx]);
         jac_minus_r[idx]=fma(dr_m,cv,jac_minus_r[idx]);
         jac_minus_i[idx]=fma(di_m,cv,jac_minus_i[idx]);
        }
       }
      }
     }
    }
   }
  }
  __syncthreads();
 }

 if(active){
  double f2_p=fma(fr_p,fr_p,fi_p*fi_p);
  double f2_m=fma(fr_m,fr_m,fi_m*fi_m);
  double k2=scale*scale,ip,im;
  if(exti_index>=0){
   double c=ext_g[r]*exti_x;
   ip=k2*f2_p/sqrt(fma(c,f2_p,1.0));
   im=k2*f2_m/sqrt(fma(c,f2_m,1.0));
  }else{
   ip=k2*f2_p;
   im=k2*f2_m;
  }
  single_int[r]=ip;
  inv_int[r]=im;
  res_plus[r*3]=fr_p;res_plus[r*3+1]=fi_p;res_plus[r*3+2]=(1.0-flack_x)*ip+flack_x*im;
  res_minus[r*3]=fr_m;res_minus[r*3+1]=fi_m;res_minus[r*3+2]=im;
  if(TrialWeights){
   // In this no-EXTI variant only, inv_int already holds im. The third
   // minus slot is unused by finalize and acts as the weight input.
   double wp=k2*fma(wrp,wrp,wip*wip),wm=k2*fma(wrm,wrm,wim*wim);
   res_minus[r*3+2]=(1.0-flack_x)*wp+flack_x*wm;
  }
 }
}
extern "C" __global__ __launch_bounds__(128, 2) void inv_jac1_v25(
 int nr,int na,int np,int ne,int nFold,double latWeight,double scale,double flack_x,int exti_index,double exti_x,
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms,
 const int* __restrict__ isotropic,const int* __restrict__ elements,
 const int* __restrict__ starts,const int* __restrict__ parameter,const double* __restrict__ coefficient,
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry,
 const double* __restrict__ fab,double* __restrict__ res_plus,double* __restrict__ res_minus,
 double* __restrict__ single_int,double* __restrict__ inv_int,
 double* __restrict__ jac_plus_r,double* __restrict__ jac_plus_i,
 double* __restrict__ jac_minus_r,double* __restrict__ jac_minus_i)
{
 inv_jac_v25<1>(nr,na,np,ne,nFold,latWeight,scale,flack_x,exti_index,exti_x,refs,ext_g,atoms,isotropic,elements,starts,parameter,coefficient,scattering,reciprocal,symmetry,fab,res_plus,res_minus,single_int,inv_int,jac_plus_r,jac_plus_i,jac_minus_r,jac_minus_i);
}
extern "C" __global__ __launch_bounds__(128, 2) void win_inv_jac1_v25(
 int nr,int na,int np,int ne,int nFold,double latWeight,double scale,double flack_x,int exti_index,double exti_x,
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms,
 const int* __restrict__ isotropic,const int* __restrict__ elements,
 const int* __restrict__ starts,const int* __restrict__ parameter,const double* __restrict__ coefficient,
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry,
 const double* __restrict__ fab,double* __restrict__ res_plus,double* __restrict__ res_minus,
 double* __restrict__ single_int,double* __restrict__ inv_int,
 double* __restrict__ jac_plus_r,double* __restrict__ jac_plus_i,
 double* __restrict__ jac_minus_r,double* __restrict__ jac_minus_i)
{
 inv_jac_v25<1,true>(nr,na,np,ne,nFold,latWeight,scale,flack_x,exti_index,exti_x,refs,ext_g,atoms,isotropic,elements,starts,parameter,coefficient,scattering,reciprocal,symmetry,fab,res_plus,res_minus,single_int,inv_int,jac_plus_r,jac_plus_i,jac_minus_r,jac_minus_i);
}
extern "C" __global__ __launch_bounds__(128, 2) void inv_jac2_v25(
 int nr,int na,int np,int ne,int nFold,double latWeight,double scale,double flack_x,int exti_index,double exti_x,
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms,
 const int* __restrict__ isotropic,const int* __restrict__ elements,
 const int* __restrict__ starts,const int* __restrict__ parameter,const double* __restrict__ coefficient,
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry,
 const double* __restrict__ fab,double* __restrict__ res_plus,double* __restrict__ res_minus,
 double* __restrict__ single_int,double* __restrict__ inv_int,
 double* __restrict__ jac_plus_r,double* __restrict__ jac_plus_i,
 double* __restrict__ jac_minus_r,double* __restrict__ jac_minus_i)
{
 inv_jac_v25<2>(nr,na,np,ne,nFold,latWeight,scale,flack_x,exti_index,exti_x,refs,ext_g,atoms,isotropic,elements,starts,parameter,coefficient,scattering,reciprocal,symmetry,fab,res_plus,res_minus,single_int,inv_int,jac_plus_r,jac_plus_i,jac_minus_r,jac_minus_i);
}
extern "C" __global__ __launch_bounds__(128, 2) void win_inv_jac2_v25(
 int nr,int na,int np,int ne,int nFold,double latWeight,double scale,double flack_x,int exti_index,double exti_x,
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms,
 const int* __restrict__ isotropic,const int* __restrict__ elements,
 const int* __restrict__ starts,const int* __restrict__ parameter,const double* __restrict__ coefficient,
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry,
 const double* __restrict__ fab,double* __restrict__ res_plus,double* __restrict__ res_minus,
 double* __restrict__ single_int,double* __restrict__ inv_int,
 double* __restrict__ jac_plus_r,double* __restrict__ jac_plus_i,
 double* __restrict__ jac_minus_r,double* __restrict__ jac_minus_i)
{
 inv_jac_v25<2,true>(nr,na,np,ne,nFold,latWeight,scale,flack_x,exti_index,exti_x,refs,ext_g,atoms,isotropic,elements,starts,parameter,coefficient,scattering,reciprocal,symmetry,fab,res_plus,res_minus,single_int,inv_int,jac_plus_r,jac_plus_i,jac_minus_r,jac_minus_i);
}
extern "C" __global__ __launch_bounds__(128, 2) void inv_jac4_v25(
 int nr,int na,int np,int ne,int nFold,double latWeight,double scale,double flack_x,int exti_index,double exti_x,
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms,
 const int* __restrict__ isotropic,const int* __restrict__ elements,
 const int* __restrict__ starts,const int* __restrict__ parameter,const double* __restrict__ coefficient,
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry,
 const double* __restrict__ fab,double* __restrict__ res_plus,double* __restrict__ res_minus,
 double* __restrict__ single_int,double* __restrict__ inv_int,
 double* __restrict__ jac_plus_r,double* __restrict__ jac_plus_i,
 double* __restrict__ jac_minus_r,double* __restrict__ jac_minus_i)
{
 inv_jac_v25<4>(nr,na,np,ne,nFold,latWeight,scale,flack_x,exti_index,exti_x,refs,ext_g,atoms,isotropic,elements,starts,parameter,coefficient,scattering,reciprocal,symmetry,fab,res_plus,res_minus,single_int,inv_int,jac_plus_r,jac_plus_i,jac_minus_r,jac_minus_i);
}
extern "C" __global__ __launch_bounds__(128, 2) void win_inv_jac4_v25(
 int nr,int na,int np,int ne,int nFold,double latWeight,double scale,double flack_x,int exti_index,double exti_x,
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms,
 const int* __restrict__ isotropic,const int* __restrict__ elements,
 const int* __restrict__ starts,const int* __restrict__ parameter,const double* __restrict__ coefficient,
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry,
 const double* __restrict__ fab,double* __restrict__ res_plus,double* __restrict__ res_minus,
 double* __restrict__ single_int,double* __restrict__ inv_int,
 double* __restrict__ jac_plus_r,double* __restrict__ jac_plus_i,
 double* __restrict__ jac_minus_r,double* __restrict__ jac_minus_i)
{
 inv_jac_v25<4,true>(nr,na,np,ne,nFold,latWeight,scale,flack_x,exti_index,exti_x,refs,ext_g,atoms,isotropic,elements,starts,parameter,coefficient,scattering,reciprocal,symmetry,fab,res_plus,res_minus,single_int,inv_int,jac_plus_r,jac_plus_i,jac_minus_r,jac_minus_i);
}
template<int Fold>
__device__ __forceinline__ void inv_fc_v25(
 int nr,int na,int ne,int nFold,double latWeight,double scale,double flack_x,int exti_index,double exti_x,
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms,
 const int* __restrict__ isotropic,const int* __restrict__ elements,
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry,
 const double* __restrict__ fab,double* __restrict__ res_plus,double* __restrict__ res_minus,
 double* __restrict__ single_int,double* __restrict__ inv_int)
{
 __shared__ double sh_sym[Fold*12];
 __shared__ double sh_rec[3];
 __shared__ double sh_atoms[32*10];
 __shared__ int sh_iso[32];
 __shared__ int sh_ele[32];

 int tid=threadIdx.x;
 int cachedSym=(Fold<=48)?(Fold*12):0;
 for(int i=tid;i<cachedSym;i+=64)sh_sym[i]=symmetry[i];
 if(tid<3)sh_rec[tid]=reciprocal[tid];
 __syncthreads();
 const double* symSrc=(Fold<=48)?sh_sym:symmetry;
 int r=blockIdx.x*64+tid;
 bool active=(r<nr);
 const double two_pi=6.283185307179586476925286766559;
 const double minus_two_pi2=-19.739208802178717237668981999752;
 const double minus_eight_pi2=-78.956835208714868950675927999008;
 double hv0=0.0,hv1=0.0,hv2=0.0,ss=0.0;
 double fr_p=0.0,fi_p=0.0,fr_m=0.0,fi_m=0.0;
 if(active){
  hv0=refs[r*4];hv1=refs[r*4+1];hv2=refs[r*4+2];ss=refs[r*4+3];
  if(fab!=0){fr_p=fab[r*2];fi_p=fab[r*2+1];fr_m=fr_p;fi_m=fi_p;}
 }
 double iso_z=minus_eight_pi2*ss;
 double rec0=sh_rec[0],rec1=sh_rec[1],rec2=sh_rec[2];

 if(Fold<=4){
  double cq0[4],cq1[4],cq2[4],cuc0[4],cuc1[4],cuc2[4],cuc3[4],cuc4[4],cuc5[4],ctsh[4];
  if(active){
   #pragma unroll
   for(int k=0;k<4;k++){
    if(k<Fold){
     const double* sy=symSrc+k*12;
     double q0=fma(hv0,sy[0],fma(hv1,sy[3],hv2*sy[6]));
     double q1=fma(hv0,sy[1],fma(hv1,sy[4],hv2*sy[7]));
     double q2=fma(hv0,sy[2],fma(hv1,sy[5],hv2*sy[8]));
     cq0[k]=q0;cq1[k]=q1;cq2[k]=q2;
     double h=q0*rec0,kk=q1*rec1,l=q2*rec2;
     cuc0[k]=h*h;cuc1[k]=kk*kk;cuc2[k]=l*l;cuc3[k]=2.0*kk*l;cuc4[k]=2.0*h*l;cuc5[k]=2.0*h*kk;
     ctsh[k]=fma(hv0,sy[9],fma(hv1,sy[10],hv2*sy[11]));
    }
   }
  }
  for(int a0=0;a0<na;a0+=32){
   int tileNa=(na-a0<32)?(na-a0):32;
   for(int t=tid;t<tileNa*10;t+=64)sh_atoms[t]=atoms[a0*10+t];
   if(tid<tileNa){sh_iso[tid]=isotropic[a0+tid];sh_ele[tid]=elements[a0+tid];}
   __syncthreads();
   if(active){
    for(int la=0;la<tileNa;la++){
     const double* p=sh_atoms+la*10;
     double p0=p[0],p1=p[1],p2=p[2],p3=p[3],p4=p[4];
     int iso=sh_iso[la],e=sh_ele[la];
     double f=scattering[(r*ne+e)*2],g=scattering[(r*ne+e)*2+1];
     double iso_dw=iso?exp(iso_z*p4):0.0;
     double p5=iso?0.0:p[5],p6=iso?0.0:p[6],p7=iso?0.0:p[7],p8=iso?0.0:p[8],p9=iso?0.0:p[9];
     double csum=0.0,ssum=0.0;
     #pragma unroll
     for(int k=0;k<4;k++){
      if(k<Fold){
       double dw=iso?iso_dw:exp(minus_two_pi2*fma(cuc0[k],p4,fma(cuc1[k],p5,fma(cuc2[k],p6,fma(cuc3[k],p7,fma(cuc4[k],p8,cuc5[k]*p9))))));
       double phase=two_pi*fma(cq0[k],p0,fma(cq1[k],p1,fma(cq2[k],p2,ctsh[k])));
       double s,c;sincos(phase,&s,&c);
       csum=fma(dw,c,csum);
       ssum=fma(dw,s,ssum);
      }
     }
     double dp=p3*latWeight;
     double fc=f*csum,fs=f*ssum,gc=g*csum,gs=g*ssum;
     fr_p=fma(dp,fc-gs,fr_p);fi_p=fma(dp,fs+gc,fi_p);
     fr_m=fma(dp,fc+gs,fr_m);fi_m=fma(dp,fs-gc,fi_m);
    }
   }
   __syncthreads();
  }
 }
 if(active){
  double f2_p=fma(fr_p,fr_p,fi_p*fi_p);
  double f2_m=fma(fr_m,fr_m,fi_m*fi_m);
  double k2=scale*scale,ip,im;
  if(exti_index>=0){
   double c=ext_g[r]*exti_x;
   ip=k2*f2_p/sqrt(fma(c,f2_p,1.0));
   im=k2*f2_m/sqrt(fma(c,f2_m,1.0));
  }else{
   ip=k2*f2_p;
   im=k2*f2_m;
  }
  single_int[r]=ip;
  inv_int[r]=im;
  res_plus[r*3]=fr_p;res_plus[r*3+1]=fi_p;res_plus[r*3+2]=(1.0-flack_x)*ip+flack_x*im;
  res_minus[r*3]=fr_m;res_minus[r*3+1]=fi_m;res_minus[r*3+2]=im;
 }
}
extern "C" __global__ __launch_bounds__(64, 3) void inv_fc1_v25(
 int nr,int na,int ne,int nFold,double latWeight,double scale,double flack_x,int exti_index,double exti_x,
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms,
 const int* __restrict__ isotropic,const int* __restrict__ elements,
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry,
 const double* __restrict__ fab,double* __restrict__ res_plus,double* __restrict__ res_minus,
 double* __restrict__ single_int,double* __restrict__ inv_int)
{
 inv_fc_v25<1>(nr,na,ne,nFold,latWeight,scale,flack_x,exti_index,exti_x,refs,ext_g,atoms,isotropic,elements,scattering,reciprocal,symmetry,fab,res_plus,res_minus,single_int,inv_int);
}
extern "C" __global__ __launch_bounds__(64, 3) void inv_fc2_v25(
 int nr,int na,int ne,int nFold,double latWeight,double scale,double flack_x,int exti_index,double exti_x,
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms,
 const int* __restrict__ isotropic,const int* __restrict__ elements,
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry,
 const double* __restrict__ fab,double* __restrict__ res_plus,double* __restrict__ res_minus,
 double* __restrict__ single_int,double* __restrict__ inv_int)
{
 inv_fc_v25<2>(nr,na,ne,nFold,latWeight,scale,flack_x,exti_index,exti_x,refs,ext_g,atoms,isotropic,elements,scattering,reciprocal,symmetry,fab,res_plus,res_minus,single_int,inv_int);
}
extern "C" __global__ __launch_bounds__(64, 3) void inv_fc4_v25(
 int nr,int na,int ne,int nFold,double latWeight,double scale,double flack_x,int exti_index,double exti_x,
 const double* __restrict__ refs,const double* __restrict__ ext_g,const double* __restrict__ atoms,
 const int* __restrict__ isotropic,const int* __restrict__ elements,
 const double* __restrict__ scattering,const double* __restrict__ reciprocal,const double* __restrict__ symmetry,
 const double* __restrict__ fab,double* __restrict__ res_plus,double* __restrict__ res_minus,
 double* __restrict__ single_int,double* __restrict__ inv_int)
{
 inv_fc_v25<4>(nr,na,ne,nFold,latWeight,scale,flack_x,exti_index,exti_x,refs,ext_g,atoms,isotropic,elements,scattering,reciprocal,symmetry,fab,res_plus,res_minus,single_int,inv_int);
}
