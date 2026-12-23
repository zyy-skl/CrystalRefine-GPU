using System;
using System.IO;
using System.Linq;
using System.Text;
using System.Threading.Tasks;
using System.Collections.Generic;

namespace XtalRefine {
public sealed class WeightFit {
 public double A,B,Score;
 public static WeightFit Fit(Model m,Eval e){int total=m.Reflections.Count,n=m.RefinementReflectionCount;double correction=Math.Max(.1,1.0-(double)m.Parameters.Count/n);
   var order=new int[n];int wr=0;
   for(int i=0;i<total;i++)if(m.Reflections[i].UseForRefinement)order[wr++]=i;
   var keys=new double[n];for(int k=0;k<n;k++)keys[k]=e.Intensity[order[k]];
   Array.Sort(keys,order);
   int bins=Math.Min(10,Math.Max(1,n/50));
   double[] p=new double[n],p2=new double[n],d2=new double[n],sig2=new double[n],eEff=m.ExtinctionIndex>=0?new double[n]:null;double sd=0,sp=0,sp2=0;
   for(int k=0;k<n;k++){int i=order[k];Reflection r=m.Reflections[i];double pk=m.WeightP(r.Observed,e.Intensity[i]),pk2=pk*pk,d=r.Observed-e.Intensity[i];p[k]=pk;p2[k]=pk2;d2[k]=d*d;sig2[k]=r.Sigma*r.Sigma;if(eEff!=null)eEff[k]=Calculation.EffectiveExtinctionFactor(m,e,i);sd+=d*d;sp+=pk;sp2+=pk2;}
   double alphaScale=Math.Max(1e-12,sd/(correction*Math.Max(sp2,1e-30))*8),betaScale=Math.Max(1e-10,sd/(correction*Math.Max(sp,1e-30))*8);
   Func<double,double,double> objective=(alpha,beta)=>{double loss=0;if(eEff==null){for(int b=0;b<bins;b++){int start=b*n/bins,end=(b+1)*n/bins;double sum=0;for(int j=start;j<end;j++)sum+=d2[j]/(sig2[j]+alpha*p2[j]+beta*p[j]);double q=sum/((end-start)*correction);double v=Math.Log(Math.Max(1e-30,q));loss+=(end-start)*v*v/n;}}else{for(int b=0;b<bins;b++){int start=b*n/bins,end=(b+1)*n/bins;double sum=0;for(int j=start;j<end;j++)sum+=d2[j]/(sig2[j]+alpha*p2[j]+beta*eEff[j]*p[j]);double q=sum/((end-start)*correction);double v=Math.Log(Math.Max(1e-30,q));loss+=(end-start)*v*v/n;}}return loss;};
   double best=double.PositiveInfinity,ax=0,bx=0;
   var gridScores=new double[21*21];
   Parallel.For(0,21,i=>{
    double a=(i/20.0)*alphaScale;
    int row=i*21;
    // Evaluate three independent beta trials together. Retain the
    // original summation order and extinction multiplication order.
    if(eEff!=null){for(int j=0;j<=20;j++)gridScores[row+j]=objective(a,(j/20.0)*betaScale);return;}
    for(int k=0;k<=18;k+=3){
     double b0=k/20.0*betaScale,b1=(k+1)/20.0*betaScale,b2=(k+2)/20.0*betaScale;
     double l0=0,l1=0,l2=0;
     for(int b=0;b<bins;b++){
      int start=b*n/bins,end=(b+1)*n/bins;
      double s0=0,s1=0,s2=0;
      for(int j=start;j<end;j++){
       double d=d2[j],x=p[j],g=sig2[j]+a*p2[j];
       s0+=d/(g+b0*x);s1+=d/(g+b1*x);s2+=d/(g+b2*x);
      }
      double den=(end-start)*correction;
      double v0=Math.Log(Math.Max(1e-30,s0/den)),v1=Math.Log(Math.Max(1e-30,s1/den)),v2=Math.Log(Math.Max(1e-30,s2/den));
      l0+=(end-start)*v0*v0/n;l1+=(end-start)*v1*v1/n;l2+=(end-start)*v2*v2/n;
     }
     gridScores[row+k]=l0;gridScores[row+k+1]=l1;gridScores[row+k+2]=l2;
    }
   });
   for(int i=0;i<=20;i++)for(int j=0;j<=20;j++){double s=gridScores[i*21+j];if(s<best){best=s;ax=i/20.0;bx=j/20.0;}}
   int[] di8={-1,-1,-1,0,0,1,1,1},dj8={-1,0,1,-1,1,-1,0,1};
   var nbrScores=new double[8];
   double step=.05;
   for(int iter=0;iter<35;iter++){
    double cax=ax,cbx=bx,cstep=step;
    Parallel.For(0,8,k=>{
     double a=Math.Max(0,cax+di8[k]*cstep),b=Math.Max(0,cbx+dj8[k]*cstep);
     nbrScores[k]=objective(a*alphaScale,b*betaScale);
    });
    bool improved=false;double nx=ax,ny=bx;
    for(int k=0;k<8;k++){
     double s=nbrScores[k];
     if(s<best){best=s;nx=Math.Max(0,ax+di8[k]*step);ny=Math.Max(0,bx+dj8[k]*step);improved=true;}
    }
    ax=nx;bx=ny;if(!improved)step*=.5;if(step<1e-8)break;
   }
   double scale=m.Parameters[0].Value;
   return new WeightFit{A=Math.Sqrt(ax*alphaScale),B=bx*betaScale/(scale*scale),Score=best};
 }
}
public sealed class DensityPeak {public double X,Y,Z,Height;}
public sealed class FourierMap {
 public int Nx,Ny,Nz;
 double[] density;
 internal float[] DensityFloats;
 Gpu densityGpuSource;
 public double[] Density {
  get{if(density==null&&densityGpuSource!=null)density=densityGpuSource.ReadLastFftDoubles(Nx*Ny*Nz);return density;}
  set{density=value;densityGpuSource=null;}
 }
 public double Volume,Rms,Minimum,Maximum;public DensityPeak Hole,Peak;
 double gridMin=double.PositiveInfinity,gridMax=double.NegativeInfinity;
 // Write may still fetch Density lazily for the CCP4 header or payload.
 // The fast writer only needs managed peaks and phase coefficients.
 internal bool CanWriteWithoutDevice(bool skipCcp4){
  return skipCcp4||densityGpuSource==null||density!=null||
   (DensityFloats!=null&&!double.IsInfinity(gridMin)&&!double.IsInfinity(gridMax));
 }
 public List<DensityPeak> Peaks=new List<DensityPeak>();
 List<double[]> coefficients;
 int lazyCount;
 int[] lazyH,lazyJ,lazyL;
 double[] lazyWObs,lazyW,lazyFr,lazyFi,lazyFn2;
 internal int CoefficientCount {
  get{return coefficients!=null?coefficients.Count:(PackedGpuCoeffs!=null?PackedGpuCoeffs.Length/5:lazyCount);}
 }
 public List<double[]> Coefficients {
  get{
   if(coefficients==null){
    if(lazyCount>0&&lazyH!=null){
     const double radToDeg=180.0/Math.PI;
     var arr=new double[lazyCount][];
     for(int idx=0;idx<lazyCount;idx++){
      double fn2v=lazyFn2[idx],wv=lazyW[idx],fc=Math.Sqrt(fn2v),fo=Math.Sqrt(Math.Max(0,lazyWObs[idx]/wv)),sigma=Math.Sqrt(1/wv),delta=NoiseWeight(fn2v,sigma)*(fo-fc);
      double frv=lazyFr[idx],fiv=lazyFi[idx],scale=delta/fc;
      arr[idx]=new[]{(double)lazyH[idx],(double)lazyJ[idx],(double)lazyL[idx],scale*frv,scale*fiv,fc,fo,sigma,Math.Atan2(fiv,frv)*radToDeg};
     }
     coefficients=new List<double[]>(arr);
    }else coefficients=new List<double[]>();
   }
   return coefficients;
  }
  set{coefficients=value;}
 }
 internal double[] PackedGpuCoeffs;
 static int Power2(int x){int n=1;while(n<x)n*=2;return n;}
 static int Mod(int i,int n){i%=n;return i<0?i+n:i;}
 public static double NoiseWeight(double fcSquared,double sigmaIntensity){
   if(double.IsNaN(fcSquared)||double.IsInfinity(fcSquared)||fcSquared<0||double.IsNaN(sigmaIntensity)||double.IsInfinity(sigmaIntensity)||sigmaIntensity<0)throw new ArgumentException("Invalid Fourier-map intensity or uncertainty");
   if(fcSquared==0)return 0;if(sigmaIntensity==0)return 1;
   double r=sigmaIntensity/fcSquared;
   if(r<=.5){double a=2*r;return 1/(1+a*a);}
   double b=.5/r;return b*b/(1+b*b);
 }
 static readonly double[] MapCos24=MakeMapTrig(true),MapSin24=MakeMapTrig(false);
 static double[] MakeMapTrig(bool cosine){var a=new double[24];for(int i=0;i<24;i++){double ang=2*Math.PI*i/24.0;a[i]=cosine?Math.Cos(ang):Math.Sin(ang);}return a;}
 public static FourierMap Compute(Model m,Eval full,int count){return Compute(m,full,count,null,false);}
 public static FourierMap Compute(Model m,Eval full,int count,Gpu gpu,bool skipFloatRead=false){
   var map=new FourierMap();double[] saved=m.Scattering;int ne=m.Elements.Count,nrAll=m.Reflections.Count;
   var normal=new double[saved.Length];
   var fpArr=new double[ne];for(int a=0;a<ne;a++)fpArr[a]=m.Elements[a].Fp;
   if(nrAll>=2048){
    Parallel.For(0,nrAll,r=>{
     int ro=r*ne*2;
     for(int a=0;a<ne;a++){normal[ro+a*2]=saved[ro+a*2]-fpArr[a];}
    });
   }else{
    for(int r=0;r<nrAll;r++){int ro=r*ne*2;for(int a=0;a<ne;a++){normal[ro+a*2]=saved[ro+a*2]-fpArr[a];}}
   }
   Eval f0;try{m.Scattering=normal;f0=gpu==null?Calculation.CpuSingle(m,false):gpu.EvaluateSingle(m,false);}finally{m.Scattering=saved;}
   int nsAll=m.Symmetry.Count;
   var uniqueOps=new List<SymOp>(nsAll);
   for(int i=0;i<nsAll;i++){
    SymOp cand=m.Symmetry[i];
    bool dup=false;
    for(int j=0;j<uniqueOps.Count;j++){
     int[] rj=uniqueOps[j].R,rc=cand.R;
     bool eqPos=true,eqNeg=true;
     for(int k=0;k<9;k++){if(rj[k]!=rc[k])eqPos=false;if(rj[k]!=-rc[k])eqNeg=false;}
     if(eqPos||eqNeg){dup=true;break;}
    }
    if(!dup)uniqueOps.Add(cand);
   }
   int ns=uniqueOps.Count;
   var uRot=new int[ns*9];var uTr=new int[ns*3];
   for(int oi=0;oi<ns;oi++){
    Array.Copy(uniqueOps[oi].R,0,uRot,oi*9,9);
    Array.Copy(uniqueOps[oi].T,0,uTr,oi*3,3);
   }
   double k2=m.Parameters[0].Value*m.Parameters[0].Value;
   int mh=0,mk=0,ml=0,gCount=0;
   int[] gh,gj,gl;
   double[] gWObs,gW,gFr,gFi,gFn2;
   if(m.Centric&&m.Merge>=2&&nrAll>=1024){
    int rChunk=Math.Max(256,(nrAll+15)/16),nRChunks=(nrAll+rChunk-1)/rChunk;
    var cH=new int[nRChunks][];var cJ=new int[nRChunks][];var cL=new int[nRChunks][];
    var cWObs=new double[nRChunks][];var cW=new double[nRChunks][];
    var cFr=new double[nRChunks][];var cFi=new double[nRChunks][];var cFn2=new double[nRChunks][];
    var cCnt=new int[nRChunks];
    Parallel.For(0,nRChunks,ci=>{
     int r0=ci*rChunk,r1=Math.Min(nrAll,r0+rChunk),cap=(r1-r0)*ns;
     var lh=new int[cap];var lj=new int[cap];var ll=new int[cap];
     var lwObs=new double[cap];var lw=new double[cap];
     var lfr=new double[cap];var lfi=new double[cap];var lfn2=new double[cap];
     var seen=new long[ns];
     int lc=0;
     for(int r=r0;r<r1;r++){
      Reflection q=m.Reflections[r];if(!q.UseForRefinement)continue;
      double rRe=f0.Real[r],rIm=f0.Imag[r];
      double fn2=rRe*rRe+rIm*rIm,ff2=full.Intensity[r]/k2;if(fn2<1e-20||ff2<1e-20)continue;
      double ratio=fn2/ff2,obs=q.Observed/k2*ratio,sig=q.Sigma/k2*ratio,w=1/(sig*sig),wObs=w*obs;
      int seenCount=0,qH=q.H,qK=q.K,qL=q.L;
      for(int oi=0;oi<ns;oi++){
       int ro=oi*9;
       int h=uRot[ro]*qH+uRot[ro+3]*qK+uRot[ro+6]*qL;
       int j=uRot[ro+1]*qH+uRot[ro+4]*qK+uRot[ro+7]*qL;
       int l=uRot[ro+2]*qH+uRot[ro+5]*qK+uRot[ro+8]*qL;
       int sign=h<0||(h==0&&j<0)||(h==0&&j==0&&l<0)?-1:1;
       h*=sign;j*=sign;l*=sign;
       long key=(((long)(uint)(h+32768))<<32)|(((long)(uint)(j+32768))<<16)|(long)(uint)(l+32768);
       bool dup=false;for(int s=0;s<seenCount;s++)if(seen[s]==key){dup=true;break;}
       if(dup)continue;
       seen[seenCount++]=key;
       int to=oi*3;
       int m24=(qH*uTr[to]+qK*uTr[to+1]+qL*uTr[to+2])%24;if(m24<0)m24+=24;
       double c=MapCos24[m24],sn=-MapSin24[m24];
       lh[lc]=h;lj[lc]=j;ll[lc]=l;
       lwObs[lc]=wObs;lw[lc]=w;
       lfr[lc]=rRe*c-rIm*sn;lfi[lc]=(rRe*sn+rIm*c)*sign;lfn2[lc]=fn2;
       lc++;
      }
     }
     cH[ci]=lh;cJ[ci]=lj;cL[ci]=ll;cWObs[ci]=lwObs;cW[ci]=lw;cFr[ci]=lfr;cFi[ci]=lfi;cFn2[ci]=lfn2;cCnt[ci]=lc;
    });
    var cOff=new int[nRChunks];
    for(int ci=0;ci<nRChunks;ci++){cOff[ci]=gCount;gCount+=cCnt[ci];}
    gh=new int[gCount];gj=new int[gCount];gl=new int[gCount];
    gWObs=new double[gCount];gW=new double[gCount];gFr=new double[gCount];gFi=new double[gCount];gFn2=new double[gCount];
    Parallel.For(0,nRChunks,ci=>{
     int n=cCnt[ci],off=cOff[ci];
     if(n>0){
      Array.Copy(cH[ci],0,gh,off,n);Array.Copy(cJ[ci],0,gj,off,n);Array.Copy(cL[ci],0,gl,off,n);
      Array.Copy(cWObs[ci],0,gWObs,off,n);Array.Copy(cW[ci],0,gW,off,n);
      Array.Copy(cFr[ci],0,gFr,off,n);Array.Copy(cFi[ci],0,gFi,off,n);Array.Copy(cFn2[ci],0,gFn2,off,n);
     }
    });
   }else{
    int estCap=Math.Max(64,nrAll*ns);
    int hashPow=64;while(hashPow<estCap*2)hashPow<<=1;
    int hashMask=hashPow-1;
    var buckets=new int[hashPow];
    for(int i=0;i<hashPow;i++)buckets[i]=-1;
    int arrCap=Math.Max(64,nrAll*ns+16);
    var gKeys=new long[arrCap];
    var gNext=new int[arrCap];
    gh=new int[arrCap];gj=new int[arrCap];gl=new int[arrCap];
    gWObs=new double[arrCap];gW=new double[arrCap];
    gFr=new double[arrCap];gFi=new double[arrCap];gFn2=new double[arrCap];
    var seenOps=new long[ns];
    for(int r=0;r<nrAll;r++){
      Reflection q=m.Reflections[r];if(!q.UseForRefinement)continue;
      double rRe=f0.Real[r],rIm=f0.Imag[r];
      double fn2=rRe*rRe+rIm*rIm,ff2=full.Intensity[r]/k2;if(fn2<1e-20||ff2<1e-20)continue;
      double ratio=fn2/ff2,obs=q.Observed/k2*ratio,sig=q.Sigma/k2*ratio,w=1/(sig*sig),wObs=w*obs;
      int seenCount=0,qH=q.H,qK=q.K,qL=q.L;
      for(int oi=0;oi<ns;oi++){
       int ro=oi*9;
       int h=uRot[ro]*qH+uRot[ro+3]*qK+uRot[ro+6]*qL;
       int j=uRot[ro+1]*qH+uRot[ro+4]*qK+uRot[ro+7]*qL;
       int l=uRot[ro+2]*qH+uRot[ro+5]*qK+uRot[ro+8]*qL;
       int sign=h<0||(h==0&&j<0)||(h==0&&j==0&&l<0)?-1:1;
       h*=sign;j*=sign;l*=sign;
       long key=(((long)(uint)(h+32768))<<32)|(((long)(uint)(j+32768))<<16)|(long)(uint)(l+32768);
       bool dup=false;for(int s=0;s<seenCount;s++)if(seenOps[s]==key){dup=true;break;}
       if(dup)continue;
       seenOps[seenCount++]=key;
       // Mix all three packed Miller indices. Low-bit masks alone
       // cluster many reflections with similar l into the same chain.
       int bIdx=unchecked((int)(((ulong)key*11400714819323198485UL)>>32))&hashMask;
       int idx=buckets[bIdx];
       while(idx>=0&&gKeys[idx]!=key)idx=gNext[idx];
       if(idx<0){
        if(gCount==arrCap){
         arrCap*=2;
         Array.Resize(ref gKeys,arrCap);Array.Resize(ref gNext,arrCap);
         Array.Resize(ref gh,arrCap);Array.Resize(ref gj,arrCap);Array.Resize(ref gl,arrCap);
         Array.Resize(ref gWObs,arrCap);Array.Resize(ref gW,arrCap);
         Array.Resize(ref gFr,arrCap);Array.Resize(ref gFi,arrCap);Array.Resize(ref gFn2,arrCap);
        }
        idx=gCount++;
        int to=oi*3;
        int m24=(qH*uTr[to]+qK*uTr[to+1]+qL*uTr[to+2])%24;if(m24<0)m24+=24;
        double c=MapCos24[m24],sn=-MapSin24[m24];
        gKeys[idx]=key;gNext[idx]=buckets[bIdx];buckets[bIdx]=idx;
        gh[idx]=h;gj[idx]=j;gl[idx]=l;
        gWObs[idx]=wObs;gW[idx]=w;gFr[idx]=rRe*c-rIm*sn;gFi[idx]=(rRe*sn+rIm*c)*sign;gFn2[idx]=fn2;
       }else{
        gWObs[idx]+=wObs;gW[idx]+=w;
       }
      }
    }
   }
   var gpuPacked=new double[gCount*5];
   if(gCount>=2048){
    int chunk=Math.Max(512,(gCount+15)/16),nChunks=(gCount+chunk-1)/chunk;
    var locMh=new int[nChunks];var locMk=new int[nChunks];var locMl=new int[nChunks];
    Parallel.For(0,nChunks,ci=>{
     int s0=ci*chunk,s1=Math.Min(gCount,s0+chunk),lmh=0,lmk=0,lml=0;
     for(int idx=s0;idx<s1;idx++){
      double fn2v=gFn2[idx],wv=gW[idx],fc=Math.Sqrt(fn2v),fo=Math.Sqrt(Math.Max(0,gWObs[idx]/wv)),sigma=Math.Sqrt(1/wv),delta=NoiseWeight(fn2v,sigma)*(fo-fc);
      int hi=gh[idx],ji=gj[idx],li=gl[idx];
      int ah=hi>=0?hi:-hi,ak=ji>=0?ji:-ji,al=li>=0?li:-li;
      if(ah>lmh)lmh=ah;if(ak>lmk)lmk=ak;if(al>lml)lml=al;
      double scale=delta/fc;
      int po=idx*5;
      gpuPacked[po]=hi;gpuPacked[po+1]=ji;gpuPacked[po+2]=li;gpuPacked[po+3]=scale*gFr[idx];gpuPacked[po+4]=scale*gFi[idx];
     }
     locMh[ci]=lmh;locMk[ci]=lmk;locMl[ci]=lml;
    });
    for(int ci=0;ci<nChunks;ci++){if(locMh[ci]>mh)mh=locMh[ci];if(locMk[ci]>mk)mk=locMk[ci];if(locMl[ci]>ml)ml=locMl[ci];}
   }else{
    for(int idx=0;idx<gCount;idx++){
     double fn2v=gFn2[idx],wv=gW[idx],fc=Math.Sqrt(fn2v),fo=Math.Sqrt(Math.Max(0,gWObs[idx]/wv)),sigma=Math.Sqrt(1/wv),delta=NoiseWeight(fn2v,sigma)*(fo-fc);
     int hi=gh[idx],ji=gj[idx],li=gl[idx];
     int ah=hi>=0?hi:-hi,ak=ji>=0?ji:-ji,al=li>=0?li:-li;
     if(ah>mh)mh=ah;if(ak>mk)mk=ak;if(al>ml)ml=al;
     double scale=delta/fc;
     int po=idx*5;
     gpuPacked[po]=hi;gpuPacked[po+1]=ji;gpuPacked[po+2]=li;gpuPacked[po+3]=scale*gFr[idx];gpuPacked[po+4]=scale*gFi[idx];
    }
   }
   map.lazyCount=gCount;
   map.lazyH=gh;map.lazyJ=gj;map.lazyL=gl;
   map.lazyWObs=gWObs;map.lazyW=gW;map.lazyFr=gFr;map.lazyFi=gFi;map.lazyFn2=gFn2;
   map.PackedGpuCoeffs=gpuPacked;
   int fineX=Math.Min((int)Math.Ceiling(m.Cell[1]/.15),Math.Max(128,3*mh+2));
   int fineY=Math.Min((int)Math.Ceiling(m.Cell[2]/.15),Math.Max(128,3*mk+2));
   int fineZ=Math.Min((int)Math.Ceiling(m.Cell[3]/.15),Math.Max(128,3*ml+2));
   map.Nx=Power2(Math.Max(m.MapMinimum[0],Math.Max(2*mh+2,fineX)));
   map.Ny=Power2(Math.Max(m.MapMinimum[1],Math.Max(2*mk+2,fineY)));
   map.Nz=Power2(Math.Max(m.MapMinimum[2],Math.Max(2*ml+2,fineZ)));
   if((long)map.Nx*map.Ny*map.Nz>16777216)throw new Exception("Fourier map exceeds 16 million grid points; reduce cell or resolution");
   int total=map.Nx*map.Ny*map.Nz;
   double[] g0=m.Metric;map.Volume=Math.Sqrt(g0[0]*g0[1]*g0[2]+2*g0[3]*g0[4]*g0[5]-g0[0]*g0[5]*g0[5]-g0[1]*g0[4]*g0[4]-g0[2]*g0[3]*g0[3]);
   double invVol=1.0/map.Volume;
   int maxi=0,mini=0;
   List<DensityPeak> candidates;
   if(gpu!=null&&map.Nx<=1024&&map.Ny<=1024&&map.Nz<=1024){
    gpu.ComputeDensityFftFast(map,invVol,true,out map.DensityFloats,out map.gridMin,out mini,out map.gridMax,out maxi,out map.Rms,out candidates,skipFloatRead);
    map.density=null;map.densityGpuSource=gpu;
    map.Minimum=map.gridMin;map.Maximum=map.gridMax;
   }else{
    var re=new double[total];var im=new double[total];
    foreach(double[] c in map.Coefficients){int a=map.Index((int)c[0],(int)c[1],(int)c[2]),b=map.Index(-(int)c[0],-(int)c[1],-(int)c[2]);re[a]=c[3];im[a]=c[4];re[b]=c[3];im[b]=-c[4];}
    Transform3(re,im,map.Nx,map.Ny,map.Nz);
    map.Density=re;
    int nx=map.Nx,ny=map.Ny,nz=map.Nz,nxy=nx*ny;
    var sliceSq=new double[nz];var sliceMax=new double[nz];var sliceMin=new double[nz];
    var sliceMaxIdx=new int[nz];var sliceMinIdx=new int[nz];
    Parallel.For(0,nz,z=>{
     int zBase=z*nxy;double lSq=0,lMax=double.NegativeInfinity,lMin=double.PositiveInfinity;int lMaxI=zBase,lMinI=zBase;
     for(int i=zBase,end=zBase+nxy;i<end;i++){
      double v=re[i]*invVol;
      re[i]=v;
      lSq+=v*v;
      if(v>lMax){lMax=v;lMaxI=i;}
      if(v<lMin){lMin=v;lMinI=i;}
     }
     sliceSq[z]=lSq;sliceMax[z]=lMax;sliceMin[z]=lMin;sliceMaxIdx[z]=lMaxI;sliceMinIdx[z]=lMinI;
    });
    map.Minimum=double.PositiveInfinity;map.Maximum=double.NegativeInfinity;double sq=0;
    for(int z=0;z<nz;z++){
     sq+=sliceSq[z];
     if(sliceMax[z]>map.Maximum){map.Maximum=sliceMax[z];maxi=sliceMaxIdx[z];}
     if(sliceMin[z]<map.Minimum){map.Minimum=sliceMin[z];mini=sliceMinIdx[z];}
    }
    map.gridMin=map.Minimum;map.gridMax=map.Maximum;
    map.Rms=Math.Sqrt(sq/total);
    candidates=map.GridExtrema(re);
   }
   map.ResolveExtrema(m,gpu,candidates,maxi,mini,count);
   return map;
 }

 // CPU FFT and the exceptional CUDA candidate-buffer overflow path both
 // inspect the complete periodic double-precision grid, including holes.
 internal List<DensityPeak> GridExtrema(double[] re){
   int nx=Nx,ny=Ny,nz=Nz,nxy=nx*ny;
   var slicePeaks=new List<DensityPeak>[nz];
   Parallel.For(0,nz,z=>{
    var local=new List<DensityPeak>();
    int zPrev=(z==0?nz-1:z-1)*nxy,zCur=z*nxy,zNext=(z==nz-1?0:z+1)*nxy;
    for(int y=0;y<ny;y++){
     int yPrev=(y==0?ny-1:y-1)*nx,yCur=y*nx,yNext=(y==ny-1?0:y+1)*nx;
     for(int x=0;x<nx;x++){
      double v=re[zCur+yCur+x];
      if(v==0)continue;
      int xPrev=x==0?nx-1:x-1,xNext=x==nx-1?0:x+1;
      bool high=v>0;
      if(high ? (re[zCur+yCur+xPrev]>=v||re[zCur+yCur+xNext]>=v||
                 re[zCur+yPrev+x]>=v||re[zCur+yNext+x]>=v||
                 re[zPrev+yCur+x]>=v||re[zNext+yCur+x]>=v)
              : (re[zCur+yCur+xPrev]<=v||re[zCur+yCur+xNext]<=v||
                 re[zCur+yPrev+x]<=v||re[zCur+yNext+x]<=v||
                 re[zPrev+yCur+x]<=v||re[zNext+yCur+x]<=v))continue;
      bool keep=true;
      for(int dz=-1;dz<=1&&keep;dz++)for(int dy=-1;dy<=1&&keep;dy++){
       if(dz==0&&dy==0)continue;
       int row=(dz<0?zPrev:dz==0?zCur:zNext)+(dy<0?yPrev:dy==0?yCur:yNext);
       if(high ? (re[row+xPrev]>=v||re[row+xNext]>=v||(dy!=0&&dz!=0&&re[row+x]>=v))
               : (re[row+xPrev]<=v||re[row+xNext]<=v||(dy!=0&&dz!=0&&re[row+x]<=v)))keep=false;
      }
      if(keep)local.Add(new DensityPeak{X=(double)x/nx,Y=(double)y/ny,Z=(double)z/nz,Height=v});
     }
    }
    slicePeaks[z]=local;
   });
   var candidates=new List<DensityPeak>(slicePeaks.Sum(s=>s.Count));
   foreach(var slice in slicePeaks)candidates.AddRange(slice);
   return candidates;
 }

 // Break exact ties in grid traversal order, independent of CUDA block order.
 static int StrongestFirst(DensityPeak a,DensityPeak b){
   int order=Math.Abs(b.Height).CompareTo(Math.Abs(a.Height));
   if(order==0)order=a.Z.CompareTo(b.Z);
   if(order==0)order=a.Y.CompareTo(b.Y);
   if(order==0)order=a.X.CompareTo(b.X);
   return order==0?b.Height.CompareTo(a.Height):order;
 }

 static readonly IComparer<DensityPeak> GridOrder=Comparer<DensityPeak>.Create((a,b)=>{
   int order=a.Z.CompareTo(b.Z);
   if(order==0)order=a.Y.CompareTo(b.Y);
   return order==0?a.X.CompareTo(b.X):order;
 });

 // Keep independent pools for maxima and minima. A crowded neighbourhood
 // may collapse to one entry in the final 0.45 A exclusion pass. Retain the
 // original seeds and allow extra, more widely spaced candidates in that case.
 sealed class ExtremumSeeds {
   public const int Nominal=128;
   readonly SymmetryPeakSpatialSet orbit,spread;
   int used,limit=Nominal;
   public ExtremumSeeds(Model m,int candidateCount){
    if(m.Symmetry.Count>1)orbit=new SymmetryPeakSpatialSet(m,0.0324,Nominal);
    if(candidateCount>Nominal)spread=new SymmetryPeakSpatialSet(m,0.2025,Nominal);
   }
   public bool Full{get{return used>=limit;}}
   public bool Accept(DensityPeak p){
    if(Full)return false;
    if(orbit!=null){
     if(orbit.HasClose(p))return false; // 0.18 A, same sign
     orbit.AddOrbit(p);
    }
    if(spread!=null&&limit<2*Nominal){
     if(spread.HasClose(p))limit++;
     else spread.AddOrbit(p);
    }
    used++;
    return true;
   }
 }

 int GridIndex(DensityPeak p){return ((int)(p.Z*Nz)*Ny+(int)(p.Y*Ny))*Nx+(int)(p.X*Nx);}

 void ResolveExtrema(Model m,Gpu gpu,List<DensityPeak> candidates,int maxi,int mini,int count){
   // Bound direct Fourier work independently of the requested Q count (0..100)
   // and the sign of FMAP. Always search both ends, including with --peaks 0.
   candidates.Sort(StrongestFirst);
   var starts=new List<DensityPeak>(2+Math.Min(candidates.Count,2*ExtremumSeeds.Nominal));
   var positive=new ExtremumSeeds(m,candidates.Count);
   var negative=new ExtremumSeeds(m,candidates.Count);
   bool haveMax=false,haveMin=false;
   int end=0;
   for(int i=0;i<candidates.Count;i++){
    // Resolve FFT roundoff ties by grid order BEFORE limiting the seed pool.
    // Anchor each group to its largest member to avoid a non-transitive sort.
    // Never round refined heights or the values used for final ranking.
    if(i==end){
     double limit=Math.Abs(candidates[i].Height)*(1-1e-12);
     end=i+1;
     while(end<candidates.Count&&Math.Abs(candidates[end].Height)>=limit)end++;
     if(end>i+1)candidates.Sort(i,end-i,GridOrder);
    }
    DensityPeak p=candidates[i];
    if(!(p.Height>0?positive:negative).Accept(p))continue;
    int index=GridIndex(p);
    if(index==maxi)haveMax=true;
    if(index==mini)haveMin=true;
    starts.Add(p);
    if(positive.Full&&negative.Full)break;
   }
   // Include a strict grid winner even if a numerical tie displaced it from
   // its orbit or quota. A flat grid seed remains eligible for the extrema
   // report only. Do not manufacture a Q record for a plateau.
   Peak=FromIndex(maxi);Peak.Height=gridMax;
   Hole=FromIndex(mini);Hole.Height=gridMin;
   if(!haveMax&&candidates.Exists(p=>GridIndex(p)==maxi)){starts.Add(Peak);haveMax=true;}
   if(!haveMin&&candidates.Exists(p=>GridIndex(p)==mini)){starts.Add(Hole);haveMin=true;}
   int listed=starts.Count;
   if(!haveMax)starts.Add(Peak);
   if(!haveMin)starts.Add(Hole);
   DensityPeak[] refined;
   if(gpu!=null)refined=gpu.RefinePeaks(this,starts);
   else{
    refined=new DensityPeak[starts.Count];
    Parallel.For(0,starts.Count,i=>{refined[i]=Refine(starts[i]);});
   }
   for(int i=0;i<refined.Length;i++){
    DensityPeak p=refined[i],start=starts[i];
    // A poorly conditioned Newton step can move towards a saddle. Never
    // accept a weaker extremum or a sign flip in place of an actual sample.
    if(double.IsNaN(p.Height)||double.IsInfinity(p.Height)||
       (start.Height>0?p.Height<start.Height:p.Height>start.Height))p=refined[i]=start;
    if(p.Height>Peak.Height)Peak=p;
    if(p.Height<Hole.Height)Hole=p;
   }
   Maximum=Peak.Height;
   Minimum=Hole.Height;
   if(count<=0)return;
   // Refined heights can reverse the grid ranking. Retain the strongest member
   // of each symmetry orbit after refinement, then truncate the displayed list.
   Array.Sort(refined,0,listed,Comparer<DensityPeak>.Create(StrongestFirst));
   var postSet=new SymmetryPeakSpatialSet(m,0.2025,count); // 0.45 A
   for(int i=0;i<listed&&Peaks.Count<count;i++){
    DensityPeak p=refined[i];
    if(!m.SignedDifferencePeaks&&p.Height<=0)continue;
    if(postSet.HasClose(p))continue;
    postSet.AddOrbit(p);
    Peaks.Add(p);
   }
 }
 int Index(int x,int y,int z){return (Mod(z,Nz)*Ny+Mod(y,Ny))*Nx+Mod(x,Nx);}
 DensityPeak FromIndex(int i){return new DensityPeak{X=(double)(i%Nx)/Nx,Y=(double)((i/Nx)%Ny)/Ny,Z=(double)(i/(Nx*Ny))/Nz};}
 public double At(double x,double y,double z){double sum=0;foreach(var c in Coefficients){double phase=2*Math.PI*(c[0]*x+c[1]*y+c[2]*z);sum+=2*(c[3]*Math.Cos(phase)+c[4]*Math.Sin(phase));}return sum/Volume;}
 DensityPeak Refine(DensityPeak start){double x=start.X,y=start.Y,z=start.Z;for(int it=0;it<8;it++){double g0=0,g1=0,g2=0,h0=0,h1=0,h2=0,h3=0,h4=0,h5=0;foreach(var c in Coefficients){double ch=c[0],ck=c[1],cl=c[2],cre=c[3],cim=c[4],ph=2*Math.PI*(ch*x+ck*y+cl*z),s=Math.Sin(ph),co=Math.Cos(ph),v=cre*co+cim*s,d=4*Math.PI*(-cre*s+cim*co),dd=-8*Math.PI*Math.PI*v;g0+=d*ch;g1+=d*ck;g2+=d*cl;h0+=dd*ch*ch;h1+=dd*ck*ck;h2+=dd*cl*cl;h3+=dd*ch*ck;h4+=dd*ch*cl;h5+=dd*ck*cl;}
     double det=h0*h1*h2+2*h3*h4*h5-h0*h5*h5-h1*h4*h4-h2*h3*h3;if(Math.Abs(det)<1e-20)break;
     double dx=-((h1*h2-h5*h5)*g0+(h4*h5-h3*h2)*g1+(h3*h5-h4*h1)*g2)/det;
     double dy=-((h4*h5-h3*h2)*g0+(h0*h2-h4*h4)*g1+(h3*h4-h0*h5)*g2)/det;
     double dz=-((h3*h5-h4*h1)*g0+(h3*h4-h0*h5)*g1+(h0*h1-h3*h3)*g2)/det;
     if(Math.Abs(dx)>1.5/Nx||Math.Abs(dy)>1.5/Ny||Math.Abs(dz)>1.5/Nz)break;x+=dx;y+=dy;z+=dz;if(Math.Abs(dx)+Math.Abs(dy)+Math.Abs(dz)<1e-9)break;
   }x-=Math.Floor(x);y-=Math.Floor(y);z-=Math.Floor(z);return new DensityPeak{X=x,Y=y,Z=z,Height=At(x,y,z)};
 }
 sealed class SymmetryPeakSpatialSet {
  readonly Model model;
  readonly double[] met;
  readonly double cut2,maxFx,maxFy,maxFz;
  readonly int radX,radY,radZ;
  readonly int[] buckets;
  double[] vxArr,vyArr,vzArr;
  int[] nextArr;
  int count;
  public SymmetryPeakSpatialSet(Model m,double c2,int expectedOrbits){
   model=m;met=m.Metric;cut2=c2;
   double cut=Math.Sqrt(c2);
   maxFx=cut*m.Reciprocal[0]+1e-8;
   maxFy=cut*m.Reciprocal[1]+1e-8;
   maxFz=cut*m.Reciprocal[2]+1e-8;
   radX=Math.Min(8,(int)Math.Ceiling(maxFx*16.0+1e-6));
   radY=Math.Min(8,(int)Math.Ceiling(maxFy*16.0+1e-6));
   radZ=Math.Min(8,(int)Math.Ceiling(maxFz*16.0+1e-6));
   buckets=new int[4096];
   for(int i=0;i<4096;i++)buckets[i]=-1;
   int cap=Math.Max(64,expectedOrbits*Math.Min(48,m.Symmetry.Count));
   vxArr=new double[cap];vyArr=new double[cap];vzArr=new double[cap];nextArr=new int[cap];
  }
  public bool HasClose(DensityPeak p){
   if(count==0)return false;
   double px=p.X-Math.Floor(p.X),py=p.Y-Math.Floor(p.Y),pz=p.Z-Math.Floor(p.Z);
   if(px>=1.0)px=0.0;if(py>=1.0)py=0.0;if(pz>=1.0)pz=0.0;
   int bx0=((int)(px*16.0))&15,by0=((int)(py*16.0))&15,bz0=((int)(pz*16.0))&15;
   int zLo=radZ>=8?0:-radZ,zHi=radZ>=8?15:radZ;
   int yLo=radY>=8?0:-radY,yHi=radY>=8?15:radY;
   int xLo=radX>=8?0:-radX,xHi=radX>=8?15:radX;
   for(int dzB=zLo;dzB<=zHi;dzB++){
    int bz=radZ>=8?dzB:((bz0+dzB)&15);
    int zOff=bz<<8;
    for(int dyB=yLo;dyB<=yHi;dyB++){
     int by=radY>=8?dyB:((by0+dyB)&15);
     int yzOff=zOff|(by<<4);
     for(int dxB=xLo;dxB<=xHi;dxB++){
      int bx=radX>=8?dxB:((bx0+dxB)&15);
      for(int idx=buckets[yzOff|bx];idx>=0;idx=nextArr[idx]){
       double dx=px-vxArr[idx];dx-=Math.Round(dx);if(Math.Abs(dx)>maxFx)continue;
       double dy=py-vyArr[idx];dy-=Math.Round(dy);if(Math.Abs(dy)>maxFy)continue;
       double dz=pz-vzArr[idx];dz-=Math.Round(dz);if(Math.Abs(dz)>maxFz)continue;
       if(Model.Quadratic(met,dx,dy,dz)<cut2)return true;
      }
     }
    }
   }
   return false;
  }
  public void AddOrbit(DensityPeak q){
   int ns=model.Symmetry.Count;
   double qx=q.X,qy=q.Y,qz=q.Z;
   for(int oi=0;oi<ns;oi++){
    SymOp op=model.Symmetry[oi];int[] r=op.R,t=op.T;
    double vx=r[0]*qx+r[1]*qy+r[2]*qz+t[0]/24.0;
    double vy=r[3]*qx+r[4]*qy+r[5]*qz+t[1]/24.0;
    double vz=r[6]*qx+r[7]*qy+r[8]*qz+t[2]/24.0;
    vx-=Math.Floor(vx);if(vx>=1.0)vx=0.0;
    vy-=Math.Floor(vy);if(vy>=1.0)vy=0.0;
    vz-=Math.Floor(vz);if(vz>=1.0)vz=0.0;
    int cell=((((int)(vz*16.0))&15)<<8)|((((int)(vy*16.0))&15)<<4)|(((int)(vx*16.0))&15);
    bool dup=false;
    for(int idx=buckets[cell];idx>=0;idx=nextArr[idx]){
     if(Math.Abs(vx-vxArr[idx])<1e-7&&Math.Abs(vy-vyArr[idx])<1e-7&&Math.Abs(vz-vzArr[idx])<1e-7){dup=true;break;}
    }
    if(dup)continue;
    if(count==vxArr.Length){
     int nc=count*2;
     Array.Resize(ref vxArr,nc);Array.Resize(ref vyArr,nc);Array.Resize(ref vzArr,nc);Array.Resize(ref nextArr,nc);
    }
    vxArr[count]=vx;vyArr[count]=vy;vzArr[count]=vz;
    nextArr[count]=buckets[cell];buckets[cell]=count;
    count++;
   }
  }
 }
 sealed class FftPlan {
  public int[] Rev;public double[][] Wr,Wi;
  public static FftPlan Create(int n){
   var rev=new int[n];
   for(int i=1,j=0;i<n;i++){int bit=n>>1;for(;(j&bit)!=0;bit>>=1)j^=bit;j^=bit;rev[i]=j;}
   int stages=0;for(int len=2;len<=n;len*=2)stages++;
   var wr=new double[stages][];var wi=new double[stages][];
   int st=0;
   for(int len=2;len<=n;len*=2,st++){
    int half=len/2;wr[st]=new double[half];wi[st]=new double[half];
    double angle=-2*Math.PI/len,wrc=Math.Cos(angle),wic=Math.Sin(angle),ar=1,ai=0;
    for(int j=0;j<half;j++){wr[st][j]=ar;wi[st][j]=ai;double nr=ar*wrc-ai*wic;ai=ar*wic+ai*wrc;ar=nr;}
   }
   return new FftPlan{Rev=rev,Wr=wr,Wi=wi};
  }
 }
 public static void Fft(double[] re,double[] im){
  int n=re.Length;
  for(int i=1,j=0;i<n;i++){int bit=n>>1;for(;(j&bit)!=0;bit>>=1)j^=bit;j^=bit;if(i<j){double t=re[i];re[i]=re[j];re[j]=t;t=im[i];im[i]=im[j];im[j]=t;}}
  for(int len=2;len<=n;len*=2){double angle=-2*Math.PI/len,wr=Math.Cos(angle),wi=Math.Sin(angle);for(int i=0;i<n;i+=len){double ar=1,ai=0;for(int j=0;j<len/2;j++){int a=i+j,b=a+len/2;double tr=ar*re[b]-ai*im[b],ti=ar*im[b]+ai*re[b];re[b]=re[a]-tr;im[b]=im[a]-ti;re[a]+=tr;im[a]+=ti;double nr=ar*wr-ai*wi;ai=ar*wi+ai*wr;ar=nr;}}}
 }
 static void FftWithPlan(double[] re,double[] im,FftPlan plan){
  int n=re.Length;int[] rev=plan.Rev;
  for(int i=1;i<n;i++){int j=rev[i];if(i<j){double t=re[i];re[i]=re[j];re[j]=t;t=im[i];im[i]=im[j];im[j]=t;}}
  int st=0;
  for(int len=2;len<=n;len*=2,st++){
   int half=len>>1;double[] twr=plan.Wr[st],twi=plan.Wi[st];
   for(int i=0;i<n;i+=len){
    for(int j=0;j<half;j++){
     int a=i+j,b=a+half;
     double ar=twr[j],ai=twi[j],rb=re[b],ib=im[b];
     double tr=ar*rb-ai*ib,ti=ar*ib+ai*rb;
     re[b]=re[a]-tr;im[b]=im[a]-ti;re[a]+=tr;im[a]+=ti;
    }
   }
  }
 }
 static void Transform3(double[] re,double[] im,int nx,int ny,int nz){
  for(int axis=0;axis<3;axis++){
   int n=axis==0?nx:axis==1?ny:nz,lines=re.Length/n;
   FftPlan plan=FftPlan.Create(n);
   int stride=axis==0?1:axis==1?nx:nx*ny;
   int chunk=Math.Max(16,(lines+23)/24);
   int numChunks=(lines+chunk-1)/chunk;
   Parallel.For(0,numChunks,ci=>{
    double[] r=new double[n],q=new double[n];
    int l0=ci*chunk,l1=Math.Min(lines,l0+chunk);
    for(int line=l0;line<l1;line++){
     int start=axis==0?line*nx:axis==1?(line/nx)*nx*ny+line%nx:line;
     bool nonZero=false;
     for(int j=0;j<n;j++){
      int idx=start+j*stride;double rv=re[idx],iv=im[idx];
      r[j]=rv;q[j]=iv;if(rv!=0||iv!=0)nonZero=true;
     }
     if(!nonZero)continue;
     FftWithPlan(r,q,plan);
     for(int j=0;j<n;j++){int idx=start+j*stride;re[idx]=r[j];im[idx]=q[j];}
    }
   });
  }
 }
 public void Write(string stem,Model m,bool skipCcp4=false){
   var csv=new StringBuilder("label,x,y,z,density_e_per_A3\n");
   csv.AppendLine(string.Format(Model.CI,"maximum,{0:G14},{1:G14},{2:G14},{3:G14}",Peak.X,Peak.Y,Peak.Z,Maximum));
   csv.AppendLine(string.Format(Model.CI,"minimum,{0:G14},{1:G14},{2:G14},{3:G14}",Hole.X,Hole.Y,Hole.Z,Minimum));
   int k=0;foreach(var p in Peaks)csv.AppendLine(string.Format(Model.CI,"Q{0},{1:G14},{2:G14},{3:G14},{4:G14}",++k,p.X,p.Y,p.Z,p.Height));
   File.WriteAllText(stem+".peaks.csv",csv.ToString());
   if(skipCcp4)return;
   byte[] header=new byte[1024];Action<int,int> putI=(o,v)=>Array.Copy(BitConverter.GetBytes(v),0,header,o,4);Action<int,double> putF=(o,v)=>Array.Copy(BitConverter.GetBytes((float)v),0,header,o,4);
   putI(0,Nx);putI(4,Ny);putI(8,Nz);putI(12,2);putI(28,Nx);putI(32,Ny);putI(36,Nz);for(int i=0;i<6;i++)putF(40+4*i,m.Cell[i+1]);putI(64,1);putI(68,2);putI(72,3);
   double minVal=!double.IsInfinity(gridMin)?gridMin:(Density!=null&&Density.Length>0?Density.Min():0.0);
   double maxVal=!double.IsInfinity(gridMax)?gridMax:(Density!=null&&Density.Length>0?Density.Max():0.0);
   putF(76,minVal);putF(80,maxVal);putF(84,0);putI(88,m.SpaceGroupNumber);Encoding.ASCII.GetBytes("MAP ").CopyTo(header,208);header[212]=0x44;header[213]=0x41;putF(216,Rms);putI(220,1);Encoding.ASCII.GetBytes(m.NeutronProbe?"XtalRefine nuclear Fo-Fc, fm/A^3":m.HasAbIn?"XtalRefine ABIN-masked Fo-Fc; anomalous-corrected; e/A^3":"XtalRefine noise-weighted Fo-Fc; anomalous-corrected; e/A^3").CopyTo(header,224);
   float[] floats=DensityFloats;
   if(floats==null){
    double[] dens=Density;
    floats=new float[dens.Length];
    int sliceLen=Nx*Ny;
    Parallel.For(0,Nz,z=>{int b0=z*sliceLen,b1=b0+sliceLen;for(int i=b0;i<b1;i++)floats[i]=(float)dens[i];});
   }
   using(var fs=new FileStream(stem+".ccp4",FileMode.Create,FileAccess.Write,FileShare.None,65536)){
    fs.Write(header,0,header.Length);
    const int chunkFloats=16384;
    var buf=new byte[chunkFloats*4];
    for(int off=0;off<floats.Length;off+=chunkFloats){
     int cnt=Math.Min(chunkFloats,floats.Length-off);
     Buffer.BlockCopy(floats,off*4,buf,0,cnt*4);
     fs.Write(buf,0,cnt*4);
    }
   }
 }
 public void WriteFcf(string path,Model m){
   string blk=CifOutput.SanitizeBlockName(Path.GetFileNameWithoutExtension(path));
   var hdr=new StringBuilder(512);
   hdr.Append("data_").Append(blk).Append("\n_shelx_refln_list_code 6\n");
   string[] fields={"_cell_length_a","_cell_length_b","_cell_length_c","_cell_angle_alpha","_cell_angle_beta","_cell_angle_gamma"};
   for(int i=0;i<6;i++)hdr.Append(fields[i]).Append(' ').AppendLine(m.Cell[i+1].ToString("G14",Model.CI));
   hdr.Append("loop_\n_space_group_symop_operation_xyz\n");
   foreach(var op in m.Symmetry)hdr.Append('\'').Append(op.Xyz).AppendLine("'");
   hdr.Append("loop_\n_refln_index_h\n_refln_index_k\n_refln_index_l\n_refln_F_squared_meas\n_refln_F_squared_sigma\n_refln_F_calc\n_refln_phase_calc\n");
   // GPU map generation leaves the source arrays populated. Format from
   // them in parallel instead of serially allocating one double[9] per row.
   // Respect an explicitly supplied or previously materialized list.
   bool direct=coefficients==null&&lazyCount>0&&lazyH!=null;
   List<double[]> rows=direct?null:Coefficients;
   int nc=direct?lazyCount:rows.Count;
   const double radToDeg=180.0/Math.PI;
   int chunk=Math.Max(512,(nc+7)/8),nChunks=Math.Max(1,(nc+chunk-1)/chunk);
   var parts=new string[nChunks];
   Parallel.For(0,nChunks,ci=>{
    int s0=ci*chunk,s1=Math.Min(nc,s0+chunk);
    var sb=new StringBuilder((s1-s0)*64);
    for(int i=s0;i<s1;i++){
     int h,k,l;
     double fc,fo,sigma,phase;
     if(direct){
      h=lazyH[i];k=lazyJ[i];l=lazyL[i];
      double w=lazyW[i];
      fc=Math.Sqrt(lazyFn2[i]);
      fo=Math.Sqrt(Math.Max(0,lazyWObs[i]/w));
      sigma=Math.Sqrt(1/w);
      phase=Math.Atan2(lazyFi[i],lazyFr[i])*radToDeg;
     }else{
      double[] c=rows[i];
      h=(int)c[0];k=(int)c[1];l=(int)c[2];
      fc=c[5];fo=c[6];sigma=c[7];phase=c[8];
     }
     FastFmt.AppendInt(sb,h);sb.Append(' ');
     FastFmt.AppendInt(sb,k);sb.Append(' ');
     FastFmt.AppendInt(sb,l);sb.Append(' ');
     FastFmt.AppendG15(sb,fo*fo);sb.Append(' ');
     FastFmt.AppendG15(sb,sigma);sb.Append(' ');
     FastFmt.AppendG15(sb,fc);sb.Append(' ');
     FastFmt.AppendG15(sb,phase);sb.AppendLine();
    }
    parts[ci]=sb.ToString();
   });
   using(var sw=new StreamWriter(path,false,new UTF8Encoding(false),65536)){
    sw.Write(hdr.ToString());
    for(int i=0;i<nChunks;i++)if(parts[i]!=null)sw.Write(parts[i]);
   }
 }
}
}
