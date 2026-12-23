using System;
using System.IO;
using System.Linq;
using System.Text;
using System.Diagnostics;
using System.Threading.Tasks;
using System.Collections.Generic;

namespace XtalRefine {
public sealed class Eval {
 public double[] Real,Imag,Intensity,Jacobian,SingleIntensity,InverseIntensity,UnextinguishedF2;
 public Eval(int nr,int np,bool derivatives){ModelLimits.Evaluation(nr,np,derivatives);Real=new double[nr];Imag=new double[nr];Intensity=new double[nr];if(derivatives)Jacobian=new double[nr*np];}
}
public sealed class Stats {public double R1,R1Observed,WR2,GooF,RestrainedGooF,Objective,RestraintObjective;}
public static partial class Calculation {
 public static Eval Cpu(Model m,bool derivatives){if(m.UseMultiTwinPath)return CpuMultiTwin(m,derivatives);return m.Swat(AbsoluteStructure.Evaluate(m,derivatives,()=>CpuSingle(m,derivatives)));}
 public static Eval CpuSingle(Model m,bool derivatives){
  int np=m.Parameters.Count,na=m.Atoms.Count,ne=m.Elements.Count,ns=m.Symmetry.Count;
  double[] atoms=m.Packed();DependencyMap deps=derivatives?m.Dependencies():null;double scale=m.Parameters[0].Value;
  int extIdx=m.ExtinctionIndex;double extX=extIdx>=0?m.Parameters[extIdx].Value:0.0;
  var result=new Eval(m.Reflections.Count,np,derivatives);
  if(extIdx>=0)result.UnextinguishedF2=new double[m.Reflections.Count];
  double rec0=m.Reciprocal[0],rec1=m.Reciprocal[1],rec2=m.Reciprocal[2];
  var isIso=new bool[na];var elems=new int[na];
  for(int a=0;a<na;a++){isIso[a]=m.Atoms[a].Isotropic;elems[a]=m.Atoms[a].Element;}
  double[] sym=m.SymmetryPacked();
  double[] fab=m.FabContribution;
  const double twoPi=2.0*Math.PI,minusTwoPi2=-2.0*Math.PI*Math.PI,minusEightPi2=-8.0*Math.PI*Math.PI;
  Parallel.For(0,m.Reflections.Count,r=>{
   Reflection refl=m.Reflections[r];double hv0=refl.H,hv1=refl.K,hv2=refl.L,ss=refl.S2,fr=fab!=null?fab[r*2]:0.0,fi=fab!=null?fab[r*2+1]:0.0;
   double isoZ=minusEightPi2*ss;
   double[] dFr=derivatives?new double[np]:null,dFi=derivatives?new double[np]:null;
   double[] dr=derivatives?new double[10]:null,di=derivatives?new double[10]:null;
   for(int a=0;a<na;a++){
    int off=a*10,e=elems[a];bool iso=isIso[a];
    double p0=atoms[off],p1=atoms[off+1],p2=atoms[off+2],p3=atoms[off+3],p4=atoms[off+4],p5=atoms[off+5],p6=atoms[off+6],p7=atoms[off+7],p8=atoms[off+8],p9=atoms[off+9];
    double f=m.Scattering[(r*ne+e)*2],g=m.Scattering[(r*ne+e)*2+1];
    double isoDw=iso?Math.Exp(isoZ*p4):0;
    if(derivatives){int jmax=iso?5:10;for(int j=0;j<jmax;j++){dr[j]=0;di[j]=0;}}
    for(int oi=0;oi<ns;oi++){
     int so=oi*12;
     double q0=hv0*sym[so]+hv1*sym[so+3]+hv2*sym[so+6];
     double q1=hv0*sym[so+1]+hv1*sym[so+4]+hv2*sym[so+7];
     double q2=hv0*sym[so+2]+hv1*sym[so+5]+hv2*sym[so+8];
     double dw,uc0=0,uc1=0,uc2=0,uc3=0,uc4=0,uc5=0;
     if(iso)dw=isoDw;
     else{
      double h=q0*rec0,k=q1*rec1,l=q2*rec2;
      uc0=h*h;uc1=k*k;uc2=l*l;uc3=2*k*l;uc4=2*h*l;uc5=2*h*k;
      dw=Math.Exp(minusTwoPi2*(uc0*p4+uc1*p5+uc2*p6+uc3*p7+uc4*p8+uc5*p9));
     }
     double phase=twoPi*(q0*p0+q1*p1+q2*p2+hv0*sym[so+9]+hv1*sym[so+10]+hv2*sym[so+11]);
     double c=Math.Cos(phase),sn=Math.Sin(phase),br=dw*(f*c-g*sn),bi=dw*(f*sn+g*c),ar=p3*br,ai=p3*bi;
     fr+=ar;fi+=ai;
     if(derivatives){
      dr[0]+=-twoPi*q0*ai;di[0]+=twoPi*q0*ar;
      dr[1]+=-twoPi*q1*ai;di[1]+=twoPi*q1*ar;
      dr[2]+=-twoPi*q2*ai;di[2]+=twoPi*q2*ar;
      dr[3]+=br;di[3]+=bi;
      if(iso){dr[4]+=isoZ*ar;di[4]+=isoZ*ai;}
      else{
       dr[4]+=minusTwoPi2*uc0*ar;di[4]+=minusTwoPi2*uc0*ai;
       dr[5]+=minusTwoPi2*uc1*ar;di[5]+=minusTwoPi2*uc1*ai;
       dr[6]+=minusTwoPi2*uc2*ar;di[6]+=minusTwoPi2*uc2*ai;
       dr[7]+=minusTwoPi2*uc3*ar;di[7]+=minusTwoPi2*uc3*ai;
       dr[8]+=minusTwoPi2*uc4*ar;di[8]+=minusTwoPi2*uc4*ai;
       dr[9]+=minusTwoPi2*uc5*ar;di[9]+=minusTwoPi2*uc5*ai;
      }
     }
    }
    if(derivatives){
     int jmax=iso?5:10;
     for(int j=0;j<jmax;j++)for(int v=deps.Starts[off+j];v<deps.Starts[off+j+1];v++){
      int pidx=deps.Indices[v];double cv=deps.Values[v];
      dFr[pidx]+=dr[j]*cv;dFi[pidx]+=di[j]*cv;
     }
    }
   }
   double f2=fr*fr+fi*fi;
   result.Real[r]=fr;result.Imag[r]=fi;
   if(extIdx>=0){
    result.UnextinguishedF2[r]=f2;
    double gh=refl.ExtinctionG,c=gh*extX,u=1.0+c*f2,invSqrtU=1.0/Math.Sqrt(u);
    result.Intensity[r]=scale*scale*f2*invSqrtU;
    if(derivatives){
     double invU32=invSqrtU/u;
     int roff=r*np;double s2=2.0*scale*scale*(1.0+0.5*c*f2)*invU32;
     for(int p=0;p<np;p++)result.Jacobian[roff+p]=s2*(fr*dFr[p]+fi*dFi[p]);
     result.Jacobian[roff]+=2.0*scale*f2*invSqrtU;
     result.Jacobian[roff+extIdx]+=-0.5*scale*scale*gh*f2*f2*invU32;
    }
   }else{
    result.Intensity[r]=scale*scale*f2;
    if(derivatives){
     int roff=r*np;double s2=2*scale*scale;
     for(int p=0;p<np;p++)result.Jacobian[roff+p]=s2*(fr*dFr[p]+fi*dFi[p]);
     result.Jacobian[roff]+=2*scale*f2;
    }
   }
  });
  return result;
 }
 public static double EffectiveExtinctionFactor(Model m,Eval e,int i){
  if(m.ExtinctionIndex<0)return 1.0;
  double scale=m.Parameters[0].Value,k2=scale*scale;
  double f2=e.UnextinguishedF2!=null?e.UnextinguishedF2[i]:(e.Real[i]*e.Real[i]+e.Imag[i]*e.Imag[i]);
  if(f2>1e-30&&k2>1e-30){double eh=e.Intensity[i]/(k2*f2);if(eh>1e-12&&eh<=1e6&&!double.IsNaN(eh)&&!double.IsInfinity(eh))return eh;}
  double x=m.Parameters[m.ExtinctionIndex].Value;
  return x>0.0?1.0/Math.Sqrt(1.0+m.Reflections[i].ExtinctionG*x*Math.Max(0.0,f2)):1.0;
 }
 public static double ReflectionWeight(Model m,Eval e,int i){Reflection r=m.Reflections[i];double p=m.WeightP(r.Observed,e.Intensity[i]),scale=m.Parameters[0].Value,k2Eff=m.ExtinctionIndex<0?(scale*scale):(scale*scale*EffectiveExtinctionFactor(m,e,i)),w=1/(r.Sigma*r.Sigma+m.WeightA*m.WeightA*p*p+m.WeightB*k2Eff*p);if(double.IsNaN(w)||double.IsInfinity(w)||w<=0)throw new Exception("Invalid reflection weight");return w;}
 public static double[] Weights(Model m,Eval e){var w=new double[e.Intensity.Length];for(int i=0;i<w.Length;i++)w[i]=m.Reflections[i].UseForRefinement?ReflectionWeight(m,e,i):0;return w;}
 public static Stats Statistics(Model m,Eval e,double[] weights){return Statistics(m,e,weights,-1,-1,-1.0);}
 internal static Stats Statistics(Model m,Eval e,double[] weights,int cachedRefinedCount,int cachedRestraintRank,double precomputedRestraintObjective=-1.0){
  double s=0,allS=0,denom=0,numR=0,denR=0,numObs=0,denObs=0;
  bool hasExti=m.ExtinctionIndex>=0&&m.Parameters[m.ExtinctionIndex].Value>0.0;
  for(int i=0;i<e.Intensity.Length;i++){
   Reflection r=m.Reflections[i];double calc=e.Intensity[i],obs=r.Observed,delta=obs-calc;
   s+=weights[i]*delta*delta;
   double diagnosticWeight=r.UseForRefinement&&weights[i]>0?weights[i]:ReflectionWeight(m,e,i);
   allS+=diagnosticWeight*delta*delta;denom+=diagnosticWeight*obs*obs;
   double fo=obs>0?Math.Sqrt(obs):0,fc=calc>0?Math.Sqrt(calc):0;
   if(hasExti){double invSqrtE=1.0/Math.Sqrt(EffectiveExtinctionFactor(m,e,i));fo*=invSqrtE;fc*=invSqrtE;}
   double ad=Math.Abs(fo-fc);
   numR+=ad;denR+=fo;
   if(obs>2*r.Sigma){numObs+=ad;denObs+=fo;}
  }
  double rest=precomputedRestraintObjective>=0.0?precomputedRestraintObjective:RestraintTerms(m,null,null);
  int nRef=cachedRefinedCount>=0?cachedRefinedCount:m.RefinementReflectionCount;
  int nRest=cachedRestraintRank>=0?cachedRestraintRank:m.RestraintCount;
  int effParams=m.Parameters.Count+m.LsExtraParameters;
  return new Stats{R1=numR/Math.Max(denR,1e-300),R1Observed=numObs/Math.Max(denObs,1e-300),WR2=Math.Sqrt(allS/Math.Max(denom,1e-300)),GooF=Math.Sqrt(s/Math.Max(1,nRef-effParams)),RestrainedGooF=Math.Sqrt((s+rest)/Math.Max(1,nRef+nRest-effParams)),Objective=s,RestraintObjective=rest};
 }
 public static void Normal(Model m,Eval e,double[] w,out double[] matrix,out double[] rhs){
  double unusedRestr;
  Normal(m,e,w,out matrix,out rhs,out unusedRestr);
 }
 internal static void Normal(Model m,Eval e,double[] w,out double[] matrix,out double[] rhs,out double restraintObjective){
  int n=m.Parameters.Count,nr=m.Reflections.Count;var h=new double[n*n];var b=new double[n];
  var wz=new double[nr];
  for(int r=0;r<nr;r++)wz[r]=w[r]*(m.Reflections[r].Observed-e.Intensity[r]);
  Parallel.For(0,n,i=>{
   double bi=0;int row=i*n;
   for(int r=0;r<nr;r++){
    double wr=w[r];if(wr==0)continue;
    int off=r*n;double ji=e.Jacobian[off+i];
    bi+=wz[r]*ji;
    double z=wr*ji;
    int j=0;
    for(;j<=i-4;j+=4){
     h[row+j]+=z*e.Jacobian[off+j];
     h[row+j+1]+=z*e.Jacobian[off+j+1];
     h[row+j+2]+=z*e.Jacobian[off+j+2];
     h[row+j+3]+=z*e.Jacobian[off+j+3];
    }
    for(;j<=i;j++)h[row+j]+=z*e.Jacobian[off+j];
   }
   b[i]=bi;
  });
  for(int i=0;i<n;i++)for(int j=0;j<i;j++)h[j*n+i]=h[i*n+j];
  m.InitializeCycleWeight(e,w);
  restraintObjective=RestraintTerms(m,h,b);matrix=h;rhs=b;
 }
 public static double RestraintTerms(Model m,double[] h,double[] rhs){
  return m.AccumulateRestraintNormal(h,rhs);
 }
 internal static double RestraintTerms(Model m,double[] p,DependencyMap deps,double[] h,double[] rhs){
  return m.AccumulateRestraintNormal(p,deps,h,rhs);
 }

 static bool FactorCholesky(double[] a,int n){
  for(int i=0;i<n;i++){
   int rowI=i*n;
   for(int j=0;j<=i;j++){
    int rowJ=j*n;double s0=0,s1=0,s2=0,s3=0;int k=0;
    for(;k<=j-4;k+=4){
     s0+=a[rowI+k]*a[rowJ+k];
     s1+=a[rowI+k+1]*a[rowJ+k+1];
     s2+=a[rowI+k+2]*a[rowJ+k+2];
     s3+=a[rowI+k+3]*a[rowJ+k+3];
    }
    double v=a[rowI+j]-((s0+s1)+(s2+s3));
    for(;k<j;k++)v-=a[rowI+k]*a[rowJ+k];
    if(i==j){if(v<=1e-14||double.IsNaN(v)||double.IsInfinity(v))return false;a[rowI+j]=Math.Sqrt(v);}
    else a[rowI+j]=v/a[rowJ+j];
   }
  }
  return true;
 }

 public static bool Solve(double[] h,double[] b,int n,double damping,out double[] delta){
  var a=new double[n*n];var rhs=new double[n];var d=new double[n];
  for(int i=0;i<n;i++){d[i]=Math.Sqrt(Math.Max(h[i*n+i],1e-30));rhs[i]=b[i]/d[i];}
  for(int i=0;i<n;i++){int row=i*n;double di=d[i];for(int j=0;j<=i;j++)a[row+j]=h[row+j]/(di*d[j]);a[row+i]+=damping;}
  if(!FactorCholesky(a,n)){delta=null;return false;}
  var temp=new double[n];delta=new double[n];
  for(int i=0;i<n;i++){int row=i*n;double v=rhs[i];for(int j=0;j<i;j++)v-=a[row+j]*temp[j];temp[i]=v/a[row+i];}
  // Transpose L^T in upper triangle so back-substitution is also row-contiguous
  for(int i=0;i<n;i++){int row=i*n;for(int j=0;j<i;j++)a[j*n+i]=a[row+j];}
  for(int i=n-1;i>=0;i--){int row=i*n;double v=temp[i];for(int j=i+1;j<n;j++)v-=a[row+j]*delta[j];delta[i]=v/a[row+i];}
  for(int i=0;i<n;i++)delta[i]/=d[i];
  return true;
 }
 public static double[] ParameterCovariance(Model m,double[] h,double variance){
  int n=m.Parameters.Count;ModelLimits.Parameters(n,"Parameter covariance");if(h.Length!=(long)n*n)throw new Exception("Normal-matrix dimensions do not match independent parameters");if(variance<0||double.IsNaN(variance)||double.IsInfinity(variance))throw new Exception("Invalid covariance variance scale");
  var a=new double[n*n];var d=new double[n];
  for(int i=0;i<n;i++)d[i]=Math.Sqrt(Math.Max(h[i*n+i],1e-30));
  for(int i=0;i<n;i++){int row=i*n;double di=d[i];for(int j=0;j<=i;j++)a[row+j]=h[row+j]/(di*d[j]);}
  if(!FactorCholesky(a,n))return null;
  var invDiag=new double[n];
  for(int i=0;i<n;i++){invDiag[i]=1.0/a[i*n+i];int row=i*n;for(int j=0;j<i;j++)a[j*n+i]=a[row+j];}
  var covariance=new double[n*n];
  Parallel.For(0,n,column=>{
   var temp=new double[n];var x=new double[n];
   temp[column]=(1.0/d[column])*invDiag[column];
   for(int i=column+1;i<n;i++){
    int row=i*n;double value=0;
    for(int j=column;j<i;j++)value-=a[row+j]*temp[j];
    temp[i]=value*invDiag[i];
   }
   for(int i=n-1;i>=0;i--){
    int row=i*n;double value=i>=column?temp[i]:0;
    for(int j=i+1;j<n;j++)value-=a[row+j]*x[j];
    x[i]=value*invDiag[i];
   }
   for(int i=0;i<n;i++)covariance[i*n+column]=x[i]/d[i]*variance;
  });
  return covariance;
 }
 public static double[] Uncertainties(Model m,double[] h,double variance){double[] c=ParameterCovariance(m,h,variance);if(c==null)return null;int n=m.Parameters.Count;var su=new double[n];for(int i=0;i<n;i++)su[i]=Math.Sqrt(Math.Max(0,c[i*n+i]));return su;}
}
public sealed partial class Refiner {
 public readonly StringBuilder Log=new StringBuilder();public readonly List<string> History=new List<string>();
 public string Backend;public Eval Final;public Stats FinalStats;public double[] StandardUncertainties,Covariance;public double Seconds;
 public AbsoluteResult Absolute;public ReflectionReport ReflectionDiagnostics;public LaueUncertaintyInfo Uncertainty;
 public GeometryAnalysisResult GeometryAnalysis;
 public bool OptimizeWeights,GenerateMap=true;public int MaxPeaks=20;public WeightFit Suggested;public FourierMap Map;
 public double MaxShiftOverSu=double.NaN,MeanShiftOverSu=double.NaN,SignedMaxShiftOverSu=double.NaN,MaxSiteShiftAngstrom=double.NaN,MaxAdpShift=double.NaN;
 public int MaxShiftOverSuParameter=-1;
 public string MaxShiftOverSuLabel,MaxShiftOverSuAtom,MaxShiftOverSuCause,MaxSiteShiftAtom,MaxAdpShiftAtom;
 public ShiftDiagnosticsResult ShiftReport;
 double[] lastStep;
 readonly Model model; readonly Gpu gpu;
 Task<string[]> prebuiltSelectionAuditTask;
 internal Task<CifReflectionStatistics> cifStatsPrewarmTask;
 readonly StringBuilder pendingConsole=new StringBuilder();
 long lastConsoleFlushTicks=Stopwatch.GetTimestamp();
 public Refiner(Model m,Gpu g){model=m;gpu=g;Backend=g==null?"CPU FP64":"CUDA FP64 / "+g.Name;}
 void Print(string s,bool forceFlush=false){
  Log.AppendLine(s);
  pendingConsole.AppendLine(s);
  long now=Stopwatch.GetTimestamp();
  if(forceFlush||(now-lastConsoleFlushTicks)>=Stopwatch.Frequency*35/100){
   Console.Out.Write(pendingConsole.ToString());
   Console.Out.Flush();
   pendingConsole.Length=0;
   lastConsoleFlushTicks=now;
  }
 }
 void FlushConsole(){
  if(pendingConsole.Length>0){
   Console.Out.Write(pendingConsole.ToString());
   Console.Out.Flush();
   pendingConsole.Length=0;
   lastConsoleFlushTicks=Stopwatch.GetTimestamp();
  }
 }
 Eval EvaluateSingle(){return gpu==null?Calculation.CpuSingle(model,false):gpu.EvaluateSingle(model,false);}
 Eval Evaluate(bool derivatives){return gpu==null?Calculation.Cpu(model,derivatives):gpu.Evaluate(model,derivatives);}
 Eval EvaluateNormal(out double[] weights,out double[] h,out double[] b,out double restraintObjective,bool populateHostJacobian=false,bool reuseHostMatrix=false){
  if(gpu!=null)return gpu.EvaluateNormal(model,out weights,out h,out b,out restraintObjective,populateHostJacobian,reuseHostMatrix);
  Eval e=Calculation.Cpu(model,true);weights=Calculation.Weights(model,e);Calculation.Normal(model,e,weights,out h,out b,out restraintObjective);return e;
 }
 static bool AllNonNegativeFinite(double[] values){
  for(int i=0;i<values.Length;i++){double v=values[i];if(!(v>=0)||double.IsNaN(v)||double.IsInfinity(v))return false;}
  return true;
 }
 static string FormatWghtToken(double v){
  if(!(v>0.0)||double.IsNaN(v)||double.IsInfinity(v))return "0.0000";
  if(v<0.0001)return v.ToString("G4",Model.CI);
  if(v<10.0)return v.ToString("F4",Model.CI);
  return v.ToString("F2",Model.CI);
 }
 static string NearestAtomTag(Model m,double[] packed,DensityPeak pk){
  if(pk==null||packed==null||m.Atoms.Count==0||m.Metric==null)return "";
  int na=m.Atoms.Count,ns=m.Symmetry.Count;
  var ox=new double[ns];var oy=new double[ns];var oz=new double[ns];
  double[] pxyz=new[]{pk.X,pk.Y,pk.Z};
  for(int s=0;s<ns;s++){
   double[] tr=m.Symmetry[s].Apply(pxyz);
   ox[s]=tr[0];oy[s]=tr[1];oz[s]=tr[2];
  }
  double bestD2=double.PositiveInfinity;
  int bestAtom=-1;
  double[] met=m.Metric;
  for(int a=0;a<na;a++){
   int ao=a*10;
   double ax=packed[ao],ay=packed[ao+1],az=packed[ao+2];
   for(int s=0;s<ns;s++){
    double dx=ox[s]-ax;dx-=Math.Round(dx);
    double dy=oy[s]-ay;dy-=Math.Round(dy);
    double dz=oz[s]-az;dz-=Math.Round(dz);
    double d2=Model.Quadratic(met,dx,dy,dz);
    if(d2<bestD2){bestD2=d2;bestAtom=a;}
    if(Math.Abs(dx)>0.32||Math.Abs(dy)>0.32||Math.Abs(dz)>0.32){
     for(int sx=-1;sx<=1;sx++)for(int sy=-1;sy<=1;sy++)for(int sz=-1;sz<=1;sz++){
      if(sx==0&&sy==0&&sz==0)continue;
      double d2s=Model.Quadratic(met,dx+sx,dy+sy,dz+sz);
      if(d2s<bestD2){bestD2=d2s;bestAtom=a;}
     }
    }
   }
  }
  if(bestAtom<0||double.IsInfinity(bestD2))return "";
  return string.Format(Model.CI,"  [ {0,5:F2} A from {1} ]",Math.Sqrt(Math.Max(0.0,bestD2)),m.FormatXlAtomIndex(bestAtom));
 }
 public void Run(){
  if((model.GenerateCif||ForceCif)&&model.OmitThreshold>0)throw new Exception("Positive OMIT intensity threshold is incompatible with ACTA or --cif. Refine without CIF export or justify individual OMIT h k l exclusions.");
  lastConsoleFlushTicks=Stopwatch.GetTimestamp();
  string unsafeGeometry=model.CheckInputGeometry();
  if(unsafeGeometry!=null){
   if(!AllowExtremeRestraints&&model.Cycles>0)throw new Exception(unsafeGeometry+" Refinement stopped before cycle 1. Use --cycles 0 to inspect, or --allow-extreme-restraints only after review.");
   model.Notices.Add("WARNING: "+unsafeGeometry);
  }
  Task<int> initRankTask=null;
  try{
  var timer=Stopwatch.StartNew();
  // Selection metadata is immutable after Model.Read. Prepare full-mode
  // audit rows concurrently with LS, before the output transaction.
  prebuiltSelectionAuditTask=(!FastIo&&model.Cycles>0&&model.ReflectionAudit.Count>=2048)
    ?Task.Run(()=>ReflectionReport.BuildSelectionAuditChunks(model)):null;
  cifStatsPrewarmTask=(model.GenerateCif||ForceCif)?Task.Run(()=>CifReflectionStatistics.Calculate(model)):null;
  bool useResidentGpu=(gpu!=null&&!model.CustomWeightP&&!model.SwatRequested&&model.Parameters.Count>0&&model.Reflections.Count>0);
  int refinedCount=model.RefinementReflectionCount;
  model.ResetCycleWeights();
  int initialRestraintRank=0;
  if(useResidentGpu&&model.Cycles>0&&model.RestraintEquationCount>0){
   double[] initP=model.Packed();
   DependencyMap initDeps=model.Dependencies();
   initRankTask=Task.Run(()=>{long s0=StageWatch.Now();int v=model.ComputeRestraintRank(initP,initDeps);StageWatch.ParallelCost("init_rank",s0);return v;});
  }else{
   initialRestraintRank=model.RestraintCount;
  }
  double muVal=model.CalculatedMu;
  if(double.IsNaN(muVal)){
   try{AbsorptionResult ar=Absorption.Calculate(model);if(ar.Available)muVal=ar.Mu;}catch{}
  }
  string sgDetail=string.IsNullOrEmpty(model.Setting)
   ?string.Format(Model.CI,"#{0}, {1} symop{2}",model.SpaceGroupNumber,model.Symmetry.Count,model.Symmetry.Count==1?"":"s")
   :string.Format(Model.CI,"#{0}, {1}, {2} symop{3}",model.SpaceGroupNumber,model.Setting,model.Symmetry.Count,model.Symmetry.Count==1?"":"s");
  string muPart=(!double.IsNaN(muVal)&&!double.IsInfinity(muVal))?string.Format(Model.CI,"  |  Mu = {0:F2} mm^-1",muVal):"";
  lastConsoleFlushTicks=Stopwatch.GetTimestamp();
  Print("XtalRefine 0.14.0-beta.1  ["+Backend+"]");
  Print(string.Format(Model.CI,"Space group: {0} ({1})  |  lambda = {2:G7} A{3}",model.SpaceGroupName,sgDetail,model.Cell[0],muPart));
  var dataSb=new StringBuilder(112);
  if(model.IsHklf5){
   dataSb.AppendFormat(Model.CI,"Data: {0} HKLF 5 clusters ({1} input",model.Reflections.Count,model.RawReflectionCount);
   if(model.ExcludedInputCount>0)dataSb.AppendFormat(Model.CI,", {0} suppressed",model.ExcludedInputCount);
   dataSb.Append(')');
  }else{
   dataSb.AppendFormat(Model.CI,"Data: {0} {1} ({2} input",model.Reflections.Count,model.Merge<=1?"unmerged":"unique",model.RawReflectionCount);
   if(model.ExcludedInputCount>0)dataSb.AppendFormat(Model.CI,", {0} suppressed",model.ExcludedInputCount);
   dataSb.Append(')');
   if(!double.IsNaN(model.MergingRint)&&!double.IsInfinity(model.MergingRint)&&model.MergingRint>=0.0)
    dataSb.AppendFormat(Model.CI,"   R(int) = {0:F4}",model.MergingRint);
   if(!double.IsNaN(model.MergingRsigma)&&!double.IsInfinity(model.MergingRsigma)&&model.MergingRsigma>=0.0)
    dataSb.AppendFormat(Model.CI,"   R(sigma) = {0:F4}",model.MergingRsigma);
  }
  Print(dataSb.ToString());
  Print(string.Format(Model.CI,"Model: {0} atoms, {1} parameters, {2} restraints, WGHT {3} {4}",
   model.Atoms.Count,model.Parameters.Count,
   initRankTask!=null?"__XTR_INIT_RANK__":initialRestraintRank.ToString(Model.CI),
   FormatWghtToken(model.WeightA),FormatWghtToken(model.WeightB))+model.WeightSuffix());
  foreach(string n in model.Notices){
   if(n.StartsWith("ABIN solvent mask:",StringComparison.Ordinal))Print("Solvent mask:"+n.Substring("ABIN solvent mask:".Length));
   else if(n.StartsWith("Twin:",StringComparison.Ordinal)||n.StartsWith("Origin:",StringComparison.Ordinal))Print(n);
   else Print("Note: "+n);
  }
  History.Add("cycle,R1_all,wR2,GooF,data_objective,restraint_objective,damping,max_absolute_shift,R1_observed,weight_a,weight_b,max_shift_parameter,max_site_shift_A,max_site_atom,max_dU,max_dU_atom");
  InspectTwinSupport();
  double damping=1e-3;
  var initial=new double[model.Parameters.Count];
  double[] hProj=null,bProj=null;
  var cycleShifts=new List<CycleShiftRecord>(Math.Max(1,model.Cycles));
  double[] postLastCycleValues=null;
  bool stoppedEarly=false;
  string earlyStopReason=null;
  XlParameterInfo[] xlInfos=model.GetXlParameterInfos();
  if(useResidentGpu)gpu.RefreshReflectionTargets(model);
  for(int cycle=0;cycle<model.Cycles;cycle++){
StageWatch.Next("prep");
   double[] packedBefore=model.PrepareCycleAtoms(cycle==0?null:lastTrialPacked);
   if(cycle>0)model.FreezeAdpFrame(packedBefore);
StageWatch.Count("cycles");
   if(useResidentGpu){

    Stats before;
StageWatch.Next("normal");
    double[] firstStep=gpu.EvaluateAndSolveResident(model,refinedCount,initialRestraintRank,out before,packedBefore,Math.Max(damping,model.RequestedDamping));
StageWatch.Next("rank_wait");
    if(initRankTask!=null){
     initialRestraintRank=initRankTask.GetAwaiter().GetResult();
     initRankTask=null;
     string rkStr=initialRestraintRank.ToString(Model.CI);
     Log.Replace("__XTR_INIT_RANK__",rkStr);
     pendingConsole.Replace("__XTR_INIT_RANK__",rkStr);
     before.RestrainedGooF=Math.Sqrt((before.Objective+before.RestraintObjective)/Math.Max(1,refinedCount+initialRestraintRank-(model.Parameters.Count+model.LsExtraParameters)));
    }
StageWatch.Next("trial");
    for(int i=0;i<initial.Length;i++)initial[i]=model.Parameters[i].Value;
    double[] acceptedStep=null;bool accepted=false;Stats after=before;double usedDamping=damping;
    int np=initial.Length,extIdx=model.ExtinctionIndex,acceptedAttempt=0;
    string firstRejectReason=null,lastAttemptReason=null;
    for(int attempt=0;attempt<16;attempt++){
StageWatch.Count("attempts");
     double[] step;damping=Math.Max(damping,model.RequestedDamping);usedDamping=damping;
     bool solved;
     if(attempt==0){step=firstStep;solved=step!=null;}
     else{StageWatch.Next("resolve");solved=gpu.SolveResident(np,damping,out step,false);StageWatch.Next("trial");}
     if(!solved){
      string rsn=string.Format(Model.CI,"normal matrix not positive-definite at lambda={0:G3}",damping);
      if(firstRejectReason==null)firstRejectReason=rsn;lastAttemptReason=rsn;
      damping*=10;continue;
     }
     bool clampedToZero=false;
     if(extIdx>=0&&initial[extIdx]+step[extIdx]<0.0){
      double fixedExtStep=attempt==0?-initial[extIdx]:(-initial[extIdx]/(1.0+damping));
      clampedToZero=(attempt==0||initial[extIdx]==0.0);
StageWatch.Next("resolve");
      gpu.ProjectExtiResident(np,extIdx,damping,fixedExtStep);
      solved=gpu.SolveResident(np,damping,out step,true);
StageWatch.Next("trial");
      if(!solved){
       string rsn=string.Format(Model.CI,"EXTI-projected normal matrix singular at lambda={0:G3}",damping);
       if(firstRejectReason==null)firstRejectReason=rsn;lastAttemptReason=rsn;
       damping*=10;continue;
      }
      step[extIdx]=fixedExtStep;
     }
     if(attempt==0&&CanAccelerate(before,cycle))PrepareStep(step,null,damping,cycle,extIdx,initial);
     for(int i=0;i<np;i++)model.Parameters[i].Value=initial[i]+step[i];
     if(extIdx>=0&&(clampedToZero||model.Parameters[extIdx].Value<0.0))model.Parameters[extIdx].Value=0.0;
     string rejection;
     if(AcceptableTrial(initial,packedBefore,null,null,damping,ref step,out rejection)){
      bool validInt;
      gpu.EvaluateTrialStatsResident(model,refinedCount,initialRestraintRank,out after,out validInt,lastTrialPacked);
      double baseObj=before.Objective+before.RestraintObjective,newObj=after.Objective+after.RestraintObjective;
      if(validInt&&!double.IsNaN(newObj)&&!double.IsInfinity(newObj)){
       // Most proposals already satisfy the stricter tolerance.
       // Only a borderline or rejected step needs the full vector scan.
       int maxStepIdx=0;
       double tol=1e-12*Math.Max(1.0,baseObj);
       if(newObj>baseObj+tol){
        double maxStepTry=0;
        for(int i=0;i<np;i++){double asv=Math.Abs(step[i]);if(asv>maxStepTry){maxStepTry=asv;maxStepIdx=i;}}
        if(maxStepTry<1e-7)tol=1e-10*Math.Max(1.0,baseObj);
       }
       if(newObj<=baseObj+tol&&ConfirmRelaxation(cycle,attempt,baseObj,newObj)){
        accepted=true;acceptedStep=step;acceptedAttempt=attempt;damping=Math.Max(1e-10,damping/3);break;
       }
       Eval spareTrial=null;
       if(TryShorterStep(initial,packedBefore,null,null,refinedCount,initialRestraintRank,before,ref after,ref spareTrial,ref step,usedDamping,cycle)){
        accepted=true;acceptedStep=step;acceptedAttempt=attempt;damping=Math.Max(1e-10,damping/3);break;
       }
       string rsn="nonlinear step overshoot on "+(maxStepIdx<xlInfos.Length?xlInfos[maxStepIdx].CompactLabel:("P"+(maxStepIdx+1).ToString(Model.CI)));
       if(firstRejectReason==null)firstRejectReason=rsn;lastAttemptReason=rsn;
      }else{
       string rsn="non-finite trial intensity/objective";
       if(firstRejectReason==null)firstRejectReason=rsn;lastAttemptReason=rsn;
      }
     }else{
      if(firstRejectReason==null||attempt==15){
       string inv=rejection??model.DescribeInvalidState();
       if(firstRejectReason==null)firstRejectReason=inv;
       lastAttemptReason=inv;
      }
     }
     for(int i=0;i<np;i++)model.Parameters[i].Value=initial[i];
     damping*=10;
    }
    if(!accepted){
     for(int i=0;i<initial.Length;i++)model.Parameters[i].Value=initial[i];
     stoppedEarly=true;earlyStopReason=lastAttemptReason??firstRejectReason??"no improving valid damped step";
     Print("No improving valid step found ("+earlyStopReason+"); retained last accepted model.");break;
    }
    Eval spare=null;
    ImproveStep(initial,packedBefore,null,null,refinedCount,initialRestraintRank,before,ref after,ref spare,ref acceptedStep,usedDamping,cycle);
StageWatch.Next("diagnostics");
    lastStep=acceptedStep;
    if(postLastCycleValues==null||postLastCycleValues.Length!=np)postLastCycleValues=new double[np];
    for(int i=0;i<np;i++)postLastCycleValues[i]=model.Parameters[i].Value;
    double[] packedAfter=lastTrialPacked;
    CycleShiftRecord shiftRec=ShiftDiagnostics.MeasureAcceptedCycle(model,cycle+1,packedBefore,packedAfter,acceptedStep,acceptedAttempt,usedDamping,firstRejectReason);
    cycleShifts.Add(shiftRec);
    model.SetCycleWeight(after.Objective,refinedCount);
    string shiftInline=ShiftDiagnostics.FormatCycleInlineSummary(model,shiftRec);
    string maxParamLbl=(shiftRec.MaxRawParamIndex>=0&&shiftRec.MaxRawParamIndex<xlInfos.Length)?xlInfos[shiftRec.MaxRawParamIndex].CompactLabel:"";
    string siteLbl=shiftRec.MaxSiteAtom>=0?model.FormatXlAtomIndex(shiftRec.MaxSiteAtom):"";
    string duLbl=shiftRec.MaxDuAtom>=0?model.FormatXlAtomIndex(shiftRec.MaxDuAtom):"";
    string extraInline=(model.ExtinctionIndex>=0?"  EXTI="+model.Parameters[model.ExtinctionIndex].Value.ToString("F5",Model.CI):"")+(model.FlackIndex>=0?"  Flack="+model.Parameters[model.FlackIndex].Value.ToString("F4",Model.CI):"")+(model.BasfParameterIndices!=null&&model.BasfParameterIndices.Length>0?"  BASF="+string.Join(",",model.BasfParameterIndices.Select(bi=>model.Parameters[bi].Value.ToString("F4",Model.CI))):"");
    PrintCycle(shiftRec,after,shiftInline,extraInline);
    History.Add(string.Format(Model.CI,"{0},{1:G17},{2:G17},{3:G17},{4:G17},{5:G17},{6:G17},{7:G17},{8:G17},{9:G17},{10:G17},{11},{12:G17},{13},{14:G17},{15}",cycle+1,after.R1,after.WR2,after.GooF,after.Objective,after.RestraintObjective,usedDamping,shiftRec.MaxRawAbsShift,after.R1Observed,model.WeightA,model.WeightB,maxParamLbl,shiftRec.MaxSiteShiftA,siteLbl,shiftRec.MaxSignedDu,duLbl));
    if(OptimizeWeights&&cycle+1==Math.Max(1,model.Cycles/2)){Eval midEval=gpu.ReadCurrentResidentEval(model);WeightFit fit=WeightFit.Fit(model,midEval);model.WeightA=fit.A;model.WeightB=fit.B;Print(string.Format(Model.CI,"Applied optimized WGHT  {0}  {1}",FormatWghtToken(fit.A),FormatWghtToken(fit.B))+model.WeightSuffix());}
   }else{
   double[] weights,h,b;double beforeRestr;
StageWatch.Next("normal");
   Eval e=EvaluateNormal(out weights,out h,out b,out beforeRestr,false,true);
StageWatch.Next("trial");
   Stats before=Calculation.Statistics(model,e,weights,refinedCount,initialRestraintRank,beforeRestr);
   for(int i=0;i<initial.Length;i++)initial[i]=model.Parameters[i].Value;
   double[] acceptedStep=null;Eval acceptedEval=null;bool accepted=false;Stats after=before;double usedDamping=damping;
   bool cholHasOriginalH=false;
   int acceptedAttempt=0;
   string firstRejectReason=null,lastAttemptReason=null;
   for(int attempt=0;attempt<16;attempt++){
StageWatch.Count("attempts");
    double[] step;damping=Math.Max(damping,model.RequestedDamping);usedDamping=damping;
StageWatch.Next(attempt==0?"normal":"resolve");
    bool solved=gpu!=null?gpu.Solve(h,b,initial.Length,damping,out step,cholHasOriginalH):Calculation.Solve(h,b,initial.Length,damping,out step);
StageWatch.Next("trial");
    cholHasOriginalH=true;
    if(!solved){
     string rsn=string.Format(Model.CI,"normal matrix not positive-definite at lambda={0:G3}",damping);
     if(firstRejectReason==null)firstRejectReason=rsn;lastAttemptReason=rsn;
     damping*=10;continue;
    }
    int extIdx=model.ExtinctionIndex;
    bool clampedToZero=false;
    if(extIdx>=0&&initial[extIdx]+step[extIdx]<0.0){
     int np=initial.Length;
     double fixedExtStep=attempt==0?-initial[extIdx]:(-initial[extIdx]/(1.0+damping));
     clampedToZero=(attempt==0||initial[extIdx]==0.0);
     if(hProj==null||hProj.Length!=np*np){hProj=new double[np*np];bProj=new double[np];}
     Array.Copy(h,hProj,np*np);
     double diagExt=Math.Max(h[extIdx*np+extIdx],1.0);
     for(int j=0;j<np;j++){
      if(j==extIdx){
       bProj[j]=(1.0+damping)*diagExt*fixedExtStep;
      }else{
       bProj[j]=b[j]-h[j*np+extIdx]*fixedExtStep;
       hProj[j*np+extIdx]=0.0;
       hProj[extIdx*np+j]=0.0;
      }
     }
     hProj[extIdx*np+extIdx]=diagExt;
     cholHasOriginalH=false;
StageWatch.Next("resolve");
     solved=gpu!=null?gpu.Solve(hProj,bProj,np,damping,out step,false):Calculation.Solve(hProj,bProj,np,damping,out step);
StageWatch.Next("trial");
     if(!solved){
      string rsn=string.Format(Model.CI,"EXTI-projected normal matrix singular at lambda={0:G3}",damping);
      if(firstRejectReason==null)firstRejectReason=rsn;lastAttemptReason=rsn;
      damping*=10;continue;
     }
     step[extIdx]=fixedExtStep;
    }
    if(attempt==0&&CanAccelerate(before,cycle))PrepareStep(step,b,damping,cycle,extIdx,initial);
    for(int i=0;i<initial.Length;i++)model.Parameters[i].Value=initial[i]+step[i];
    if(extIdx>=0&&(clampedToZero||model.Parameters[extIdx].Value<0.0))model.Parameters[extIdx].Value=0.0;
    string rejection;
    if(AcceptableTrial(initial,packedBefore,h,b,damping,ref step,out rejection)){
     Eval trial=Evaluate(false);
     after=Calculation.Statistics(model,trial,weights,refinedCount,initialRestraintRank);
     double baseObj=before.Objective+before.RestraintObjective,newObj=after.Objective+after.RestraintObjective;
     if(AllNonNegativeFinite(trial.Intensity)&&!double.IsNaN(newObj)&&!double.IsInfinity(newObj)){
      if(newObj<=baseObj+1e-12*Math.Max(1,baseObj)&&ConfirmRelaxation(cycle,attempt,baseObj,newObj)){
       accepted=true;acceptedStep=step;acceptedEval=trial;acceptedAttempt=attempt;damping=Math.Max(1e-12,damping/3);break;
      }
      if(TryShorterStep(initial,packedBefore,b,weights,refinedCount,initialRestraintRank,before,ref after,ref trial,ref step,usedDamping,cycle)){
       accepted=true;acceptedStep=step;acceptedEval=trial;acceptedAttempt=attempt;damping=Math.Max(1e-12,damping/3);break;
      }
      int maxStepIdx=0;double maxStepTry=-1.0;
      for(int i=0;i<step.Length;i++){double asv=Math.Abs(step[i]);if(asv>maxStepTry){maxStepTry=asv;maxStepIdx=i;}}
      string rsn="nonlinear step overshoot on "+(maxStepIdx<xlInfos.Length?xlInfos[maxStepIdx].CompactLabel:("P"+(maxStepIdx+1).ToString(Model.CI)));
      if(firstRejectReason==null)firstRejectReason=rsn;lastAttemptReason=rsn;
     }else{
      string rsn="non-finite trial intensity/objective";
      if(firstRejectReason==null)firstRejectReason=rsn;lastAttemptReason=rsn;
     }
    }else{
     if(firstRejectReason==null||attempt==15){
      string inv=rejection??model.DescribeInvalidState();
      if(firstRejectReason==null)firstRejectReason=inv;
      lastAttemptReason=inv;
     }
    }
    for(int i=0;i<initial.Length;i++)model.Parameters[i].Value=initial[i];
    damping*=10;
   }
   if(!accepted){
    for(int i=0;i<initial.Length;i++)model.Parameters[i].Value=initial[i];
    stoppedEarly=true;earlyStopReason=lastAttemptReason??firstRejectReason??"no improving valid damped step";
    Print("No improving valid step found ("+earlyStopReason+"); retained last accepted model.");break;
   }
   ImproveStep(initial,packedBefore,b,weights,refinedCount,initialRestraintRank,before,ref after,ref acceptedEval,ref acceptedStep,usedDamping,cycle);
StageWatch.Next("diagnostics");
   lastStep=acceptedStep;
   if(postLastCycleValues==null||postLastCycleValues.Length!=initial.Length)postLastCycleValues=new double[initial.Length];
   for(int i=0;i<initial.Length;i++)postLastCycleValues[i]=model.Parameters[i].Value;
   double[] packedAfter=lastTrialPacked;
   CycleShiftRecord shiftRec=ShiftDiagnostics.MeasureAcceptedCycle(model,cycle+1,packedBefore,packedAfter,acceptedStep,acceptedAttempt,usedDamping,firstRejectReason);
   cycleShifts.Add(shiftRec);
   model.SetCycleWeight(after.Objective,refinedCount);
   string shiftInline=ShiftDiagnostics.FormatCycleInlineSummary(model,shiftRec);
   string maxParamLbl=(shiftRec.MaxRawParamIndex>=0&&shiftRec.MaxRawParamIndex<xlInfos.Length)?xlInfos[shiftRec.MaxRawParamIndex].CompactLabel:"";
   string siteLbl=shiftRec.MaxSiteAtom>=0?model.FormatXlAtomIndex(shiftRec.MaxSiteAtom):"";
   string duLbl=shiftRec.MaxDuAtom>=0?model.FormatXlAtomIndex(shiftRec.MaxDuAtom):"";
   string extraInline=(model.ExtinctionIndex>=0?"  EXTI="+model.Parameters[model.ExtinctionIndex].Value.ToString("F5",Model.CI):"")+(model.FlackIndex>=0?"  Flack="+model.Parameters[model.FlackIndex].Value.ToString("F4",Model.CI):"")+(model.BasfParameterIndices!=null&&model.BasfParameterIndices.Length>0?"  BASF="+string.Join(",",model.BasfParameterIndices.Select(bi=>model.Parameters[bi].Value.ToString("F4",Model.CI))):"");
   PrintCycle(shiftRec,after,shiftInline,extraInline);
   History.Add(string.Format(Model.CI,"{0},{1:G17},{2:G17},{3:G17},{4:G17},{5:G17},{6:G17},{7:G17},{8:G17},{9:G17},{10:G17},{11},{12:G17},{13},{14:G17},{15}",cycle+1,after.R1,after.WR2,after.GooF,after.Objective,after.RestraintObjective,usedDamping,shiftRec.MaxRawAbsShift,after.R1Observed,model.WeightA,model.WeightB,maxParamLbl,shiftRec.MaxSiteShiftA,siteLbl,shiftRec.MaxSignedDu,duLbl));
   if(OptimizeWeights&&cycle+1==Math.Max(1,model.Cycles/2)){WeightFit fit=WeightFit.Fit(model,acceptedEval);model.WeightA=fit.A;model.WeightB=fit.B;Print(string.Format(Model.CI,"Applied optimized WGHT  {0}  {1}",FormatWghtToken(fit.A),FormatWghtToken(fit.B))+model.WeightSuffix());}
   }
  }
StageWatch.Next("final");
  model.ReidealizeHydrogens();
  model.FreezeAdpFrame(null);
  int finalRestraintRank=initialRestraintRank;
  double[] finalWeights=null,matrix=null,rhs=null;double finalRestr=0.0;
  inverseUpdates=0;inverseFallback=false;
  model.BeginInverse();
  var inverseRows=model.InverseRows;
  try{
  if(useResidentGpu){
   Task<int> finRankTask=null;
   if(model.Cycles>0&&model.RestraintEquationCount>0){
    double[] finP=model.Packed();
    DependencyMap finDeps=model.Dependencies();
    finRankTask=Task.Run(()=>{long s0=StageWatch.Now();int v=model.ComputeRestraintRank(finP,finDeps);StageWatch.ParallelCost("fin_rank",s0);return v;});
   }else if(model.Cycles>0){
    finalRestraintRank=0;
   }
   gpu.EvaluateFinalResident(model,refinedCount,initialRestraintRank,out Final,out FinalStats,model.Parameters.Count<=96&&!FastIo);
StageWatch.Next("rank_wait");
   if(finRankTask!=null){
    finalRestraintRank=finRankTask.GetAwaiter().GetResult();
    FinalStats.RestrainedGooF=Math.Sqrt((FinalStats.Objective+FinalStats.RestraintObjective)/Math.Max(1,refinedCount+finalRestraintRank-(model.Parameters.Count+model.LsExtraParameters)));
   }
  }else{
   if(model.Cycles>0)finalRestraintRank=model.RestraintCount;
   Final=EvaluateNormal(out finalWeights,out matrix,out rhs,out finalRestr,model.Parameters.Count<=96);
   FinalStats=Calculation.Statistics(model,Final,finalWeights,refinedCount,finalRestraintRank,finalRestr);
  }
  }finally{model.InverseRows=null;}
if(model.RecoveryActive&&(!AllNonNegativeFinite(Final.Intensity)||double.IsNaN(FinalStats.Objective+FinalStats.RestraintObjective)||double.IsInfinity(FinalStats.Objective+FinalStats.RestraintObjective)))
   throw new Exception("Non-finite final intensity or objective in NPD recovery. Check the model or specify a positive XNPD.");
StageWatch.Next("scale");
  Task<WeightFit> fitTask=Task.Run(()=>{long s0=StageWatch.Now();var v=WeightFit.Fit(model,Final);StageWatch.ParallelCost("fit",s0);return v;});
  Task<ReflectionReport> diagTask=Task.Run(()=>{long s0=StageWatch.Now();var v=ReflectionReport.Create(model,Final,CompactDiagnostics);StageWatch.ParallelCost("diagnose",s0);return v;});
  Uncertainty=LaueUncertaintyInfo.Create(model,FinalStats,finalRestraintRank);
  // Public final restraint residuals remain in the input-sigma units, so
  // that a RES round trip can reproduce them without optimizer history.
  if(model.cycleWeight!=1.0){
   Print("Final restraint variance multiplier: "+model.cycleWeight.ToString("G12",Model.CI)+"; cycle objectives and covariance use scaled weights.");
   FinalStats.RestraintObjective/=model.cycleWeight;
  }
  if(Uncertainty.Available){
StageWatch.Next("cov");
   Covariance=useResidentGpu?gpu.ParameterCovarianceResident(model.Parameters.Count,Uncertainty.CorrectedVariance):(gpu!=null?gpu.ParameterCovariance(model,matrix,Uncertainty.CorrectedVariance):Calculation.ParameterCovariance(model,matrix,Uncertainty.CorrectedVariance));
StageWatch.Next("stiff");
   if(inverseRows!=null&&inverseRows.Count>0){
    if(CompleteInverse(Covariance,Uncertainty.CorrectedVariance,inverseRows,model.Parameters.Count)){
     inverseUpdates=inverseRows.Count;
    }else{
     inverseFallback=true;
     Print("WARNING: stiff-row inverse update unavailable. Check conditioning of full normal-matrix uncertainties.");
     if(useResidentGpu){
      Stats unused;
      gpu.EvaluateCycleNormalResident(model,refinedCount,finalRestraintRank,out unused);
      Covariance=gpu.ParameterCovarianceResident(model.Parameters.Count,Uncertainty.CorrectedVariance);
     }else{
      Calculation.Normal(model,Final,finalWeights,out matrix,out rhs);
      Covariance=Calculation.ParameterCovariance(model,matrix,Uncertainty.CorrectedVariance);
     }
    }
   }
  }else Covariance=null;
StageWatch.Next("checks");
  Uncertainty.CovarianceValid=Covariance!=null;
  if(Covariance!=null)Uncertainty.NormalRank=model.Parameters.Count;
  if(Covariance!=null){int n=model.Parameters.Count;StandardUncertainties=new double[n];for(int i=0;i<n;i++)StandardUncertainties[i]=Math.Sqrt(Math.Max(0,Covariance[i*n+i]));}
  Task<GeometryAnalysisResult> geomTask=model.HasGeometryTables?Task.Run(()=>{long s0=StageWatch.Now();var v=GeometryTables.Analyze(model,this);StageWatch.ParallelCost("geom",s0);return v;}):null;
  if(StandardUncertainties==null)Print(Uncertainty.VarianceAvailable?"WARNING: undamped normal matrix is rank deficient; standard uncertainties unavailable.":"WARNING: non-positive Laue-unique degrees of freedom; standard uncertainties unavailable.");
  double[] finalPacked=model.Atoms.Count>0?model.Packed():null;
long prof_shift=StageWatch.Now();
  ShiftReport=ShiftDiagnostics.Analyze(model,cycleShifts,postLastCycleValues,finalPacked,StandardUncertainties,Covariance,stoppedEarly,earlyStopReason);
StageWatch.ParallelCost("shift",prof_shift);
  MaxShiftOverSu=ShiftReport.MaxShiftOverSu;
  MeanShiftOverSu=ShiftReport.MeanShiftOverSu;
  SignedMaxShiftOverSu=ShiftReport.SignedMaxShiftOverSu;
  MaxShiftOverSuParameter=ShiftReport.MaxShiftOverSuParameter;
  MaxShiftOverSuLabel=ShiftReport.MaxShiftOverSuLabel;
  MaxShiftOverSuAtom=ShiftReport.MaxShiftOverSuAtom;
  MaxShiftOverSuCause=ShiftReport.MaxShiftOverSuCause;
  MaxSiteShiftAngstrom=ShiftReport.MaxSiteShiftAngstrom;
  MaxSiteShiftAtom=ShiftReport.MaxSiteShiftAtom;
  MaxAdpShift=ShiftReport.MaxAdpShift;
  MaxAdpShiftAtom=ShiftReport.MaxAdpShiftAtom;
  CompleteCycleListing(cycleShifts,xlInfos);
  if(!string.IsNullOrEmpty(ShiftReport.EarlyStopDiagnosticLine))Print(ShiftReport.EarlyStopDiagnosticLine);
  if(!string.IsNullOrEmpty(ShiftReport.TableHeaderAndRows)){
   string lstTbl=!string.IsNullOrEmpty(ShiftReport.LstTableHeaderAndRows)?ShiftReport.LstTableHeaderAndRows:ShiftReport.TableHeaderAndRows;
   Log.AppendLine().AppendLine(lstTbl).AppendLine();
   if(ShiftReport.ShowTableOnConsole)pendingConsole.AppendLine(ShiftReport.TableHeaderAndRows);
  }
  if(!string.IsNullOrEmpty(ShiftReport.MeanMaxSummaryLine))Print(ShiftReport.MeanMaxSummaryLine);
  if(!string.IsNullOrEmpty(ShiftReport.SiteAdpSummaryLine))Print(ShiftReport.SiteAdpSummaryLine);
  ReportShiftCheck(cycleShifts);
  if(!string.IsNullOrEmpty(ShiftReport.CorrelationBlock)){
   if(ShiftReport.ShowCorrelationOnConsole)Print(ShiftReport.CorrelationBlock.TrimStart('\r','\n').TrimEnd('\r','\n'));
   else Log.AppendLine(ShiftReport.CorrelationBlock.TrimEnd('\r','\n'));
  }
  if(finalPacked!=null){
   var npdList=new List<string>();
   for(int a=0;a<model.Atoms.Count;a++){
    if(model.Atoms[a].RidingParent<0||model.RecoveryActive){
     double uMin,uMid,uMax;
     model.ComputePrincipalAdpValues(finalPacked,a,out uMin,out uMid,out uMax);
     if(double.IsNaN(Uncertainty.MinimumU)||uMin<Uncertainty.MinimumU)Uncertainty.MinimumU=uMin;
     if(!double.IsNaN(uMin)&&uMin<=0.0)npdList.Add(model.FormatXlAtomIndex(a));
    }
   }
   if(npdList.Count>0){
    Print(string.Format(Model.CI,"** Warning: {0} atom(s) NPD ({1}) **",npdList.Count,string.Join(", ",npdList.Take(8))+(npdList.Count>8?", ...":"")));
   }
  }
long prof_termination=StageWatch.Now();
  RecordTermination(cycleShifts,stoppedEarly,rhs);
StageWatch.ParallelCost("termination",prof_termination);
  int obsReflCount=0;
  for(int i=0;i<model.Reflections.Count;i++)if(model.Reflections[i].Observed>2.0*model.Reflections[i].Sigma)obsReflCount++;
  if(finalRestraintRank>0){
   Print(string.Format(Model.CI,"wR2 = {0:F4}, GooF = S = {1:F3}, Restrained GooF = {2:F3} for all {3} data",FinalStats.WR2,FinalStats.GooF,FinalStats.RestrainedGooF,refinedCount));
  }else{
   Print(string.Format(Model.CI,"wR2 = {0:F4}, GooF = S = {1:F3} for all {2} data",FinalStats.WR2,FinalStats.GooF,refinedCount));
  }
  Print(string.Format(Model.CI,"R1 = {0:F4} for {1} Fo > 4sig(Fo) and {2:F4} for all {3} data",FinalStats.R1Observed,obsReflCount,FinalStats.R1,model.Reflections.Count));
  if(model.ExtinctionIndex>=0){double extVal=model.Parameters[model.ExtinctionIndex].Value,extSu=StandardUncertainties!=null?StandardUncertainties[model.ExtinctionIndex]:double.NaN;Print("Extinction x = "+CifOutput.WithSu(extVal,extSu));}
  if(model.BasfParameterIndices!=null&&model.BasfParameterIndices.Length>0){
   var bParts=new string[model.BasfParameterIndices.Length];
   for(int bi=0;bi<bParts.Length;bi++){
    int pIdx=model.BasfParameterIndices[bi];
    double bSu=StandardUncertainties!=null?StandardUncertainties[pIdx]:double.NaN;
    bParts[bi]=CifOutput.WithSu(model.Parameters[pIdx].Value,bSu);
   }
   Print("Twin BASF = "+string.Join(" ",bParts));
  }
StageWatch.Next("absolute");
  Absolute=AbsoluteStructure.Analyse(model,this,EvaluateSingle);
  if(!model.Centric){
   if(Absolute.HasParsons){
    if(Absolute.HasClassical)Print("Flack x = "+AbsoluteResult.Format(Absolute.ClassicalFlack,Absolute.ClassicalFlackSu)+" by classical fit to all intensities");
    Print("Flack x = "+AbsoluteResult.Format(Absolute.Flack,Absolute.FlackSu)+" from "+Absolute.ParsonsQuotientCount.ToString(Model.CI)+" selected quotients (Parsons' method)");
   }else if(Absolute.HasFlack){
    Print("Flack x = "+AbsoluteResult.Format(Absolute.Flack,Absolute.FlackSu)+(model.FlackIndex>=0?" (full-matrix inversion twin)":""));
   }
   if(Absolute.HasHooft){
    Print(string.Format(Model.CI,"Hooft y = {0} ({1} Bijvoet pairs; P2(true)={2:F3}, P3(true)={3:F3}, P3(twin)={4:F3})",
     AbsoluteResult.Format(Absolute.Hooft,Absolute.HooftSu),Absolute.Pairs.Count,Absolute.P2True,Absolute.P3True,Absolute.P3Twin));
   }
  }
StageWatch.Next("map");
  FourierMap computedMap=GenerateMap?FourierMap.Compute(model,Final,MaxPeaks,gpu,FastIo):null;
StageWatch.Next("finish");
  Suggested=fitTask.GetAwaiter().GetResult();Print(string.Format(Model.CI,"Recommended WGHT  {0}  {1}",FormatWghtToken(Suggested.A),FormatWghtToken(Suggested.B))+model.WeightSuffix());
  if(GenerateMap){
   Map=computedMap;
   Print(string.Format(Model.CI,"Highest peak {0,7:F2}  at {1,7:F4} {2,7:F4} {3,7:F4}{4}",Map.Peak.Height,Map.Peak.X,Map.Peak.Y,Map.Peak.Z,NearestAtomTag(model,finalPacked,Map.Peak)));
   Print(string.Format(Model.CI,"Deepest hole {0,7:F2}  at {1,7:F4} {2,7:F4} {3,7:F4}{4}  (RMS {5:F2} "+(model.NeutronProbe?"fm":"e")+"/A^3)",Map.Hole.Height,Map.Hole.X,Map.Hole.Y,Map.Hole.Z,NearestAtomTag(model,finalPacked,Map.Hole),Map.Rms));
  }
  ReflectionDiagnostics=diagTask.GetAwaiter().GetResult();
  if(geomTask!=null){
   GeometryAnalysis=geomTask.GetAwaiter().GetResult();
   if(!string.IsNullOrEmpty(GeometryAnalysis.LstSummary))Log.Append(GeometryAnalysis.LstSummary);
  }
  if(projectionLog.Length>0)
   Log.AppendLine().AppendLine("Trial ADP projections (including rejected trials)").Append(projectionLog).AppendLine();
  timer.Stop();Seconds=timer.Elapsed.TotalSeconds;Print(string.Format(Model.CI,"Total elapsed time: {0:F2} s",Seconds),true);
  }finally{
   if(initRankTask!=null){
    try{
     string rkStr=initRankTask.GetAwaiter().GetResult().ToString(Model.CI);
     Log.Replace("__XTR_INIT_RANK__",rkStr);
     pendingConsole.Replace("__XTR_INIT_RANK__",rkStr);
    }catch{}
   }
   FlushConsole();
  }
 }
 public bool ForceCif,FastIo;
 internal bool CompactDiagnostics;
 public void Write(string basename){
  Task<string[]> resTask=Task.Run(()=>{
   string resTxt,resHash;
long prof_res=StageWatch.Now();
   model.WriteResWithInfo(basename+".res",FinalStats,this,out resTxt,out resHash);
StageWatch.ParallelCost("res",prof_res);
   return new[]{resTxt,resHash};
  });
  Parallel.Invoke(
   delegate{
    resTask.GetAwaiter().GetResult();
   },
   delegate{
    // Keep small independent files off the serial path. Parallel.Invoke
    // joins all writers before validation or publication can begin.
long prof_diagnostic_files=StageWatch.Now();
    if(Uncertainty!=null)Uncertainty.Write(basename+".uncertainty-summary.json");
    model.WriteRestraintDiagnostics(basename+".restraints.csv");
    if(GeometryAnalysis!=null&&GeometryAnalysis.Planes.Count>0)GeometryAnalysis.WritePlanesCsv(basename+".planes.csv");
StageWatch.ParallelCost("diagnostic_files",prof_diagnostic_files);
   },
   delegate{
long prof_diagnostic_files=StageWatch.Now();
    if(Absolute!=null)Absolute.Write(basename);
StageWatch.ParallelCost("diagnostic_files",prof_diagnostic_files);
   },
   delegate{
long prof_diagnostic_files=StageWatch.Now();
    File.WriteAllText(basename+".lst",Log.ToString(),new UTF8Encoding(false));
    File.WriteAllLines(basename+".cycles.csv",History,new UTF8Encoding(false));
StageWatch.ParallelCost("diagnostic_files",prof_diagnostic_files);
   },
   delegate{
long prof_diagnostic_files=StageWatch.Now();
    XlParameterInfo[] pInfos=model.GetXlParameterInfos();
    var p=new StringBuilder(model.Parameters.Count*72+80);
    p.Append("parameter,value,standard_uncertainty,last_shift,shift_over_su,xl_parameter\n");
    for(int i=0;i<model.Parameters.Count;i++){
     p.Append(model.Parameters[i].Name).Append(',').Append(model.Parameters[i].Value.ToString("G17",Model.CI)).Append(',');
     if(StandardUncertainties!=null)p.Append(StandardUncertainties[i].ToString("G17",Model.CI));
     p.Append(',');
     if(lastStep!=null&&i<lastStep.Length)p.Append(lastStep[i].ToString("G17",Model.CI));
     p.Append(',');
     if(lastStep!=null&&StandardUncertainties!=null&&i<lastStep.Length&&StandardUncertainties[i]>0)p.Append((lastStep[i]/StandardUncertainties[i]).ToString("G17",Model.CI));
     p.Append(',');
     if(pInfos!=null&&i<pInfos.Length&&pInfos[i]!=null)p.Append(pInfos[i].CompactLabel);
     p.AppendLine();
    }
    File.WriteAllText(basename+".parameters.csv",p.ToString(),new UTF8Encoding(false));
StageWatch.ParallelCost("diagnostic_files",prof_diagnostic_files);
   },
   delegate{
    string resHash=resTask.GetAwaiter().GetResult()[1];
long prof_reflection_files=StageWatch.Now();
    ReflectionDiagnostics.Write(basename,model,null,resHash,true,FastIo);
StageWatch.ParallelCost("reflection_files",prof_reflection_files);
   },
   delegate{
    if(FastIo)return;
    string[] prebuilt=prebuiltSelectionAuditTask!=null?prebuiltSelectionAuditTask.GetAwaiter().GetResult():null;
    ReflectionReport.WriteSelectionAuditCsv(basename,model,prebuilt);
   },
   delegate{
long prof_map_file=StageWatch.Now();
    if(Map!=null)Map.Write(basename,model,FastIo);
StageWatch.ParallelCost("map_file",prof_map_file);
   },
   delegate{
long prof_fcfs=StageWatch.Now();
    bool sameList=(!model.HasExplicitList||Math.Abs(model.ListCode)==4)&&!model.HasExplicitListMultiplier;
    if(!FastIo&&!sameList)FcfWriter.WriteList4(basename+".intensities.fcf",basename,model,Final,false);
    FcfWriter.Write(basename+".fcf",basename,model,Final,gpu);
    if(!FastIo&&sameList)File.Copy(basename+".fcf",basename+".intensities.fcf",true);
    if(Map!=null){
     Map.WriteFcf(basename+".phases.fcf",model);
    }
StageWatch.ParallelCost("fcfs",prof_fcfs);
   },
   delegate{
    if(model.GenerateCif||ForceCif){
     if(cifStatsPrewarmTask!=null)cifStatsPrewarmTask.GetAwaiter().GetResult();
long prof_cif=StageWatch.Now();
     CifOutput.Write(basename,model,this,null,resTask);
StageWatch.ParallelCost("cif",prof_cif);
    }
   }
  );
 }
}
}
