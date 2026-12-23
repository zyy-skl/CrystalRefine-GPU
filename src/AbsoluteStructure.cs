using System;
using System.IO;
using System.Linq;
using System.Text;
using System.Collections.Generic;
namespace XtalRefine {
public sealed class BijvoetPair {
 public int H,K,L;public double Plus,Minus,SigmaPlus,SigmaMinus,CalcPlus,CalcMinus;
 public double Difference {get{return Plus-Minus;}}
 public double CalculatedDifference {get{return CalcPlus-CalcMinus;}}
 public double Variance {get{return SigmaPlus*SigmaPlus+SigmaMinus*SigmaMinus;}}
}
public sealed class AbsoluteResult {
 public double Flack=double.NaN,FlackSu=double.NaN,Hooft=double.NaN,HooftSu=double.NaN;
 public double ParsonsFlack=double.NaN,ParsonsFlackSu=double.NaN,ClassicalFlack=double.NaN,ClassicalFlackSu=double.NaN;
 public int ParsonsQuotientCount=0;
 public double P2True=double.NaN,P2False=double.NaN,P3True=double.NaN,P3False=double.NaN,P3Twin=double.NaN;
 public string FlackMethod="not available",Reason="";public List<BijvoetPair> Pairs=new List<BijvoetPair>();
 public bool HasFlack {get{return Finite(Flack)&&Finite(FlackSu)&&FlackSu>=0;}}
 public bool HasParsons {get{return ParsonsQuotientCount>=10&&Finite(ParsonsFlack)&&Finite(ParsonsFlackSu)&&ParsonsFlackSu>=0;}}
 public bool HasClassical {get{return Finite(ClassicalFlack)&&Finite(ClassicalFlackSu)&&ClassicalFlackSu>=0;}}
 public bool HasHooft {get{return Finite(Hooft)&&Finite(HooftSu)&&HooftSu>0;}}
 public static bool Finite(double x){return !double.IsNaN(x)&&!double.IsInfinity(x);}
 public static string Format(double value,double su){return Finite(value)&&Finite(su)?CifOutput.WithSu(value,su):"n/a";}
 public string Details {get{return (HasFlack?"Flack x "+FlackMethod+". ":"")+"Hooft y: Gaussian Bijvoet-difference likelihood (Hooft, Straver & Spek, 2008, J. Appl. Cryst. 41, 96-103), unbounded Gaussian parameter; "+Pairs.Count+" measured acentric Bijvoet pairs. P2 compares untwinned original/inverted structures with equal priors; P3 additionally includes a 50:50 inversion twin, with equal discrete priors. No automatic error rescaling, outlier rejection or Student-t model. "+Reason;}}
 public void Write(string stem){
  var text=new StringBuilder();
  text.AppendLine(Details);
  if(HasParsons){
   if(HasClassical)text.AppendLine("Flack x (classical fit to all intensities) = "+Format(ClassicalFlack,ClassicalFlackSu));
   text.AppendLine("Flack x (Parsons' method, "+ParsonsQuotientCount.ToString(Model.CI)+" selected quotients) = "+Format(ParsonsFlack,ParsonsFlackSu));
  }
  text.AppendLine("Flack x = "+Format(Flack,FlackSu));
  text.AppendLine("Hooft y = "+Format(Hooft,HooftSu));
  text.AppendLine("P2(true/inverted) = "+P2True.ToString("G12",Model.CI)+" / "+P2False.ToString("G12",Model.CI));
  text.AppendLine("P3(true/inverted/racemic twin) = "+P3True.ToString("G12",Model.CI)+" / "+P3False.ToString("G12",Model.CI)+" / "+P3Twin.ToString("G12",Model.CI));
  File.WriteAllText(stem+".absolute.txt",text.ToString(),new UTF8Encoding(false));
  const string header="h,k,l,I_plus,sigma_plus,I_minus,sigma_minus,I_calc_plus,I_calc_minus,delta_observed,delta_calculated,sigma_delta\n";
  if(Pairs.Count==0){File.WriteAllText(stem+".absolute.csv",header,new UTF8Encoding(false));return;}
  // Format independent ranges in parallel but emit in the original pair
  // order. Keep the exact G17 strings for all nine floating-point fields.
  int width=Math.Max(384,(Pairs.Count+7)/8),count=(Pairs.Count+width-1)/width;
  var parts=new string[count];
  Action<int> format=i=>{
   int start=i*width,end=Math.Min(Pairs.Count,start+width);
   var csv=new StringBuilder((end-start)*200);
   for(int j=start;j<end;j++){
    var q=Pairs[j];
    FastFmt.AppendInt(csv,q.H);csv.Append(',');
    FastFmt.AppendInt(csv,q.K);csv.Append(',');
    FastFmt.AppendInt(csv,q.L);csv.Append(',');
    csv.Append(q.Plus.ToString("G17",Model.CI)).Append(',').Append(q.SigmaPlus.ToString("G17",Model.CI)).Append(',');
    csv.Append(q.Minus.ToString("G17",Model.CI)).Append(',').Append(q.SigmaMinus.ToString("G17",Model.CI)).Append(',');
    csv.Append(q.CalcPlus.ToString("G17",Model.CI)).Append(',').Append(q.CalcMinus.ToString("G17",Model.CI)).Append(',');
    csv.Append(q.Difference.ToString("G17",Model.CI)).Append(',').Append(q.CalculatedDifference.ToString("G17",Model.CI)).Append(',');
    csv.AppendLine(Math.Sqrt(q.Variance).ToString("G17",Model.CI));
   }
   parts[i]=csv.ToString();
  };
  if(count>1)System.Threading.Tasks.Parallel.For(0,count,format);else format(0);
  using(var sw=new StreamWriter(stem+".absolute.csv",false,new UTF8Encoding(false),16384)){
   sw.Write(header);for(int i=0;i<count;i++)sw.Write(parts[i]);
  }
 }
}
public static class AbsoluteStructure {
 public static Eval Inverse(Model m,Func<Eval> calculate){double[] saved=m.Scattering;double[] inverse=(double[])saved.Clone();for(int i=1;i<inverse.Length;i+=2)inverse[i]=-inverse[i];try{m.Scattering=inverse;return calculate();}finally{m.Scattering=saved;}}
 public static Eval Evaluate(Model m,bool derivatives,Func<Eval> single){Eval plus=single();if(m.FlackIndex<0)return plus;Eval minus=Inverse(m,single);double x=m.Parameters[m.FlackIndex].Value;plus.SingleIntensity=(double[])plus.Intensity.Clone();plus.InverseIntensity=minus.Intensity;if(plus.UnextinguishedF2!=null&&minus.UnextinguishedF2!=null)for(int i=0;i<plus.UnextinguishedF2.Length;i++)plus.UnextinguishedF2[i]=(1-x)*plus.UnextinguishedF2[i]+x*minus.UnextinguishedF2[i];int n=m.Parameters.Count;for(int i=0;i<plus.Intensity.Length;i++){double fp=plus.Intensity[i],fm=minus.Intensity[i];plus.Intensity[i]=(1-x)*fp+x*fm;if(derivatives){for(int j=0;j<n;j++)plus.Jacobian[i*n+j]=(1-x)*plus.Jacobian[i*n+j]+x*minus.Jacobian[i*n+j];plus.Jacobian[i*n+m.FlackIndex]=fm-fp;}}return plus;}
 sealed class Aggregate {public HklKey Hkl;public double Weight,Observed,Calculated;}
 static List<BijvoetPair> Pair(Model m,Eval single){var groups=new Dictionary<HklKey,Aggregate>(m.Reflections.Count);for(int i=0;i<m.Reflections.Count;i++){Reflection q=m.Reflections[i];if(!q.UseForRefinement)continue;HklKey key=m.EquivalentKey(q.H,q.K,q.L);Aggregate a;if(!groups.TryGetValue(key,out a)){a=new Aggregate{Hkl=key,Calculated=single.Intensity[i]};groups[key]=a;}double w=1/(q.Sigma*q.Sigma);a.Weight+=w;a.Observed+=w*q.Observed;}
  var seen=new HashSet<HklKey>();var result=new List<BijvoetPair>(groups.Count/2+1);foreach(var entry in groups){Aggregate p=entry.Value;HklKey inverse=m.EquivalentKey(-p.Hkl.H,-p.Hkl.K,-p.Hkl.L);if(inverse.Equals(entry.Key)||!seen.Add(entry.Key))continue;Aggregate n;if(!groups.TryGetValue(inverse,out n))continue;seen.Add(inverse);result.Add(new BijvoetPair{H=p.Hkl.H,K=p.Hkl.K,L=p.Hkl.L,Plus=p.Observed/p.Weight,Minus=n.Observed/n.Weight,SigmaPlus=Math.Sqrt(1/p.Weight),SigmaMinus=Math.Sqrt(1/n.Weight),CalcPlus=p.Calculated,CalcMinus=n.Calculated});}return result;
 }
 public static void Hooft(AbsoluteResult result){double a=0,b=0,contrast=0,norm=0;foreach(var p in result.Pairs){double d=p.CalculatedDifference,w=1/p.Variance;a+=w*d*d;b+=w*d*p.Difference;contrast+=d*d;norm+=(p.CalcPlus+p.CalcMinus)*(p.CalcPlus+p.CalcMinus);}if(!(a>1e-20)||!AbsoluteResult.Finite(a)||contrast<=1e-24*Math.Max(1,norm)){result.Reason="No measurable calculated anomalous contrast in the available pairs.";return;}double gamma=b/a;result.Hooft=(1-gamma)/2;result.HooftSu=.5/Math.Sqrt(a);
  // Exact Gaussian posterior moments. Stable normalisation of the three
  // point-hypothesis likelihoods avoids exponent overflow/underflow.
  double[] logs={-.5*a*(1-gamma)*(1-gamma),-.5*a*(-1-gamma)*(-1-gamma),-.5*a*gamma*gamma};double shift=Math.Max(logs[0],logs[1]),first=Math.Exp(logs[0]-shift),second=Math.Exp(logs[1]-shift);result.P2True=first/(first+second);result.P2False=second/(first+second);shift=logs.Max();double[] probabilities=logs.Select(v=>Math.Exp(v-shift)).ToArray();double sum=probabilities.Sum();result.P3True=probabilities[0]/sum;result.P3False=probabilities[1]/sum;result.P3Twin=probabilities[2]/sum;
 }
 public static void Parsons(AbsoluteResult result){
  int total=result.Pairs.Count;
  if(total==0)return;
  var qo=new List<double>(total);
  var qc=new List<double>(total);
  var w0=new List<double>(total);
  double contrast=0,sumW0Qc2=0;
  for(int i=0;i<total;i++){
   BijvoetPair p=result.Pairs[i];
   double sp3=3.0*p.SigmaPlus,sm3=3.0*p.SigmaMinus;
   if(!(p.Plus>sp3&&p.Minus>sm3&&p.CalcPlus>sp3&&p.CalcMinus>sm3))continue;
   double so=p.Plus+p.Minus,sc=p.CalcPlus+p.CalcMinus;
   if(!(so>0.0&&sc>0.0))continue;
   double so2=so*so;
   double varQ=4.0*(p.Minus*p.Minus*p.SigmaPlus*p.SigmaPlus+p.Plus*p.Plus*p.SigmaMinus*p.SigmaMinus)/(so2*so2);
   if(!(varQ>0.0)||!AbsoluteResult.Finite(varQ))continue;
   double qObs=(p.Plus-p.Minus)/so,qCalc=(p.CalcPlus-p.CalcMinus)/sc,wi=1.0/varQ;
   if(!AbsoluteResult.Finite(qObs)||!AbsoluteResult.Finite(qCalc)||!AbsoluteResult.Finite(wi))continue;
   qo.Add(qObs);qc.Add(qCalc);w0.Add(wi);
   contrast+=qCalc*qCalc;sumW0Qc2+=wi*qCalc*qCalc;
  }
  int n=qo.Count;
  result.ParsonsQuotientCount=n;
  if(n<10||!(sumW0Qc2>1e-20)||!AbsoluteResult.Finite(sumW0Qc2)||contrast<=1e-24*n)return;
  var w=new double[n];
  for(int i=0;i<n;i++)w[i]=w0[i];
  double m=0.0;
  for(int iter=0;iter<16;iter++){
   double swxx=0.0,swxy=0.0;
   for(int i=0;i<n;i++){
    double wi=w[i],qci=qc[i];
    swxx+=wi*qci*qci;
    swxy+=wi*qci*qo[i];
   }
   if(!(swxx>1e-30)||!AbsoluteResult.Finite(swxx))return;
   double nextM=swxy/swxx;
   for(int i=0;i<n;i++){
    double r=qo[i]-nextM*qc[i],w0i=w0[i];
    w[i]=w0i/(1.0+0.2*w0i*r*r);
   }
   bool converged=iter>0&&Math.Abs(nextM-m)<=1e-13*Math.Max(1.0,Math.Abs(nextM));
   m=nextM;
   if(converged)break;
  }
  double finalSwxx=0.0,finalSwxy=0.0;
  for(int i=0;i<n;i++){
   double wi=w[i],qci=qc[i];
   finalSwxx+=wi*qci*qci;
   finalSwxy+=wi*qci*qo[i];
  }
  if(!(finalSwxx>1e-30)||!AbsoluteResult.Finite(finalSwxx))return;
  m=finalSwxy/finalSwxx;
  double s2=0.0;
  for(int i=0;i<n;i++){
   double r=qo[i]-m*qc[i];
   s2+=w0[i]*r*r;
  }
  s2/=n-1;
  result.ParsonsFlack=0.5*(1.0-m);
  result.ParsonsFlackSu=0.5*Math.Sqrt(Math.Max(0.0,s2/finalSwxx));
 }
 static void PostFlack(Model m,Refiner refiner,Eval plus,Eval minus,AbsoluteResult result){
  double a=0,b=0,c=0,u=0,v=0;
  double[] weights=Calculation.Weights(m,plus);
  for(int i=0;i<m.Reflections.Count;i++){
   double s=(plus.Intensity[i]+minus.Intensity[i])/2,d=(plus.Intensity[i]-minus.Intensity[i])/2,w=weights[i],obs=m.Reflections[i].Observed;
   a+=w*s*s;b+=w*s*d;c+=w*d*d;u+=w*s*obs;v+=w*d*obs;
  }
  double det=a*c-b*b;
  if(!(det>1e-20*Math.Max(1,a*c)))return;
  double scale=(c*u-b*v)/det,gamma=(a*v-b*u)/det;
  if(!(scale>0))return;
  double objective=0;
  for(int i=0;i<m.Reflections.Count;i++){
   double s=(plus.Intensity[i]+minus.Intensity[i])/2,d=(plus.Intensity[i]-minus.Intensity[i])/2,delta=m.Reflections[i].Observed-scale*s-gamma*d;
   objective+=weights[i]*delta*delta;
  }
  int laueDof=(refiner!=null&&refiner.Uncertainty!=null)?(refiner.Uncertainty.LaueUniqueCount-m.Parameters.Count-m.LsExtraParameters):0;
  int dof=laueDof>0?laueDof:Math.Max(1,m.RefinementReflectionCount-2);
  double variance=objective/dof;
  double varX=.25*variance/det*(gamma*gamma*c/Math.Pow(scale,4)+a/(scale*scale)+2*gamma*b/Math.Pow(scale,3));
  result.ClassicalFlack=(1-gamma/scale)/2;
  result.ClassicalFlackSu=Math.Sqrt(Math.Max(0,varX));
 }
 public static AbsoluteResult Analyse(Model m,Refiner refiner,Func<Eval> single){
  var result=new AbsoluteResult();
  if(m.NeutronProbe){result.Reason="Absolute-structure statistics are not reported for nuclear scattering.";return result;}
  if(m.Centric){result.Reason="Centrosymmetric space group: Flack/Hooft are not applicable.";return result;}
  if(!m.Elements.Any(e=>e.Fpp!=0)){result.Reason="No imaginary anomalous scattering factors (f-double-prime = 0).";return result;}
  if(m.UseMultiTwinPath){
   if(m.IsMultiDomainTwin&&m.TwinN<0&&m.BasfParameterIndices!=null){
    int rotComp=(-m.TwinN)/2,np=m.Parameters.Count;
    double invFrac=0,invVar=0;bool hasCov=refiner.Covariance!=null;
    for(int c=0;c<rotComp;c++){
     int pA=m.BasfParameterIndices[rotComp-1+c];
     invFrac+=m.Parameters[pA].Value;
     if(hasCov){
      for(int c2=0;c2<rotComp;c2++){
       int pB=m.BasfParameterIndices[rotComp-1+c2];
       invVar+=refiner.Covariance[pA*np+pB];
      }
     }
    }
    result.Flack=invFrac;
    result.FlackSu=hasCov?Math.Sqrt(Math.Max(0,invVar)):double.NaN;
    result.FlackMethod="from sum of inverted-hand BASF fractions in "+m.TwinComponentCount+"-component composite rotation+inversion TWIN refinement (full-matrix covariance)";
    result.Reason="Multi-component composite TWIN active; post-refinement Bijvoet-quotient Hooft y is suppressed for overlapped twin reflections.";
    if(result.HasFlack&&result.FlackSu>=.1)result.Reason+=" Flack s.u. >= 0.1: weak absolute-structure information.";
    return result;
   }
   result.Reason=m.FixedSeparateDomains?"HKLF 5 with fixed equal fractions and no overlapping observations. No BASF was specified.":m.IsHklf5
    ?"Multi-domain HKLF 5 refinement active ("+m.TwinComponentCount+" component(s)); twin domain fractions are refined via BASF rather than single-crystal Bijvoet pairs."
    :"General "+m.TwinComponentCount+"-component TWIN refinement active; twin domain fractions are refined via BASF rather than single-crystal Bijvoet pairs.";
   return result;
  }
  Eval plus=(m.FlackIndex<0&&refiner!=null&&refiner.Final!=null&&refiner.Final.Intensity!=null&&refiner.Final.Intensity.Length==m.Reflections.Count)?refiner.Final:single();
  result.Pairs=Pair(m,plus);
  if(m.FlackIndex>=0){
   result.Flack=m.Parameters[m.FlackIndex].Value;
   result.FlackSu=refiner.StandardUncertainties==null?double.NaN:refiner.StandardUncertainties[m.FlackIndex];
   result.FlackMethod="from full-matrix inversion-twin refinement with coordinates, ADPs, scale and other active parameters";
  }
  if(result.Pairs.Count==0){result.Reason="No measured acentric Bijvoet pairs; Hooft and automatic post-refinement Flack are unavailable. Data may have been Friedel-merged.";return result;}
  Hooft(result);
  if(m.FlackIndex<0&&result.HasHooft){
   Parsons(result);
   Eval inverse=Inverse(m,single);
   PostFlack(m,refiner,plus,inverse,result);
   if(result.HasParsons){
    result.Flack=result.ParsonsFlack;
    result.FlackSu=result.ParsonsFlackSu;
    result.FlackMethod="determined using "+result.ParsonsQuotientCount.ToString(Model.CI)+" quotients [(I+)-(I-)]/[(I+)+(I-)] (Parsons, Flack and Wagner, Acta Cryst. B69 (2013) 249-259)"+(result.HasClassical?"; classical fit to all intensities = "+AbsoluteResult.Format(result.ClassicalFlack,result.ClassicalFlackSu):"");
   }else if(result.HasClassical){
    result.Flack=result.ClassicalFlack;
    result.FlackSu=result.ClassicalFlackSu;
    result.FlackMethod="by classical post-refinement fit to all intensities with atomic parameters held fixed (only "+result.ParsonsQuotientCount.ToString(Model.CI)+" quotients met Io > 3sigma and Ic > 3sigma; >= 10 required for Parsons' method)";
   }
  }
  if(result.HasHooft&&result.HooftSu>=.1)result.Reason+=" Hooft s.u. >= 0.1: weak absolute-structure information; do not assign absolute configuration from the point estimate alone.";
  if(result.HasFlack&&result.FlackSu>=.1)result.Reason+=" Flack s.u. >= 0.1: weak absolute-structure information.";
  return result;
 }
}
public sealed partial class Model {
 public int FlackIndex=-1;public bool InversionTwinRequested;public double InitialTwinFraction=.1;
 public void EnableInversionTwin(){
  if(NeutronProbe)throw new Exception("NEUT does not support inversion-twin refinement");
  if(SwatRequested)throw new Exception("SWAT with inversion twinning is unsupported");
  if(FlackIndex>=0)return;
  if(Centric)throw new Exception("An inversion-twin Flack parameter is undefined for a centrosymmetric group");
  if(!Elements.Any(e=>e.Fpp!=0))throw new Exception("Inversion-twin refinement needs nonzero anomalous scattering f-double-prime");
  ModelLimits.Reflections(Reflections.Count,Parameters.Count+1,RefinementReflectionCount);
  if(!HasSampleBijvoetContrast()){
   Eval plus=Calculation.CpuSingle(this,false),minus=AbsoluteStructure.Inverse(this,()=>Calculation.CpuSingle(this,false));
   double difference=0,norm=0;
   for(int i=0;i<plus.Intensity.Length;i++){difference+=Math.Pow(plus.Intensity[i]-minus.Intensity[i],2);norm+=Math.Pow(plus.Intensity[i]+minus.Intensity[i],2);}
   if(difference<=1e-24*Math.Max(1,norm))throw new Exception("No calculated Bijvoet contrast for inversion-twin Flack refinement");
  }
  FlackIndex=Parameters.Count;Parameters.Add(new Parameter("Flack_x(inversion twin)",InitialTwinFraction));Notices.Add("Twin: 2-component inversion twin (full-matrix Flack x)");
 }
 bool HasSampleBijvoetContrast(){
  int nr=Reflections.Count,na=Atoms.Count,ne=Elements.Count,ns=Symmetry.Count;
  if(nr==0||na==0)return false;
  double[] atoms=Packed();
  double scale2=Parameters[0].Value*Parameters[0].Value;
  int step=Math.Max(1,nr/48);
  double diff=0,norm=0;
  const double twoPi=2.0*Math.PI,m2Pi2=-2.0*Math.PI*Math.PI,m8Pi2=-8.0*Math.PI*Math.PI;
  for(int r=0;r<nr;r+=step){
   Reflection q=Reflections[r];
   double h0=q.H,k0=q.K,l0=q.L,ss=q.S2;
   double pr=(FabContribution!=null)?FabContribution[r*2]:0.0,pi=(FabContribution!=null)?FabContribution[r*2+1]:0.0;
   double mr=pr,mi=pi;
   for(int a=0;a<na;a++){
    int ao=a*10,e=Atoms[a].Element;
    double f=Scattering[(r*ne+e)*2],g=Scattering[(r*ne+e)*2+1],occ=atoms[ao+3];
    bool iso=Atoms[a].Isotropic;
    double isoDw=iso?Math.Exp(m8Pi2*atoms[ao+4]*ss):0.0;
    for(int oi=0;oi<ns;oi++){
     SymOp op=Symmetry[oi];int[] rot=op.R,tr=op.T;
     double q0=h0*rot[0]+k0*rot[3]+l0*rot[6];
     double q1=h0*rot[1]+k0*rot[4]+l0*rot[7];
     double q2=h0*rot[2]+k0*rot[5]+l0*rot[8];
     double dw;
     if(iso)dw=isoDw;
     else{
      double rh=q0*Reciprocal[0],rk=q1*Reciprocal[1],rl=q2*Reciprocal[2];
      double u=rh*rh*atoms[ao+4]+rk*rk*atoms[ao+5]+rl*rl*atoms[ao+6]+2*rk*rl*atoms[ao+7]+2*rh*rl*atoms[ao+8]+2*rh*rk*atoms[ao+9];
      dw=Math.Exp(m2Pi2*u);
     }
     double ph=twoPi*(q0*atoms[ao]+q1*atoms[ao+1]+q2*atoms[ao+2]+(h0*tr[0]+k0*tr[1]+l0*tr[2])/24.0);
     double c=Math.Cos(ph),s=Math.Sin(ph),odw=occ*dw;
     double fc=odw*f*c,fs=odw*f*s,gc=odw*g*c,gs=odw*g*s;
     pr+=fc-gs;pi+=fs+gc;
     mr+=fc+gs;mi+=fs-gc;
    }
   }
   double ip=scale2*(pr*pr+pi*pi),im=scale2*(mr*mr+mi*mi);
   double d=ip-im,sm=ip+im;
   diff+=d*d;norm+=sm*sm;
  }
  return diff>1e-20*Math.Max(1.0,norm);
 }
}
}
