using System;
using System.Linq;
using System.Text;
using System.Collections.Generic;
namespace XtalRefine {
public sealed partial class Model {
 internal double ConstantPenalty;
 internal int ConstantRows;
 internal string CheckInputGeometry(){
  if(SimilarityRestraints.Count==0&&Restraints.Count==0)return null;
  double[] p=Packed();
  foreach(var g in SimilarityRestraints){
   double lo=double.MaxValue,hi=-1;Restraint longest=null,shortest=null;
   foreach(var pair in g.Pairs){
    double d=DistanceAccumulate(pair,p,null,null);
    if(d<lo){lo=d;shortest=pair;}if(d>hi){hi=d;longest=pair;}
   }
   if(longest!=null&&hi-lo>Math.Max(5.0,100*g.Sigma))
    return string.Format(CI,"Cycle 0: {0} line {1}, {2}-{3} {4:F3} A vs {5}-{6} {7:F3} A, spread {8:F1} sigma. Check atom labels, EQIV and cell images.",
     longest.SourceKind??"SAME",longest.SourceLine,Atoms[longest.A].Name,Atoms[longest.B].Name,hi,Atoms[shortest.A].Name,Atoms[shortest.B].Name,lo,(hi-lo)/g.Sigma);
  }
  foreach(var pair in Restraints){
   double d=DistanceAccumulate(pair,p,null,null),t=pair.TargetAt(this);
   if(Math.Abs(d-t)>Math.Max(5.0,100*pair.Sigma))
    return string.Format(CI,"Cycle 0: {0} line {1}, {2}-{3} {4:F3} A vs target {5:F3} A. Check atom labels, EQIV and cell images.",pair.SourceKind,pair.SourceLine,Atoms[pair.A].Name,Atoms[pair.B].Name,d,t);
  }
  return null;
 }
 internal void AppendDistanceDiagnostics(StringBuilder text){
  if(Restraints.Count==0&&SimilarityRestraints.Count==0)return;
  double[] p=Packed();
  foreach(var r in Restraints){
   double d=DistanceAccumulate(r,p,null,null),t=r.TargetAt(this),z=(d-t)/r.Sigma;
   text.AppendFormat(CI,"{0},{1},{2},0,{3:G17},1,{4},{5:G12},{6:G12},{7:G12},\n",r.SourceKind,Atoms[r.A].Name,Atoms[r.B].Name,r.Sigma,r.SourceLine,d,t,z*z);
  }
  int id=0;
  foreach(var group in SimilarityRestraints){
   int n=group.Pairs.Count;var ds=new double[n];double mean=0;id++;
   for(int i=0;i<n;i++){ds[i]=DistanceAccumulate(group.Pairs[i],p,null,null);mean+=ds[i];}
   mean/=n;
   for(int i=0;i<n;i++){
    var r=group.Pairs[i];double z=(ds[i]-mean)/group.Sigma;
    text.AppendFormat(CI,"{0},{1},{2},0,{3:G17},{4},{5},{6:G12},{7:G12},{8:G12},{9}\n",r.SourceKind??"SAME",Atoms[r.A].Name,Atoms[r.B].Name,group.Sigma,i==0?n-1:0,r.SourceLine,ds[i],mean,SimilarDistances.CenteredWeight*z*z,id);
   }
  }
 }
 // Never change a weight or a restraint target. Reject implausible individual
 // displacements before evaluating a trial and let LM retry from its baseline.
 internal bool SafeMove(double[] from,double[] to,out int atom){
  atom=-1;
  for(int a=0;a<Atoms.Count;a++){
   if(Atoms[a].RidingParent>=0)continue;
   int i=10*a;
   if(Quadratic(Metric,to[i]-from[i],to[i+1]-from[i+1],to[i+2]-from[i+2])>6.25){atom=a;return false;}
  }
  return true;
 }
}
public sealed partial class Refiner {
 public bool AllowExtremeRestraints;
 double[] lastTrialPacked;
 int projectedTrials,guardedTrials;string lastBlock;
 int physicalFraction=-1;
 bool requireLower,requireUpper;
 // A missing HKLF 5 domain makes its BASF indistinguishable from
 // overall scale. Do not regularize this away or invent its fraction.
 // An observed singleton, conversely, cannot carry negative intensity.
 void InspectTwinSupport(){
  if(model.BasfParameterIndices==null||model.BasfParameterIndices.Length==0)return;
  bool binary=model.BasfParameterIndices.Length==1;
  if(model.IsHklf5){
   var seen=new bool[model.TwinComponentCount];
   for(int r=0;r<model.Reflections.Count;r++)if(model.Reflections[r].UseForRefinement){
    int start=model.ObsSubStarts[r],end=model.ObsSubStarts[r+1];
    int active=0;
    for(int j=start;j<end;j++){
     var sub=model.SubReflections[j];
     if(model.SubFabContribution==null&&model.Absent(sub.H,sub.K,sub.L))continue;
     seen[sub.Domain]=true;
     active|=1<<sub.Domain;
    }
    if(binary){
     // In a mixed overlap the primary may be systematically extinct.
     // Only the active domain then determines the sign of Fo-model F².
     if(active==2)requireLower=true;
     if(active==1)requireUpper=true;
    }
   }
   for(int j=0;j<seen.Length;j++)if(!seen[j])
    Print("WARNING: no active HKLF 5 contribution from domain "+(j+1)+". BASF and scale may be linearly dependent. Verify component indices and BASF count.");
  }
  if(!binary||model.Cycles==0)return;
  physicalFraction=model.BasfParameterIndices[0];
  double f=model.Parameters[physicalFraction].Value;
  if(f>=0&&f<=1)return;
  // Negative estimates can be statistically meaningful. Do not project
  // an out-of-range estimate unless it actually gives negative F^2.
  double[] calc=Evaluate(false).Intensity;
  int worst=-1;
  for(int i=0;i<calc.Length;i++)if(calc[i]<0&&(worst<0||calc[i]<calc[worst]))worst=i;
  if(worst<0)return;
  var h=model.Reflections[worst];
  if(f<0)requireLower=true;else requireUpper=true;
  double edge=f<0?0:1;
  model.Parameters[physicalFraction].Value=edge;
  if(!model.Valid()||!AllNonNegativeFinite(Evaluate(false).Intensity)){
   model.Parameters[physicalFraction].Value=f;return;
  }
  projectedTrials++;lastBlock=model.Parameters[physicalFraction].Name;
  Print(string.Format(Model.CI,"WARNING: input {0}={1:G9} predicts negative F^2 ({2:G9}) for {3} {4} {5}. Restored feasibility at {0}={6}; boundary review required.",lastBlock,f,calc[worst],h.H,h.K,h.L,edge));
 }
 bool OutsideSupportedFraction(){
  if(physicalFraction<0)return false;
  double f=model.Parameters[physicalFraction].Value;
  return (requireLower&&f<0)||(requireUpper&&f>1);
 }
 // Only invoked for invalid trial states. Recover feasible motion of other
 // parameters by solving a reduced damped normal equation. Each trial starts
 // with a new unconstrained solve, so inward directions can be released.
 bool RecoverTrial(double[] initial,double[] before,double[] h,double[] rhs,double damping,ref double[] step){
  double[] trial=model.Packed();
  var blocked=new SortedDictionary<int,double>();
  DependencyMap deps=null;
  int n=initial.Length;
  if(OutsideSupportedFraction()){
   double edge=model.Parameters[physicalFraction].Value<0?0:1;
   blocked[physicalFraction]=edge-initial[physicalFraction];
  }
  for(int a=0;a<model.Atoms.Count;a++){
   int i=10*a;double upper=1.0/model.SiteOrders[a];
   if(trial[i+3]<0||trial[i+3]>upper+1e-5){
    if(before[i+3]>0.0001&&before[i+3]<upper-0.0001&&damping<1.0)continue;
    if(deps==null)deps=model.Dependencies();
    int s=deps.Starts[i+3];
    if(deps.Starts[i+4]-s==1&&Math.Abs(deps.Values[s])>1e-14){
     int k=deps.Indices[s];double target=trial[i+3]<0?0:upper;
     // Leave a small margin against round-off for linked complementary SOFs.
     double fix=(target-before[i+3])/deps.Values[s];
     if(Math.Abs(fix)>1e-12)fix*=1-1e-10;else fix=0;
     if(!blocked.ContainsKey(k)||Math.Abs(fix)<Math.Abs(blocked[k]))blocked[k]=fix;
    }
   }
   bool iso=model.Atoms[a].Isotropic;
   double x=trial[i+4],y=trial[i+5],z=trial[i+6],yz=trial[i+7],xz=trial[i+8],xy=trial[i+9];
   if(model.RecoverySite(a)&&model.AdpFeasible(trial,a))continue;
   double adpFloor=model.TrialFloor(a);
   if(iso&&x<adpFloor&&(adpFloor>0||model.RecoverySite(a))){
    if(deps==null)deps=model.Dependencies();
    int start=deps.Starts[i+4];
    if(deps.Starts[i+5]==start+1&&Math.Abs(deps.Values[start])>1e-14){
     int k=deps.Indices[start];double fix=(adpFloor+1e-14-before[i+4])/deps.Values[start];
     if(!blocked.ContainsKey(k)||Math.Abs(fix)<Math.Abs(blocked[k]))blocked[k]=fix;
    }
    continue;
   }
   if(iso?(x>0&&x<=5):(x>0&&x*y>xy*xy&&x*y*z+2*xy*xz*yz-x*yz*yz-y*xz*xz-z*xy*xy>0)){
    if(iso||model.UisoFloor<=0)continue;
    double l,m,highTrial;model.ComputePrincipalAdpValues(trial,a,out l,out m,out highTrial);
    if(l>=model.UisoFloor-1e-12)continue;
   }
   double low,mid,high;model.ComputePrincipalAdpValues(before,a,out low,out mid,out high);
   if(low>adpFloor+1e-4&&(!iso||low<4.9999))continue;
   double unconstrained;
   if(!iso&&model.TryPrincipalStep(a,before,trial,blocked,out unconstrained)){
    projectionLog.AppendFormat(Model.CI,"Cycle "+History.Count+" trial ADP projection {0}: minimum {1:G10} A^2 before repair, target {2:G10} A^2. Other two trial principal values unchanged.\n",model.FormatXlAtomIndex(a),unconstrained,adpFloor+1e-7);
    continue;
   }
   if(deps==null)deps=model.Dependencies();
   for(int v=deps.Starts[i+4];v<deps.Starts[i+(iso?5:10)];v++)
    if(deps.Values[v]!=0)blocked[deps.Indices[v]]=0;
  }
  if(blocked.Count==0||blocked.Count>=n)return false;
  int ext=model.ExtinctionIndex;
  if(ext>=0&&initial[ext]+step[ext]<=0)blocked[ext]=-initial[ext];
  double[] proposal;
  // Only a resident solve owns the current device normal system.
  // SWAT may have used a host equation or an EXTI-projected upload.
  if(gpu!=null&&h==null){
   if(!gpu.SolveRestricted(n,damping,blocked,out proposal))return false;
  }else{
   var mat=(double[])h.Clone();var b=(double[])rhs.Clone();
   foreach(var kv in blocked){
    int j=kv.Key;
    for(int i=0;i<n;i++)if(i!=j){b[i]-=mat[i*n+j]*kv.Value;mat[i*n+j]=mat[j*n+i]=0;}
    mat[j*n+j]=1;b[j]=(1+damping)*kv.Value;
   }
   if(!Calculation.Solve(mat,b,n,damping,out proposal))return false;
  }
  foreach(var kv in blocked)proposal[kv.Key]=kv.Value;
  for(int k=0;k<n;k++)model.Parameters[k].Value=initial[k]+proposal[k];
  if(!model.Valid()||OutsideSupportedFraction())return false;
  lastBlock=string.Join(" ",blocked.Keys.Select(k=>model.Parameters[k].Name));
  step=proposal;projectedTrials++;
  return true;
 }
 bool AcceptableTrial(double[] initial,double[] before,double[] h,double[] rhs,double damping,ref double[] step,out string reason){
  reason=null;double[] trial;
  if(!model.Valid(out trial)||OutsideSupportedFraction()){
   if(!RecoverTrial(initial,before,h,rhs,damping,ref step))return false;
   trial=model.Packed();
  }
  lastTrialPacked=trial;
  if(!AllowExtremeRestraints&&(model.Restraints.Count!=0||model.SimilarityRestraints.Count!=0)){
   int atom;if(!model.SafeMove(before,trial,out atom)){
    guardedTrials++;reason="trial displacement over 2.5 A for "+model.Atoms[atom].Name;return false;
   }
  }
  return true;
 }
}
}
