using System;
using System.IO;
using System.Linq;
using System.Collections.Generic;
namespace XtalRefine {
// A global covariance scale following the Laue-unique observation convention.
// The least-squares objective, weights, normal matrix and ordinary GooF are unchanged.
public sealed class LaueUncertaintyInfo {
 public int ObservationCount,LaueUniqueCount,RetainedLaueUniqueCount,ParameterCount,RestraintRank;
 public int ObservationDegreesOfFreedom,LaueDegreesOfFreedom;
 public double OrdinaryVariance,CorrectedVariance,CovarianceMultiplier,StandardUncertaintyMultiplier;
 public bool VarianceAvailable {get{return LaueDegreesOfFreedom>0;}}
 public bool? CovarianceValid;
 public bool Available {get{return VarianceAvailable&&CovarianceValid!=false;}}
 public string Termination="not_run",LastBlock="",Arithmetic="";
 public int ZeroRows,AcceptedCycles,ProjectedTrials,RejectedMoves;
 public int RequestedCycles {get;private set;}
 public string PreviousRefinementStatus {get;private set;}
 internal string EvaluationNote {
  get{
   if(RequestedCycles!=0)return "";
   string note="Zero-cycle evaluation. Convergence was not tested. ";
   if(PreviousRefinementStatus==null)return note+"Previous refinement status unknown. ";
   if(PreviousRefinementStatus=="ambiguous")return note+"Conflicting input history. Review the original refinement. ";
   note+="Input history reports "+PreviousRefinementStatus+" for an earlier refinement. ";
   if(PreviousRefinementStatus=="boundary_review")note+="Review boundary parameters and their approximate standard uncertainties. ";
   else if(PreviousRefinementStatus=="npd_review")note+="Check the displacement parameters before use. ";
   return note;
  }
 }
 public int? NormalRank;
 public double ExcludedPenalty,LastLambda=double.NaN,MinimumU=double.NaN,UnconstrainedShift=double.NaN;
 static HklKey CanonicalKey(Model m,int h0,int k0,int l0){
  m.EnsureFlatSymmetry();
  int[] rot=m.laueRotFlat;int rc=m.laueRotCount;
  int bh=h0,bk=k0,bl=l0;
  if(-l0>bl||(-l0==bl&&(-k0>bk||(-k0==bk&&-h0>bh)))){bh=-h0;bk=-k0;bl=-l0;}
  for(int oi=1;oi<rc;oi++){
   int ro=oi*9;
   int ih=rot[ro]*h0+rot[ro+3]*k0+rot[ro+6]*l0;
   int ik=rot[ro+1]*h0+rot[ro+4]*k0+rot[ro+7]*l0;
   int il=rot[ro+2]*h0+rot[ro+5]*k0+rot[ro+8]*l0;
   if(il>bl||(il==bl&&(ik>bk||(ik==bk&&ih>bh)))){bh=ih;bk=ik;bl=il;}
   ih=-ih;ik=-ik;il=-il;
   if(il>bl||(il==bl&&(ik>bk||(ik==bk&&ih>bh)))){bh=ih;bk=ik;bl=il;}
  }
  return new HklKey(bh,bk,bl);
 }
 // A multi-domain observation is a multiset of (domain, Laue index).
 // Sorting removes dependence on the positive terminal row and line order.
 struct ComponentKey : IEquatable<ComponentKey>,IComparable<ComponentKey> {
  readonly int domain;
  readonly HklKey index;
  public ComponentKey(int d,HklKey hkl){domain=d;index=hkl;}
  public int CompareTo(ComponentKey other){
   int c=domain.CompareTo(other.domain);
   if(c==0)c=index.H.CompareTo(other.index.H);
   if(c==0)c=index.K.CompareTo(other.index.K);
   if(c==0)c=index.L.CompareTo(other.index.L);
   return c;
  }
  public bool Equals(ComponentKey other){return domain==other.domain&&index.Equals(other.index);}
  public override int GetHashCode(){unchecked{return domain*397^index.GetHashCode();}}
 }
 struct ObsLaueKey : IEquatable<ObsLaueKey> {
  readonly ComponentKey single;
  readonly ComponentKey[] components;
  public ObsLaueKey(Model m,int i){
   Reflection q=m.Reflections[i];
   if(!m.IsHklf5||m.ObsSubStarts[i+1]-m.ObsSubStarts[i]==1){
    single=new ComponentKey(m.IsHklf5?q.PrimaryDomain:0,CanonicalKey(m,q.H,q.K,q.L));
    components=null;
    return;
   }
   single=default(ComponentKey);
   int first=m.ObsSubStarts[i];
   components=new ComponentKey[m.ObsSubStarts[i+1]-first];
   for(int j=0;j<components.Length;j++){
    TwinSubReflection t=m.SubReflections[first+j];
    components[j]=new ComponentKey(t.Domain+1,CanonicalKey(m,t.H,t.K,t.L));
   }
   Array.Sort(components);
  }
  public bool Equals(ObsLaueKey q){
   if(components==null||q.components==null)return components==q.components&&single.Equals(q.single);
   if(components.Length!=q.components.Length)return false;
   for(int j=0;j<components.Length;j++)if(!components[j].Equals(q.components[j]))return false;
   return true;
  }
  public override bool Equals(object o){return o is ObsLaueKey&&Equals((ObsLaueKey)o);}
  public override int GetHashCode(){
   if(components==null)return single.GetHashCode();
   int h=components.Length;
   unchecked{for(int j=0;j<components.Length;j++)h=h*397^components[j].GetHashCode();}
   return h;
  }
 }
 public static int UniqueCount(Model m,bool activeOnly){
  var keys=new HashSet<ObsLaueKey>();
  for(int i=0;i<m.Reflections.Count;i++){
   Reflection q=m.Reflections[i];
   if(!activeOnly||q.UseForRefinement)keys.Add(new ObsLaueKey(m,i));
  }
  return keys.Count;
 }
 public static LaueUncertaintyInfo Create(Model m,Stats stats){return Create(m,stats,-1);}
 internal static LaueUncertaintyInfo Create(Model m,Stats stats,int precomputedRestraintRank){
  int[] counts=m.Selection==null?null:m.Selection.Counts;
  if(counts==null){
  var activeKeys=new HashSet<ObsLaueKey>();
  HashSet<ObsLaueKey> allKeys=null;
  int obsCount=0;
  for(int i=0;i<m.Reflections.Count;i++){
   Reflection q=m.Reflections[i];
   var k=new ObsLaueKey(m,i);
   if(q.UseForRefinement){obsCount++;activeKeys.Add(k);}
   else if(allKeys==null)allKeys=new HashSet<ObsLaueKey>(activeKeys);
   if(allKeys!=null)allKeys.Add(k);
  }
  counts=new[]{obsCount,activeKeys.Count,allKeys==null?activeKeys.Count:allKeys.Count};
  if(m.Selection!=null)m.Selection.Counts=counts;
  }
  int rank=precomputedRestraintRank>=0?precomputedRestraintRank:m.RestraintCount;
  var info=new LaueUncertaintyInfo{ObservationCount=counts[0],LaueUniqueCount=counts[1],RetainedLaueUniqueCount=counts[2],ParameterCount=m.Parameters.Count,RestraintRank=rank};
  info.RequestedCycles=m.Cycles;
  info.PreviousRefinementStatus=m.PreviousStatusForEvaluation();
  info.ObservationDegreesOfFreedom=info.ObservationCount+info.RestraintRank-info.ParameterCount-m.LsExtraParameters;
  info.LaueDegreesOfFreedom=info.LaueUniqueCount+info.RestraintRank-info.ParameterCount-m.LsExtraParameters;
  info.ZeroRows=m.ConstantRows;
  info.ExcludedPenalty=Math.Min(stats.RestraintObjective,Math.Max(0,m.ConstantPenalty*m.cycleWeight));
  double residual=stats.Objective+Math.Max(0,stats.RestraintObjective-info.ExcludedPenalty);
  info.OrdinaryVariance=info.ObservationDegreesOfFreedom>0?residual/info.ObservationDegreesOfFreedom:double.NaN;
  info.CorrectedVariance=info.Available?residual/info.LaueDegreesOfFreedom:double.NaN;
  info.CovarianceMultiplier=info.Available?(double)info.ObservationDegreesOfFreedom/info.LaueDegreesOfFreedom:double.NaN;
  info.StandardUncertaintyMultiplier=Math.Sqrt(info.CovarianceMultiplier);
  return info;
 }
 public string Details {get{return "Refinement status "+Termination+". "+(CovarianceValid==false?"WARNING: covariance unavailable ("+(VarianceAvailable?"undamped normal matrix singular or factorization failed":"nonpositive effective degrees of freedom")+"). ":"")+
  "Zero-sensitivity restraint penalty "+ExcludedPenalty.ToString("G10",Model.CI)+" excluded from the estimated variance only. Weights and objective are unchanged. "+Arithmetic+" Laue-unique covariance scaling: "+ObservationCount+" active observations, "+LaueUniqueCount+" Laue-unique indices (point-group rotations plus inversion, Friedel mates counted together), "+ParameterCount+" independent parameters, restraint Jacobian rank "+RestraintRank+"; covariance variance=(data residual sum + restraint residual sum)/(Laue unique + restraint rank - parameters), denominator="+LaueDegreesOfFreedom+(VarianceAvailable?"; s.u. multiplier="+StandardUncertaintyMultiplier.ToString("G10",Model.CI):"; non-positive effective degrees of freedom, standard uncertainties unavailable")+". No variance floor at GooF=1. Ordinary/reflection GooF retains observation degrees of freedom. Conditional post-refinement Flack and Gaussian Hooft uncertainties retain their separate likelihood scales. Restraints use this engine's cycle weights/effective rank; this does not emulate all SHELXL restraint/error conventions.";}}
 static string N(double value){return double.IsNaN(value)||double.IsInfinity(value)?"null":value.ToString("G17",Model.CI);}
 public void Write(string path){File.WriteAllText(path,"{\n  \"method\": \"Laue-unique global covariance scale\",\n  \"active_observations\": "+ObservationCount+",\n  \"active_Laue_unique\": "+LaueUniqueCount+",\n  \"retained_Laue_unique\": "+RetainedLaueUniqueCount+",\n  \"independent_parameters\": "+ParameterCount+",\n  \"restraint_Jacobian_rank\": "+RestraintRank+",\n  \"ordinary_degrees_of_freedom\": "+ObservationDegreesOfFreedom+",\n  \"Laue_degrees_of_freedom\": "+LaueDegreesOfFreedom+",\n  \"ordinary_variance\": "+N(OrdinaryVariance)+",\n  \"corrected_variance\": "+N(CorrectedVariance)+",\n  \"covariance_multiplier\": "+N(CovarianceMultiplier)+",\n  \"standard_uncertainty_multiplier\": "+N(StandardUncertaintyMultiplier)+",\n  \"variance_floor_at_one\": false,\n  \"variance_scale_available\": "+(VarianceAvailable?"true":"false")+",\n  \"covariance_valid\": "+(CovarianceValid.HasValue?(CovarianceValid.Value?"true":"false"):"null")+",\n  \"normal_rank\": "+(NormalRank.HasValue?NormalRank.Value.ToString(Model.CI):"null")+",\n  \"requested_cycles\": "+RequestedCycles.ToString(Model.CI)+",\n  \"previous_refinement_status\": "+(PreviousRefinementStatus==null?"null":"\""+PreviousRefinementStatus+"\"")+",\n  \"termination_reason\": \""+Termination+"\",\n  \"arithmetic\": \""+Arithmetic+"\",\n  \"accepted_cycles\": "+AcceptedCycles+",\n  \"last_damping\": "+N(LastLambda)+",\n  \"minimum_adp_eigenvalue_A2\": "+N(MinimumU)+",\n  \"max_undamped_unconstrained_shift_over_su\": "+N(UnconstrainedShift)+",\n  \"projected_trials\": "+ProjectedTrials+",\n  \"last_projected_parameters\": \""+LastBlock.Replace("\\","\\\\").Replace("\"","\\\"")+"\",\n  \"displacement_rejections\": "+RejectedMoves+",\n  \"zero_sensitivity_restraints\": "+ZeroRows+",\n  \"penalty_excluded_from_variance\": "+N(ExcludedPenalty)+",\n  \"available\": "+(Available?"true":"false")+"\n}\n");}
}
}
