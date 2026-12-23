using System;
using System.Collections.Generic;
namespace XtalRefine {
public sealed partial class Model {
 internal SortedSet<int> PlanarAfixParents;
}
public sealed partial class Refiner {
 double ShiftRatio(int i,int n,double[] rhs,double variance){
    double x0=0,x1=0,x2=0,x3=0;int j=0,r=i*n;
    for(;j+3<n;j+=4){
     x0+=Covariance[r+j]*rhs[j];x1+=Covariance[r+j+1]*rhs[j+1];
     x2+=Covariance[r+j+2]*rhs[j+2];x3+=Covariance[r+j+3]*rhs[j+3];
    }
    for(;j<n;j++)x0+=Covariance[r+j]*rhs[j];
    double den=variance*StandardUncertainties[i];
    return den>0?Math.Abs((x0+x1+x2+x3)/den):0;
 }
 double[] ParallelShiftRatios(double[] rhs,int n,double variance){
  var z=new double[n];
  System.Threading.Tasks.Parallel.For(0,(n+63)/64,t=>{
   int end=Math.Min(n,t*64+64);
   for(int i=t*64;i<end;i++)z[i]=ShiftRatio(i,n,rhs,variance);
  });
  return z;
 }
 // The covariance has already been computed. For positive scale its product
 // with the final RHS gives the undamped GN step, including the restraints.
 // This is an unconstrained diagnostic, not a KKT certificate at a boundary.
 void RecordTermination(List<CycleShiftRecord> records,bool stopped,double[] rhs){
  var u=Uncertainty;
  if(model.PlanarAfixParents!=null)foreach(int atom in model.PlanarAfixParents)
   Print("Review: AFIX 1n near-planar centre "+model.FormatXlAtomIndex(atom)+" retained H orientation across a normal reversal. Check local geometry and disorder.");
  u.Arithmetic=gpu==null?"CPU FP64 normal equations and Cholesky.":"GPU FP64 structure factors, Ozaki-7 INT8 sliced products for normal equations, FP64 Cholesky.";
  if(inverseUpdates>0)u.Arithmetic+=" Final inverse includes "+inverseUpdates+" stiff distance row(s) by exact rank-one updates at full weight.";
  if(inverseFallback)u.Arithmetic+=" WARNING: direct stiff-row factorization fallback. Review conditioning.";
  int n=model.Parameters.Count;
  u.AcceptedCycles=records.Count;u.ProjectedTrials=projectedTrials;u.RejectedMoves=guardedTrials;u.LastBlock=lastBlock??"";
  if(records.Count>0)u.LastLambda=records[records.Count-1].UsedDamping;
  int maxIndex=-1;
  if(Covariance!=null&&u.CorrectedVariance>0&&records.Count>0){
   if(rhs==null)rhs=gpu.NormalRhs(n);
   double max=0;
   // Independent dot products. Preserve the four accumulators and the
   // ordered reduction, including the first parameter on an exact tie.
   if(n>=1200){
    double[] ratios=ParallelShiftRatios(rhs,n,u.CorrectedVariance);
    for(int i=0;i<n;i++){
     double z=ratios[i];if(z>max)maxIndex=i;max=Math.Max(max,z);
    }
   }else for(int i=0;i<n;i++){
    double z=ShiftRatio(i,n,rhs,u.CorrectedVariance);
    if(z>max)maxIndex=i;max=Math.Max(max,z);
   }
   u.UnconstrainedShift=max;
  }
  if(!u.VarianceAvailable)u.Termination="insufficient_degrees_of_freedom";
  else if(Covariance==null)u.Termination="rank_deficient_or_factorization_failed";
  else if(u.MinimumU<=0)u.Termination="npd_review";
  else if(stopped)u.Termination="no_acceptable_step";
  else if(records.Count==0)u.Termination="evaluation_only";
  else if(projectedTrials>0||u.MinimumU<=1e-7||(model.UisoFloor>0&&u.MinimumU<=model.UisoFloor+1e-10))u.Termination="boundary_review";
  else if(u.LastLambda>=1)u.Termination="damping_review";
  else if(double.IsNaN(MaxShiftOverSu)||double.IsNaN(u.UnconstrainedShift))u.Termination="stationarity_unavailable";
  else if(Math.Abs(MaxShiftOverSu)>=ShiftDiagnostics.NonConvergedCutoff)u.Termination="cycle_limit";
  else if(u.UnconstrainedShift>=ShiftDiagnostics.NonConvergedCutoff)u.Termination="small_step_residual_gradient";
  else u.Termination="shift_tests_passed";
  if(records.Count>0&&MaxShiftOverSu<ShiftDiagnostics.NonConvergedCutoff){
   string note=null;
   switch(u.Termination){
    case "small_step_residual_gradient":note="small applied step, but the undamped shift/esd still exceeds the threshold";break;
    case "boundary_review":note="a bound or projection affected the step. Check constrained parameters and their esds";break;
    case "damping_review":note="strong damping reduced the applied step. Check the undamped shift/esd";break;
    case "npd_review":note="the applied shift is small but a displacement parameter is non-positive";break;
    case "stationarity_unavailable":note="the undamped shift could not be evaluated";break;
   }
   if(note!=null)Print("Shift diagnostics: "+note+".");
  }
  if(u.RequestedCycles==0)Print("Review: "+u.EvaluationNote.TrimEnd());
  if(model.FlackIndex>=0&&StandardUncertainties!=null){
   int fi=model.FlackIndex;
   double x=model.Parameters[fi].Value,su=StandardUncertainties[fi];
   if(su>=1.0||x<0.0||x>1.0)
    Print(string.Format(Model.CI,"Review: inversion BASF = {0:G9}, s.u. = {1:G6}. {2}{3}Check anomalous signal and absolute structure before interpretation.",
       x,su,(x<0.0||x>1.0)?"Estimate outside [0,1]. ":"",su>=1.0?"Uncertainty spans the full fraction range. ":""));
  }
  if(u.ExcludedPenalty>1e-10)
   Print(string.Format(Model.CI,"WARNING: zero-sensitivity restraint penalty {0:G9} excluded from variance. Weights and objective are unchanged.",u.ExcludedPenalty));
  if(guardedTrials>0)Print("WARNING: rejected "+guardedTrials+" trial displacement(s) above 2.5 A.");
  string summary=string.Format(Model.CI,"XTR status {0} | lambda {1:G4} | max undamped unconstrained shift/s.u. {2:G4} | min U {3:G5} A^2",u.Termination,u.LastLambda,u.UnconstrainedShift,u.MinimumU);
  if(maxIndex>=0)summary+=" | undamped parameter "+model.GetXlParameterInfos()[maxIndex].CompactLabel;
  if(projectedTrials>0)summary+=" | projected trials "+projectedTrials+" (last: "+lastBlock+"). Boundary s.u.s are unconstrained approximations.";
  if(u.Termination=="shift_tests_passed"||u.Termination=="evaluation_only")Log.AppendLine(summary);
  else Print("Review: "+summary);
 }
}
}