using System;
namespace XtalRefine {
public sealed partial class Model {
 internal bool HasExplicitDamping{get{return dampingSeen;}}
}
public sealed partial class Refiner {
 // A resident RHS is constant across LM retries. Fetch it lazily at
 // most once per cycle. Projection uses separate device buffers.
 int cachedCycle;
 double[] cachedRhs;
 double[] ReadRhs(int cycle,int n){
  if(cachedCycle!=cycle+1){cachedRhs=gpu.NormalRhs(n);cachedCycle=cycle+1;}
  return cachedRhs;
 }
 // Compare the signed directional derivative along the previous
 // accepted displacement with the proposed descent. A substantial
 // reversal can signal an alternating fixed point after recomputing
 // weights and riding sites. Use a bounded secant interpolation in
 // that case, never a change of convergence threshold or restraints.
 int relaxationCycle;
 double relaxationScale;
 void PrepareStep(double[] step,double[] rhs,double damping,int cycle,int ext,double[] x){
  if(model.HasExplicitDamping||projectedTrials>0||OptimizeWeights||damping>.25||lastStep==null)return;
  if(rhs==null)rhs=ReadRhs(cycle,step.Length);
  if(SecantProposal(step,rhs,damping,cycle,ext,x))return;
  if(damping>=.01)return;
  if(ext>=0&&x[ext]+step[ext]<=0)return;
  int n=step.Length;
  double g=0,b=0;
  for(int k=0;k<n;k++){g+=rhs[k]*step[k];b+=rhs[k]*lastStep[k];}
  if(g>1e-6&&b<-.5*g){
   double t=Math.Min(.75,Math.Max(.5,-b/(g-b)));
   for(int k=0;k<n;k++)step[k]*=t;
   relaxationCycle=cycle+1;relaxationScale=t;
   return;
  }
  if(ext<0)MixStep(step,rhs,damping,cycle);
 }
 bool ConfirmRelaxation(int cycle,int attempt,double before,double after){
  if(relaxationCycle!=cycle+1||attempt!=0)return true;
  if(!(after<before))return false;
  Log.AppendFormat(Model.CI,"Cycle {0} relaxation: scale {1:G6}, fixed-weight objective {2:G17} -> {3:G17}\n",cycle+1,relaxationScale,before,after);
  return true;
 }
 // In longer refinements only, use a restartable preconditioned
 // Polak-Ribiere direction. The local metric is the current damped
 // normal matrix. Keep only descent directions, capped for stability.
 // Missing history, projection, changed weights, EXTI and LM retries
 // restart with the ordinary LM direction. The new direction goes
 // through all the original feasibility and objective checks.
 double[] prevDir,prevRhs;
 double prevG;
 int prevCycle;
 void MixStep(double[] step,double[] rhs,double damping,int cycle){
  if(damping>=1e-4)return;
  int n=step.Length;if(rhs==null)rhs=ReadRhs(cycle,n);
  double g=0,gp=0,pg=0;
  bool ready=prevCycle==cycle&&prevG>1e-10;
  for(int k=0;k<n;k++){
    g+=rhs[k]*step[k];
    if(ready){gp+=prevRhs[k]*step[k];pg+=rhs[k]*prevDir[k];}
  }
  if(!(g>=1e-6&&g<=5))return;
  if(ready){
   double beta=Math.Min(1.5,Math.Max(0,(g-gp)/prevG));
   if(beta>.05&&g+beta*pg>.25*g){
    for(int k=0;k<n;k++)step[k]+=beta*prevDir[k];
    Log.AppendFormat(Model.CI,"Cycle {0} conjugate: {1:G6}\n",cycle+1,beta);
   }
  }
  prevDir=(double[])step.Clone();prevRhs=rhs;prevCycle=cycle+1;prevG=g;
 }
 // A near-exact fit has too little signal for extrapolating from
 // previous steps. Use the ordinary local LM search in this region.
 static bool CanAccelerate(Stats before,int cycle){
  return cycle>=10&&before.Objective+before.RestraintObjective>1.0;
 }
 int shortenedCycle;
 bool TryShorterStep(double[] x,double[] packed,double[] rhs,double[] weights,int count,int rank,
                  Stats before,ref Stats after,ref Eval acceptedEval,ref double[] step,
                  double lambda,int cycle){
  if(!CanAccelerate(before,cycle)||lambda>=1)return false;
  return SearchStep(x,packed,rhs,weights,count,rank,before,ref after,ref acceptedEval,ref step,lambda,cycle,true);
 }
 void ImproveStep(double[] x,double[] packed,double[] rhs,double[] weights,int count,int rank,
                  Stats before,ref Stats after,ref Eval acceptedEval,ref double[] step,
                  double lambda,int cycle){
  if(cycle<2||relaxationCycle==cycle+1||shortenedCycle==cycle+1||lambda>=(CanAccelerate(before,cycle)?.01:1e-4))return;
  SearchStep(x,packed,rhs,weights,count,rank,before,ref after,ref acceptedEval,ref step,lambda,cycle,false);
 }
 // F(t) approximately F0 - 2*g*t + (2*g - (F0-F1))*t*t.
 // If the full trial overshot, a strictly improving shorter step can
 // save an expensive refactorization. Never accept on prediction alone.
 bool SearchStep(double[] x,double[] packed,double[] rhs,double[] weights,int count,int rank,
                  Stats before,ref Stats after,ref Eval acceptedEval,ref double[] step,
                  double lambda,int cycle,bool overshoot){
  if(projectedTrials!=0||OptimizeWeights)return false;
  int ext=model.ExtinctionIndex;
  if(ext>=0&&model.Parameters[ext].Value<=0.0)return false;
  double f0=before.Objective+before.RestraintObjective;
  double f1=after.Objective+after.RestraintObjective;
  double eps=(overshoot?1e-14:1e-12)*Math.Max(1.0,f0);
  bool local=!CanAccelerate(before,cycle);
  double limit=local?.01:5.0,delta=f0-f1;
  // A local parabolic minimum needs delta <= 2*g. Skip the device
  // read when the reduction is outside our small-step window.
  if(!overshoot&&(delta<=eps||(f0>1&&delta>2*limit)))return false;
  int n=x.Length;
  if(rhs==null)rhs=ReadRhs(cycle,n);
  double g=0;
  for(int k=0;k<n;k++)g+=rhs[k]*step[k];
  if(!(g>10*eps))return false;
  double t;
  if(overshoot){
   t=g/(2*g-delta);
   if(!(t>=.03&&t<.5))return false;
  }else{
   if(g>limit)return false;
   double curvature=2*g-delta;
   t=curvature>0?Math.Min(local?2:2.5,Math.Max(.5,g/curvature)):2;
   if(!(Math.Abs(t-1)>.08))return false;
   // The extrapolation still requires a fresh trial with a strict decrease.
   if(secantTrial==cycle+1){
    // Do not extrapolate beyond an already accepted secant step on
    // reversal of extinction. Scale and EXTI can be almost collinear.
    bool reverseExt=ext>=0&&lastStep!=null&&lastStep[ext]*step[ext]<0;
    t=Math.Min(t,reverseExt?1.0:2.0);
   }
   if(t>1&&(model.HasExplicitDamping||cycle+1==model.Cycles||g>(local?.001:.5)))return false;
  }
  if(ext>=0&&x[ext]+t*step[ext]<0)return false;
  bool keep=false;
  try{
   for(int k=0;k<n;k++)model.Parameters[k].Value=x[k]+t*step[k];
   double[] p;
   int atom;
   if(!model.Valid(out p)||OutsideSupportedFraction()||!model.SafeMove(packed,p,out atom))return false;
   Stats trial;Eval trialEval=null;
   if(weights!=null){
    trialEval=Evaluate(false);
    if(!AllNonNegativeFinite(trialEval.Intensity))return false;
    trial=Calculation.Statistics(model,trialEval,weights,count,rank);
   }else{
    bool valid;
    gpu.EvaluateTrialStatsResident(model,count,rank,out trial,out valid,p);
    if(!valid)return false;
   }
   if(!(trial.Objective+trial.RestraintObjective<Math.Min(f0,f1)-eps))return false;
   for(int k=0;k<n;k++)step[k]*=t;
   lastTrialPacked=p;after=trial;acceptedEval=trialEval;keep=true;
   Log.AppendFormat(Model.CI,"Cycle {0} {4}: scale {1:G6}, fixed-weight objective {2:G17} -> {3:G17}\n",cycle+1,t,f1,trial.Objective+trial.RestraintObjective,overshoot?"backtrack":"line search");
  }finally{
   if(!keep)for(int k=0;k<n;k++)model.Parameters[k].Value=x[k]+step[k];
  }
  if(keep&&overshoot)shortenedCycle=cycle+1;
  return keep;
 }
}
}
