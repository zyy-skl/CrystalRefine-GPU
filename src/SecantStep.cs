using System;
using System.Collections.Generic;

namespace XtalRefine {
public sealed partial class Refiner {
 sealed class Pair {
  public double[] Move,Y,Z;
  public double Rho,Alpha;
 }
 readonly List<Pair> memory=new List<Pair>(12);
 int secantCycle,secantTrial;
 double[] rawPrevious,gradientPrevious;
 static double DotProduct(double[] a,double[] b){
  double t=0;for(int j=0;j<a.Length;j++)t+=a[j]*b[j];return t;
 }
 // A short inverse-BFGS history in the local LM metric. The exact
 // right sides supply y. A difference of consecutive LM solves
 // approximates the preconditioned y without a new factorization.
 // Invalid, strongly nonlocal or non-descent candidates restart LM.
 bool SecantProposal(double[] step,double[] rhs,double damping,int cycle,int ext,double[] x){
  if(model.HasExplicitDamping||OptimizeWeights||projectedTrials!=0||lastStep==null||damping>.25)return false;
  if(ext>=0&&x[ext]+step[ext]<=0)return false;
  int n=step.Length;
  double g=DotProduct(step,rhs);
  if(!(g>1e-12&&g<3))return false;
  if(secantCycle!=cycle)memory.Clear();
  else {
   var u=new Pair{Move=lastStep,Y=new double[n],Z=new double[n]};
   for(int j=0;j<n;j++){u.Y[j]=gradientPrevious[j]-rhs[j];u.Z[j]=rawPrevious[j]-step[j];}
   double sty=DotProduct(u.Move,u.Y),ytz=DotProduct(u.Y,u.Z);
   if(sty>1e-13&&ytz>1e-13&&sty>.002*ytz&&sty<100*ytz){
    u.Rho=1.0/sty;
    if(memory.Count>=12)memory.RemoveAt(0);memory.Add(u);
   }else memory.Clear();
  }
  secantCycle=cycle+1;rawPrevious=(double[])step.Clone();gradientPrevious=(double[])rhs.Clone();
  if(memory.Count==0)return false;
  double[] q=(double[])rhs.Clone(),r=(double[])step.Clone();
  for(int k=memory.Count-1;k>=0;k--){
   Pair u=memory[k];
   u.Alpha=u.Rho*DotProduct(u.Move,q);
   for(int j=0;j<n;j++){q[j]-=u.Alpha*u.Y[j];r[j]-=u.Alpha*u.Z[j];}
  }
  foreach(Pair u in memory){
   double c=u.Alpha-u.Rho*DotProduct(u.Y,r);
   for(int j=0;j<n;j++)r[j]+=c*u.Move[j];
  }
  double direction=DotProduct(r,rhs);
  if(!(direction>.025*g&&direction<80*g)||!(DotProduct(r,r)<=10000*DotProduct(step,step))||
     (ext>=0&&x[ext]+r[ext]<=0)){
   memory.Clear();return false;
  }
  Array.Copy(r,step,n);
  secantTrial=cycle+1;
  Log.AppendFormat(Model.CI,"Cycle {0} secant: {1} pair(s), relative directional derivative {2:G6}\n",cycle+1,memory.Count,direction/g);
  return true;
 }
}
}
