using System;
using System.Collections.Generic;
namespace XtalRefine {
public sealed partial class Model {
 // Project one physically infeasible principal component in Cartesian
 // space. Do not alter linked, constrained or special-position tensors.
 internal bool TryPrincipalStep(int atom,double[] before,double[] trial,SortedDictionary<int,double> fixedStep,out double minimum){
  minimum=double.NaN;
  if(Atoms[atom].Isotropic||SiteOrders[atom]!=1)return false;
  int off=10*atom+4;
  for(int k=0;k<6;k++){
   int ix=Map[off+k];
   if(ix<0||Coefficient[off+k]!=1||Parameters[ix].Name!=Atoms[atom].Name+"."+(k+4)
     ||fixedStep.ContainsKey(ix)||Array.IndexOf(Map,ix)!=off+k||Array.LastIndexOf(Map,ix)!=off+k)return false;
  }
  double mid,hi;
  ComputePrincipalAdpValues(trial,atom,out minimum,out mid,out hi);
  double target=TrialFloor(atom)+1e-7;
  if(!(minimum<target&&mid>target+1e-8&&hi<5&&minimum>-.5))return false;
  // The largest cross product of two rows of U - lambda I is a stable
  // null vector for a simple eigenvalue. Only its outer product is used.
  double[] u=Tensor(trial,atom,AnisoTensorBasis(Orthogonal()));
  u[0]-=minimum;u[4]-=minimum;u[8]-=minimum;
  double best=0,x=0,y=0,z=0;
  for(int col=0;col<3;col++){
   int i=col*3,j=((col+1)%3)*3;
   double a=u[i+1]*u[j+2]-u[i+2]*u[j+1];
   double b=u[i+2]*u[j]-u[i]*u[j+2];
   double c=u[i]*u[j+1]-u[i+1]*u[j];
   double ss=a*a+b*b+c*c;
   if(ss>best){best=ss;x=a;y=b;z=c;}
  }
  if(!(best>1e-28))return false;
  double[] vec=Fractional(new double[]{x,y,z});
  double scale=Math.Sqrt((target-minimum)/best);
  for(int k=0;k<3;k++)vec[k]*=scale/Reciprocal[k];
  double[] change={vec[0]*vec[0],vec[1]*vec[1],vec[2]*vec[2],vec[1]*vec[2],vec[0]*vec[2],vec[0]*vec[1]};
  // Check the complete round trip before entering the restricted solve.
  var p=(double[])trial.Clone();
  for(int k=0;k<6;k++)p[off+k]+=change[k];
  double check,checkMid,checkHi;
  ComputePrincipalAdpValues(p,atom,out check,out checkMid,out checkHi);
  if(!(Math.Abs(check-target)<1e-10&&Math.Abs(checkMid-mid)<1e-10&&Math.Abs(checkHi-hi)<1e-10))return false;
  for(int k=0;k<6;k++)fixedStep.Add(Map[off+k],p[off+k]-before[off+k]);
  return true;
 }
}
}
