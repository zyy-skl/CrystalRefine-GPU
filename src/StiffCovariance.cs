using System;
using System.Collections.Generic;

namespace XtalRefine {
public sealed partial class Model {
 // Only the FINAL undamped inverse can take this path. Cycle equations,
 // objective, variance, Jacobian rank and the complete RHS are unchanged.
 internal List<RestraintEquation> InverseRows;
 internal void BeginInverse(){
  InverseRows=null;
  for(int i=0;i<Restraints.Count;i++)
   if(Restraints[i].Sigma<=1e-6){InverseRows=new List<RestraintEquation>();break;}
 }
}
public sealed partial class Refiner {
 int inverseUpdates;
 bool inverseFallback;
 // C=s^2*H^-1. Add back each complete weighted row g by the
 // Sherman-Morrison identity C <- C - (Cg)(Cg)'/(s^2 + g'Cg).
 // This avoids losing the small transverse curvature in H + gg'.
 static bool CompleteInverse(double[] c,double variance,List<RestraintEquation> rows,int n){
  if(c==null||!(variance>0.0))return false;
  double[] u=new double[n];
  foreach(var eq in rows){
   int[] ix=eq.Indices;double[] a=eq.Coeffs;
   for(int i=0;i<n;i++){
    int r=i*n;double x=0;
    for(int j=0;j<ix.Length;j++)x+=c[r+ix[j]]*a[j];
    u[i]=x;
   }
   double den=variance;
   for(int j=0;j<ix.Length;j++)den+=u[ix[j]]*a[j];
   if(!(den>=variance)||double.IsInfinity(den))return false;
   double factor=1.0/den;
   for(int i=0;i<n;i++){
    int r=i*n;double t=u[i]*factor;
    double d=c[r+i];
    for(int j=0;j<n;j++)c[r+j]-=t*u[j];
    // Reject catastrophic loss on a diagonal. Caller repeats the full
    // undamped calculation with the conventional matrix, with a warning.
    if(!(c[r+i]>d*1e-10)||double.IsInfinity(c[r+i]))return false;
   }
  }
  return true;
 }
}
}
