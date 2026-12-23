using System;
using System.Collections.Generic;
namespace XtalRefine {
public sealed partial class Model {
 // A Q record can be promoted directly to an atom by a model editor.
 // Use the stabilizer of the written point, including centring translations.
 // No nearest-site search and no adjustment to coordinates or real atoms.
 internal int PeakSiteOrder(double x,double y,double z){
  if(Symmetry==null||Symmetry.Count<=1)return 1;
  const double half=0.5e-7;
  var p=new[]{x,y,z};
  var delta=new double[3];
  var site=new List<SymOp>(4);
  bool rounded=false;
  foreach(SymOp op in Symmetry){
   bool hit=true,approx=false;
   for(int j=0;j<3;j++){
    int n=3*j,a=op.R[n]-(j==0?1:0),b=op.R[n+1]-(j==1?1:0),c=op.R[n+2]-(j==2?1:0);
    double d=a*x+b*y+c*z+op.T[j]/24.0;
    d-=Math.Round(d);
    if(Math.Abs(d)>PrecisionEps+half*(Math.Abs(a)+Math.Abs(b)+Math.Abs(c))){hit=false;break;}
    approx|=Math.Abs(d)>PrecisionEps;
   }
   if(hit){site.Add(op);rounded|=approx;}
  }
  if(site.Count<=1||Symmetry.Count%site.Count!=0)return 1;
  if(!rounded)return site.Count;
  // Fractions such as 1/3 can round when printed. Require one common
  // invariant point inside the last printed digit, not just pairwise matches.
  foreach(SymOp op in site){
   double[] v=op.Apply(p);
   for(int j=0;j<3;j++){double d=v[j]-p[j];delta[j]+=(d-Math.Round(d))/site.Count;}
  }
  for(int j=0;j<3;j++){
   if(Math.Abs(delta[j])>half+PrecisionEps)return 1;
   p[j]+=delta[j];
  }
  int invariant=0;
  foreach(SymOp op in Symmetry){
   double[] v=op.Apply(p);int j=0;
   for(;j<3;j++){double d=v[j]-p[j];if(Math.Abs(d-Math.Round(d))>PrecisionEps)break;}
   if(j==3)invariant++;
  }
  return invariant==site.Count?invariant:1;
 }
}
}
