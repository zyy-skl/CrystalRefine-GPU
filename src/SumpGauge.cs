using System;
using System.Collections.Generic;
using System.Linq;
using System.Text;

namespace XtalRefine {
public sealed partial class Model {
 // Parameters introduced only at the SUMP stage cannot affect atoms,
 // Uij, DFIX/DANG targets or the diffraction Jacobian. If two such
 // columns coincide in *every* equation, the difference is in the
 // exact null space. Keep the estimable sum in the normal equations.
 Dictionary<int,int[]> sumpSums;
 void CollapseSumpGauge(int first){
  int n=Parameters.Count-first;
  if(n<2)return;
  var signatures=new StringBuilder[n];
  for(int k=0;k<n;k++)signatures[k]=new StringBuilder();
  for(int r=0;r<SumpRestraints.Count;r++){
   var s=SumpRestraints[r];
   for(int j=0;j<s.Parameters.Length;j++){
    int k=s.Parameters[j]-first;
    if(k>=0)signatures[k].Append(r).Append(':').Append(BitConverter.DoubleToInt64Bits(s.Coefficients[j])).Append(';');
   }
  }
  var groups=Enumerable.Range(0,n).GroupBy(k=>signatures[k].ToString()).ToArray();
  if(groups.Length==n)return;
  int[] numbers=new int[n],indices=new int[n];
  foreach(var entry in fvMap)if(entry.Value>=first)numbers[entry.Value-first]=entry.Key;
  Parameters.RemoveRange(first,n);
  sumpSums=new Dictionary<int,int[]>();
  foreach(var g in groups){
   int[] f=g.Select(k=>numbers[k]).ToArray();
   int ix=Parameters.Count;
   foreach(int k in g)indices[k]=ix;
   if(f.Length==1){
    fvMap[f[0]]=ix;
    Parameters.Add(new Parameter("FVAR"+f[0],FreeVariables[f[0]-1]));
   }else{
    foreach(int number in f)fvMap.Remove(number);
    sumpSums.Add(ix,f);
    string name="SUM("+string.Join("+",f.Select(number=>"FVAR"+number))+")";
    Parameters.Add(new Parameter(name,f.Sum(number=>FreeVariables[number-1])));
    Notices.Add("WARNING: only "+name+" is estimable. These auxiliary variables have identical SUMP columns and no structural dependence. Individual differences remain at input values; no individual s.u. is assigned.");
   }
  }
  foreach(var s in SumpRestraints){
   var used=new HashSet<int>();
   var keep=new List<int>();
   for(int j=0;j<s.Parameters.Length;j++){
    int ix=s.Parameters[j];
    if(ix>=first)ix=indices[ix-first];
    s.Parameters[j]=ix;
    // a*x + a*y = a*(x+y). The coefficient occurs once, not twice.
    if(used.Add(ix))keep.Add(j);
   }
   s.Parameters=keep.Select(j=>s.Parameters[j]).ToArray();
   s.Coefficients=keep.Select(j=>s.Coefficients[j]).ToArray();
   // FvarNumbers is source metadata for the diagnostic CSV. Keep the
   // original first and last variable there, including group members.
  }
 }
 // Minimum-norm allocation in the invisible subspace, preserving
 // all input differences and the original INS/SUMP instructions.
 void WriteSumpComponents(double[] fv){
  if(sumpSums==null)return;
  foreach(var g in sumpSums){
   int[] f=g.Value;
   double dx=(Parameters[g.Key].Value-f.Sum(number=>FreeVariables[number-1]))/f.Length;
   foreach(int number in f)fv[number-1]=FreeVariables[number-1]+dx;
  }
 }
}
}
