using System;
using System.Linq;
using System.IO;
using XtalRefine;
// Compile as a separate .NET Framework console test beside the application.
// Arguments are directories containing the unchanged m.ins and m.hkl.
class RigidFollower17Probe {
 static void Main(string[] args) {
  foreach(string d in args){
   Model m=Model.Read(Path.Combine(d,"m.ins"),Path.Combine(d,"m.hkl"),0,false);
   int n=m.Parameters.Count;
   if(!m.Notices.Any(s=>s.Contains("including rotation derivatives")))throw new Exception("No rigid followers");
   foreach(bool move in new[]{false,true}){
    if(move)foreach(var g in m.RigidGroups){
     if(g.RxParameter>=0)m.Parameters[g.RxParameter].Value+=.012;
     if(g.RyParameter>=0)m.Parameters[g.RyParameter].Value-=.021;
    }
    DependencyMap deps=m.Dependencies();double worst=0;int trial=0;
    for(int k=0;k<n;k++){
     double saved=m.Parameters[k].Value,h=1e-6;
     m.Parameters[k].Value=saved+h;double[] p=m.Packed();
     m.Parameters[k].Value=saved-h;double[] q=m.Packed();
     m.Parameters[k].Value=saved;
     for(int i=0;i<p.Length;i++){
      double v=0;
      for(int j=deps.Starts[i];j<deps.Starts[i+1];j++)if(deps.Indices[j]==k)v+=deps.Values[j];
      worst=Math.Max(worst,Math.Abs((p[i]-q[i])/(2*h)-v));trial++;
     }
    }
    Console.WriteLine(d+" rotated="+move+" parameters="+n+" entries="+trial+" max_error="+worst);
    if(!(worst<2e-7))throw new Exception("Derivative check failed");
   }
  }
 }
}
