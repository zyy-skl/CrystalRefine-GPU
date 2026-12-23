using System;
using System.IO;
using System.Linq;
using System.Globalization;
using XtalRefine;
class StableProbe {
 static void Main(string[] args){
  var m=Model.Read(args[0]+".ins",args[0]+".hkl",0,false);
  var values=File.ReadAllLines(args[1]).Skip(1).ToArray();
  int n=m.Parameters.Count;
  if(n!=values.Length)throw new Exception("size");
  for(int j=0;j<n;j++) {
   var fields=values[j].Split(',');
   if(m.Parameters[j].Name!=fields[0])throw new Exception("name "+m.Parameters[j].Name+" "+fields[0]);
   m.Parameters[j].Value=double.Parse(fields[1],CultureInfo.InvariantCulture);
  }
  var e=Calculation.Cpu(m,true);
  var w=Calculation.Weights(m,e);
  var terms=m.RestraintEquations(true);
  using(var b=new BinaryWriter(File.Create("weighted.bin"))){
   b.Write(n);b.Write(w.Length);b.Write(terms.Count);
   for(int i=0;i<w.Length;i++){
    double t=Math.Sqrt(w[i]);
    for(int j=0;j<n;j++)b.Write(e.Jacobian[i*n+j]*t);
   }
   foreach(var t in terms)foreach(double x in t.Gradient)b.Write(x);
  }
 }
}