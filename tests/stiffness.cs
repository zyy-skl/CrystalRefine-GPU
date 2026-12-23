using System;
using System.IO;
using System.Security.Cryptography;
using System.Globalization;
using XtalRefine;
class Stiffness {
 static string Hash(double[] a) {
  byte[] buf=new byte[8*a.Length];Buffer.BlockCopy(a,0,buf,0,buf.Length);
  using(var sh=SHA256.Create())return BitConverter.ToString(sh.ComputeHash(buf)).Replace("-","").ToLowerInvariant();
 }
 static void Main(string[] args){
  CultureInfo.DefaultThreadCurrentCulture=CultureInfo.InvariantCulture;
  using(var w=new StreamWriter("matrix.csv")){
   w.WriteLine("case,n,equations,penalty,normal_sha256,rhs_sha256,residuals_sha256");
   foreach(string k in File.ReadAllLines("cases.txt")){
    try{
     string prefix=Path.Combine(args[0],k,"m");
     var m=Model.Read(prefix+".ins",prefix+".hkl",0,false);
     int n=m.Parameters.Count;
     var e=m.RestraintEquations(false);
     double[] h=new double[n*n],b=new double[n],v=new double[e.Count];
     for(int i=0;i<v.Length;i++)v[i]=e[i].Value;
     double p=Calculation.RestraintTerms(m,h,b);
     w.WriteLine(String.Join(",",k,n.ToString(),e.Count.ToString(),p.ToString("R"),Hash(h),Hash(b),Hash(v)));
    }catch(Exception err){Console.WriteLine(k+" ERROR "+err.Message);}
   }
  }
 }
}