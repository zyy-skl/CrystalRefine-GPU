// Build with CSC /platform:x64 /r:XtalRefine.exe in a test copy of the release.
// Args are at least two INS paths, 96+ atoms, 4096+ reflections and 1-2 folded operators.
using System;
using System.IO;
using System.Reflection;
using XtalRefine;

class TrialCacheProbe {
 const BindingFlags Flags=BindingFlags.NonPublic|BindingFlags.Instance;
 static int Rows(Gpu gpu){return (int)typeof(Gpu).GetField("phaseRows",Flags).GetValue(gpu);}
 static double[][] Run(Gpu gpu,Model m,int chunk,bool fused){
  var args=new object[]{m,chunk,fused,null,null};
  typeof(Gpu).GetMethod("EvaluateWindowedNormalForTest",Flags).Invoke(gpu,args);
  return new[]{(double[])args[3],(double[])args[4]};
 }
 static void Equal(double[][] x,double[][] y){
  for(int j=0;j<2;j++){
   if(x[j].Length!=y[j].Length)throw new Exception("length");
   for(int i=0;i<x[j].Length;i++)
    if(BitConverter.DoubleToInt64Bits(x[j][i])!=BitConverter.DoubleToInt64Bits(y[j][i]))
     throw new Exception("different normal matrix/RHS "+j+" at "+i);
  }
 }
 static void Trial(Gpu g,Model m){
  Stats stats;bool ok;
  g.EvaluateCycleNormalResident(m,m.RefinementReflectionCount,0,out stats);
  g.EvaluateTrialStatsResident(m,m.RefinementReflectionCount,0,out stats,out ok);
  if(!ok||Rows(g)<1024)throw new Exception("expected trial snapshot");
 }
 static void Main(string[] paths){
  try{Verify(paths);}catch(Exception ex){
   for(;ex!=null;ex=ex.InnerException)Console.WriteLine("FAIL "+ex.GetType().Name+" "+ex.Message);
   Environment.ExitCode=1;
  }
 }
 static void Verify(string[] paths){
  using(var g=new Gpu()){
   foreach(string path in paths){
    Model m=Model.Read(path,Path.ChangeExtension(path,".hkl"),0,false);
    if(Rows(g)>0){
     g.Evaluate(m,false);
     if(Rows(g)!=0)throw new Exception("model change failed to invalidate trial");
     Console.WriteLine("PASS model change");
    }
    foreach(bool fused in new[]{true,false}){
     foreach(int chunk in new[]{513,2048}){
      Trial(g,m);
      if(!fused)m.Parameters[1].Value+=0.00001;
      int rows=Rows(g);
      double[][] cached=Run(g,m,chunk,fused);
      if(Rows(g)!=0)throw new Exception("packer failed to invalidate trial");
      Equal(cached,Run(g,m,chunk,fused));
      Console.WriteLine("PASS stride={0} chunk={1} changed={2}",rows,chunk,!fused);
     }
    }
    Trial(g,m);g.ReserveWorkerPool();
    if(Rows(g)!=0)throw new Exception("worker reserve");
    Console.WriteLine("PASS reserve invalidation");
    Trial(g,m);g.EndWorkerJob(false);
    if(Rows(g)!=0)throw new Exception("worker end");
    Console.WriteLine("PASS worker reset");
    Trial(g,m);
   }
  }
 }
}

