using System;
using System.IO;
using System.Text;
using System.Diagnostics;
using System.Collections.Generic;

namespace XtalRefine {
// Capacity checks use analytic matrices and deterministic synthetic data. They
// deliberately avoid allocating a boundary-sized (64 million entry) Jacobian.
public static class CapacityTests {
 static readonly StringBuilder report=new StringBuilder();
 static void Check(bool ok,string text){if(!ok)throw new Exception("Capacity test failed: "+text);Console.WriteLine("PASS capacity: "+text);report.AppendLine("PASS: "+text);}
 static bool Finite(double value){return !double.IsNaN(value)&&!double.IsInfinity(value);}
 static double Relative(double[] first,double[] second){if(first.Length!=second.Length)return double.PositiveInfinity;double sum=0,norm=0;for(int i=0;i<first.Length;i++){double delta=first[i]-second[i];sum+=delta*delta;norm+=first[i]*first[i];}return Math.Sqrt(sum/Math.Max(norm,1e-300));}
 static Model ParameterModel(int count){var model=new Model();for(int i=0;i<count;i++)model.Parameters.Add(new Parameter("analytic"+i,0));return model;}
 static void Reject(Action action,string text){bool rejected=false;string reason="";try{action();}catch(Exception error){rejected=true;reason=error.Message;}Check(rejected,text);report.AppendLine("  Rejection: "+reason);}
 static void Limits(){
  Check(ModelLimits.MaxAtoms==3072,"documented atom capacity is 3072");
  Check(ModelLimits.MaxIndependentParameters==8192,"documented independent-parameter capacity is 8192");
  ModelLimits.Parameters(512,"legacy boundary test");ModelLimits.Parameters(2048,"previous boundary test");ModelLimits.Parameters(6144,"previous full-matrix boundary test");ModelLimits.Parameters(8192,"maximum boundary test");
  Check(true,"512, 2048, 6144 and 8192 independent parameters pass the shared guard");
  Reject(delegate{ModelLimits.Parameters(8193,"over-limit test");},"8193 independent parameters are rejected");
  ModelLimits.Reflections(8193,8192,8193);ModelLimits.Reflections(95898,6311,75486);ModelLimits.Reflections(125000,8192,125000);ModelLimits.Reflections(300000,3413,3414);
  Check(true,"active-reflection, 300000-reflection and exact 1024-million-entry device Jacobian boundaries are accepted");
  Reject(delegate{ModelLimits.Reflections(8192,8192,8192);},"active least-squares reflections must exceed parameter count");
  Reject(delegate{ModelLimits.Reflections(8193,8192,8192);},"inactive rows do not satisfy the least-squares degree-of-freedom guard");
  Reject(delegate{ModelLimits.Reflections(125001,8192,125001);},"one row beyond the 1024-million-entry device Jacobian boundary is rejected");
  Reject(delegate{ModelLimits.Reflections(300001,1,300001);},"300001 reflections are rejected");
  ModelLimits.DeviceEvaluation(125000,8192,true);ModelLimits.DeviceEvaluation(300000,8192,false);
  Reject(delegate{ModelLimits.DeviceEvaluation(125001,8192,true);},"device derivative evaluation checks the 1024-million-entry budget");
  ModelLimits.Evaluation(31250,5120,true);ModelLimits.Evaluation(300000,8192,false);
  Check(true,"host evaluation accepts the exact 160-million-entry single-array boundary and intensity-only data above the host Jacobian budget");
  Reject(delegate{ModelLimits.Evaluation(31251,5120,true);},"host derivative evaluation checks the 160-million-entry CLR array budget before allocation");
  Reject(delegate{ModelLimits.Evaluation(1,8193,false);},"intensity-only evaluation still enforces the parameter limit");
  Reject(delegate{ModelLimits.Evaluation(300001,1,false);},"intensity-only evaluation still enforces the reflection limit");
 }
 // H = S (D + u u') S. The independent Sherman-Morrison inverse and
 // residual are evaluated in normalized coordinates, retaining sensitivity
 // to every parameter even when physical diagonal scales span 36 orders.
 static double[] RankOne(int n,bool scaled,out double[] diagonal,out double[] rank,out double[] scale){
  diagonal=new double[n];rank=new double[n];scale=new double[n];var h=new double[n*n];
  for(int i=0;i<n;i++){diagonal[i]=.8+.013*(i%97);rank[i]=.045+.018*Math.Sin((i+1)*.73);scale[i]=scaled?Math.Pow(10,-9+18.0*i/(n-1)):1;}
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)h[i*n+j]=scale[i]*scale[j]*(rank[i]*rank[j]+(i==j?diagonal[i]:0));return h;
 }
 static void AnalyticCovariance(int n,bool scaled){
  double[] diagonal,rank,scale;double[] h=RankOne(n,scaled,out diagonal,out rank,out scale),saved=(double[])h.Clone();double variance=scaled?.7:2.75;
  var watch=Stopwatch.StartNew();double[] covariance=Calculation.ParameterCovariance(ParameterModel(n),h,variance);watch.Stop();
  Check(covariance!=null&&covariance.Length==n*n,n+"-parameter "+(scaled?"ill-scaled ":"")+"SPD covariance is available");
  double denominator=1;for(int i=0;i<n;i++)denominator+=rank[i]*rank[i]/diagonal[i];
  var normalized=new double[n*n];double difference=0,norm=0,asymmetry=0,residual=0;
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){
   int index=i*n+j;CheckFinite(covariance[index],"covariance");normalized[index]=covariance[index]*scale[i]*scale[j]/variance;
   double expected=(i==j?1/diagonal[i]:0)-(rank[i]/diagonal[i])*(rank[j]/diagonal[j])/denominator,delta=normalized[index]-expected;
   difference+=delta*delta;norm+=expected*expected;if(h[index]!=saved[index])throw new Exception("Capacity test failed: covariance changed the input normal matrix");
  }
  for(int j=0;j<n;j++){
   double projection=0;for(int k=0;k<n;k++)projection+=rank[k]*normalized[k*n+j];
   for(int i=0;i<n;i++){residual=Math.Max(residual,Math.Abs(diagonal[i]*normalized[i*n+j]+rank[i]*projection-(i==j?1:0)));asymmetry=Math.Max(asymmetry,Math.Abs(normalized[i*n+j]-normalized[j*n+i]));}
   if(covariance[j*n+j]<=0)throw new Exception("Capacity test failed: non-positive SPD covariance diagonal");
  }
  double relative=Math.Sqrt(difference/norm);
  Check(relative<5e-12&&residual<2e-11&&asymmetry<2e-12,n+"-parameter covariance agrees with Sherman-Morrison inverse, has small scaled residual and is symmetric");
  report.AppendLine(string.Format(Model.CI,"  n={0}; diagonal scale span={1}; analytic relative L2={2:E6}; max scaled inverse residual={3:E6}; max scaled asymmetry={4:E6}; elapsed={5:F3}s; input normal matrix unchanged",n,scaled?"1E36":"bounded",relative,residual,asymmetry,watch.Elapsed.TotalSeconds));
 }
 static void CheckFinite(double value,string what){if(!Finite(value))throw new Exception("Capacity test failed: non-finite "+what);}
 static void LegacyAgreement(){
  foreach(int n in new int[]{24,37}){
   double[] diagonal,rank,scale;double[] h=RankOne(n,false,out diagonal,out rank,out scale);double variance=1.37;double[] covariance=Calculation.ParameterCovariance(ParameterModel(n),h,variance),legacy=new double[n*n];
   Check(covariance!=null,n+"-parameter covariance available for legacy comparison");
   for(int column=0;column<n;column++){var rhs=new double[n];rhs[column]=1;double[] solved;if(!Calculation.Solve(h,rhs,n,0,out solved))throw new Exception("Capacity test failed: legacy SPD solve failed");for(int row=0;row<n;row++)legacy[row*n+column]=variance*solved[row];}
   double difference=Relative(legacy,covariance);Check(difference<2e-12,n+"-parameter covariance agrees with separate undamped Calculation.Solve columns");report.AppendLine("  Legacy relative L2="+difference.ToString("E6",Model.CI));
  }
  const int size=35;var singular=new double[size*size];for(int i=0;i<size;i++)for(int j=0;j<size;j++){int a=i==size-1?0:i,b=j==size-1?0:j;singular[i*size+j]=(a==b?1+.02*a:0)+.004*(a+1)*(b+1);}
  double[] unused;Check(!Calculation.Solve(singular,new double[size],size,0,out unused)&&Calculation.ParameterCovariance(ParameterModel(size),singular,1)==null,"duplicated normal-matrix rows return null covariance without regularization");
  double almostOne=1-1e-15;Check(Calculation.ParameterCovariance(ParameterModel(2),new double[]{1,almostOne,almostOne,1},1)==null,"scaled pivot below the established 1E-14 threshold remains unavailable");
 }
 static string Template(int count,bool fixedParameters){
  var text=new StringBuilder("TITL Deterministic synthetic high-capacity test; not experimental data\nCELL .71073 24.3 26.1 27.7 83 97 104\nZERR 2 0 0 0 0 0 0\nLATT 1\nSFAC C N O S\nDISP C 0 0 0\nDISP N 0 0 0\nDISP O 0 0 0\nDISP S 0 0 0\nUNIT 30 30 30 30\nFVAR .9\nWGHT 0 0\nMERG 0\nL.S. 0\nLIST 4\n");
  var random=new Random(1212640);for(int a=0;a<count;a++){
   double x=.075+.85*random.NextDouble(),y=.075+.85*random.NextDouble(),z=.075+.85*random.NextDouble();
   if(fixedParameters)text.AppendFormat(Model.CI,"A{0} {1} {2:G17} {3:G17} {4:G17} 11 10.025\n",a+1,a%4+1,10+x,10+y,10+z);
   else {double u=.018+.00013*a;text.AppendFormat(Model.CI,"A{0} {1} {2:G17} {3:G17} {4:G17} 11 {5:G17} {6:G17} {7:G17} {8:G17} {9:G17} {10:G17}\n",a+1,a%4+1,x,y,z,u,u*1.08,u*.94,.0004*Math.Sin(a+.2),.0003*Math.Cos(a*.7),.0005*Math.Sin(a*.3+.1));}
  }text.AppendLine("HKLF 4\nEND");return Model.WrapInstructions(text.ToString());
 }
 static void Reflections(string path){var lines=new StringBuilder();int count=0;for(int l=0;l<=8&&count<768;l++)for(int k=-7;k<=7&&count<768;k++)for(int h=-7;h<=7&&count<768;h++){if(l==0&&(k<0||(k==0&&h<=0)))continue;lines.AppendFormat(Model.CI,"{0} {1} {2} 100 1\n",h,k,l);count++;}if(count!=768)throw new Exception("Capacity test reflection generator failed");lines.AppendLine("0 0 0 0 0");File.WriteAllText(path,lines.ToString());}
 static void Derivatives(Model model,Eval analytical){
  int n=model.Parameters.Count;int[] selected={0,1,3,4,7,9,n/2,512,513,n-1};double worst=0;
  foreach(int parameter in selected){
   double value=model.Parameters[parameter].Value,step=1e-6*Math.Max(1,Math.Abs(value));Eval plus,minus;
   try{model.Parameters[parameter].Value=value+step;plus=Calculation.Cpu(model,false);model.Parameters[parameter].Value=value-step;minus=Calculation.Cpu(model,false);}finally{model.Parameters[parameter].Value=value;}
   double difference=0,norm=0;for(int r=0;r<model.Reflections.Count;r++){double fd=(plus.Intensity[r]-minus.Intensity[r])/(2*step),delta=fd-analytical.Jacobian[r*n+parameter];difference+=delta*delta;norm+=fd*fd;}
   double error=Math.Sqrt(difference/Math.Max(norm,1e-24));Check(Finite(error)&&error<3e-6,"high-dimensional representative derivative "+parameter+" ("+model.Parameters[parameter].Name+") agrees with central differences");worst=Math.Max(worst,error);
  }report.AppendLine("  Representative finite-difference columns="+selected.Length+"; worst relative L2="+worst.ToString("E6",Model.CI));
 }
 static void HighModel(string directory){
  string stem=Path.Combine(directory,"capacity_pminus1_anis"),data=stem+".hkl";File.WriteAllText(stem+".ins",Template(60,false));Reflections(data);
  Model model=Model.Read(stem+".ins",data,0,false);int n=model.Parameters.Count;bool general=true;foreach(int order in model.SiteOrders)if(order!=1)general=false;
  Check(model.Centric&&model.Atoms.Count==60&&n==541&&general&&model.RefinementReflectionCount>n,"60 general-position P-1 anisotropic atoms produce 541 independent parameters and 768 active reflections");
  Eval cpu=Calculation.Cpu(model,true);Check(cpu.Jacobian!=null&&cpu.Jacobian.Length==model.Reflections.Count*n,"CPU allocates and evaluates the complete Jacobian above 512 parameters");
  using(var gpu=new Gpu()){
   Eval device=gpu.Evaluate(model,true);double intensity=Relative(cpu.Intensity,device.Intensity),jacobian=Relative(cpu.Jacobian,device.Jacobian);
   Check(intensity<1e-11&&jacobian<1e-10,"541-parameter CPU/GPU FP64 intensity and Jacobian agreement");report.AppendLine(string.Format(Model.CI,"  GPU={0}; intensity relative L2={1:E6}; Jacobian relative L2={2:E6}",gpu.Name,intensity,jacobian));
   Eval intensityOnly=gpu.Evaluate(model,false);Check(intensityOnly.Jacobian==null&&Relative(cpu.Intensity,intensityOnly.Intensity)<1e-11,"541-parameter GPU intensity-only evaluation agrees and does not return a Jacobian");
   double[] wRef,hRef,rhsRef,hWinFused,rhsWinFused,hWinUnfused,rhsWinUnfused;
   gpu.EvaluateNormal(model,out wRef,out hRef,out rhsRef,false);
   gpu.EvaluateWindowedNormalForTest(model,128,true,out hWinFused,out rhsWinFused);
   gpu.EvaluateWindowedNormalForTest(model,128,false,out hWinUnfused,out rhsWinUnfused);
   double errHF=Relative(hRef,hWinFused),errRF=Relative(rhsRef,rhsWinFused);
   double errHU=Relative(hRef,hWinUnfused),errRU=Relative(rhsRef,rhsWinUnfused);
   Check(errHF<1e-12&&errRF<1e-13&&errHU<1e-12&&errRU<1e-13,"541-parameter 6-window reflection-chunked GPU Ozaki-7 normal equations (fused and unfused) match single-pass normal equations");
   report.AppendLine(string.Format(Model.CI,"  Windowed (chunk=128) vs single-pass: fused H rel={0:E6}, rhs rel={1:E6}; unfused H rel={2:E6}, rhs rel={3:E6}",errHF,errRF,errHU,errRU));

   string invTwinIns=File.ReadAllText(stem+".ins").Replace("LATT 1","LATT -1").Replace("DISP S 0 0 0","DISP S 0.12 0.35 0").Replace("HKLF 4","TWIN\nBASF 0.31\nHKLF 4");
   File.WriteAllText(stem+"_invtwin.ins",invTwinIns);
   Model invModel=Model.Read(stem+"_invtwin.ins",data,0,false);
   double[] wInv,hInv,rhsInv,hInvWin,rhsInvWin;
   gpu.EvaluateNormal(invModel,out wInv,out hInv,out rhsInv,false);
   gpu.EvaluateWindowedNormalForTest(invModel,128,true,out hInvWin,out rhsInvWin);
   Check(Relative(hInv,hInvWin)<1e-12&&Relative(rhsInv,rhsInvWin)<1e-13,"windowed inversion-twin GPU Ozaki-7 normal equations match single-pass");

   string multiTwinIns=File.ReadAllText(stem+".ins").Replace("HKLF 4","TWIN 1 0 0 0 -1 0 0 0 -1 2\nBASF 0.27\nHKLF 4");
   File.WriteAllText(stem+"_multitwin.ins",multiTwinIns);
   Model multiModel=Model.Read(stem+"_multitwin.ins",data,0,false);
   double[] wMt,hMt,rhsMt,hMtWin,rhsMtWin;
   gpu.EvaluateNormal(multiModel,out wMt,out hMt,out rhsMt,false);
   gpu.EvaluateWindowedNormalForTest(multiModel,128,true,out hMtWin,out rhsMtWin);
   Check(Relative(hMt,hMtWin)<1e-12&&Relative(rhsMt,rhsMtWin)<1e-13,"windowed multi-domain twin GPU Ozaki-7 normal equations match single-pass");
  }
  Derivatives(model,cpu);
  model.WriteRes(stem+"_roundtrip.res",new Stats());Model roundtrip=Model.Read(stem+"_roundtrip.res",data,0,false);
  Check(roundtrip.Parameters.Count==n&&roundtrip.Atoms.Count==60&&Relative(model.Packed(),roundtrip.Packed())<1e-14&&Relative(cpu.Intensity,Calculation.Cpu(roundtrip,false).Intensity)<1e-12,"high-dimensional RES round trip preserves independent parameters, packed atoms and calculated intensities");
  string excess=Path.Combine(directory,"capacity_3073_atoms.ins");File.WriteAllText(excess,Template(3073,true));bool atomRejected=false;string atomReason="";try{Model.Read(excess,data,0,false);}catch(Exception error){atomReason=error.Message;atomRejected=atomReason.IndexOf("3072",StringComparison.OrdinalIgnoreCase)>=0&&atomReason.IndexOf("atom",StringComparison.OrdinalIgnoreCase)>=0;}
  Check(atomRejected,"3073 atoms fail the expanded 3072-atom model limit");report.AppendLine("  Rejection: "+atomReason);
 }
 public static int Run(string directory){
  directory=Path.GetFullPath(directory);Directory.CreateDirectory(directory);report.Length=0;report.AppendLine("XtalRefine 0.14.0-beta.1 high-dimensional numerical and capacity validation");report.AppendLine("Data: deterministic synthetic models and independent analytic SPD inverses; no experimental-data claim.");
  try{Limits();LegacyAgreement();AnalyticCovariance(640,false);AnalyticCovariance(96,true);HighModel(directory);report.AppendLine("RESULT: PASS");Console.WriteLine(report.ToString());return 0;}
  catch(Exception error){report.AppendLine("RESULT: FAIL: "+error.Message);throw;}
  finally{File.WriteAllText(Path.Combine(directory,"capacity-validation.txt"),report.ToString());}
 }
}
}
