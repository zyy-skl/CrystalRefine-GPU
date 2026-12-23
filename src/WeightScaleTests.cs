using System;
using System.IO;
namespace XtalRefine {
public static class WeightScaleTests {
 static void Check(bool value,string message){if(!value)throw new Exception("WGHT scale test: "+message);Console.WriteLine("PASS WGHT: "+message);}
 public static int Run(string directory){Directory.CreateDirectory(directory);var m=new Model();m.Parameters.Add(new Parameter("scale(F)",.35));m.WeightA=.128;m.WeightB=20;
  for(int i=0;i<200;i++)m.Reflections.Add(new Reflection{H=i+1,Observed=30+i*2,Sigma=1+.03*i});var e=new Eval(200,1,false);for(int i=0;i<200;i++)e.Intensity[i]=m.Reflections[i].Observed+Math.Sin(i*1.7)*(.4+.07*i);
  double scale2=.35*.35,fo=m.Reflections[0].Observed/scale2,fc=e.Intensity[0]/scale2,sigma=m.Reflections[0].Sigma/scale2,p=(Math.Max(0,fo)+2*fc)/3;
  double expected=1/(sigma*sigma+m.WeightA*m.WeightA*p*p+m.WeightB*p)/(scale2*scale2);
  Check(Math.Abs(Calculation.ReflectionWeight(m,e,0)/expected-1)<1e-13,"raw-data precision equals the independent absolute-scale WGHT expression");
  double[] weights=Calculation.Weights(m,e);WeightFit before=WeightFit.Fit(m,e);
  for(int i=0;i<200;i++){m.Reflections[i].Observed*=4;m.Reflections[i].Sigma*=4;e.Intensity[i]*=4;}m.Parameters[0].Value*=2;
  double error=0;for(int i=0;i<200;i++)error=Math.Max(error,Math.Abs(Calculation.ReflectionWeight(m,e,i)*16/weights[i]-1));Check(error<1e-12,"200 intensity rescalings preserve raw-data precision");
  WeightFit after=WeightFit.Fit(m,e);Check(Math.Abs(before.A-after.A)<1e-10&&Math.Abs(before.B-after.B)<1e-8,"recommended WGHT a/b are invariant to arbitrary observed-intensity scale");
  File.WriteAllText(Path.Combine(directory,"weight-scale-validation.txt"),"PASS: independent absolute/raw-scale precision, 200 intensity-scale invariants, and fitted WGHT parameter scale invariance.\n");return 0;
 }
}
}
