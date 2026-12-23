using System;
using System.IO;
namespace XtalRefine {
public static class CifTests {
 static void Check(bool condition,string message){if(!condition)throw new Exception("CIF test failed: "+message);Console.WriteLine("PASS CIF: "+message);}
 public static void CheckCellCovariance(){
  double[] cube={.71073,10,10,10,90,90,90};
  string[] z="ZERR 4 .002 .002 .002 .1 .2 .3".Split(' ');
  Func<double[],double> volume=c=>c[1]*c[2]*c[3];
  var cubic=new CellUncertainty(cube,225,"",z);
  Check(Math.Abs(Math.Sqrt(cubic.Variance(volume))-.6)<1e-9,"cubic volume uses 3 a^2 sigma(a)");
  Check(cubic.Variance(c=>c[1]-c[2])==0.0&&cubic.Su(5)==0.0,"cubic equal lengths co-vary and all angles are fixed");
  var ortho=new CellUncertainty(cube,62,"",z);
  Check(Math.Abs(ortho.Variance(volume)-.12)<1e-9,"accidental a=b=c in orthorhombic symmetry keeps lengths independent");
  var tri=new CellUncertainty(cube,1,"",z);
  Check(Math.Abs(tri.Variance(c=>c[4]+c[5]+c[6])-.14)<1e-9,"triclinic angles remain independent even at 90 degrees");
  foreach(string setting in new[]{"-a1","b2","c"}){
   var mono=new CellUncertainty(cube,14,setting,z);
   double free=setting=="-a1"?.1:setting=="b2"?.2:.3;
   Check(Math.Abs(mono.Variance(c=>c[4]+c[5]+c[6])-free*free)<1e-9,"monoclinic angle follows setting "+setting);
  }
  foreach(int group in new[]{75,146,194}){
   double[] cell={.71,10,10,12,90,90,group==75?90:120};
   var tied=new CellUncertainty(cell,group,group==146?":H":"","ZERR 4 .002 .002 .003 .1 .2 .3".Split(' '));
   double factor=group==75?1.0:Math.Sqrt(.75);
   Check(Math.Abs(tied.Variance(c=>volume(c)*factor)-factor*factor*(.48*.48+.30*.30))<1e-9,"symmetry-linked basal plane volume for group "+group);
   Check(Math.Abs(tied.Variance(c=>Math.Sqrt(c[1]*c[1]+c[2]*c[2]+2*c[1]*c[2]*Math.Cos(c[6]*Math.PI/180)))-.002*.002*(group==75?2:1))<1e-12,"diagonal bond includes covariance cross term for group "+group);
  }
  var inconsistent=new CellUncertainty(cube,225,"","ZERR 4 .001 .002 .003 0 0 0".Split(' '));
  Check(inconsistent.Su(1)==.003&&inconsistent.Su(2)==.003&&inconsistent.Details.Contains("WARNING"),"inconsistent symmetry-equivalent input errors are disclosed");
  Check(new CellUncertainty(cube,225,"",null).Variance(volume)==0,"no invented cell uncertainty without ZERR");
 }
 public static void Run(string directory){
  CheckCellCovariance();
  var m=new Model();m.Parameters.Add(new Parameter("a",0));m.Parameters.Add(new Parameter("b",0));
  double[] covariance=Calculation.ParameterCovariance(m,new double[]{4,1,1,9},2);
  Check(Math.Abs(covariance[0]-18.0/35)<1e-14&&Math.Abs(covariance[1]+2.0/35)<1e-14&&Math.Abs(covariance[2]+2.0/35)<1e-14&&Math.Abs(covariance[3]-8.0/35)<1e-14,"full covariance agrees with independent two-parameter inverse");
  Check(CifOutput.WithSu(1.23456,.00012)=="1.23456(12)","value and standard uncertainty use the same decimal place");
  Check(CifOutput.WithSu(1.25,double.NaN)=="1.25","unknown uncertainty does not invent an esd");
  Check(CifOutput.Quote("data_x") == "'data_x'"&&CifOutput.Quote("a 'quote'")=="\"a 'quote'\"","reserved and quoted text are encoded safely");
  Check(!File.Exists(Path.Combine(directory,"hydrogen_constraints_gpu.cif")),"No ACTA does not generate CIF");
  foreach(string name in new[]{"p1_iso_gpu","pminus1_anis_gpu"})Check(File.Exists(Path.Combine(directory,name+".cif")),"successful refinement creates "+name+".cif");
 }
}
}
