using System;
using System.IO;
using System.Linq;
using System.Text;
using System.Collections.Generic;
namespace XtalRefine {
public static class AdpTests {
 internal static void CheckAnisotropicSimu(string directory,string system,string input,string observations){
  Model m=Read(Path.Combine(directory,system+"_simu_raw"),input.Replace("HKLF 4","SIMU .04 .08 2.0 C1 > O1\nHKLF 4"),observations);
  double[] p=m.Packed();double expected=0;
  foreach(var restraint in m.AdpRestraints)
   for(int j=4;j<10;j++){
    double z=(p[restraint.A*10+j]-p[restraint.B*10+j])/restraint.Sigma;
    expected+=z*z;
   }
  Check(expected>0&&Math.Abs(Calculation.RestraintTerms(m,null,null)-expected)<1e-11,system+" SIMU compares the six crystallographic Uij values");
  ConstraintTests.Derivatives(m);
 }
 static void Check(bool ok,string message){if(!ok)throw new Exception("ADP test failed: "+message);Console.WriteLine("PASS ADP: "+message);}
 static void CheckPrincipal(Model m,string system){
  double[] before=m.Packed(),trial=(double[])before.Clone();
  trial[4]=-.0009;trial[5]=.024;trial[6]=.032;
  trial[7]=.001;trial[8]=.002;trial[9]=-.003;
  var map=new SortedDictionary<int,double>();
  double low;
  Check(m.TryPrincipalStep(0,before,trial,map,out low)&&low<0&&map.Count==6,system+" one negative principal ADP, full Cartesian round trip");
  Check(!m.TryPrincipalStep(0,before,trial,map,out low),system+" avoid changing a tensor with an existing restriction");
  map.Clear();trial[5]=-.015;
  Check(!m.TryPrincipalStep(0,before,trial,map,out low)&&map.Count==0,system+" two negative principal values keep safe fallback");
 }
 static string Base(string system){return "TITL Synthetic ADP restraints; not experimental data\nCELL .71073 20 21 22 "+(system=="orthorhombic"?"90 90 90":system=="monoclinic"?"90 103 90":"83 97 104")+"\nZERR 4 0 0 0 0 0 0\nLATT "+(system=="centric"?"1":"-1")+"\n"+(system=="orthorhombic"?"SYMM -x,-y,z+1/2\nSYMM x+1/2,-y+1/2,z\nSYMM -x+1/2,y+1/2,z+1/2\n":system=="monoclinic"?"SYMM -x,y+1/2,-z\n":"")+"SFAC C O N F H\nDISP C .003 .002 0\nDISP O .01 .006 0\nDISP N .006 .003 0\nDISP F .017 .01 0\nDISP H 0 0 0\nUNIT 12 4 4 4 0\nFVAR 1.15 .75\nWGHT 0 0\nMERG 0\nL.S. 25\nACTA NOHKL\nLIST 4\nC1 1 .25 .25 .25 11 .025\nC2 1 .32 .26 .255 11 .025\nC3 1 .37 .31 .265 11 .025\nO1 2 .435 .305 .27 11 .025\nN1 3 .55 .43 .4 11 .025\nF1 4 .3 .5 .43 11 .025\nHKLF 4\nEND\n";}
 static string Anisotropic(string text,Model m,bool mixed,bool perturb){var output=new StringBuilder();foreach(string line in text.Split('\n')){string[] t=line.Split(new[]{' '},StringSplitOptions.RemoveEmptyEntries);if(t.Length==7&&new[]{"C1","C2","C3","O1","N1","F1"}.Contains(t[0])&&!(mixed&&t[0]=="C2")){int a=m.Atoms.FindIndex(x=>x.Name==t[0]);double u=.025;double[] values={u,u,u,u*m.InverseMetric[5]/(m.Reciprocal[1]*m.Reciprocal[2]),u*m.InverseMetric[4]/(m.Reciprocal[0]*m.Reciprocal[2]),u*m.InverseMetric[3]/(m.Reciprocal[0]*m.Reciprocal[1])};if(perturb){values[0]+=.003*(a+1);values[1]+=.002*(a%2);values[3]+=.0008*(a%3-1);values[4]-=.0005;values[5]+=.0004;}output.AppendLine(string.Join(" ",t.Take(6))+" "+string.Join(" ",values.Select(v=>v.ToString("G17",Model.CI))));}else output.AppendLine(line);}return output.ToString();}
 static Model Read(string stem,string text,string hkl){File.WriteAllText(stem+".ins",Model.WrapInstructions(text));return Model.Read(stem+".ins",hkl,0,false);}
 public static int Run(string directory){directory=Path.GetFullPath(directory);Directory.CreateDirectory(directory);string data=Path.Combine(directory,"synthetic.hkl");var hkl=new StringBuilder();for(int h=-9;h<=9;h++)for(int k=-9;k<=9;k++)for(int l=-9;l<=9;l++)if(h!=0||k!=0||l!=0)hkl.AppendLine(h+" "+k+" "+l+" 100 1");hkl.AppendLine("0 0 0 0 0");File.WriteAllText(data,hkl.ToString());var report=new StringBuilder();
 using(var gpu=new Gpu()){
 foreach(string system in new[]{"triclinic","centric","monoclinic","orthorhombic"}){string baseText=Base(system);Model iso=Read(Path.Combine(directory,system+"_iso"),baseText,data);string truthText=Anisotropic(baseText,iso,false,false),perturbed=Anisotropic(baseText,iso,false,true);Model truth=Read(Path.Combine(directory,system+"_truth"),truthText,data);CheckPrincipal(truth,system);Eval ev=Calculation.Cpu(truth,false);hkl.Clear();for(int r=0;r<truth.Reflections.Count;r++){Reflection q=truth.Reflections[r];double sigma=Math.Max(.2,.01*ev.Intensity[r]);hkl.AppendFormat(Model.CI,"{0} {1} {2} {3:G17} {4:G17}\n",q.H,q.K,q.L,ev.Intensity[r]+Math.Sqrt(2)*sigma*Math.Sin(r*1.7),sigma);}hkl.AppendLine("0 0 0 0 0");string observations=Path.Combine(directory,system+".hkl");File.WriteAllText(observations,hkl.ToString());
 foreach(string kind in new[]{"SIMU","DELU","RIGU","ISOR","ALL"}){string instruction=kind=="SIMU"?"SIMU .04 .08 2.0 C1 > O1":kind=="DELU"?"DELU .01 .02 C1 > O1":kind=="RIGU"?"RIGU .004 .006 C1 > O1":kind=="ISOR"?"ISOR .1 .2 $C $N $O $F":"SIMU .04 .08 2.0 C1 > O1\nDELU .01 .02 C1 > O1\nRIGU .004 .006 C1 > O1\nISOR .1 .2 $C $N $O $F";string stem=Path.Combine(directory,system+"_"+kind.ToLowerInvariant());Model model=Read(stem,perturbed.Replace("HKLF 4",instruction+"\nHKLF 4"),observations);Check(model.AdpRestraints.Count>0,system+" "+kind+" generated physical tensor equations");ConstraintTests.Derivatives(model);if(kind=="ALL")Tests.Compare(model,gpu,true);model.WriteAdpReference(stem+".adp-reference.csv");model.Cycles=25;var fit=new Refiner(model,gpu){GenerateMap=false};fit.Run();Check(fit.Covariance!=null&&fit.FinalStats.GooF>.5&&fit.FinalStats.GooF<1.5,system+" "+kind+" noise recovery and full covariance");Check(fit.FinalStats.R1<.015,system+" "+kind+" fits noisy synthetic data");fit.Write(stem+"_gpu");Model rt=Model.Read(stem+"_gpu.res",observations,0,false);Check(rt.Parameters.Count==model.Parameters.Count&&rt.AdpRestraints.Count==model.AdpRestraints.Count&&rt.RestraintCount==model.RestraintCount,system+" "+kind+" RES parameter / generated restraint / rank round trip");double objective=Calculation.RestraintTerms(rt,null,null);Check(Math.Abs(objective-fit.FinalStats.RestraintObjective)<1e-6*Math.Max(1,objective),system+" "+kind+" RES retains ADP objective");report.AppendLine(system+" "+kind+": "+model.AdpRestraints.Count+" atom/pair restraints; rank "+model.RestraintCount+"; R1="+fit.FinalStats.R1.ToString("G9",Model.CI)+"; PASS");}
 CheckAnisotropicSimu(directory,system,perturbed,observations);
 if(system!="triclinic")continue;
 {
  string testStem=Path.Combine(directory,"rigu_floor");
  var guarded=Read(testStem,perturbed.Replace("HKLF 4","RIGU .0001 0 C1 > O1\nHKLF 4"),observations);
  Check(guarded.AdpRestraints.Count>0&&guarded.AdpRestraints.All(x=>x.Order==12&&x.Sigma==.001),"RIGU positive floor and disabled secondary distances");
  var literalRiguTest=Model.Read(testStem+".ins",observations,0,false,null,true);
  Check(literalRiguTest.AdpRestraints.Count==guarded.AdpRestraints.Count&&literalRiguTest.AdpRestraints.All(x=>x.Sigma==.0001),"RIGU literal override");
 }
 foreach(string command in new[]{"SIMU .04 0 2.0","ISOR .1 0","DELU 0 .02 C1 > O1","RIGU .004 0 C1 > O1"}){Model m=Read(Path.Combine(directory,"sigma_switch_"+command.Split(' ')[0]),perturbed.Replace("HKLF 4",command+"\nHKLF 4"),observations);Check(m.AdpRestraints.Count>0,command+" zero sigma switches one class off");Check(m.AdpRestraints.All(r=>command.StartsWith("SIMU")?r.A==1&&r.B==2:command.StartsWith("ISOR")?r.A==1||r.A==2:command.StartsWith("DELU")?r.Order==13:r.Order==12),command+" terminal/1,2/1,3 selection");}
 string mixed=Anisotropic(baseText,iso,true,true).Replace("HKLF 4","SIMU .04 .08 2.0 C1 > O1\nDELU .01 .02 C1 > O1\nRIGU .004 .006 C1 > O1\nISOR .1 .2\nHKLF 4");Model mm=Read(Path.Combine(directory,"mixed"),mixed,observations);ConstraintTests.Derivatives(mm);Tests.Compare(mm,gpu,true);mm.WriteAdpReference(Path.Combine(directory,"mixed.adp-reference.csv"));Check(mm.AdpRestraints.Any(r=>r.Kind=="SIMU"&&(r.A==1||r.B==1))&&!mm.AdpRestraints.Any(r=>r.Kind!="SIMU"&&(r.A==1||r.B==1)),"mixed Uiso/Uij SIMU and appropriate DELU/RIGU/ISOR exclusion");
 string dfixText=perturbed.Replace("HKLF 4","DFIX 21.9 .03 C1 C2\nDANG 2.7 .04 C1 C3\nHKLF 4");Model dm=Read(Path.Combine(directory,"dfix_fvar"),dfixText,observations);ConstraintTests.Derivatives(dm);Tests.Compare(dm,gpu,true);Check(dm.Restraints[0].TargetParameter>=0,"DFIX target FVAR is a true independent parameter");dm.Cycles=30;var df=new Refiner(dm,gpu){GenerateMap=false};df.Run();Check(df.Covariance!=null,"DFIX/FVAR undamped covariance");df.Write(Path.Combine(directory,"dfix_fvar_gpu"));Model drt=Model.Read(Path.Combine(directory,"dfix_fvar_gpu.res"),observations,0,false);Check(drt.Parameters.Count==dm.Parameters.Count&&Math.Abs(drt.Restraints[0].TargetAt(drt)-dm.Restraints[0].TargetAt(dm))<1e-12,"DFIX/FVAR RES round trip");
 string chained=perturbed.Replace("C1 1 .25 .25 .25 11 0.028000000000000001","C1 1 .25 .25 .25 11 20.04").Replace("HKLF 4","EADP C2 C3\nISOR .04 .08\nSIMU .04 .08 2.0 C1 > O1\nRIGU .004 .006 C1 > O1\nHKLF 4");Model cm=Read(Path.Combine(directory,"eadp_shared"),chained,observations);ConstraintTests.Derivatives(cm);Tests.Compare(cm,gpu,true);Check(cm.Map[14]==cm.Map[24]&&cm.Parameters.Any(q=>q.Name=="FVAR2"),"EADP and ADP FVAR project soft restraints to independent parameters");
 Model prig=Read(Path.Combine(directory,"prig"),perturbed.Replace("HKLF 4","PRIG .8\nRIGU .004 .006 C1 > O1\nHKLF 4"),observations);ConstraintTests.Derivatives(prig);Check(prig.RiguP==.8,"PRIG modifies the RIGU Ueq/distance weight");
 Model complement=Read(Path.Combine(directory,"dfix_complement"),perturbed.Replace("HKLF 4","DFIX -21.9 .03 C1 C2\nHKLF 4"),observations);ConstraintTests.Derivatives(complement);Check(Math.Abs(complement.Restraints[0].TargetAt(complement)-1.9*.25)<1e-12,"complementary FVAR target in DFIX");
 string across=baseText.Replace("C1 1 .25 .25 .25","C1 1 .95 .25 .25").Replace("C2 1 .32 .26 .255","C2 1 .05 .25 .25");Model literal=Read(Path.Combine(directory,"dfix_literal_image"),across.Replace("HKLF 4","DFIX 14 .02 C1 C2\nHKLF 4"),observations);Check(Math.Abs(Calculation.RestraintTerms(literal,null,null)-40000)<1e-6,"plain DFIX uses the stated atom image, without hidden nearest-image substitution");
 bool symmetryRejected=false;try{Read(Path.Combine(directory,"symmetry_fragment"),across.Replace("HKLF 4","ANIS\nRIGU C1 C2\nHKLF 4"),observations);}catch(Exception error){symmetryRejected=error.Message.Contains("crosses");}Check(symmetryRejected,"unsupported symmetry-crossing rigid fragment fails explicitly");
 string roundtripText=File.ReadAllText(Path.Combine(directory,"triclinic_rigu_gpu.res"));Check(!System.Text.RegularExpressions.Regex.IsMatch(roundtripText.Substring(0,roundtripText.IndexOf("HKLF")),@"\d[Ee][+-]\d"),"high precision RES numbers remain compatible with SHELXL numeric syntax");
 foreach(string bad in new[]{"ISOR -.1 C1","SIMU .04 .08 0 C1 C2","RIGU .004 C1_$1 C2","DELU .01 C1 > C99","PRIG 0","SIMU .04 $Xe","CONN -1 C1"}){bool rejected=false;try{Read(Path.Combine(directory,"invalid"),perturbed.Replace("HKLF 4",bad+"\nHKLF 4"),observations);}catch{rejected=true;}Check(rejected,"explicit rejection: "+bad);}
 }
 }
 File.WriteAllText(Path.Combine(directory,"adp-validation.txt"),report.ToString());return 0;
 }
}
public sealed partial class Model {
 public void WriteAdpReference(string path){var text=new StringBuilder("kind,a,b,sigma,objective,ax,ay,az,bx,by,bz,a11,a22,a33,a12,a13,a23,b11,b22,b33,b12,b13,b23\n");double[] p=Packed();var equations=new List<RestraintEquation>();AddAdpEquations(equations,p,null);int offset=0;foreach(var r in AdpRestraints){int count=r.Equations(this);double objective=equations.Skip(offset).Take(count).Sum(e=>e.Value*e.Value);offset+=count;double[] a=Cartesian(Position(p,r.A)),b=r.B<0?new double[3]:Cartesian(Position(p,r.B));double[] ua=Tensor(p,r.A,TensorBasis(r.A)),ub=r.B<0?new double[9]:Tensor(p,r.B,TensorBasis(r.B));var values=new[]{r.Sigma,objective}.Concat(a).Concat(b).Concat(new[]{ua[0],ua[4],ua[8],ua[1],ua[2],ua[5]}).Concat(new[]{ub[0],ub[4],ub[8],ub[1],ub[2],ub[5]});text.AppendLine(r.Kind+","+(Atoms[r.A].Isotropic?"iso":"aniso")+","+(r.B<0?"none":Atoms[r.B].Isotropic?"iso":"aniso")+","+string.Join(",",values.Select(v=>v.ToString("G17",CI))));}File.WriteAllText(path,text.ToString());}
}
}

