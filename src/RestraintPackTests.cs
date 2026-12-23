using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.IO;
using System.Linq;
using System.Text;
using System.Text.RegularExpressions;
using System.Threading.Tasks;

namespace XtalRefine {
// A check is optional only when SHELXL_EXE is unset. Publish external
// successes only after the calling suite has checked the numerical results.
internal sealed class ShelxlCheck {
 readonly string executable;
 readonly List<string> checks=new List<string>();
 internal bool Enabled {get{return executable!=null;}}
 ShelxlCheck(){
  string path=Environment.GetEnvironmentVariable("SHELXL_EXE");
  if(string.IsNullOrEmpty(path))return;
  if(!File.Exists(path))throw new FileNotFoundException("Invalid SHELXL_EXE path: "+path);
  executable=Path.GetFullPath(path);
 }
 internal static int RunSuite(string directory,string filename,int expected,Func<string,ShelxlCheck,string> test){
  directory=Path.GetFullPath(directory);
  Directory.CreateDirectory(directory);
  string report=Path.Combine(directory,filename);
  // Invalidate any previous success before checking configuration or CUDA.
  File.WriteAllText(report,"INCOMPLETE: test started.\n");
  try{
   var external=new ShelxlCheck();
   string summary=test(directory,external);
   if(external.Enabled&&external.checks.Count!=expected)
    throw new Exception("Incomplete SHELXL checks: "+external.checks.Count+" of "+expected);
   string status=external.Enabled?string.Join("\n",external.checks):
    "SKIP SHELXL: SHELXL_EXE is unset. No external comparisons were run.";
   File.WriteAllText(report,summary.TrimEnd()+"\n"+status+"\n");
   Console.WriteLine(status);
   return 0;
  }catch(Exception e){
   File.WriteAllText(report,"FAIL: "+e.Message+"\n");
   throw;
  }
 }
 // Never reuse RES, LST, FCF or CIF files from a previous invocation.
 internal string NewDirectory(string root){
  return Directory.CreateDirectory(Path.Combine(root,"run_"+Guid.NewGuid().ToString("N").Substring(0,12))).FullName;
 }
 // Drain both pipes concurrently, without buffering unbounded process output.
 const string MissingFactors="PARTIAL STRUCTURE FACTORS MISSING";
 static async Task<bool> Drain(StreamReader reader){
  var buffer=new char[4096];
  string tail="";
  bool missing=false;
  int n;
  while((n=await reader.ReadAsync(buffer,0,buffer.Length).ConfigureAwait(false))>0){
   if(missing)continue;
   string text=tail+new string(buffer,0,n);
   missing=text.IndexOf(MissingFactors,StringComparison.OrdinalIgnoreCase)>=0;
   tail=text.Substring(Math.Max(0,text.Length-MissingFactors.Length));
  }
  return missing;
 }
 internal void Run(string dir,string name,string comparison,params string[] extra){
  string stem=Path.Combine(dir,name);
  string[] required=new[]{".lst",".res"}.Concat(extra).ToArray();
  foreach(string ext in required)if(File.Exists(stem+ext))throw new IOException("Stale SHELXL output: "+stem+ext);
  var psi=new ProcessStartInfo(executable,name){WorkingDirectory=dir,UseShellExecute=false,
   RedirectStandardInput=true,RedirectStandardOutput=true,RedirectStandardError=true,CreateNoWindow=true};
  using(var process=Process.Start(psi)){
   var stdout=Drain(process.StandardOutput);
   var stderr=Drain(process.StandardError);
   process.StandardInput.Close();
   if(!process.WaitForExit(30000)){
    try{process.Kill();process.WaitForExit(3000);}catch(InvalidOperationException){}
    throw new TimeoutException("SHELXL timed out after 30 seconds: "+stem);
   }
   if(process.ExitCode!=0)throw new Exception("SHELXL exit code "+process.ExitCode+": "+stem);
   if(!Task.WaitAll(new Task[]{stdout,stderr},5000))throw new TimeoutException("SHELXL output did not close: "+stem);
   if(stdout.Result||stderr.Result)throw new Exception("SHELXL "+MissingFactors+": "+stem);
  }
  foreach(string ext in required)if(!File.Exists(stem+ext)||new FileInfo(stem+ext).Length==0)
   throw new IOException("Missing or empty SHELXL output: "+stem+ext);
  string header=string.Join("\n",File.ReadLines(stem+".lst").Take(8));
  Match version=Regex.Match(header,@"(?is)\bSHELXL\b.*?\bVersion\s+(\d{4}/\d+)\b");
  if(!version.Success)throw new InvalidDataException("Missing SHELXL version in "+stem+".lst");
  checks.Add("PASS SHELXL "+version.Groups[1].Value+": "+comparison);
 }
}

public static class RestraintPackTests {
 static int passCount;
 static void Check(bool ok,string msg){
  if(!ok)throw new Exception("RestraintPack test failed: "+msg);
  passCount++;
  Console.WriteLine("PASS RPACK: "+msg);
 }

 static string WriteHkl(string dir,string name,Model truth,double noiseLevel){
  Eval ev=Calculation.Cpu(truth,false);
  var sb=new StringBuilder(truth.Reflections.Count*36+32);
  for(int i=0;i<truth.Reflections.Count;i++){
   Reflection q=truth.Reflections[i];
   double calc=Math.Min(95000.0,ev.Intensity[i]);
   double sig=Math.Max(0.5,0.015*calc);
   double obs=Math.Max(0.01,calc+noiseLevel*sig*Math.Sin(i*1.713+0.31));
   sb.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}\n",q.H,q.K,q.L,obs,sig);
  }
  sb.AppendLine("   0   0   0    0.00    0.00");
  string path=Path.Combine(dir,name+".hkl");
  File.WriteAllText(path,sb.ToString(),Encoding.ASCII);
  return path;
 }

 static string MakeGridHkl(string dir,string name,int hMax){
  var sb=new StringBuilder();
  for(int h=-hMax;h<=hMax;h++)
   for(int k=-hMax;k<=hMax;k++)
    for(int l=-hMax;l<=hMax;l++){
     if(h==0&&k==0&&l==0)continue;
     if(l<0||(l==0&&k<0)||(l==0&&k==0&&h<0))continue;
     sb.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}\n",h,k,l,200.0,2.0);
    }
  sb.AppendLine("   0   0   0    0.00    0.00");
  string path=Path.Combine(dir,name+".hkl");
  File.WriteAllText(path,sb.ToString(),Encoding.ASCII);
  return path;
 }

 static Model ReadModel(string dir,string label,string insText,string hklPath,int cycles=0){
  string insPath=Path.Combine(dir,label+".ins");
  File.WriteAllText(insPath,insText,new UTF8Encoding(false));
  return Model.Read(insPath,hklPath,cycles,false);
 }

 public static int Run(string directory){
  return ShelxlCheck.RunSuite(directory,"restraint-pack-validation.txt",1,RunChecks);
 }
 static string RunChecks(string directory,ShelxlCheck external){
  passCount=0;
  string gridHkl=MakeGridHkl(directory,"grid",5);

  using(var gpu=new Gpu()){
   // 1. Targeted ANIS [names / ranges / $elem / $*]
   string anisBase=
@"TITL Targeted ANIS test
CELL 0.71073 14.0 15.0 16.0 85 95 102
ZERR 1 0.001 0.001 0.001 0.01 0.01 0.01
LATT -1
SFAC C N O F H
DISP C 0 0 0
DISP N 0 0 0
DISP O 0 0 0
DISP F 0 0 0
DISP H 0 0 0
UNIT 3 1 1 1 1
L.S. 0
MERG 0
WGHT 0.02 0
FVAR 1.0
C1 1 0.200 0.210 0.220 11 0.030
H1 5 0.250 0.210 0.220 11 -1.20
C2 1 0.295 0.265 0.240 11 0.032
N1 2 0.370 0.240 0.290 11 0.028
O1 3 0.440 0.300 0.310 11 0.035
F1 4 0.180 0.305 0.245 11 0.040 0.042 0.038 0.001 -0.001 0.002
HKLF 4
END
";
   var emptySadi=ReadModel(directory,"empty_sadi",anisBase.Replace("HKLF 4","SADI\nHKLF 4"),gridHkl);
   Check(emptySadi.SimilarityRestraints.Count==0&&emptySadi.Notices.Any(x=>x.Contains("WARNING")&&x.Contains("empty SADI")),"Bare SADI produces a warning and no equation");
   string fix="DFIX 1.4 0.02 C1 C2\n",angle="DANG 1.6 0.04 C2 C1\n";
   var dfixOnly=ReadModel(directory,"dfix_only",anisBase.Replace("HKLF 4",fix+"HKLF 4"),gridHkl);
   var dangOnly=ReadModel(directory,"dang_only",anisBase.Replace("HKLF 4",angle+"HKLF 4"),gridHkl);
   var dual=ReadModel(directory,"dfix_dang_dual",anisBase.Replace("HKLF 4",fix+angle+"HKLF 4"),gridHkl);
   double separate=Calculation.RestraintTerms(dfixOnly,null,null)+Calculation.RestraintTerms(dangOnly,null,null);
   Check(dual.Restraints.Count==2&&dual.Notices.Any(x=>x.Contains("WARNING")&&x.Contains("both DFIX and DANG"))&&Math.Abs(Calculation.RestraintTerms(dual,null,null)-separate)<1e-9,"DFIX and DANG on the same pair keep both penalties and emit a warning");
   string secondFix="DFIX 1.6 .005 C2 C1\n";
   var secondOnly=ReadModel(directory,"dfix_second",anisBase.Replace("HKLF 4",secondFix+"HKLF 4"),gridHkl);
   var repeated=ReadModel(directory,"dfix_conflict",anisBase.Replace("HKLF 4",fix+secondFix+secondFix+"HKLF 4"),gridHkl);
   double sumFix=Calculation.RestraintTerms(dfixOnly,null,null)+Calculation.RestraintTerms(secondOnly,null,null);
   Check(repeated.Restraints.Count==2&&repeated.Notices.Any(x=>x.Contains("WARNING")&&x.Contains("conflicting DFIX"))&&Math.Abs(Calculation.RestraintTerms(repeated,null,null)-sumFix)<1e-8,"Distinct literal DFIX targets keep both weighted residuals and warn, with exact duplicates coalesced");
   bool sameTypeRejected=false;
   try{ReadModel(directory,"dang_conflict",anisBase.Replace("HKLF 4",angle+"DANG 1.8 C1 C2\nHKLF 4"),gridHkl);}
   catch(Exception ex){sameTypeRejected=ex.Message.Contains("Conflicting DANG");}
   Check(sameTypeRejected,"Conflicting DANG instructions on a single pair still rejected");
   string tail="SAME C1 > N1\nC3 1 .55 .55 .55 11 .03\nC4 1 .62 .55 .55 11 .03\n";
   var partialSame=ReadModel(directory,"same_short",anisBase.Replace("HKLF 4",tail+"HKLF 4"),gridHkl);
   Check(partialSame.SimilarityRestraints.Count==1&&partialSame.Notices.Any(x=>x.Contains("WARNING")&&x.Contains("incomplete SAME")),"A terminal SAME range matches the available two-atom prefix and warns");
   bool noPair=false;
   try{ReadModel(directory,"same_too_short",anisBase.Replace("HKLF 4",tail.Split(new[]{"C4 1"},StringSplitOptions.None)[0]+"HKLF 4"),gridHkl);}
   catch(Exception ex){noPair=ex.Message.Contains("matching reference atoms");}
   Check(noPair,"A terminal SAME range with only one reference atom still fails");
   Model mAnisNamed=ReadModel(directory,"anis_named",anisBase.Replace("HKLF 4","ANIS C1 O1 F1\nHKLF 4"),gridHkl);
   Check(!mAnisNamed.Atoms[0].Isotropic&&mAnisNamed.Atoms[1].Isotropic&&mAnisNamed.Atoms[2].Isotropic&&mAnisNamed.Atoms[3].Isotropic&&!mAnisNamed.Atoms[4].Isotropic&&!mAnisNamed.Atoms[5].Isotropic,
    "ANIS C1 O1 F1 converts only C1 and O1, leaves C2/N1/H1 isotropic, and no-ops already-anisotropic F1");
   double[] eq=mAnisNamed.UeqCoefficients(),pk=mAnisNamed.Packed();
   double ueqC1=0;for(int j=0;j<6;j++)ueqC1+=eq[j]*pk[4+j];
   Check(Math.Abs(ueqC1-0.030)<1e-12,"ANIS triclinic metric Uij tensor preserves exact Ueq = Uiso");

   Model mAnisRange=ReadModel(directory,"anis_range",anisBase.Replace("HKLF 4","ANIS C1 > N1\nHKLF 4"),gridHkl);
   Check(!mAnisRange.Atoms[0].Isotropic&&mAnisRange.Atoms[1].Isotropic&&!mAnisRange.Atoms[2].Isotropic&&!mAnisRange.Atoms[3].Isotropic&&mAnisRange.Atoms[4].Isotropic,
    "ANIS C1 > N1 converts C1, C2, N1 while skipping interleaved H1 and leaving O1 isotropic");

   Model mAnisElem=ReadModel(directory,"anis_elem",anisBase.Replace("HKLF 4","ANIS $C $O\nHKLF 4"),gridHkl);
   Check(!mAnisElem.Atoms[0].Isotropic&&!mAnisElem.Atoms[2].Isotropic&&mAnisElem.Atoms[3].Isotropic&&!mAnisElem.Atoms[4].Isotropic,
    "ANIS $C $O converts all C and O atoms only");
   string anisRes=Path.Combine(directory,"anis_elem_out.res");
   mAnisElem.WriteRes(anisRes,new Stats());
   Check(!Regex.IsMatch(File.ReadAllText(anisRes),@"(?im)^ANIS\b"),"ANIS is omitted from written .res once atoms are anisotropic");
   Model mAnisRt=Model.Read(anisRes,gridHkl,0,false);
   Check(mAnisRt.Parameters.Count==mAnisElem.Parameters.Count,"ANIS .res round-trip retains exact parameter count");

   // 2. CONN / BIND / FREE unified across ADP, Hydrogens, SAME, CHIV, BUMP, and CIF
   string connIns=
@"TITL CONN BIND FREE test
CELL 0.71073 15.0 15.0 15.0 90 90 90
ZERR 1 0.002 0.002 0.002 0 0 0
LATT 1
SFAC C N O H
DISP C 0 0 0
DISP N 0 0 0
DISP O 0 0 0
DISP H 0 0 0
UNIT 4 2 2 2
L.S. 0
MERG 0
WGHT 0.02 0
ACTA NOHKL
FVAR 1.0
EQIV $1 1-x,1-y,1-z
CONN 0 C1
BIND C1 O1
BIND N1 N1_$1
C1 1 0.200 0.200 0.200 11 0.030
C2 1 0.295 0.200 0.200 11 0.030
O1 3 0.200 0.380 0.200 11 0.032
N1 2 0.450 0.500 0.500 11 0.028
ANIS
DELU 0.01 0.02 C1 C2 O1
HKLF 4
END
";
   Model mConn=ReadModel(directory,"conn_bind_free",connIns,gridHkl);
   Check(mConn.AdpRestraints.Count==1&&mConn.AdpRestraints[0].A==0&&mConn.AdpRestraints[0].B==2&&mConn.AdpRestraints[0].Order==12,
    "CONN 0 C1 + BIND C1 O1 suppresses auto C1-C2 (1.425 A) and forces C1-O1 (2.70 A) in DELU");
   var rConn=new Refiner(mConn,gpu){GenerateMap=false,ForceCif=true};
   rConn.Run();
   string connOut=Path.Combine(directory,"conn_bind_free_out");
   rConn.Write(connOut);
   string connCif=File.ReadAllText(connOut+".cif");
   Check(connCif.Contains("'C1' 'O1'")&&!connCif.Contains("'C1' 'C2'")&&Regex.IsMatch(connCif,@"'N1'\s+'N1'\s+[0-9.()]+\s+\.\s+\d+_\d{3}"),
    "CIF _geom_bond loop honors CONN 0, BIND C1 O1, and symmetry BIND N1 N1_$1");

   // Test CONN 1 r + FREE priority
   string conn1FreeIns=
@"TITL CONN 1 r + FREE test
CELL 0.71073 15.0 15.0 15.0 90 90 90
ZERR 1 0 0 0 0 0 0
LATT -1
SFAC C N O
DISP C 0 0 0
DISP N 0 0 0
DISP O 0 0 0
UNIT 2 1 1
L.S. 0
MERG 0
WGHT 0.02 0
FVAR 1.0
CONN 1 2.5 C1
FREE C1 C2
C1 1 0.200 0.200 0.200 11 0.03
C2 1 0.295 0.200 0.200 11 0.03
O1 3 0.200 0.370 0.200 11 0.03
N1 2 0.200 0.200 0.390 11 0.03
ANIS
RIGU 0.004 0.004 C1 C2 O1 N1
HKLF 4
END
";
   Model mConn1=ReadModel(directory,"conn1_free",conn1FreeIns,gridHkl);
   Check(mConn1.AdpRestraints.Count==1&&mConn1.AdpRestraints[0].A==0&&mConn1.AdpRestraints[0].B==2,
    "FREE C1 C2 removes 1.425 A bond before CONN 1 2.5 truncation so shortest remaining bond C1-O1 (2.55 A) is kept over C1-N1 (2.85 A)");

   // 3. FLAT (6-atom ring + EQIV centrosymmetric plane, exact volume, FD derivatives, refinement, CIF)
   string flatTruthIns=
@"TITL FLAT synthetic phenyl test
CELL 0.71073 14.0 14.5 15.0 87 93 96
ZERR 1 0.001 0.001 0.001 0 0 0
LATT 1
SFAC C O
DISP C 0 0 0
DISP O 0 0 0
UNIT 12 2
L.S. 20
MERG 0
WGHT 0.01 0
ACTA NOHKL
FVAR 1.0
EQIV $1 1-x,1-y,1-z
FLAT 0.04 C1 > C6
FLAT 0.05 C1 O1 C1_$1 O1_$1
C1 1 0.4500 0.4800 0.5000 11 0.028
C2 1 0.3600 0.4400 0.5000 11 0.030
C3 1 0.2800 0.5050 0.5000 11 0.031
C4 1 0.2900 0.6100 0.5000 11 0.032
C5 1 0.3800 0.6500 0.5000 11 0.031
C6 1 0.4600 0.5850 0.5000 11 0.029
O1 2 0.5300 0.4200 0.5000 11 0.034
HKLF 4
END
";
   Model mFlatTruth=ReadModel(directory,"flat_truth",flatTruthIns,gridHkl,0);
   Check(mFlatTruth.FlatRestraints.Count==2&&mFlatTruth.FlatRestraints[0].Equations==3&&mFlatTruth.FlatRestraints[1].Equations==1,
    "FLAT generates n-3 equations (3 for 6-atom range + 1 for 4-atom EQIV plane)");
   Check(Calculation.RestraintTerms(mFlatTruth,null,null)<1e-24,"Coplanar truth has zero FLAT restraint objective");
   string flatHkl=WriteHkl(directory,"flat_obs",mFlatTruth,0.4);
   string flatPertIns=flatTruthIns
    .Replace("C4 1 0.2900 0.6100 0.5000","C4 1 0.2900 0.6100 0.5280")
    .Replace("C5 1 0.3800 0.6500 0.5000","C5 1 0.3800 0.6500 0.4760")
    .Replace("O1 2 0.5300 0.4200 0.5000","O1 2 0.5300 0.4200 0.5220");
   Model mFlatGpu=ReadModel(directory,"flat_pert_gpu",flatPertIns,flatHkl,20);
   Model mFlatCpu=ReadModel(directory,"flat_pert_cpu",flatPertIns,flatHkl,20);
   Check(Calculation.RestraintTerms(mFlatGpu,null,null)>5.0,"Out-of-plane perturbation activates strong FLAT penalty");
   ConstraintTests.Derivatives(mFlatGpu);
   Tests.Compare(mFlatGpu,gpu,true);
   var refFlatGpu=new Refiner(mFlatGpu,gpu){GenerateMap=false};
   var refFlatCpu=new Refiner(mFlatCpu,null){GenerateMap=false};
   refFlatGpu.Run();refFlatCpu.Run();
   double maxFlatDiff=0;
   for(int i=0;i<mFlatGpu.Parameters.Count;i++)maxFlatDiff=Math.Max(maxFlatDiff,Math.Abs(mFlatGpu.Parameters[i].Value-mFlatCpu.Parameters[i].Value));
   Check(maxFlatDiff<1e-12&&refFlatGpu.FinalStats.RestraintObjective<0.05&&refFlatGpu.Covariance!=null,
    "FLAT CPU/GPU 20-cycle parity < 1e-12 ("+maxFlatDiff.ToString("E3",Model.CI)+") and flattens ring");
   string flatOut=Path.Combine(directory,"flat_out");
   refFlatGpu.Write(flatOut);
   Model mFlatRt=Model.Read(flatOut+".res",flatHkl,0,false);
   Check(mFlatRt.FlatRestraints.Count==2&&Math.Abs(Calculation.RestraintTerms(mFlatRt,null,null)-refFlatGpu.FinalStats.RestraintObjective)<1e-10,
    "FLAT .res round-trip preserves exact objective");

   // 4. CHIV (alphabetical neighbour sorting Z9/A2/M5 -> A2, M5, Z9, signed chiral volume, FD derivatives, refinement)
   string chivIns=
@"TITL CHIV alphabetical order & signed volume test
CELL 0.71073 15.0 15.0 15.0 90 90 90
ZERR 1 0 0 0 0 0 0
LATT -1
SFAC C N O F H
DISP C 0 0 0
DISP N 0 0 0
DISP O 0 0 0
DISP F 0 0 0
DISP H 0 0 0
UNIT 2 1 1 1 1
L.S. 15
MERG 0
WGHT 0.01 0
FVAR 1.0
CHIV 2.25 0.05 C1
C1 1 0.3000 0.3000 0.3000 11 0.028
AFIX 13
H1 5 0.2600 0.2600 0.2600 11 -1.20
AFIX 0
Z9 4 0.3000 0.3000 0.3900 11 0.032
A2 2 0.3950 0.3000 0.3000 11 0.030
M5 3 0.3000 0.3920 0.3000 11 0.031
HKLF 4
END
";
   Model mChiv=ReadModel(directory,"chiv_alpha",chivIns,gridHkl,15);
   // Vectors from C1 in 15 A cubic cell:
   // A2 - C1 = (1.425, 0, 0), M5 - C1 = (0, 1.380, 0), Z9 - C1 = (0, 0, 1.350)
   // Alphabetical order (A2, M5, Z9) -> det = +1.425 * 1.380 * 1.350 = +2.654775 A^3!
   // (Whereas file order Z9, A2, M5 would be +2.654775, and Z9, M5, A2 would be -2.654775; let's swap Y/Z on Z9 & M5 to distinguish alphabetical from input/distance order!)
   double expectedVol=1.425*1.380*1.350;
   double expectedChivObj=Math.Pow((expectedVol-2.25)/0.05,2.0);
   Check(mChiv.ChivRestraints.Count==1&&Math.Abs(Calculation.RestraintTerms(mChiv,null,null)-expectedChivObj)<1e-10,
    "CHIV computes exact signed tetrahedral volume");
   // Verify swapping A2 and M5 labels flips sign (proving strict alphabetical sorting!)
   string chivFlipped=chivIns.Replace("A2 2 ","N2 2 "); // Now alphabetical order is M5 (y), N2 (x), Z9 (z) -> det((0,1.38,0),(1.425,0,0),(0,0,1.35)) = -2.654775!
   Model mChivFlip=ReadModel(directory,"chiv_flip",chivFlipped,gridHkl,0);
   double expectedFlipObj=Math.Pow((-expectedVol-2.25)/0.05,2.0);
   Check(Math.Abs(Calculation.RestraintTerms(mChivFlip,null,null)-expectedFlipObj)<1e-10,
    "CHIV sorts 3 non-H bonded neighbours strictly alphabetically (M5, Q2, Z9 flips determinant sign)");
   ConstraintTests.Derivatives(mChiv);

   // 5. SUMP (3-part disorder occupancy sum restraint FVAR2 + FVAR3 + FVAR4 = 1.0)
   string sumpTruthIns=
@"TITL SUMP 3-part disorder test
CELL 0.71073 12.0 13.0 14.0 88 94 97
ZERR 1 0 0 0 0 0 0
LATT 1
SFAC C F S
DISP C 0 0 0
DISP F 0 0 0
DISP S 0 0 0
UNIT 4 2 2
L.S. 25
MERG 0
WGHT 0.01 0
FVAR 1.0 0.50 0.30 0.20
SUMP 1.0 0.002 1.0 2 1.0 3 1.0 4
C1  1 0.200 0.220 0.250 11 0.026
S1  3 0.310 0.280 0.270 11 0.025
PART 1
F1A 2 0.420 0.310 0.240 21 0.032
PART 2
F1B 2 0.405 0.355 0.315 31 0.034
PART 3
F1C 2 0.385 0.245 0.355 41 0.036
PART 0
HKLF 4
END
";
   Model mSumpTruth=ReadModel(directory,"sump_truth",sumpTruthIns,gridHkl,0);
   string sumpHkl=WriteHkl(directory,"sump_obs",mSumpTruth,0.2);
   string sumpStartIns=sumpTruthIns.Replace("FVAR 1.0 0.50 0.30 0.20","FVAR 1.0 0.56 0.34 0.24");
   Model mSump=ReadModel(directory,"sump_fit",sumpStartIns,sumpHkl,25);
   Check(Math.Abs(Calculation.RestraintTerms(mSump,null,null)-Math.Pow(0.14/0.002,2))<1e-8,"SUMP initial linear FVAR residual matches (0.56+0.34+0.24-1.0)/0.002");
   ConstraintTests.Derivatives(mSump);
   var refSump=new Refiner(mSump,gpu){GenerateMap=false};
   refSump.Run();
   double fvSum=mSump.Parameters.Where(p=>p.Name.StartsWith("FVAR")).Sum(p=>p.Value);
   Check(refSump.Covariance!=null&&Math.Abs(fvSum-1.0)<5e-4,
    "SUMP drives 3-part FVAR occupancy sum to 1.0000 ("+fvSum.ToString("F6",Model.CI)+") with full undamped covariance");
   string sumpOut=Path.Combine(directory,"sump_out");
   refSump.Write(sumpOut);
   Model mSumpRt=Model.Read(sumpOut+".res",sumpHkl,0,false);
   double rtSum=mSumpRt.FreeVariables[1]+mSumpRt.FreeVariables[2]+mSumpRt.FreeVariables[3];
   Check(Math.Abs(rtSum-fvSum)<1e-12,"SUMP .res round-trip writes refined FVAR occupancies");

   // 6. SAME (with interleaved AFIX riding H atoms + single-sigma s2=2*s1 rule + stacked 3-part SAME)
   string sameIns=
@"TITL SAME with interleaved riding H test
CELL 0.71073 16.0 16.0 16.0 90 90 90
ZERR 1 0 0 0 0 0 0
LATT -1
SFAC C O H
DISP C 0 0 0
DISP O 0 0 0
DISP H 0 0 0
UNIT 6 2 10
L.S. 15
MERG 0
WGHT 0.01 0
FVAR 1.0 0.62
PART 1 21
SAME 0.015 C1B > O1B
C1A  1 0.1500 0.2000 0.2500 11 0.030
AFIX 33
H1A1 3 0.0000 0.0000 0.0000 11 -1.50
H1A2 3 0.0000 0.0000 0.0000 11 -1.50
H1A3 3 0.0000 0.0000 0.0000 11 -1.50
AFIX 0
C2A  1 0.2420 0.2000 0.2500 11 0.031
AFIX 23
H2A1 3 0.0000 0.0000 0.0000 11 -1.20
H2A2 3 0.0000 0.0000 0.0000 11 -1.20
AFIX 0
O1A  2 0.2880 0.2780 0.2500 11 0.034
PART 2 -21
C1B  1 0.1520 0.2040 0.2850 11 0.032
AFIX 33
H1B1 3 0.0000 0.0000 0.0000 11 -1.50
H1B2 3 0.0000 0.0000 0.0000 11 -1.50
H1B3 3 0.0000 0.0000 0.0000 11 -1.50
AFIX 0
C2B  1 0.2510 0.2030 0.2870 11 0.033
AFIX 23
H2B1 3 0.0000 0.0000 0.0000 11 -1.20
H2B2 3 0.0000 0.0000 0.0000 11 -1.20
AFIX 0
O1B  2 0.3010 0.2860 0.2840 11 0.035
PART 0
HKLF 4
END
";
   Model mSame=ReadModel(directory,"same_h",sameIns,gridHkl,15);
   // C1A-C2A-O1A has two 1,2 bonds (sigma=0.015) and one 1,3 angle distance C1-O1 (sigma=2*0.015=0.030)
   Check(mSame.SimilarityRestraints.Count==3
    &&mSame.SimilarityRestraints.Count(g=>Math.Abs(g.Sigma-0.015)<1e-12)==2
    &&mSame.SimilarityRestraints.Count(g=>Math.Abs(g.Sigma-0.030)<1e-12)==1,
    "SAME 0.015 C1B > O1B skips interleaved AFIX 23 H atoms and generates two 1,2 (s1=0.015) and one 1,3 (s2=0.030) SADI groups");
   ConstraintTests.Derivatives(mSame);

   // 7. BUMP (exact SHELXL radii C..O = 2.80, O..O = 2.30, C..C = 3.30, H..H = 2.10, one-sided activation, 1,2/1,3 exclusion)
   string bumpIns=
@"TITL BUMP anti-bumping test
CELL 0.71073 20.0 20.0 20.0 90 90 90
ZERR 1 0 0 0 0 0 0
LATT -1
SFAC C N O S Cl H
DISP C 0 0 0
DISP N 0 0 0
DISP O 0 0 0
DISP S 0 0 0
DISP Cl 0 0 0
DISP H 0 0 0
UNIT 4 1 2 1 1 0
L.S. 0
MERG 0
WGHT 0.02 0
BUMP 0.02
FVAR 1.0
C1  1 0.1000 0.1000 0.1000 11 0.03
C2  1 0.1698 0.1000 0.1000 11 0.03
C3  1 0.2047 0.0396 0.1000 11 0.03
C4  1 0.1698 -0.0208 0.1000 11 0.03
O1  3 0.1000 0.2250 0.1000 11 0.03
O2  3 0.1000 0.3300 0.1000 11 0.03
N1  2 0.5000 0.5000 0.5000 11 0.03
S1  4 0.5000 0.6400 0.5000 11 0.03
Cl1 5 0.5000 0.5000 0.6100 11 0.03
HKLF 4
END
";
   // Distances in 20 A cell:
   // C1-C2 = 1.50 A (1,2 bond -> excluded!), C2-C3 = 1.475 A (1,2 bond -> excluded!), C1..C3 = 2.615 A (1,3 angle -> excluded!)
   // C1..O1 = 2.50 A (< 2.80 A, non-bonded -> active! res = (2.50 - 2.80)/0.02 = -15 -> 225)
   // O1..O2 = 2.10 A (< 2.30 A, non-bonded -> active! res = (2.10 - 2.30)/0.02 = -10 -> 100)
   // N1..S1 = 2.80 A (< 3.00 A, non-bonded -> active! res = (2.80 - 3.00)/0.02 = -10 -> 100)
   // N1..Cl1 = 2.20 A (Cl is NOT a SHELXL BUMP element -> 0!)
   // Other pairs > 3.5 A (>= target -> inactive, 0!)
   Model mBump=ReadModel(directory,"bump_test",bumpIns,gridHkl,0);
   double bumpObj=Calculation.RestraintTerms(mBump,null,null);
   Check(Math.Abs(bumpObj-(225.0+100.0+100.0))<1e-7&&mBump.RestraintEquationCount==3,
    "BUMP matches exact SHELXL targets (C..O=2.80, O..O=2.30, N..S=3.00), excludes 1,2/1,3/1,4 C1-C2-C3-C4 (para C1..C4=2.79 A) and non-BUMP Cl, and ignores pairs >= target");
   ConstraintTests.Derivatives(mBump);

   // Move O1, O2, S1 beyond BUMP cutoffs -> one-sided BUMP becomes 0 equations & 0 objective!
   string bumpInactive=bumpIns
    .Replace("O1  3 0.1000 0.2250 0.1000","O1  3 0.1000 0.2600 0.1000")
    .Replace("O2  3 0.1000 0.3300 0.1000","O2  3 0.1000 0.4000 0.1000")
    .Replace("S1  4 0.5000 0.6400 0.5000","S1  4 0.5000 0.6700 0.5000");
   Model mBumpOff=ReadModel(directory,"bump_off",bumpInactive,gridHkl,0);
   Check(Calculation.RestraintTerms(mBumpOff,null,null)==0.0&&mBumpOff.RestraintEquationCount==0&&mBumpOff.RestraintCount==0,
    "One-sided BUMP contributes zero objective and zero restraint rank when non-bonded contacts exceed d_min");
   string bumpSymIns=
@"TITL BUMP negative sigma symmetry self-contact test
CELL 0.71073 10.0 10.0 10.0 90 90 90
ZERR 2 0.001 0.001 0.001 0 0 0
LATT 1
SFAC C O H
DISP C 0 0 0
DISP O 0 0 0
DISP H 0 0 0
UNIT 2 6 4
L.S. 0
BUMP 0.02
FVAR 1.0
FVAR 0.5
O1' 2 0.10 0.00 0.00 11 0.03
O2' 2 0.30 0.20 0.00 11 0.03
O3' 2 0.50 0.20 0.00 11 0.03
H1' 3 0.50 0.50 0.10 11 0.05
HKLF 4
END
";
   Model mBumpPos=ReadModel(directory,"bump_sym_pos",bumpSymIns,gridHkl,0);
   Model mBumpNeg=ReadModel(directory,"bump_sym_neg",bumpSymIns.Replace("BUMP 0.02","BUMP -0.02"),gridHkl,0);
   Check(mBumpPos.FreeVariables.Count==2&&mBumpPos.RestraintEquationCount==3&&mBumpNeg.RestraintEquationCount==2&&Math.Abs(mBumpNeg.BumpSigma-0.02)<1e-12,
    "Multi-line FVAR, primed labels (O1') and BUMP -s suppress non-H symmetry self-contact while retaining O2'..O3' and H1'..H1'[-x+1,-y+1,-z]");

   var oneVar=ReadModel(directory,"sump_one_term",sumpTruthIns.Replace("SUMP 1.0 0.002 1.0 2 1.0 3 1.0 4","SUMP 1.8 0.1 4 2"),gridHkl,0);
   Check(Math.Abs(Calculation.RestraintTerms(oneVar,null,null)-4.0)<1e-7,"SUMP accepts a single nonzero term and weights it by sigma");
   // 8. Explicit syntax rejections for malformed inputs
   string[] badCases={
    "FLAT 0.1 C1 C2 C3",
    "FLAT -0.1 C1 C2 C3 O1",
    "CHIV 0 -0.1 C1",
    "CHIV 0 0.1 C1", // C1 in anisBase has < 3 non-H bonds!
    "SUMP 1.0 0.01 1.0",
    "SUMP 1.0 0.01 1.0 1 1.0 2",
    "SUMP 1.0 -0.01 1.0 2 1.0 3",
    "SAME 0.02 0.04 C1",
    "BUMP 0.02 0.04",
    "BUMP 0",
    "CONN -1 C1",
    "BIND C1 C1",
    "ANIS H1"
   };
   foreach(string bad in badCases){
    bool rejected=false;
    try{ReadModel(directory,"bad_case",anisBase.Replace("FVAR 1.0","FVAR 1.0 0.5 0.5").Replace("HKLF 4",bad+"\nHKLF 4"),gridHkl,0);}
    catch{rejected=true;}
    Check(rejected,"Explicit rejection of invalid syntax/model: "+bad);
   }

   // One synthetic model. Compare only R1(observed) and the sum of two free variables.
   if(external.Enabled){
    string combTruth=
@"TITL Combined Restraint Pack vs SHELXL
CELL 0.71073 14.0 15.0 16.0 90 98 90
ZERR 2 0.001 0.001 0.001 0 0.01 0
LATT 1
SYMM -x,y+1/2,-z+1/2
SFAC C N O F H
DISP C 0 0 0
DISP N 0 0 0
DISP O 0 0 0
DISP F 0 0 0
DISP H 0 0 0
UNIT 10 2 2 4 6
L.S. 20
MERG 2
WGHT 0.01 0.0
FVAR 0.10 0.60 0.40
SUMP 1.0 0.002 1.0 2 1.0 3
FLAT 0.05 C1 C2 C3 N1
CHIV 0.0 0.08 C2
SIMU 0.02 0.04 2.0 C1 > C3
BUMP 0.02
C1  1 0.1800 0.2200 0.2500 11 0.028
C2  1 0.2750 0.2450 0.2500 11 0.027
N1  2 0.3100 0.3320 0.2500 11 0.029
C3  1 0.3420 0.1720 0.2500 11 0.030
PART 1
SAME 0.02 0.04 C4B F1B O1B
C4A 1 0.4450 0.1950 0.2550 21 0.032
F1A 4 0.5050 0.1250 0.2400 21 0.036
O1A 3 0.4780 0.2750 0.2750 21 0.035
PART 2
C4B 1 0.4420 0.1980 0.2950 31 0.033
F1B 4 0.5010 0.1320 0.3180 31 0.037
O1B 3 0.4740 0.2810 0.2920 31 0.036
PART 0
ANIS C1 > C3
HKLF 4
END
";
    Model mCombTruth=ReadModel(directory,"comb_truth",combTruth,gridHkl,0);
    string combHkl=WriteHkl(directory,"comb_xl",mCombTruth,0.25);
    string combStart=combTruth
     .Replace("FVAR 0.10 0.60 0.40","FVAR 0.105 0.66 0.42")
     .Replace("N1  2 0.3100 0.3320 0.2500","N1  2 0.3120 0.3300 0.2680")
     .Replace("F1B 4 0.5010 0.1320 0.3180","F1B 4 0.5090 0.1360 0.3240");
    Model mCombCrg=ReadModel(directory,"comb_xtr",combStart,combHkl,20);
    var refComb=new Refiner(mCombCrg,gpu){GenerateMap=false,ForceCif=true};
    refComb.Run();
    string combOut=Path.Combine(directory,"comb_xtr_out");
    refComb.Write(combOut);

    string xlDir=external.NewDirectory(Path.Combine(directory,"xl_comb"));
    File.Copy(combHkl,Path.Combine(xlDir,"xl.hkl"),true);
    File.WriteAllText(Path.Combine(xlDir,"xl.ins"),combStart,Encoding.ASCII);
    external.Run(xlDir,"xl","combined synthetic restraint model, R1(observed) and FVAR2 + FVAR3");
    string xlRes=File.ReadAllText(Path.Combine(xlDir,"xl.res"));
    Match mR1=Regex.Match(xlRes,@"REM\s+R1\s*=\s*([0-9.]+)");
    Match mFvar=Regex.Match(xlRes,@"(?im)^FVAR\s+([0-9.+-]+)\s+([0-9.+-]+)\s+([0-9.+-]+)");
    Check(mR1.Success&&mFvar.Success,"SHELXL RES reports R1 and free variables");
    double xlR1=double.Parse(mR1.Groups[1].Value,Model.CI);
    double xlFvSum=double.Parse(mFvar.Groups[2].Value,Model.CI)+double.Parse(mFvar.Groups[3].Value,Model.CI);
    double xtrFvSum=mCombCrg.Parameters.First(q=>q.Name=="FVAR2").Value+mCombCrg.Parameters.First(q=>q.Name=="FVAR3").Value;
    Check(Math.Abs(refComb.FinalStats.R1Observed-xlR1)<1e-3&&Math.Abs(xtrFvSum-xlFvSum)<2e-4&&Math.Abs(xtrFvSum-1.0)<5e-4,
     string.Format(Model.CI,"Combined synthetic model, R1(observed) and FVAR2 + FVAR3 (XTR R1={0:F5} vs XL R1={1:F5}, XTR sum={2:F5} vs XL sum={3:F5})",
      refComb.FinalStats.R1Observed,xlR1,xtrFvSum,xlFvSum));
   }
  }

  Console.WriteLine("RestraintPackTests complete: "+passCount+" PASS assertions.");
  return "PASS: "+passCount+" assertions across ANIS selectors, CONN/BIND/FREE, FLAT, CHIV, SUMP, SAME, BUMP, central FD derivatives, CPU/GPU comparisons and RES/CIF round-trip.";
 }
}
}
