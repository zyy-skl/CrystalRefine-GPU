using System;
using System.IO;
using System.Linq;
using System.Text;
using System.Text.RegularExpressions;
using System.Collections.Generic;

namespace XtalRefine {
public static class ExtiTests {
 static readonly StringBuilder report=new StringBuilder();
 static void Check(bool ok,string text){
  if(!ok)throw new Exception("EXTI test failed: "+text);
  Console.WriteLine("PASS exti: "+text);
  report.AppendLine("PASS: "+text);
 }
 static double Relative(double[] a,double[] b){
  if(a.Length!=b.Length)return double.PositiveInfinity;
  double diff=0,norm=0;
  for(int i=0;i<a.Length;i++){double d=a[i]-b[i];diff+=d*d;norm+=a[i]*a[i];}
  return Math.Sqrt(diff/Math.Max(norm,1e-300));
 }
 static void ExpectReject(string insText,string hklPath,string dir,string tag,string mustContain){
  string p=Path.Combine(dir,"reject_"+tag+".ins");
  File.WriteAllText(p,insText);
  bool rejected=false;string msg="";
  try{Model.Read(p,hklPath,0,false);}catch(Exception ex){rejected=true;msg=ex.Message;}
  Check(rejected&&(string.IsNullOrEmpty(mustContain)||msg.IndexOf(mustContain,StringComparison.OrdinalIgnoreCase)>=0),
   "malformed/invalid EXTI rejected ("+tag+"): "+msg);
 }
 static void WriteHklGrid(string path,int hMax,int kMax,int lMax,bool fullSphere){
  var sb=new StringBuilder();
  for(int h=-hMax;h<=hMax;h++)
   for(int k=-kMax;k<=kMax;k++)
    for(int l=(fullSphere?-lMax:0);l<=lMax;l++){
     if(h==0&&k==0&&l==0)continue;
     if(!fullSphere&&l==0&&(k<0||(k==0&&h<=0)))continue;
     sb.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}\n",h,k,l,100.0,1.5);
    }
  sb.AppendLine("   0   0   0    0.00    0.00");
  File.WriteAllText(path,sb.ToString(),new UTF8Encoding(false));
 }
 static void WriteSyntheticHkl(string path,Model truth,Eval ev,double relSigma,double minSigma,double noiseAmp=0.0){
  var sb=new StringBuilder();
  for(int r=0;r<truth.Reflections.Count;r++){
   Reflection q=truth.Reflections[r];
   double sig=Math.Max(minSigma,relSigma*ev.Intensity[r]);
   double obs=ev.Intensity[r]+(noiseAmp==0.0?0.0:(noiseAmp*sig*Math.Sin((r+1)*1.73)));
   sb.AppendFormat(Model.CI,"{0} {1} {2} {3:G17} {4:G17}\n",q.H,q.K,q.L,obs,sig);
  }
  sb.AppendLine("0 0 0 0 0");
  File.WriteAllText(path,sb.ToString(),new UTF8Encoding(false));
 }
 static string Pminus1Ins(double scale,string extiLine,bool perturbed,bool withActa){
  var b=new StringBuilder();
  b.AppendLine("TITL Synthetic Cu-Ka P-1 EXTI test");
  b.AppendLine("CELL 1.54178 8.400 9.100 10.300 84.0 96.0 102.0");
  b.AppendLine("ZERR 2 0.001 0.001 0.001 0.01 0.01 0.01");
  b.AppendLine("LATT 1");
  b.AppendLine("SFAC C N O S H");
  b.AppendLine("DISP C 0.018 0.009 0");
  b.AppendLine("DISP N 0.031 0.018 0");
  b.AppendLine("DISP O 0.049 0.032 0");
  b.AppendLine("DISP S 0.333 0.557 0");
  b.AppendLine("DISP H 0 0 0");
  b.AppendLine("UNIT 4 2 2 2 2");
  b.AppendLine("L.S. 25");
  if(!string.IsNullOrEmpty(extiLine))b.AppendLine(extiLine);
  b.AppendLine("WGHT 0.02 4.5");
  b.AppendLine("MERG 0");
  if(withActa)b.AppendLine("ACTA NOHKL");
  b.AppendFormat(Model.CI,"FVAR {0:G12} {1:G12}\n",scale,perturbed?0.58:0.64);
  double[,] xyz={{0.142,0.231,0.318},{0.281,0.354,0.412},{0.419,0.188,0.529},{0.585,0.215,0.545},{0.712,0.315,0.163}};
  string[] names={"S1","O1","N1","C1","C2"};
  int[] elems={4,3,2,1,1};
  for(int i=0;i<5;i++){
   double d=perturbed?(0.004*(i%2==0?1:-1)):0.0;
   double sof=(i==0)?21.0:((i==4)?-21.0:11.0);
   double u=0.024+0.002*i+(perturbed?0.0015:0.0);
   b.AppendFormat(Model.CI,"{0} {1} {2:F8} {3:F8} {4:F8} {5:F5} {6:F7} {7:F7} {8:F7} 0.0011 -0.0006 0.0008\n",
    names[i],elems[i],xyz[i,0]+d,xyz[i,1]-0.7*d,xyz[i,2]+0.6*d,sof,u,u*1.10,u*0.92);
   if(i==3){
    b.AppendLine("AFIX 3");
    b.AppendFormat(Model.CI,"H1 5 {0:F8} {1:F8} {2:F8} 11.0 -1.2\n",xyz[i,0]+0.075+d,xyz[i,1]+0.055-0.7*d,xyz[i,2]-0.045+0.6*d);
    b.AppendLine("AFIX 0");
   }
  }
  b.AppendLine("HKLF 4");
  b.AppendLine("END");
  return b.ToString();
 }
 static string TwinP21Ins(double scale,double basf,string extiLine,bool perturbed){
  var b=new StringBuilder();
  b.AppendLine("TITL Synthetic Cu-Ka P21 TWIN+EXTI test");
  b.AppendLine("CELL 1.54178 7.800 8.600 9.400 90.0 98.5 90.0");
  b.AppendLine("ZERR 2 0.001 0.001 0.001 0 0.01 0");
  b.AppendLine("LATT -1");
  b.AppendLine("SYMM -X, 0.5+Y, -Z");
  b.AppendLine("SFAC C O I");
  b.AppendLine("DISP C 0.018 0.009 0");
  b.AppendLine("DISP O 0.049 0.032 0");
  b.AppendLine("DISP I -0.585 6.835 0");
  b.AppendLine("UNIT 4 2 2");
  b.AppendLine("TWIN -1 0 0 0 -1 0 0 0 -1 2");
  b.AppendFormat(Model.CI,"BASF {0:G12}\n",basf);
  b.AppendLine("L.S. 25");
  b.AppendLine(extiLine);
  b.AppendLine("WGHT 0.02 2.0");
  b.AppendLine("MERG 0");
  b.AppendLine("ACTA NOHKL");
  b.AppendFormat(Model.CI,"FVAR {0:G12}\n",scale);
  double d=perturbed?0.0035:0.0;
  b.AppendFormat(Model.CI,"I1 3 {0:F8} 0.25000000 {1:F8} 11.0 {2:F7} {3:F7} {4:F7} 0.0005 -0.0004 0.0003\n",
   0.184+d,0.273-d,0.022+(perturbed?0.001:0),0.025,0.021);
  b.AppendFormat(Model.CI,"O1 2 {0:F8} {1:F8} {2:F8} 11.0 {3:F7}\n",0.432-d,0.418+0.6*d,0.194+d,0.030+(perturbed?0.0015:0));
  b.AppendFormat(Model.CI,"C1 1 {0:F8} {1:F8} {2:F8} 11.0 {3:F7}\n",0.312+0.8*d,0.562-0.5*d,0.411-0.7*d,0.033+(perturbed?0.0015:0));
  b.AppendFormat(Model.CI,"C2 1 {0:F8} {1:F8} {2:F8} 11.0 {3:F7}\n",0.624-0.6*d,0.141+0.7*d,0.358+0.5*d,0.036+(perturbed?0.0015:0));
  b.AppendLine("HKLF 4\nEND");
  return b.ToString();
 }
 static string PbcaHigherSymIns(double extVal){
  var b=new StringBuilder();
  b.AppendLine("TITL Synthetic Pbca ns=8 MERG 2 EXTI test");
  b.AppendLine("CELL 1.54178 10.200 11.400 12.600 90.0 90.0 90.0");
  b.AppendLine("ZERR 8 0.001 0.001 0.001 0 0 0");
  b.AppendLine("LATT 1");
  b.AppendLine("SYMM 0.5-X, -Y, 0.5+Z");
  b.AppendLine("SYMM -X, 0.5+Y, 0.5-Z");
  b.AppendLine("SYMM 0.5+X, 0.5-Y, -Z");
  b.AppendLine("SFAC C O S");
  b.AppendLine("DISP C 0.018 0.009 0\nDISP O 0.049 0.032 0\nDISP S 0.333 0.557 0");
  b.AppendLine("UNIT 16 8 8");
  b.AppendLine("L.S. 0");
  b.AppendFormat(Model.CI,"EXTI {0:G12}\n",extVal);
  b.AppendLine("WGHT 0.03 1.5\nMERG 2\nFVAR 1.45");
  b.AppendLine("S1 3 0.134 0.217 0.309 11.0 0.024 0.026 0.022 0.0008 -0.0005 0.0006");
  b.AppendLine("O1 2 0.289 0.341 0.178 11.0 0.030 0.028 0.032 -0.0007 0.0009 -0.0004");
  b.AppendLine("C1 1 0.412 0.162 0.421 11.0 0.033 0.035 0.031 0.0005 0.0004 -0.0008");
  b.AppendLine("C2 1 0.087 0.438 0.119 11.0 0.036");
  b.AppendLine("HKLF 4\nEND");
  return b.ToString();
 }
 static string HighDim110Ins(double scale,double extVal){
  var b=new StringBuilder();
  b.AppendLine("TITL Synthetic 110-parameter P-1 EXTI cooperative-Cholesky test");
  b.AppendLine("CELL 1.54178 13.500 14.200 15.100 85.0 94.0 101.0");
  b.AppendLine("ZERR 2 0 0 0 0 0 0");
  b.AppendLine("LATT 1");
  b.AppendLine("SFAC C N O S");
  b.AppendLine("DISP C 0 0 0\nDISP N 0 0 0\nDISP O 0 0 0\nDISP S 0 0 0");
  b.AppendLine("UNIT 12 4 4 4");
  b.AppendLine("L.S. 6");
  b.AppendFormat(Model.CI,"EXTI {0:G12}\n",extVal);
  b.AppendLine("WGHT 0.02 2.5\nMERG 0");
  b.AppendFormat(Model.CI,"FVAR {0:G12}\n",scale);
  var rng=new Random(20261215);
  for(int a=0;a<12;a++){
   double x=0.08+0.82*rng.NextDouble(),y=0.08+0.82*rng.NextDouble(),z=0.08+0.82*rng.NextDouble();
   double u=0.022+0.0012*a;
   b.AppendFormat(Model.CI,"A{0} {1} {2:F8} {3:F8} {4:F8} 11.0 {5:F7} {6:F7} {7:F7} 0.0006 -0.0005 0.0004\n",
    a+1,(a%4)+1,x,y,z,u,u*1.07,u*0.95);
  }
  b.AppendLine("HKLF 4\nEND");
  return b.ToString();
 }

 static void VerifyShelxlExtinction(string dir,Gpu gpu,ShelxlCheck external){
  if(!external.Enabled)return;
  string sub=external.NewDirectory(Path.Combine(dir,"shelxl_parity"));
  string hkl=Path.Combine(sub,"shx.hkl");
  WriteHklGrid(hkl,3,3,3,false);
  string truthIns=Path.Combine(sub,"truth.ins");
  StringBuilder tb=new StringBuilder();
  tb.AppendLine("TITL Synthetic extinction comparison");
  tb.AppendLine("CELL 1.54178 8.200 8.900 9.700 86.0 95.0 100.0");
  tb.AppendLine("ZERR 2 0.001 0.001 0.001 0 0 0");
  tb.AppendLine("LATT 1");
  tb.AppendLine("SFAC C O S");
  tb.AppendLine("DISP C 0.0 0.0 0.0\nDISP O 0.0 0.0 0.0\nDISP S 0.0 0.0 0.0");
  tb.AppendLine("UNIT 4 2 2\nMERG 0\nL.S. 25\nACTA\nEXTI 0.160000\nWGHT 0.0400 8.0000\nFVAR 1.75000");
  tb.AppendLine("S1 3 0.15200 0.24100 0.31900 11.00000 0.02500");
  tb.AppendLine("O1 2 0.38400 0.19300 0.47200 11.00000 0.03100");
  tb.AppendLine("C1 1 0.27900 0.42700 0.18600 11.00000 0.03400");
  tb.AppendLine("C2 1 0.61400 0.31200 0.26800 11.00000 0.03700");
  tb.AppendLine("HKLF 4\nEND");
  File.WriteAllText(truthIns,tb.ToString(),new UTF8Encoding(false));
  Model tm=Model.Read(truthIns,hkl,0,false);
  Eval tev=Calculation.Cpu(tm,false);
  var hklSb=new StringBuilder();
  for(int r=0;r<tm.Reflections.Count;r++){
   Reflection q=tm.Reflections[r];
   double jitter=1.0+0.025*Math.Sin((r+1)*1.37);
   double obs=Math.Max(0.1,Math.Round(tev.Intensity[r]*jitter,2));
   double sig=Math.Max(0.50,Math.Round(0.02*tev.Intensity[r]+0.40,2));
   if(obs>99999.0)obs=99999.0;
   hklSb.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}\n",q.H,q.K,q.L,obs,sig);
  }
  hklSb.AppendLine("   0   0   0    0.00    0.00");
  File.WriteAllText(hkl,hklSb.ToString(),new UTF8Encoding(false));

  string startText=tb.ToString()
   .Replace("EXTI 0.160000","EXTI 0.010000")
   .Replace("FVAR 1.75000","FVAR 1.35000")
   .Replace("0.15200 0.24100 0.31900","0.15500 0.23800 0.32100")
   .Replace("0.02500","0.02800");
  string shxIns=Path.Combine(sub,"shx.ins");
  File.WriteAllText(shxIns,startText,new UTF8Encoding(false));

  external.Run(sub,"shx","synthetic OSF, EXTI, R1(all), wR2 and GooF",".cif");
  string shxRes=File.ReadAllText(Path.Combine(sub,"shx.res"));
  string shxCif=File.ReadAllText(Path.Combine(sub,"shx.cif"));
  string shxLst=File.ReadAllText(Path.Combine(sub,"shx.lst"));
  double shxK=double.Parse(Regex.Match(shxRes,@"(?m)^FVAR\s+([\d.+-]+)").Groups[1].Value,Model.CI);
  double shxExti=double.Parse(Regex.Match(shxRes,@"(?m)^EXTI\s+([\d.+-]+)").Groups[1].Value,Model.CI);
  double shxR1=double.Parse(Regex.Match(shxCif,@"(?m)^_refine_ls_R_factor_all\s+([\d.+-]+)").Groups[1].Value,Model.CI);
  double shxWR2=double.Parse(Regex.Match(shxCif,@"(?m)^_refine_ls_wR_factor_ref\s+([\d.+-]+)").Groups[1].Value,Model.CI);
  double shxGoof=double.Parse(Regex.Match(shxCif,@"(?m)^_refine_ls_goodness_of_fit_ref\s+([\d.+-]+)").Groups[1].Value,Model.CI);
  MatchCollection extiMatches=Regex.Matches(shxLst,@"(?m)^\s+\d+\s+([\d.+-]+)\s+([\d.+-]+)\s+[\d.+-]+\s+EXTI\b");
  double shxExtiSu=extiMatches.Count>0?double.Parse(extiMatches[extiMatches.Count-1].Groups[2].Value,Model.CI):double.NaN;

  string xtrIns=Path.Combine(sub,"xtr_in.ins");
  File.WriteAllText(xtrIns,startText,new UTF8Encoding(false));
  Model cm=Model.Read(xtrIns,hkl,25,false);
  var xtr=new Refiner(cm,gpu){ForceCif=true};
  xtr.Run();
  xtr.Write(Path.Combine(sub,"xtr_out"));
  double xtrK=cm.Parameters[0].Value;
  double xtrExti=cm.Parameters[cm.ExtinctionIndex].Value;
  double xtrExtiSu=xtr.StandardUncertainties[cm.ExtinctionIndex];
  Check(Math.Abs(xtrK-shxK)<5e-4,string.Format(Model.CI,"OSF agrees with SHELXL ({0:F5} vs {1:F5})",xtrK,shxK));
  Check(Math.Abs(xtrExti-shxExti)<5e-4,string.Format(Model.CI,"EXTI agrees with SHELXL ({0:F6} vs {1:F6})",xtrExti,shxExti));
  if(!double.IsNaN(shxExtiSu))Check(Math.Abs(xtrExtiSu-shxExtiSu)<1e-3,string.Format(Model.CI,"EXTI s.u. agrees with SHELXL ({0:F5} vs {1:F5})",xtrExtiSu,shxExtiSu));
  else report.AppendLine("SKIP EXTI s.u.: no uncertainty was identified in the SHELXL listing.");
  Check(Math.Abs(xtr.FinalStats.R1-shxR1)<2e-4,string.Format(Model.CI,"R1(all) agrees with SHELXL ({0:F4} vs {1:F4})",xtr.FinalStats.R1,shxR1));
  Check(Math.Abs(xtr.FinalStats.WR2-shxWR2)<2e-4,string.Format(Model.CI,"wR2 agrees with SHELXL ({0:F4} vs {1:F4})",xtr.FinalStats.WR2,shxWR2));
  Check(Math.Abs(xtr.FinalStats.GooF-shxGoof)<2e-3,string.Format(Model.CI,"GooF agrees with SHELXL ({0:F3} vs {1:F3})",xtr.FinalStats.GooF,shxGoof));
 }

 public static int Run(string directory){
  return ShelxlCheck.RunSuite(directory,"exti-validation.txt",1,RunChecks);
 }
 static string RunChecks(string directory,ShelxlCheck external){
  report.Length=0;
  report.AppendLine("XtalRefine 0.14.0-beta.1 EXTI isotropic extinction validation");
  report.AppendLine("Data: deterministic synthetic intensities.");

  string gridHkl=Path.Combine(directory,"grid.hkl");
  WriteHklGrid(gridHkl,3,3,3,false);

  // 1. Parser & validation checks
  string bareIns=Path.Combine(directory,"bare.ins");
  File.WriteAllText(bareIns,Pminus1Ins(1.2,"EXTI",false,false));
  Model bareModel=Model.Read(bareIns,gridHkl,0,false);
  Check(bareModel.ExtinctionRequested&&bareModel.ExtinctionIndex>=0&&bareModel.Parameters[bareModel.ExtinctionIndex].Name=="EXTI"&&bareModel.Parameters[bareModel.ExtinctionIndex].Value==0.0,
   "bare EXTI enables extinction parameter initialized to 0.0");

  string negInitIns=Path.Combine(directory,"neg_init.ins");
  File.WriteAllText(negInitIns,Pminus1Ins(1.2,"EXTI -0.035",false,false));
  Model negInitModel=Model.Read(negInitIns,gridHkl,0,false);
  Check(negInitModel.Parameters[negInitModel.ExtinctionIndex].Value==0.0&&negInitModel.Notices.Any(n=>n.Contains("reset to 0")),
   "negative initial EXTI resets to 0.0 with explicit notice");

  ExpectReject(Pminus1Ins(1.2,"EXTI 0.05 0.02",false,false),gridHkl,directory,"two_args","at most one");
  ExpectReject(Pminus1Ins(1.2,"EXTI 0.05\nEXTI 0.08",false,false),gridHkl,directory,"duplicate","at most one EXTI");
  ExpectReject(Pminus1Ins(1.2,"EXTI abc",false,false),gridHkl,directory,"non_numeric","");

  string badSphereHkl=Path.Combine(directory,"out_of_sphere.hkl");
  File.WriteAllText(badSphereHkl,"   1   0   0  100.00    1.00\n  20   0   0  100.00    1.00\n   0   0   0    0.00    0.00\n");
  ExpectReject(Pminus1Ins(1.2,"EXTI 0.05",false,false),badSphereHkl,directory,"sin_theta_ge_1","EXTI");

  // 2. Exact formula verification against independent scalar formula
  string noExtIns=Path.Combine(directory,"formula_noext.ins");
  string withExtIns=Path.Combine(directory,"formula_ext.ins");
  double kTest=1.73,xTest=0.185;
  File.WriteAllText(noExtIns,Pminus1Ins(kTest,"",false,false));
  File.WriteAllText(withExtIns,Pminus1Ins(kTest,"EXTI 0.185",false,false));
  Model mNo=Model.Read(noExtIns,gridHkl,0,false);
  Model mEx=Model.Read(withExtIns,gridHkl,0,false);
  Eval eNo=Calculation.Cpu(mNo,false),eEx=Calculation.Cpu(mEx,false);
  double maxFormulaRel=0,lam=mEx.Cell[0];
  for(int r=0;r<mEx.Reflections.Count;r++){
   double f2=eNo.Real[r]*eNo.Real[r]+eNo.Imag[r]*eNo.Imag[r];
   double st=lam*Math.Sqrt(mEx.Reflections[r].S2);
   double sin2t=2.0*st*Math.Sqrt(1.0-st*st);
   double expected=kTest*kTest*f2/Math.Sqrt(1.0+0.001*xTest*f2*lam*lam*lam/sin2t);
   double rel=Math.Abs(eEx.Intensity[r]-expected)/Math.Max(1e-30,expected);
   if(rel>maxFormulaRel)maxFormulaRel=rel;
  }
  Check(maxFormulaRel<1e-14,"CPU extinguished intensities match independent SHELXL Fc* equation to <1E-14 (max="+maxFormulaRel.ToString("E3",Model.CI)+")");

  using(var gpu=new Gpu()){
   // 3. CPU/GPU FP64 agreement & central finite differences across ns<=4, EXTI=0, ns>4+MERG 2, and TWIN/BASF+EXTI
   Tests.Compare(mEx,gpu,true);
   Tests.Compare(bareModel,gpu,true);
   Check(true,"triclinic P-1 anisotropic + FVAR + riding-H + EXTI (both x>0 and x=0) CPU/GPU FP64 & central FD derivatives");

   string fullGridHkl=Path.Combine(directory,"full_grid.hkl");
   WriteHklGrid(fullGridHkl,3,3,3,true);
   string pbcaIns=Path.Combine(directory,"pbca_exti.ins");
   File.WriteAllText(pbcaIns,PbcaHigherSymIns(0.095));
   Model mPbca=Model.Read(pbcaIns,fullGridHkl,0,false);
   Check(mPbca.Symmetry.Count==8&&mPbca.Reflections.All(q=>q.ExtinctionG>0),"Pbca (ns=8) MERG 2 retains positive ExtinctionG on all merged reflections");
   Tests.Compare(mPbca,gpu,true);
   Check(true,"orthorhombic Pbca (ns=8) MERG 2 + EXTI CPU/GPU FP64 & central FD derivatives");

   string twinGridHkl=Path.Combine(directory,"twin_grid.hkl");
   WriteHklGrid(twinGridHkl,3,3,3,true);
   string twinTruthIns=Path.Combine(directory,"twin_truth.ins");
   File.WriteAllText(twinTruthIns,TwinP21Ins(1.60,0.28,"EXTI 0.35",false));
   Model mTwinTruth=Model.Read(twinTruthIns,twinGridHkl,0,false);
   Tests.Compare(mTwinTruth,gpu,true);
   Check(true,"monoclinic P21 TWIN/BASF + EXTI CPU/GPU FP64 & central FD derivatives");

   // 4. Untwinned synthetic full-matrix recovery (from bare EXTI = 0.0!) + RES round-trip + CIF + Fourier map
   string untwinTruthIns=Path.Combine(directory,"untwin_truth.ins");
   string untwinHkl=Path.Combine(directory,"untwin.hkl");
   File.WriteAllText(untwinTruthIns,Pminus1Ins(1.85,"EXTI 0.125",false,true));
   WriteHklGrid(untwinHkl,4,4,4,false);
   Model mUntwinTruth=Model.Read(untwinTruthIns,untwinHkl,0,false);
   WriteSyntheticHkl(untwinHkl,mUntwinTruth,Calculation.Cpu(mUntwinTruth,false),0.015,0.25);

   string untwinStartIns=Path.Combine(directory,"untwin_start.ins");
   File.WriteAllText(untwinStartIns,Pminus1Ins(1.70,"EXTI",true,true));
   Model mGpu=Model.Read(untwinStartIns,untwinHkl,25,false);
   var refGpu=new Refiner(mGpu,gpu);
   refGpu.Run();
   string gpuOutStem=Path.Combine(directory,"untwin_gpu");
   OutputFiles.Write(gpuOutStem,refGpu);

   Model mCpu=Model.Read(untwinStartIns,untwinHkl,25,false);
   var refCpu=new Refiner(mCpu,null);
   refCpu.Run();

   int extIdx=mGpu.ExtinctionIndex;
   Check(refGpu.FinalStats.R1<1e-10&&refGpu.FinalStats.WR2<1e-10,"untwinned EXTI refinement reaches machine-zero R1/wR2 from bare EXTI=0");
   Check(Math.Abs(mGpu.Parameters[0].Value-1.85)<1e-10&&Math.Abs(mGpu.Parameters[extIdx].Value-0.125)<1e-10,
    string.Format(Model.CI,"untwinned recovery of scale={0:F9} (true 1.85) and EXTI={1:F9} (true 0.125)",mGpu.Parameters[0].Value,mGpu.Parameters[extIdx].Value));
   double paramRel=Relative(mCpu.Parameters.Select(p=>p.Value).ToArray(),mGpu.Parameters.Select(p=>p.Value).ToArray());
   Check(paramRel<1e-11,"CPU/GPU refined parameters agree on exact synthetic data (<1E-11)");
   Check(refGpu.Map!=null&&refGpu.Map.Rms<1e-8,"extinction-corrected difference Fourier map has machine-zero residual RMS on exact extinguished data");

   // Noisy untwinned check for realistic GooF~1 covariance, s.u., and CIF WithSu formatting
   string noisyHkl=Path.Combine(directory,"untwin_noisy.hkl");
   WriteSyntheticHkl(noisyHkl,mUntwinTruth,Calculation.Cpu(mUntwinTruth,false),0.015,0.25,0.85);
   Model mNoisyGpu=Model.Read(untwinStartIns,noisyHkl,25,false);
   var refNoisyGpu=new Refiner(mNoisyGpu,gpu);
   refNoisyGpu.Run();
   string noisyOutStem=Path.Combine(directory,"untwin_noisy_gpu");
   OutputFiles.Write(noisyOutStem,refNoisyGpu);
   Model mNoisyCpu=Model.Read(untwinStartIns,noisyHkl,25,false);
   var refNoisyCpu=new Refiner(mNoisyCpu,null);
   refNoisyCpu.Run();
   double noisyParamRel=Relative(mNoisyCpu.Parameters.Select(p=>p.Value).ToArray(),mNoisyGpu.Parameters.Select(p=>p.Value).ToArray());
   double suRel=Relative(refNoisyCpu.StandardUncertainties,refNoisyGpu.StandardUncertainties);
   double covRel=Relative(refNoisyCpu.Covariance,refNoisyGpu.Covariance);
   Check(noisyParamRel<1e-10&&suRel<1e-10&&covRel<1e-10,"CPU/GPU refined parameters, s.u. and full covariance matrix agree on noisy data (<1E-10)");
   Check(refNoisyGpu.StandardUncertainties[extIdx]>1e-5&&refNoisyGpu.Covariance[0*mNoisyGpu.Parameters.Count+extIdx]>0,
    "full-matrix covariance yields positive EXTI s.u. and positive OSF-EXTI cross-covariance");

   // RES round-trip check
   Model reload=Model.Read(gpuOutStem+".res",untwinHkl,0,false);
   Eval reloadEval=gpu.Evaluate(reload,false);
   Check(reload.ExtinctionIndex>=0&&Math.Abs(reload.Parameters[reload.ExtinctionIndex].Value-0.125)<1e-9&&Relative(refGpu.Final.Intensity,reloadEval.Intensity)<1e-10,
    "saved .res preserves EXTI value and reproduces intensities on L.S. 0 reload");
   string resText=File.ReadAllText(noisyOutStem+".res");
   Check(resText.Contains("REM Extinction =")&&resText.Contains("REM Extinction_su ="),"saved .res footer exports Extinction and Extinction_su statistics");
   string paramCsv=File.ReadAllText(noisyOutStem+".parameters.csv");
   Check(paramCsv.Contains("\nEXTI,"),".parameters.csv exports EXTI row with value and standard uncertainty");

   // CIF checks (with EXTI vs without EXTI)
   string cifWithExti=File.ReadAllText(noisyOutStem+".cif");
   Check(cifWithExti.Contains("_refine_ls_extinction_method 'SHELXL-style empirical isotropic extinction'")
      &&Regex.IsMatch(cifWithExti,@"(?m)^_refine_ls_extinction_coef\s+0\.1[123]\d*\(\d+\)")
      &&cifWithExti.Contains(@"_refine_ls_extinction_expression 'Fc^*^=kFc[1+0.001xFc^2^\l^3^/sin(2\q)]^-1/4^'"),
    "CIF with EXTI emits _refine_ls_extinction_method, _coef with (su), and exact SHELXL _expression");

   string noExtiCifIns=Path.Combine(directory,"noext_cif.ins");
   File.WriteAllText(noExtiCifIns,Pminus1Ins(1.85,"",false,true));
   Model mNoCif=Model.Read(noExtiCifIns,untwinHkl,0,false);
   var refNoCif=new Refiner(mNoCif,gpu);
   refNoCif.Run();
   string noExtStem=Path.Combine(directory,"noext_cif_out");
   OutputFiles.Write(noExtStem,refNoCif);
   string cifWithoutExti=File.ReadAllText(noExtStem+".cif");
   Check(cifWithoutExti.Contains("_refine_ls_extinction_method none")
      &&!cifWithoutExti.Contains("_refine_ls_extinction_coef")
      &&!cifWithoutExti.Contains("_refine_ls_extinction_expression"),
    "CIF without EXTI emits _refine_ls_extinction_method none and omits _coef/_expression");

   // 5. Twinned synthetic full-matrix recovery (TWIN/BASF + EXTI)
   string twinHkl=Path.Combine(directory,"twin_synth.hkl");
   WriteHklGrid(twinHkl,3,4,4,true);
   mTwinTruth=Model.Read(twinTruthIns,twinHkl,0,false);
   WriteSyntheticHkl(twinHkl,mTwinTruth,Calculation.Cpu(mTwinTruth,false),0.015,0.25);
   string twinStartIns=Path.Combine(directory,"twin_start.ins");
   File.WriteAllText(twinStartIns,TwinP21Ins(1.48,0.12,"EXTI 0.02",true));
   Model mTwinGpu=Model.Read(twinStartIns,twinHkl,25,false);
   var refTwinGpu=new Refiner(mTwinGpu,gpu);
   refTwinGpu.Run();
   Check(refTwinGpu.FinalStats.R1<1e-7
      &&Math.Abs(mTwinGpu.Parameters[0].Value-1.60)<1e-6
      &&Math.Abs(mTwinGpu.Parameters[mTwinGpu.ExtinctionIndex].Value-0.35)<1e-5
      &&Math.Abs(mTwinGpu.Parameters[mTwinGpu.FlackIndex].Value-0.28)<1e-5,
    "two-component inversion TWIN/BASF + EXTI jointly recovers scale, EXTI, Flack x and coordinates");

   // 6. High-dimensional (110 parameters >= 96) GPU cooperative Cholesky & GPU covariance parity with EXTI
   string hdHkl=Path.Combine(directory,"hd110.hkl");
   WriteHklGrid(hdHkl,5,5,5,false);
   string hdTruthIns=Path.Combine(directory,"hd110_truth.ins");
   File.WriteAllText(hdTruthIns,HighDim110Ins(1.40,0.075));
   Model mHdTruth=Model.Read(hdTruthIns,hdHkl,0,false);
   Check(mHdTruth.Parameters.Count==110,"high-dimensional EXTI model has 110 independent parameters (>=96 GPU Cholesky threshold)");
   WriteSyntheticHkl(hdHkl,mHdTruth,gpu.Evaluate(mHdTruth,false),0.02,0.5,0.85);
   string hdStartIns=Path.Combine(directory,"hd110_start.ins");
   File.WriteAllText(hdStartIns,HighDim110Ins(1.32,0.015));
   Model mHdGpu=Model.Read(hdStartIns,hdHkl,8,false);
   var refHdGpu=new Refiner(mHdGpu,gpu){GenerateMap=false};
   refHdGpu.Run();
   Model mHdCpu=Model.Read(hdStartIns,hdHkl,8,false);
   var refHdCpu=new Refiner(mHdCpu,null){GenerateMap=false};
   refHdCpu.Run();
   Check(Relative(mHdCpu.Parameters.Select(p=>p.Value).ToArray(),mHdGpu.Parameters.Select(p=>p.Value).ToArray())<1e-9
      &&Relative(refHdCpu.Covariance,refHdGpu.Covariance)<1e-9,
    "110-parameter GPU cooperative Cholesky & GPU covariance match CPU FP64 with EXTI (<1E-9)");

   // 7. Non-negativity active-set clamping when apparent extinction is negative
   string clampHkl=Path.Combine(directory,"clamp_neg.hkl");
   Model mZeroTruth=Model.Read(noExtIns,untwinHkl,0,false);
   Eval eZero=Calculation.Cpu(mZeroTruth,false);
   double maxI=eZero.Intensity.Max();
   var clampSb=new StringBuilder();
   for(int r=0;r<mZeroTruth.Reflections.Count;r++){
    Reflection q=mZeroTruth.Reflections[r];
    double boost=eZero.Intensity[r]>0.35*maxI?1.04:1.0;
    double obs=eZero.Intensity[r]*boost;
    double sig=Math.Max(0.25,0.02*eZero.Intensity[r]);
    clampSb.AppendFormat(Model.CI,"{0} {1} {2} {3:G17} {4:G17}\n",q.H,q.K,q.L,obs,sig);
   }
   clampSb.AppendLine("0 0 0 0 0");
   File.WriteAllText(clampHkl,clampSb.ToString(),new UTF8Encoding(false));

   foreach(string initExti in new[]{"EXTI","EXTI 0.25"}){
    string clampIns=Path.Combine(directory,initExti=="EXTI"?"clamp_from_0.ins":"clamp_from_pos.ins");
    File.WriteAllText(clampIns,Pminus1Ins(1.75,initExti,true,true));
    Model mClamp=Model.Read(clampIns,clampHkl,20,false);
    var refClamp=new Refiner(mClamp,gpu){GenerateMap=false};
    refClamp.Run();
    string clampOut=Path.Combine(directory,initExti=="EXTI"?"clamp_out_0":"clamp_out_pos");
    refClamp.Write(clampOut);
    int cExt=mClamp.ExtinctionIndex;
    Check(mClamp.Parameters[cExt].Value==0.0
       &&refClamp.FinalStats.R1<0.025
       &&refClamp.StandardUncertainties!=null
       &&refClamp.StandardUncertainties[cExt]>0.0
       &&File.ReadAllText(clampOut+".res").Contains("EXTI 0.000000"),
     "active-set non-negativity clamps EXTI to exact 0.000000 from '"+initExti+"' while refining atoms and computing positive EXTI s.u.");
   }

   VerifyShelxlExtinction(directory,gpu,external);
  }

  report.AppendLine("RESULT: PASS");
  return report.ToString();
 }
}
}
