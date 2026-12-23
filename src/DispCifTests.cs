using System;
using System.IO;
using System.Linq;
using System.Text;
using System.Text.RegularExpressions;
using System.Collections.Generic;

namespace XtalRefine {
public static class DispCifTests {
 static int passCount;
 static void Check(bool condition,string message){
  if(!condition)throw new Exception("DISP/CIF test failed: "+message);
  passCount++;
  Console.WriteLine("PASS disp-cif: "+message);
 }
 static string MakeHkl(bool withTrailingMetadata=false){
  var sb=new StringBuilder();
  if(withTrailingMetadata)sb.AppendLine();
  for(int h=-4;h<=4;h++)for(int k=-4;k<=4;k++)for(int l=0;l<=4;l++){
   if(h==0&&k==0&&l==0)continue;
   double val=120.0+15.0*Math.Abs(h)+10.0*Math.Abs(k)+8.0*l;
   sb.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}\n",h,k,l,val,Math.Max(1.0,0.03*val));
   if(h==1&&k==0&&l==1&&withTrailingMetadata)sb.AppendLine("   ");
  }
  sb.AppendLine("   0   0   0    0.00    0.00");
  if(withTrailingMetadata){
   sb.AppendLine();
   sb.AppendLine();
   sb.AppendLine("_computing_structure_solution     'SHELXT 2018/2 (Sheldrick, 2018)'");
   sb.AppendLine("_computing_structure_solution     'SHELXT 2018/2 (Sheldrick, 2018)'");
  }
  return sb.ToString();
 }
 static void VerifyBuiltInDispersion(){
  // 1. Characteristic radiation types (Alert 660 / 009)
  Check(AnomalousDispersion.CharacteristicRadiationType(0.71073)==@"MoK\a","MoKa radiation type at 0.71073 A");
  Check(AnomalousDispersion.CharacteristicRadiationType(1.54178)==@"CuK\a"&&AnomalousDispersion.CharacteristicRadiationType(1.54184)==@"CuK\a","CuKa radiation type at 1.54178/1.54184 A");
  Check(AnomalousDispersion.CharacteristicRadiationType(0.56086)==@"AgK\a"&&AnomalousDispersion.CharacteristicRadiationType(0.56087)==@"AgK\a","AgKa radiation type at 0.56086/0.56087 A");
  Check(AnomalousDispersion.CharacteristicRadiationType(1.34139)==@"GaK\a","GaKa radiation type at 1.34139 A");
  Check(AnomalousDispersion.CharacteristicRadiationType(0.51359)==@"InK\a","InKa radiation type at 0.51359 A");
  Check(AnomalousDispersion.CharacteristicRadiationType(0.80000)=="?","Non-characteristic synchrotron wavelength stays '?'");

  // 2. Exact International Tables Vol C Table 4.2.6.8 values (Alert 982 / 983)
  var expectedMo=new[]{
   Tuple.Create("H",0.0000,0.0000),
   Tuple.Create("C",0.0033,0.0016),
   Tuple.Create("N",0.0061,0.0033),
   Tuple.Create("O",0.0106,0.0060),
   Tuple.Create("Cl",0.1484,0.1585),
   Tuple.Create("Fe",0.3463,0.8444),
   Tuple.Create("Br",-0.2901,2.4595),
   Tuple.Create("Pt",-1.7033,8.3905),
   Tuple.Create("U",-9.6767,9.6646)
  };
  foreach(var item in expectedMo){
   double fp,fpp;string src;
   Check(AnomalousDispersion.TryLookup(item.Item1,0.71073,out fp,out fpp,out src)&&
         Math.Abs(fp-item.Item2)<1e-6&&Math.Abs(fpp-item.Item3)<1e-6&&
         src.Contains("4.2.6.8"),"Exact IT Vol C Mo dispersion for "+item.Item1);
  }
  double cuCfp,cuCfpp;string cuSrc;
  Check(AnomalousDispersion.TryLookup("C",1.54178,out cuCfp,out cuCfpp,out cuSrc)&&Math.Abs(cuCfp-0.0181)<1e-6&&Math.Abs(cuCfpp-0.0091)<1e-6,"Exact IT Vol C Cu dispersion for C");

  // 3. Every scattering type in scattering.csv resolves at all 5 anodes and synchrotron 0.80 A
  string[] sfacTypes=File.ReadAllLines(Path.Combine(AppDomain.CurrentDomain.BaseDirectory,"scattering.csv"))
   .Where(r=>!r.StartsWith("#")&&!string.IsNullOrWhiteSpace(r))
   .Select(r=>r.Split(',')[0]).ToArray();
  foreach(double wl in new[]{0.51359,0.56086,0.71073,0.80000,1.34139,1.54178}){
   foreach(string st in sfacTypes){
    double fp,fpp;string src;
    Check(AnomalousDispersion.TryLookup(st,wl,out fp,out fpp,out src)&&!double.IsNaN(fp)&&!double.IsNaN(fpp),"Dispersion resolves for "+st+" at "+wl+" A");
   }
  }
  // Edge preservation around Zn K-edge (9658.6 eV -> ~1.28367 A)
  double wlEdge=12398.419843320026/9658.6;
  double fpPre,fppPre,fpPost,fppPost;string sEdge;
  Check(AnomalousDispersion.TryLookup("Zn",wlEdge*1.001,out fpPre,out fppPre,out sEdge)&&
        AnomalousDispersion.TryLookup("Zn",wlEdge*0.999,out fpPost,out fppPost,out sEdge)&&
        fppPost>fppPre*5.0,"Edge-preserving Cromer-Liberman jump across Zn K-edge");
 }
 static void VerifyShelxChecksum(){
  // Exact SHELXL LCG checksum references verified against SHELXL 2025/1
  string sample="   1   0   0   10.00    1.00\n   2   0   0   10.00    1.00\n   3   0   0   10.00    1.00\n   0   0   0    0.00    0.00";
  Check(CifOutput.ShelxChecksum(sample)==71021,"Exact SHELXL checksum 71021 on minimal HKL");
  Check(CifOutput.ShelxChecksum(sample.Replace("\n","\r\n")+"\r\n\r\n")==71021,"SHELXL checksum is invariant to CRLF and trailing blank lines");
 }
 static void VerifyNoDispRefinementAndCifAlerts(string directory,Gpu gpu,ShelxlCheck external){
  // Build synthetic structure WITHOUT any DISP lines:
  // P -1, Z = 2, main organic molecule with PART 1 / PART 2 disordered ring + riding H
  string truthIns=
@"TITL No-DISP organic disorder & CIF alert test
CELL 0.71073 9.5000 9.8000 11.2000 82.000 85.000 88.000
ZERR 2 0.0020 0.0020 0.0025 0.003 0.003 0.003
LATT 1
SFAC C H N O
UNIT 10 16 4 2
TEMP 20
SIZE 0.12 0.15 0.18
L.S. 10
LIST 4
ACTA
WGHT 0.05 0.02
FVAR 1.10 0.82
N1 3 0.2500 0.3000 0.3500 11 0.032
C1 1 0.3800 0.3400 0.3600 11 0.034
AFIX 23
H1A 2 0.3900 0.4300 0.3900 11 -1.2
H1B 2 0.4200 0.2700 0.4200 11 -1.2
AFIX 0
C2 1 0.4400 0.3300 0.2400 11 0.036
N2 3 0.3400 0.2900 0.1700 11 0.035
C3 1 0.2300 0.2700 0.2400 11 0.034
PART 1
O1A 4 0.5800 0.3600 0.2200 21 0.042
C4A 1 0.6400 0.3500 0.1000 21 0.045
AFIX 137
H4A1 2 0.7400 0.3700 0.1000 21 -1.5
H4A2 2 0.5900 0.4200 0.0400 21 -1.5
H4A3 2 0.6200 0.2600 0.0800 21 -1.5
AFIX 0
C5A 1 0.1000 0.2300 0.2000 21 0.044
AFIX 137
H5A1 2 0.0300 0.2200 0.2700 21 -1.5
H5A2 2 0.0700 0.3000 0.1300 21 -1.5
H5A3 2 0.1100 0.1400 0.1700 21 -1.5
AFIX 0
PART 2
O1B 4 0.5750 0.3850 0.2150 -21 0.044
C4B 1 0.6350 0.3750 0.0950 -21 0.047
AFIX 137
H4B1 2 0.7350 0.3950 0.0950 -21 -1.5
H4B2 2 0.5850 0.4450 0.0350 -21 -1.5
H4B3 2 0.6150 0.2850 0.0750 -21 -1.5
AFIX 0
C5B 1 0.1050 0.2150 0.2050 -21 0.046
AFIX 137
H5B1 2 0.0350 0.2050 0.2750 -21 -1.5
H5B2 2 0.0750 0.2850 0.1350 -21 -1.5
H5B3 2 0.1150 0.1250 0.1750 -21 -1.5
AFIX 0
PART 0
HKLF 4
END
";
  string stem=Path.Combine(directory,"nodisp_organic");
  File.WriteAllText(stem+"_truth.ins",truthIns);
  File.WriteAllText(stem+".hkl",MakeHkl(true));
  Model truth=Model.Read(stem+"_truth.ins",stem+".hkl",0,false);
  Check(Math.Abs(truth.Elements[0].Fp-0.0033)<1e-6&&Math.Abs(truth.Elements[2].Fp-0.0061)<1e-6&&Math.Abs(truth.Elements[3].Fp-0.0106)<1e-6,"Model.Read without DISP populates IT Vol C anomalous dispersion");

  // Synthesize self-consistent intensities (with redundant pairs + trailing SHELXT tag + blank lines)
  Eval ev=Calculation.Cpu(truth,false);
  var hklSb=new StringBuilder();
  hklSb.AppendLine();
  for(int i=0;i<truth.Reflections.Count;i++){
   Reflection q=truth.Reflections[i];
   double sig=Math.Max(0.5,0.02*ev.Intensity[i]);
   hklSb.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}\n",q.H,q.K,q.L,Math.Min(9999.0,ev.Intensity[i]),Math.Min(999.0,sig));
   hklSb.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}\n",-q.H,-q.K,-q.L,Math.Min(9999.0,ev.Intensity[i]*1.004),Math.Min(999.0,sig));
  }
  hklSb.AppendLine("   0   0   0    0.00    0.00");
  hklSb.AppendLine();
  hklSb.AppendLine("_computing_structure_solution     'SHELXT 2018/2 (Sheldrick, 2018)'");
  File.WriteAllText(stem+".hkl",hklSb.ToString());
  File.WriteAllText(stem+".ins",truthIns.Replace("0.2500 0.3000 0.3500","0.2515 0.2985 0.3510"));

  Model m=Model.Read(stem+".ins",stem+".hkl",10,false);
  Tests.Compare(m,gpu,true);
  var refiner=new Refiner(m,gpu);
  refiner.Run();
  OutputFiles.Write(stem+"_out",refiner);

  string resOut=File.ReadAllText(stem+"_out.res");
  Check(!Regex.IsMatch(resOut,@"(?m)^\s*DISP\b",RegexOptions.IgnoreCase),"Output .res contains zero DISP lines when input had no DISP");

  string cifOut=File.ReadAllText(stem+"_out.cif");
  Check(Regex.IsMatch(cifOut,@"(?m)^_diffrn_radiation_type\s+MoK\\a\s*$"),"CIF writes _diffrn_radiation_type MoK\\a (fixes 660_ALERT_1_A & 009_ALERT_1_G)");
  Check(cifOut.Contains("_chemical_formula_moiety 'C5 H8 N2 O'"),"CIF writes connected-component _chemical_formula_moiety 'C5 H8 N2 O' (fixes 048_ALERT_1_C)");
  Check(cifOut.Contains("_computing_structure_solution 'SHELXT 2018/2 (Sheldrick, 2018)'"),"CIF extracts _computing_structure_solution from HKL trailer");
  Check(cifOut.Contains("_atom_site_site_symmetry_order")&&!cifOut.Contains("_atom_site_symmetry_multiplicity"),"CIF uses _atom_site_site_symmetry_order instead of superseded _atom_site_symmetry_multiplicity (fixes 700_ALERT_1_G)");
  Check(Regex.IsMatch(cifOut,@"(?m)^_diffrn_reflns_av_unetI/netI\s+0\.\d+"),"CIF writes finite _diffrn_reflns_av_unetI/netI (fixes 882_ALERT_1_G)");

  // Check <= 80 characters outside embedded res/hkl archive blocks (fixes 802_ALERT_4_G)
  int resBlockIdx=cifOut.IndexOf("\n_shelx_res_file",StringComparison.Ordinal);
  Check(resBlockIdx>0,"CIF contains _shelx_res_file");
  string cifHeaderBody=cifOut.Substring(0,resBlockIdx);
  int over80=cifHeaderBody.Split('\n').Select(x=>x.TrimEnd('\r')).Count(x=>x.Length>80);
  Check(over80==0,"All non-archive CIF lines are <= 80 characters (over80="+over80+", fixes 802_ALERT_4_G)");

  // Extract _shelx_res_file + _shelx_hkl_file and verify checksums & clean HKL
  Match mRes=Regex.Match(cifOut,@"_shelx_res_file\r?\n;\r?\n(.*?)\r?\n;\r?\n_shelx_res_checksum\s+(\d+)",RegexOptions.Singleline);
  Match mHkl=Regex.Match(cifOut,@"_shelx_hkl_file\r?\n;\r?\n(.*?)\r?\n;\r?\n_shelx_hkl_checksum\s+(\d+)",RegexOptions.Singleline);
  Check(mRes.Success&&mHkl.Success,"CIF embeds _shelx_res_file, _shelx_res_checksum, _shelx_hkl_file, _shelx_hkl_checksum");
  string embRes=mRes.Groups[1].Value,embHkl=mHkl.Groups[1].Value;
  int repResCsum=int.Parse(mRes.Groups[2].Value,Model.CI),repHklCsum=int.Parse(mHkl.Groups[2].Value,Model.CI);
  Check(CifOutput.ShelxChecksum(embRes)==repResCsum,"_shelx_res_checksum matches embedded RES (fixes 012_ALERT_1_G)");
  Check(CifOutput.ShelxChecksum(embHkl)==repHklCsum,"_shelx_hkl_checksum matches embedded HKL (fixes 013_ALERT_1_G)");
  Check(!embHkl.Contains("_computing_structure_solution")&&!embHkl.Split('\n').Any(x=>string.IsNullOrWhiteSpace(x)),"Embedded HKL has zero blank lines and stops cleanly at 0 0 0 terminator (fixes 697_ALERT_1_G)");

  if(external.Enabled){
   string xlDir=external.NewDirectory(Path.Combine(directory,"xl_fcf_recreate"));
   File.WriteAllText(Path.Combine(xlDir,"rec.ins"),embRes+"\n",Encoding.ASCII);
   File.WriteAllText(Path.Combine(xlDir,"rec.hkl"),embHkl+"\n",Encoding.ASCII);
   external.Run(xlDir,"rec","LIST 4 FCF recreation from embedded RES and HKL",".fcf");
   string fcfPath=Path.Combine(xlDir,"rec.fcf");
   Check(new FileInfo(fcfPath).Length>200&&Regex.IsMatch(File.ReadAllText(fcfPath),@"_shelx_refln_list_code\s+4\b"),
         "SHELXL recreated LIST 4 FCF from embedded RES and HKL");
  }
 }
 static void VerifyMultiMoietyAndPartMinusOne(string directory){
  // P -1, Z = 1: Main centrosymmetric dimer (C4 O2) + PART -1 inversion-disordered guest (0.5 * C2, 2 copies in P-1 -> C2) + 2 Cl counterions
  string ins=
@"TITL Multi-moiety & PART -1 test
CELL 1.54178 12.000 12.000 12.000 90.000 90.000 90.000
ZERR 1 0.001 0.001 0.001 0 0 0
LATT 1
SFAC C O Cl
L.S. 0
ACTA
C1 1 0.0550 0.0000 0.0000 11 0.030
C2 1 0.1650 0.0300 0.0000 11 0.032
O1 2 0.2500 0.0900 0.0000 11 0.035
Cl1 3 0.3500 0.3500 0.3500 11 0.040
PART -1 10.5
CG1 1 0.4900 0.5000 0.5000 10.5 0.045
CG2 1 0.5900 0.5300 0.5000 10.5 0.045
PART 0
HKLF 4
END
";
  string stem=Path.Combine(directory,"multi_moiety");
  File.WriteAllText(stem+".ins",ins);
  File.WriteAllText(stem+".hkl",MakeHkl(false));
  Model m=Model.Read(stem+".ins",stem+".hkl",0,false);
  var refiner=new Refiner(m,null){GenerateMap=false};
  refiner.Run();
  OutputFiles.Write(stem+"_out",refiner);
  string cif=File.ReadAllText(stem+"_out.cif");
  Check(Regex.IsMatch(cif,@"(?m)^_diffrn_radiation_type\s+CuK\\a\s*$"),"CuKa radiation type written for 1.54178 A");
  Check(cif.Contains("_chemical_formula_sum 'C6 Cl2 O2'"),"Multi-moiety _chemical_formula_sum is 'C6 Cl2 O2'");
  Check(cif.Contains("_chemical_formula_moiety 'C4 O2, C2, 2(Cl)'"),"Multi-moiety _chemical_formula_moiety separates centrosymmetric dimer, PART -1 guest, and 2(Cl) counterions");

  // Also verify manual 3-token DISP (without mu) is completed to 4-token DISP inside _shelx_res_file and on disk for SHELXL
  string disp3Ins=ins.Replace("L.S. 0","DISP C 0.0181 0.0091\nL.S. 0");
  File.WriteAllText(stem+"_d3.ins",disp3Ins);
  Model md3=Model.Read(stem+"_d3.ins",stem+".hkl",0,false);
  var rd3=new Refiner(md3,null){GenerateMap=false};
  rd3.Run();
  OutputFiles.Write(stem+"_d3_out",rd3);
  string d3Res=File.ReadAllText(stem+"_d3_out.res");
  string d3Cif=File.ReadAllText(stem+"_d3_out.cif");
  Check(Regex.IsMatch(d3Res,@"(?m)^DISP C 0\.0181 0\.0091 \d"),"Disk .res completes atomic-mu DISP syntax");
  Match mEmb=Regex.Match(d3Cif,@"_shelx_res_file\r?\n;\r?\n(.*?)\r?\n;\r?\n_shelx_res_checksum\s+(\d+)",RegexOptions.Singleline);
  Check(mEmb.Success&&Regex.IsMatch(mEmb.Groups[1].Value,@"(?m)^DISP C 0\.0181 0\.0091 \d")&&
        CifOutput.ShelxChecksum(mEmb.Groups[1].Value)==int.Parse(mEmb.Groups[2].Value,Model.CI),
        "Embedded _shelx_res_file completes 3-arg DISP with NIST atomic mu and matching checksum");
  // Also verify deliberate UNIT discrepancy keeps _chemical_formula_moiety as '?' instead of inventing inconsistent stoichiometry
  File.WriteAllText(stem+"_badunit.ins",ins.Replace("L.S. 0","UNIT 20 20 20\nL.S. 0"));
  Model mBadU=Model.Read(stem+"_badunit.ins",stem+".hkl",0,false);
  var rBadU=new Refiner(mBadU,null){GenerateMap=false};
  rBadU.Run();
  OutputFiles.Write(stem+"_badunit_out",rBadU);
  Check(File.ReadAllText(stem+"_badunit_out.cif").Contains("_chemical_formula_moiety ?"),"UNIT discrepancy leaves _chemical_formula_moiety as '?' without fabricating conflicting stoichiometry");
 }
 public static int Run(string directory){
  return ShelxlCheck.RunSuite(directory,"disp-cif-validation.txt",1,RunChecks);
 }
 static string RunChecks(string directory,ShelxlCheck external){
  passCount=0;
  VerifyBuiltInDispersion();
  VerifyShelxChecksum();
  using(var gpu=new Gpu()){
   VerifyNoDispRefinementAndCifAlerts(directory,gpu,external);
  }
  VerifyMultiMoietyAndPartMinusOne(directory);
  Console.WriteLine("ALL DISP & CIF ALERT TESTS PASSED: "+passCount+" assertions");
  return "PASS: "+passCount+" checks covering built-in IT Vol. C / Cromer-Liberman anomalous dispersion, DISP-free refinement, radiation type, embedded RES/HKL checksums, moiety formula, site symmetry order, record length and R_sigma.";
 }
}
}
