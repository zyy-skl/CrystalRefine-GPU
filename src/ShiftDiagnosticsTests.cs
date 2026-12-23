using System;
using System.IO;
using System.Linq;
using System.Text;
using System.Collections.Generic;

namespace XtalRefine {
public static class ShiftDiagnosticsTests {
 static void Check(bool condition,string text){
  if(!condition)throw new Exception("Shift diagnostics test failed: "+text);
  Console.WriteLine("PASS shift-diag: "+text);
 }

 public static void Run(string directory){
  Directory.CreateDirectory(directory);
  string truthStem=Path.Combine(directory,"shift_truth");
  string insTruth=
   "TITL Shift non-convergence diagnostics synthetic check\n"+
   "CELL 0.71073 10.2 10.8 11.4 90 94 90\n"+
   "ZERR 2 0.001 0.001 0.001 0 0.01 0\n"+
   "LATT 1\n"+
   "SFAC C O H\n"+
   "UNIT 16 4 12\n"+
   "L.S. 0\n"+
   "ACTA\n"+
   "EXTI 0.008\n"+
   "WGHT 0.02 0.0\n"+
   "SIMU 0.04 0.08 2.0\n"+
   "FVAR 1.0 0.58\n"+
   "O1    2  0.1800  0.2200  0.2600  11.00000  0.028  0.031  0.026  0.001  0.002 -0.001\n"+
   "C1    1  0.3050  0.2450  0.3050  11.00000  0.032  0.034  0.030  0.001  0.001  0.000\n"+
   "C2    1  0.3950  0.3400  0.2750  11.00000  0.036  0.038  0.035  0.002  0.001 -0.001\n"+
   "AFIX 137\n"+
   "H2A   3  0.4790  0.3180  0.3120  11.00000 -1.50\n"+
   "H2B   3  0.3650  0.4190  0.3060  11.00000 -1.50\n"+
   "H2C   3  0.4020  0.3470  0.1920  11.00000 -1.50\n"+
   "AFIX 0\n"+
   "PART 1\n"+
   "O2A   2  0.6200  0.5400  0.4100  21.00000  0.036\n"+
   "PART 2\n"+
   "O2B   2  0.6520  0.5660  0.4320 -21.00000  0.040\n"+
   "PART -1\n"+
   "AFIX 69\n"+
   "R1    1  0.1500  0.7200  0.6800  10.50000  0.038\n"+
   "R2    1  0.2865  0.7200  0.6800  10.50000  0.038\n"+
   "R3    1  0.3547  0.8296  0.6800  10.50000  0.038\n"+
   "R4    1  0.2865  0.9393  0.6800  10.50000  0.038\n"+
   "R5    1  0.1500  0.9393  0.6800  10.50000  0.038\n"+
   "R6    1  0.0818  0.8296  0.6800  10.50000  0.038\n"+
   "AFIX 0\n"+
   "PART 0\n"+
   "HKLF 4\n"+
   "END\n";
  File.WriteAllText(truthStem+".ins",insTruth);
  var hklSb=new StringBuilder();
  for(int h=-5;h<=5;h++){
   for(int k=-5;k<=5;k++){
    for(int l=0;l<=5;l++){
     if(h==0&&k==0&&l==0)continue;
     if(l==0&&(k<0||(k==0&&h<0)))continue;
     hklSb.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}  100.00    1.50\n",h,k,l);
    }
   }
  }
  hklSb.Append("   0   0   0    0.00    0.00\n");
  File.WriteAllText(truthStem+".hkl",hklSb.ToString());

  Model truth=Model.Read(truthStem+".ins",truthStem+".hkl",0,false);
  XlParameterInfo[] infos=truth.GetXlParameterInfos();
  Check(infos[0].CompactLabel=="OSF"&&infos[0].IsGlobal,"OSF global parameter label matches SHELXL");
  Check(infos.Any(x=>x.CompactLabel=="EXTI"&&x.IsGlobal),"EXTI global parameter label matches SHELXL");
  Check(infos.Any(x=>x.CompactLabel=="FVAR 2"&&x.IsGlobal&&x.OlexSelectAtom=="O2A^a O2B^b"),"FVAR 2 maps to disorder PART 1/2 Olex2 selection atoms O2A^a O2B^b");
  Check(infos.Any(x=>x.CompactLabel=="x O2A^a")&&infos.Any(x=>x.CompactLabel=="Uiso O2B^b"),"PART 1/2 atomic coordinate and Uiso labels use SHELXL ^a/^b suffixes");
  Check(infos.Any(x=>x.CompactLabel=="tors H2A"&&x.IsRebasedIncrement),"AFIX 137 rotating methyl torsion parameter maps to SHELXL 'tors H2A'");
  Check(infos.Any(x=>x.CompactLabel=="rotX R1^a")&&infos.Any(x=>x.CompactLabel=="size R1^a"),"AFIX 69 negative-PART rigid group maps to SHELXL 'rotX R1^a' and 'size R1^a'");

  // Generate noiseless synthetic intensities from truth model.
  Eval eTruth=Calculation.Cpu(truth,false);
  hklSb.Clear();
  for(int i=0;i<truth.Reflections.Count;i++){
   Reflection q=truth.Reflections[i];
   double obs=eTruth.Intensity[i];
   double sig=Math.Max(0.05,0.015*obs);
   hklSb.AppendFormat(Model.CI,"{0,4}{1,4}{2,4} {3,12:F4} {4,10:F4}\n",q.H,q.K,q.L,obs,sig);
  }
  hklSb.Append("   0   0   0    0.00    0.00\n");
  File.WriteAllText(truthStem+".hkl",hklSb.ToString());

  // 1) Perturb O2A (PART 1 -> O2A^a) and run only 1 cycle so shift clearly does not converge.
  string pertStem=Path.Combine(directory,"nonconv_part");
  string insPert=insTruth.Replace("L.S. 0","L.S. 1").Replace("O2A   2  0.6200  0.5400  0.4100","O2A   2  0.6380  0.5400  0.4100");
  File.WriteAllText(pertStem+".ins",insPert);
  File.Copy(truthStem+".hkl",pertStem+".hkl",true);

  using(var gpu=new Gpu()){
   Model mGpu=Model.Read(pertStem+".ins",pertStem+".hkl",1,false);
   var refGpu=new Refiner(mGpu,gpu){GenerateMap=false};
   refGpu.Run();
   refGpu.Write(pertStem+"_gpu");

   Check(refGpu.MaxShiftOverSu>1.0,"1-cycle displaced O2A^a produces non-converged MaxShiftOverSu > 1.0 ("+refGpu.MaxShiftOverSu.ToString("F3",Model.CI)+")");
   Check(refGpu.MaxShiftOverSuLabel=="x O2A^a"&&refGpu.SignedMaxShiftOverSu<0.0,"MaxShiftOverSu attributes negative signed shift to 'x O2A^a'");
   Check(refGpu.MaxShiftOverSuAtom=="O2A^a","Olex2 Shift selection atom is 'O2A^a'");
   Check(refGpu.MaxSiteShiftAngstrom>0.01&&!string.IsNullOrEmpty(refGpu.MaxSiteShiftAtom),"Max. shift (Angstrom) and atom recorded");
   Check(!double.IsNaN(refGpu.MaxAdpShift)&&!string.IsNullOrEmpty(refGpu.MaxAdpShiftAtom),"Max. dU and atom recorded");

   string lstTxt=File.ReadAllText(pertStem+"_gpu.lst");
   Check(lstTxt.Contains("Parameter shift & non-convergence diagnostics")&&lstTxt.Contains("x  O2A^a")&&lstTxt.Contains("for x O2A^a"),".lst displays SHELXL-style non-convergence parameter shift table and 'for x O2A^a'");
   Check(lstTxt.Contains("Max. shift =")&&lstTxt.Contains("Max. dU ="),".lst displays SHELXL-style Max. shift and Max. dU line");
   Check(lstTxt.Contains("Largest correlation matrix elements"),".lst displays SHELXL-style Largest correlation matrix elements for disordered O2A^a/O2B^b/FVAR 2");

   string resTxt=File.ReadAllText(pertStem+"_gpu.res");
   Check(resTxt.Contains("REM Shift_max_param = x O2A^a")&&resTxt.Contains("REM Shift_max_atom = O2A^a")&&resTxt.Contains("REM Shift_site_atom =")&&resTxt.Contains("REM Shift_u_atom ="),".res footer exports complete shift attribution tags for Olex2 HOS & PHIL");
   foreach(string rl in resTxt.Replace("\r","").Split('\n')){
    Check(rl.Length<=80,".res line length <= 80 chars: "+rl);
   }

   string pCsv=File.ReadAllText(pertStem+"_gpu.parameters.csv");
   Check(pCsv.StartsWith("parameter,value,standard_uncertainty,last_shift,shift_over_su,xl_parameter\n")&&pCsv.Contains(",x O2A^a"),".parameters.csv exports last_shift, shift_over_su and xl_parameter columns");

   // 2) Perturb ONLY OSF (FVAR 1 overall scale) on exact atomic coordinates with L.S. 1 to verify i=0 OSF inclusion.
   string osfStem=Path.Combine(directory,"nonconv_osf");
   File.WriteAllText(osfStem+".ins",insTruth.Replace("L.S. 0","L.S. 1").Replace("FVAR 1.0 0.58","FVAR 1.25 0.58"));
   File.Copy(truthStem+".hkl",osfStem+".hkl",true);
   Model mOsf=Model.Read(osfStem+".ins",osfStem+".hkl",1,false);
   var refOsf=new Refiner(mOsf,gpu){GenerateMap=false};
   refOsf.Run();
   Check(refOsf.MaxShiftOverSuLabel=="OSF"&&refOsf.MaxShiftOverSu>5.0&&refOsf.SignedMaxShiftOverSu<0.0,"OSF (index 0) shift/s.u. is included in MaxShiftOverSu matching SHELXL _refine_ls_shift/su_max");
  }

  // 3) Unit check for oscillation (+/- sign reversal) and NPD trial state attribution.
  Model mCheck=Model.Read(truthStem+".ins",truthStem+".hkl",0,false);
  int np=mCheck.Parameters.Count;
  var suMock=new double[np];
  for(int i=0;i<np;i++)suMock[i]=0.01;
  int torsIdx=-1;
  XlParameterInfo[] checkInfos=mCheck.GetXlParameterInfos();
  for(int i=0;i<checkInfos.Length;i++)if(checkInfos[i].CompactLabel=="tors H2A"){torsIdx=i;break;}
  Check(torsIdx>=0,"Located tors H2A parameter index");
  var step1=new double[np];step1[torsIdx]=0.0035;
  var step2=new double[np];step2[torsIdx]=-0.0032;
  var cycList=new List<CycleShiftRecord>{
   new CycleShiftRecord{Cycle=1,MaxRawParamIndex=torsIdx,MaxRawAbsShift=0.0035,MaxRawSignedShift=0.0035,Step=step1,UsedDamping=1e-3},
   new CycleShiftRecord{Cycle=2,MaxRawParamIndex=torsIdx,MaxRawAbsShift=0.0032,MaxRawSignedShift=-0.0032,Step=step2,UsedDamping=3.3e-4}
  };
  ShiftDiagnosticsResult oscRes=ShiftDiagnostics.Analyze(mCheck,cycList,null,mCheck.Packed(),suMock,null,false,null);
  Check(oscRes.MaxShiftOverSuLabel=="tors H2A"&&oscRes.MeanMaxSummaryLine.Contains("for tors H2A")&&oscRes.MaxDetail.Contains("oscillating")&&oscRes.MaxDetail.Contains("rotating H torsion"),"Oscillating rotating-methyl torsion is diagnosed as oscillating (+/- reversal) + rotating H torsion");
  mCheck.MoreLevel=3;
  ShiftDiagnosticsResult more3Res=ShiftDiagnostics.Analyze(mCheck,cycList,null,mCheck.Packed(),suMock,null,false,null);
  Check(!string.IsNullOrEmpty(more3Res.LstTableHeaderAndRows)&&more3Res.LstTableHeaderAndRows.Contains("SHELXL MORE 3; all "+np+" parameters"),"MORE 3 populates full-parameter LST shift table");

  int o1U11=mCheck.Map[4];
  double savedU11=mCheck.Parameters[o1U11].Value;
  mCheck.Parameters[o1U11].Value=-0.01;
  string npdReason=mCheck.DescribeInvalidState();
  mCheck.Parameters[o1U11].Value=savedU11;
  Check(npdReason=="NPD Uij for O1","DescribeInvalidState pinpoints exact atom going NPD Uij ('NPD Uij for O1')");
 }
}
}
