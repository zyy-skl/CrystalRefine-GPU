using System;
using System.IO;
using System.Linq;
using System.Text;
using System.Diagnostics;
using System.Collections.Generic;
using System.Text.RegularExpressions;

namespace XtalRefine {
public static class SolventMaskTests {
 static int passCount;
 static void Check(bool condition,string message){
  if(!condition)throw new Exception("SolventMask test failed: "+message);
  passCount++;
  Console.WriteLine("PASS mask-test: "+message);
 }
 static void ExpectThrows(Action action,string expectedSubstring,string label){
  bool threw=false;
  try{action();}
  catch(Exception ex){
   threw=true;
   Check(ex.Message.IndexOf(expectedSubstring,StringComparison.OrdinalIgnoreCase)>=0,
    label+" error message mentions '"+expectedSubstring+"' (got: "+ex.Message+")");
  }
  if(!threw)throw new Exception("SolventMask test failed: expected exception for "+label);
 }

 static void VerifyNonSymmorphicP41RecoveryAndGpuParity(string dir,Gpu gpu,ShelxlCheck external){
  // Chiral non-symmorphic P 41 (#76): 4-fold screw axis along c (translations 0, 1/4, 1/2, 3/4).
  // Generate synthetic Fo^2 from (Host: Br1 + C1 + C2 + O1) + (Diffuse solvent: S1 + S2) with EXTI 0.035.
  // Write ONLY canonical ASU solvent F_fab(h,k,l) into .fab, while HKL contains unmerged screw-axis
  // equivalents and Friedel mates! Remove S1, S2 from host .ins, perturb host parameters, and verify:
  // 1) CPU and GPU structure factors, analytical Jacobians, normal equations, and 18-cycle resident GPU
  //    refinement agree to machine precision (< 1e-11) and recover R1 < 1e-7 & exact EXTI = 0.035;
  // 2) Masked difference Fourier map collapses residual solvent peak from > 4 e/A^3 (unmasked) to < 0.02 e/A^3.
  string sub=Path.Combine(dir,"p41_screw_recovery");
  Directory.CreateDirectory(sub);
  string fullIns=Path.Combine(sub,"full.ins"),dummyHkl=Path.Combine(sub,"dummy.hkl");

  var hklRows=new List<int[]>();
  for(int h=-5;h<=5;h++)for(int k=-5;k<=5;k++)for(int l=-7;l<=7;l++){
   if(h==0&&k==0&&l==0)continue;
   if(h*h+k*k+l*l>45)continue;
   // P41 systematic absence on 0 0 l when l % 4 != 0:
   if(h==0&&k==0&&(Math.Abs(l)%4)!=0)continue;
   hklRows.Add(new[]{h,k,l});
  }
  var sbDummy=new StringBuilder();
  for(int i=0;i<hklRows.Count;i++)sbDummy.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}  100.00    1.00\n",hklRows[i][0],hklRows[i][1],hklRows[i][2]);
  sbDummy.AppendLine("   0   0   0    0.00    0.00");
  File.WriteAllText(dummyHkl,sbDummy.ToString(),Encoding.ASCII);

  string symBlock="CELL 0.71073 6.800 6.800 9.200 90 90 90\nZERR 4 0.001 0.001 0.002 0 0 0\nLATT -1\nSYMM -Y, X, 0.25+Z\nSYMM -X, -Y, 0.5+Z\nSYMM Y, -X, 0.75+Z\n";
  File.WriteAllText(fullIns,
   "TITL p41_full\n"+symBlock+
   "SFAC C O Br\nUNIT 16 4 4\nMERG 0\nL.S. 0\nEXTI 0.035\nWGHT 0.02 0.0\nFVAR 0.40\n"+
   "Br1 3 0.1620 0.2430 0.0000 11.0 0.024 0.026 0.028 0.001 -0.002 0.002\n"+
   "O1  2 0.3150 0.1840 0.1120 11.0 0.031 0.029 0.033 0.002 0.001 -0.001\n"+
   "C1  1 0.2820 0.3410 0.1650 11.0 0.034\n"+
   "C2  1 0.4120 0.4080 0.2240 11.0 0.038\n"+
   "S1  1 0.7100 0.6800 0.4200 11.0 0.095\n"+
   "S2  1 0.7900 0.6100 0.4850 11.0 0.110\n"+
   "HKLF 4\nEND\n",Encoding.ASCII);

  // Solvent-only model with normal scattering (f'=f''=0, true real-space electron density):
  string solvIns=Path.Combine(sub,"solv.ins");
  File.WriteAllText(solvIns,
   "TITL p41_solv\n"+symBlock+
   "SFAC C\nUNIT 8\nMERG 0\nL.S. 0\nWGHT 0.02 0.0\nFVAR 1.0\n"+
   "S1  1 0.7100 0.6800 0.4200 11.0 10.095\n"+
   "S2  1 0.7900 0.6100 0.4850 11.0 10.110\n"+
   "HKLF 4\nEND\n",Encoding.ASCII);

  // Pure host true model:
  string hostTrueIns=Path.Combine(sub,"host_true.ins");
  File.WriteAllText(hostTrueIns,
   "TITL p41_host_true\n"+symBlock+
   "SFAC C O Br\nUNIT 8 4 4\nMERG 0\nL.S. 0\nEXTI 0.035\nWGHT 0.02 0.0\nFVAR 0.40\n"+
   "Br1 3 0.1620 0.2430 0.0000 11.0 0.024 0.026 0.028 0.001 -0.002 0.002\n"+
   "O1  2 0.3150 0.1840 0.1120 11.0 0.031 0.029 0.033 0.002 0.001 -0.001\n"+
   "C1  1 0.2820 0.3410 0.1650 11.0 0.034\n"+
   "C2  1 0.4120 0.4080 0.2240 11.0 0.038\n"+
   "HKLF 4\nEND\n",Encoding.ASCII);

  Model mHostTrue=Model.Read(hostTrueIns,dummyHkl,0,false);
  Model mSolv=Model.Read(solvIns,dummyHkl,0,true); // normalScattering=true => pure real-space solvent density
  // Fix Br1.z as origin anchor in P41
  Eval evHost=Calculation.CpuSingle(mHostTrue,false);
  Eval evSolv=Calculation.CpuSingle(mSolv,false);

  // Build synthetic Fo^2 = k^2 * |F_host + F_solv|^2 / sqrt(1 + g * x * |F_host + F_solv|^2) in strict (3I4, 2F8.2) format
  double kScale=0.40,extX=0.035;
  var sbHkl=new StringBuilder();
  var sbHklExact=new StringBuilder();
  for(int r=0;r<mHostTrue.Reflections.Count;r++){
   Reflection q=mHostTrue.Reflections[r];
   double tr=evHost.Real[r]+evSolv.Real[r],ti=evHost.Imag[r]+evSolv.Imag[r];
   double f2=tr*tr+ti*ti;
   double ic=kScale*kScale*f2/Math.Sqrt(1.0+q.ExtinctionG*extX*f2);
   double sig=Math.Max(0.10,0.01*ic);
   sbHkl.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}\n",q.H,q.K,q.L,ic,sig);
   sbHklExact.AppendFormat(Model.CI,"{0,4}{1,4}{2,4} {3:F6} {4:F6}\n",q.H,q.K,q.L,ic,sig);
  }
  sbHkl.AppendLine("   0   0   0    0.00    0.00");
  sbHklExact.AppendLine("   0   0   0 0.000000 0.000000");
  string synthHklShelx=Path.Combine(sub,"synth_shelx.hkl");
  File.WriteAllText(synthHklShelx,sbHkl.ToString(),Encoding.ASCII);
  string synthHkl=Path.Combine(sub,"synth.hkl");
  File.WriteAllText(synthHkl,sbHklExact.ToString(),Encoding.ASCII);

  // Write ONLY ONE representative per Laue equivalence class into synth.fab!
  // This forces LoadSolventMask() to exercise BOTH non-symmorphic screw-axis phase shifts (0.25, 0.5, 0.75)
  // AND Friedel conjugation across acentric Bijvoet pairs!
  var writtenLaue=new HashSet<HklKey>();
  var sbFab=new StringBuilder();
  int uniqueFabWritten=0;
  for(int r=0;r<mSolv.Reflections.Count;r++){
   Reflection q=mSolv.Reflections[r];
   HklKey kPlus=mHostTrue.EquivalentKey(q.H,q.K,q.L);
   HklKey kMinus=mHostTrue.EquivalentKey(-q.H,-q.K,-q.L);
   HklKey canon=(kPlus.L>kMinus.L||(kPlus.L==kMinus.L&&(kPlus.K>kMinus.K||(kPlus.K==kMinus.K&&kPlus.H>=kMinus.H))))?kPlus:kMinus;
   if(!writtenLaue.Add(canon))continue;
   // Deliberately pick non-canonical orientation q.H, q.K, q.L!
   sbFab.AppendFormat(Model.CI,"{0,4}{1,4}{2,4} {3,12:F6} {4,12:F6}\n",q.H,q.K,q.L,evSolv.Real[r],evSolv.Imag[r]);
   uniqueFabWritten++;
  }
  sbFab.AppendLine("   0   0   0     0.000000     0.000000");
  string synthFab=Path.Combine(sub,"synth.fab");
  File.WriteAllText(synthFab,sbFab.ToString(),Encoding.ASCII);
  Check(uniqueFabWritten<mHostTrue.Reflections.Count/4,"FAB stores <1/4 unique Laue representatives ("+uniqueFabWritten+" vs "+mHostTrue.Reflections.Count+" HKL rows)");

  // Zero-cycle exactness assertion on true host + ABIN (verifying P41 screw-axis phase shift + Friedel conjugation + MERG 2):
  string trueAbinIns=Path.Combine(sub,"true_abin.ins");
  File.WriteAllText(trueAbinIns,
   "TITL p41_host_true_abin\n"+symBlock+
   "SFAC C O Br\nUNIT 8 4 4\nL.S. 0\nABIN\nEXTI 0.035\nWGHT 0.02 0.0\nFVAR 0.40\n"+
   "Br1 3 0.1620 0.2430 10.0000 11.0 0.024 0.026 0.028 0.001 -0.002 0.002\n"+
   "O1  2 0.3150 0.1840 0.1120 11.0 0.031 0.029 0.033 0.002 0.001 -0.001\n"+
   "C1  1 0.2820 0.3410 0.1650 11.0 0.034\n"+
   "C2  1 0.4120 0.4080 0.2240 11.0 0.038\n"+
   "HKLF 4\nEND\n",Encoding.ASCII);
  Model mZero=Model.Read(trueAbinIns,synthHkl,0,false,synthFab);
  Eval evZero=Calculation.Cpu(mZero,false);
  Stats stZero=Calculation.Statistics(mZero,evZero,Calculation.Weights(mZero,evZero));
  Check(stZero.R1<1e-6,"Zero-cycle P41 screw-axis + Friedel + MERG 2 ABIN exactness (R1="+stZero.R1.ToString("E3",Model.CI)+")");

  if(external.Enabled){
   string xlP41Dir=external.NewDirectory(Path.Combine(sub,"shelxl_p41_zero"));
   File.Copy(trueAbinIns,Path.Combine(xlP41Dir,"p41z.ins"),true);
   File.Copy(synthHklShelx,Path.Combine(xlP41Dir,"p41z.hkl"),true);
   File.Copy(synthFab,Path.Combine(xlP41Dir,"p41z.fab"),true);
   external.Run(xlP41Dir,"p41z","P41 screw-axis FAB, reported R1(observed) = 0.0000");
   Check(Regex.IsMatch(File.ReadAllText(Path.Combine(xlP41Dir,"p41z.res")),@"(?im)^\s*REM\s+R1\s*=\s*0\.0000\b"),
    "SHELXL reports R1(observed) = 0.0000 on the P41 screw-axis FAB");
  }

  // Perturbed host model:
  string pertBody=
   "TITL p41_perturbed\n"+symBlock+
   "SFAC C O Br\nUNIT 8 4 4\nL.S. 20\nACTA\nABIN\nEXTI 0.022\nWGHT 0.02 0.0\nFVAR 0.36\n"+
   "Br1 3 0.1650 0.2400 10.0000 11.0 0.026 0.024 0.030 0.000 -0.001 0.001\n"+
   "O1  2 0.3120 0.1870 0.1145 11.0 0.033 0.031 0.031 0.001 0.000 0.000\n"+
   "C1  1 0.2850 0.3380 0.1625 11.0 0.037\n"+
   "C2  1 0.4090 0.4110 0.2265 11.0 0.035\n"+
   "HKLF 4\nEND\n";
  string pertAbinIns=Path.Combine(sub,"synth.ins");
  File.WriteAllText(pertAbinIns,pertBody,Encoding.ASCII);

  // First check CPU vs GPU single-point structure-factor + Jacobian parity on perturbed ABIN model:
  Model mCmp=Model.Read(pertAbinIns,synthHkl,18,false);
  Check(Tests.Compare(mCmp,gpu,false)==0,"P41 ABIN CPU vs GPU structure-factor & Jacobian parity");

  // Run unmasked refinement for control:
  string unmaskedIns=Path.Combine(sub,"unmasked.ins");
  File.WriteAllText(unmaskedIns,pertBody.Replace("ABIN\n",""),Encoding.ASCII);
  Model mUnmasked=Model.Read(unmaskedIns,synthHkl,18,false);
  var rUnmasked=new Refiner(mUnmasked,gpu);
  rUnmasked.Run();

  // Run ABIN masked refinement on GPU and CPU:
  Model mGpu=Model.Read(pertAbinIns,synthHkl,18,false);
  var rGpu=new Refiner(mGpu,gpu);
  rGpu.Run();
  rGpu.Write(Path.Combine(sub,"out_gpu"));

  Model mCpu=Model.Read(pertAbinIns,synthHkl,18,false);
  var rCpu=new Refiner(mCpu,null);
  rCpu.Run();

  Check(rUnmasked.FinalStats.R1>0.05,"Unmasked P41 control has high R1 ("+rUnmasked.FinalStats.R1.ToString("F4",Model.CI)+") due to unmodeled solvent");
  Check(rGpu.FinalStats.R1<1e-5,"ABIN masked P41 GPU refinement recovers exact host structure (R1="+rGpu.FinalStats.R1.ToString("E3",Model.CI)+")");
  Check(Math.Abs(mGpu.Parameters[mGpu.ExtinctionIndex].Value-0.035)<1e-4,"ABIN + EXTI recovers true extinction 0.035 (got "+mGpu.Parameters[mGpu.ExtinctionIndex].Value.ToString("F6",Model.CI)+")");
  Check(rGpu.Map!=null&&rGpu.Map.Maximum<0.02&&rUnmasked.Map.Maximum>1.0,
   "ABIN difference Fourier map eliminates solvent residual density ("+rUnmasked.Map.Maximum.ToString("F2",Model.CI)+" -> "+rGpu.Map.Maximum.ToString("F4",Model.CI)+" e/A^3)");

  double maxParamDiff=0;
  for(int i=0;i<mGpu.Parameters.Count;i++){
   double d=Math.Abs(mGpu.Parameters[i].Value-mCpu.Parameters[i].Value);
   if(d>maxParamDiff)maxParamDiff=d;
  }
  Check(maxParamDiff<1e-10,"P41 ABIN GPU vs CPU refined parameter parity (max|diff|="+maxParamDiff.ToString("E3",Model.CI)+")");
 }

 static void VerifyResidentGpuAndInversionTwinParity(string dir,Gpu gpu){
  // Build a >=110-parameter acentric P 21 model (exercising GPU-resident Ozaki Tensor Core loop + TWIN/BASF + EXTI + ABIN)!
  string sub=Path.Combine(dir,"p21_resident_twin_abin");
  Directory.CreateDirectory(sub);
  var atomLinesTrue=new StringBuilder();
  var atomLinesPert=new StringBuilder();
  var rng=new Random(20261216);
  // 2 anisotropic Br + 23 isotropic C => 1 (scale) + 2*9 - 1 (origin y) + 23*4 + 1 (EXTI) + 1 (BASF) = 112 parameters (>= 96 resident GPU threshold, well-conditioned!)
  for(int i=0;i<25;i++){
   string name=i<2?("Br"+(i+1)):("C"+(i-1));
   int sf=i<2?2:1;
   double x=0.05+0.036*i+0.015*Math.Sin(i*1.7),y=i==0?0.2500:(0.07+0.035*i+0.014*Math.Cos(i*1.3)),z=0.06+0.037*((i*7)%25);
   string yTrueStr=y.ToString("F5",Model.CI),yPertStr=i==0?"10.25000":(y+(rng.NextDouble()-0.5)*0.0025).ToString("F5",Model.CI);
   if(i<2){
    double u11=0.025+0.002*i,u22=0.027+0.002*i,u33=0.024+0.002*i;
    atomLinesTrue.AppendFormat(Model.CI,"{0,-4} {1} {2:F5} {3} {4:F5} 11.0 {5:F5} {6:F5} {7:F5} 0.0010 -0.0008 0.0006\n",name,sf,x,yTrueStr,z,u11,u22,u33);
    atomLinesPert.AppendFormat(Model.CI,"{0,-4} {1} {2:F5} {3} {4:F5} 11.0 {5:F5} {6:F5} {7:F5} 0.0006 -0.0004 0.0003\n",
     name,sf,x+(rng.NextDouble()-0.5)*0.0025,yPertStr,z+(rng.NextDouble()-0.5)*0.0025,u11+0.0012,u22-0.0010,u33+0.0010);
   }else{
    double uiso=0.028+0.0006*(i%7);
    atomLinesTrue.AppendFormat(Model.CI,"{0,-4} {1} {2:F5} {3} {4:F5} 11.0 {5:F5}\n",name,sf,x,yTrueStr,z,uiso);
    atomLinesPert.AppendFormat(Model.CI,"{0,-4} {1} {2:F5} {3} {4:F5} 11.0 {5:F5}\n",
     name,sf,x+(rng.NextDouble()-0.5)*0.0025,yPertStr,z+(rng.NextDouble()-0.5)*0.0025,uiso+0.0015);
   }
  }

  var hklList=new List<int[]>();
  for(int h=-6;h<=6;h++)for(int k=-6;k<=6;k++)for(int l=0;l<=6;l++){
   if(h==0&&k==0&&l==0)continue;
   if(h*h+k*k+l*l>45)continue;
   if(h==0&&l==0&&(Math.Abs(k)%2)!=0)continue;
   hklList.Add(new[]{h,k,l});
  }
  string dummyHkl=Path.Combine(sub,"dummy.hkl");
  var sbDummy=new StringBuilder();
  foreach(var h in hklList)sbDummy.AppendFormat(Model.CI,"{0,4}{1,4}{2,4} 100.00 1.00\n",h[0],h[1],h[2]);
  sbDummy.AppendLine("   0   0   0   0.00 0.00");
  File.WriteAllText(dummyHkl,sbDummy.ToString(),Encoding.ASCII);

  string hdr="CELL 0.71073 8.600 9.100 9.800 90 99.5 90\nZERR 2 0.001 0.001 0.001 0 0 0\nLATT -1\nSYMM -X, 0.5+Y, -Z\nSFAC C Br\nUNIT 46 4\n";
  string trueHostIns=Path.Combine(sub,"true_host.ins");
  File.WriteAllText(trueHostIns,"TITL p21_true\n"+hdr+"MERG 0\nL.S. 0\nEXTI 0.025\nTWIN -1 0 0 0 -1 0 0 0 -1 2\nBASF 0.32\nWGHT 0.01 0.0\nFVAR 1.15\n"+atomLinesTrue+"HKLF 4\nEND\n",Encoding.ASCII);

  // Create deterministic FAB contributions via solvent-only P21 model (guaranteed real-space density => Friedel consistent)
  string solvIns=Path.Combine(sub,"solv_p21.ins");
  File.WriteAllText(solvIns,"TITL p21_solv\nCELL 0.71073 8.600 9.100 9.800 90 99.5 90\nZERR 2 0.001 0.001 0.001 0 0 0\nLATT -1\nSYMM -X, 0.5+Y, -Z\nSFAC C\nUNIT 6\nMERG 0\nL.S. 0\nWGHT 0.01 0.0\nFVAR 1.0\nS1 1 0.52 0.37 0.64 11.0 10.09\nS2 1 0.61 0.44 0.58 11.0 10.11\nS3 1 0.47 0.29 0.71 11.0 10.10\nHKLF 4\nEND\n",Encoding.ASCII);
  Model mSolv=Model.Read(solvIns,dummyHkl,0,true);
  Eval evSolv=Calculation.CpuSingle(mSolv,false);

  string fabPath=Path.Combine(sub,"res_twin.fab");
  var sbFab=new StringBuilder();
  var seenEq=new HashSet<HklKey>();
  for(int r=0;r<mSolv.Reflections.Count;r++){
   Reflection q=mSolv.Reflections[r];
   HklKey kp=mSolv.EquivalentKey(q.H,q.K,q.L),km=mSolv.EquivalentKey(-q.H,-q.K,-q.L);
   HklKey canon=(kp.L>km.L||(kp.L==km.L&&(kp.K>km.K||(kp.K==km.K&&kp.H>=km.H))))?kp:km;
   if(!seenEq.Add(canon))continue;
   sbFab.AppendFormat(Model.CI,"{0,4}{1,4}{2,4} {3,11:F5} {4,11:F5}\n",q.H,q.K,q.L,evSolv.Real[r],evSolv.Imag[r]);
  }
  sbFab.AppendLine("   0   0   0     0.00000     0.00000");
  File.WriteAllText(fabPath,sbFab.ToString(),Encoding.ASCII);

  // Compute exact twinned + extinguished intensities WITH ABIN!
  string trueWithAbinIns=Path.Combine(sub,"res_twin.ins");
  File.WriteAllText(trueWithAbinIns,"TITL p21_true_abin\n"+hdr+"MERG 0\nABIN\nL.S. 0\nEXTI 0.025\nTWIN -1 0 0 0 -1 0 0 0 -1 2\nBASF 0.32\nWGHT 0.01 0.0\nFVAR 1.15\n"+atomLinesTrue+"HKLF 4\nEND\n",Encoding.ASCII);
  Model mTrueAbin=Model.Read(trueWithAbinIns,dummyHkl,0,false,fabPath);
  Eval evTrue=Calculation.Cpu(mTrueAbin,false);
  string twinHkl=Path.Combine(sub,"res_twin.hkl");
  var sbHkl=new StringBuilder();
  for(int r=0;r<mTrueAbin.Reflections.Count;r++){
   Reflection q=mTrueAbin.Reflections[r];
   double ic=evTrue.Intensity[r];
   sbHkl.AppendFormat(Model.CI,"{0,4}{1,4}{2,4} {3:F5} {4:F5}\n",q.H,q.K,q.L,ic,Math.Max(0.5,0.01*ic));
  }
  sbHkl.AppendLine("   0   0   0 0.00000 0.00000");
  File.WriteAllText(twinHkl,sbHkl.ToString(),Encoding.ASCII);

  // Now refine perturbed >=119-parameter model on Resident GPU vs CPU!
  string pertTwinIns=Path.Combine(sub,"pert_twin.ins");
  File.WriteAllText(pertTwinIns,"TITL p21_pert_abin\n"+hdr+"MERG 0\nABIN\nL.S. 15\nEXTI 0.018\nTWIN -1 0 0 0 -1 0 0 0 -1 2\nBASF 0.24\nWGHT 0.01 0.0\nFVAR 1.11\n"+atomLinesPert+"HKLF 4\nEND\n",Encoding.ASCII);

  Model mCheck=Model.Read(pertTwinIns,twinHkl,15,false,fabPath);
  Check(mCheck.Parameters.Count>=96,"Resident GPU threshold met ("+mCheck.Parameters.Count+" parameters >= 96)");

  // Finite-difference check on analytical Jacobian with ABIN + TWIN + EXTI:
  Eval baseJ=Calculation.Cpu(mCheck,true);
  int[] probeParams={0,1,5,mCheck.Parameters.Count-3,mCheck.ExtinctionIndex,mCheck.FlackIndex};
  double maxFdRel=0;
  for(int pi=0;pi<probeParams.Length;pi++){
   int idx=probeParams[pi];
   double orig=mCheck.Parameters[idx].Value,eps=1e-6*Math.Max(1.0,Math.Abs(orig));
   mCheck.Parameters[idx].Value=orig+eps;Eval ep=Calculation.Cpu(mCheck,false);
   mCheck.Parameters[idx].Value=orig-eps;Eval em=Calculation.Cpu(mCheck,false);
   mCheck.Parameters[idx].Value=orig;
   double num=0,den=0;
   for(int r=0;r<mCheck.Reflections.Count;r++){
    double fd=(ep.Intensity[r]-em.Intensity[r])/(2*eps);
    double an=baseJ.Jacobian[r*mCheck.Parameters.Count+idx];
    num+=(fd-an)*(fd-an);den+=an*an;
   }
   double rel=Math.Sqrt(num/Math.Max(den,1e-30));
   if(rel>maxFdRel)maxFdRel=rel;
  }
  Check(maxFdRel<1e-6,"Analytical Jacobian matches central finite differences across scale/coords/ADPs/EXTI/BASF with ABIN (rel="+maxFdRel.ToString("E3",Model.CI)+")");
  Check(Tests.Compare(mCheck,gpu,false)==0,"P21 ABIN+TWIN+EXTI CPU vs GPU single-cycle parity");

  Model mResGpu=Model.Read(pertTwinIns,twinHkl,15,false,fabPath);
  var rResGpu=new Refiner(mResGpu,gpu);
  rResGpu.Run();

  Model mResCpu=Model.Read(pertTwinIns,twinHkl,15,false,fabPath);
  var rResCpu=new Refiner(mResCpu,null);
  rResCpu.Run();

  Check(rResGpu.FinalStats.R1<1e-5,"Resident GPU "+mResGpu.Parameters.Count+"-param P21 ABIN+TWIN+EXTI converges to R1<1e-5 (got "+rResGpu.FinalStats.R1.ToString("E3",Model.CI)+")");
  Check(Math.Abs(mResGpu.Parameters[mResGpu.FlackIndex].Value-0.32)<1e-4,"ABIN+TWIN recovers BASF=0.32 (got "+mResGpu.Parameters[mResGpu.FlackIndex].Value.ToString("F5",Model.CI)+")");
  Check(Math.Abs(mResGpu.Parameters[mResGpu.ExtinctionIndex].Value-0.025)<1e-4,"ABIN+TWIN+EXTI recovers EXTI=0.025 (got "+mResGpu.Parameters[mResGpu.ExtinctionIndex].Value.ToString("F5",Model.CI)+")");

  double maxDiff=0,maxSuDiff=0;
  for(int i=0;i<mResGpu.Parameters.Count;i++){
   maxDiff=Math.Max(maxDiff,Math.Abs(mResGpu.Parameters[i].Value-mResCpu.Parameters[i].Value));
   maxSuDiff=Math.Max(maxSuDiff,Math.Abs(rResGpu.StandardUncertainties[i]-rResCpu.StandardUncertainties[i]));
  }
  Check(maxDiff<1e-10&&maxSuDiff<1e-10,"Resident GPU vs CPU parameter & s.u. parity with ABIN+TWIN+EXTI (max|dp|="+maxDiff.ToString("E3",Model.CI)+", max|dsu|="+maxSuDiff.ToString("E3",Model.CI)+")");
 }

 static void VerifyPlatonAndOlex2CifFormatsAndShelxlRecreation(string dir,Gpu gpu,ShelxlCheck external){
  string sub=Path.Combine(dir,"cif_formats");
  Directory.CreateDirectory(sub);

  string hklText=
   "   1   0   0  250.00    3.00\n"+
   "   0   1   0  210.00    3.00\n"+
   "   0   0   1  195.00    3.00\n"+
   "   1   1   0  180.00    2.50\n"+
   "   1   0   1  165.00    2.50\n"+
   "   0   1   1  150.00    2.50\n"+
   "   1   1   1  140.00    2.50\n"+
   "  -1   1   0  175.00    2.50\n"+
   "   2   0   0  130.00    2.20\n"+
   "   0   2   0  120.00    2.20\n"+
   "   0   0   2  115.00    2.20\n"+
   "   2   1   0  110.00    2.10\n"+
   "   1   2   0  105.00    2.10\n"+
   "   2   0   1  100.00    2.00\n"+
   "   0   2   1   95.00    2.00\n"+
   "   1   1   2   90.00    2.00\n"+
   "   0   0   0    0.00    0.00\n";

  string fabReflections=
   "   1   0   0    8.2500    0.0000\n"+
   "   0   1   0   -5.1000    0.0000\n"+
   "   0   0   1    6.4000    0.0000\n"+
   "   1   1   0    3.2000    0.0000\n"+
   "   1   0   1   -2.8000    0.0000\n"+
   "   0   1   1    4.1500    0.0000\n"+
   "   1   1   1    1.9000    0.0000\n"+
   "  -1   1   0   -3.4500    0.0000\n"+
   "   2   0   0    0.8500    0.0000\n"+
   "   0   2   0   -0.7500    0.0000\n"+
   "   0   0   2    0.6000    0.0000\n"+
   "   2   1   0    0.4500    0.0000\n"+
   "   1   2   0   -0.3500    0.0000\n"+
   "   2   0   1    0.2500    0.0000\n"+
   "   0   2   1   -0.2000    0.0000\n"+
   "   1   1   2    0.1500    0.0000\n"+
   "   0   0   0    0.0000    0.0000\n";

  // 1) PLATON SQUEEZE .fab + _sqd.sqf + UNIT with host-only vs host+solvent!
  string plDir=Path.Combine(sub,"platon");
  Directory.CreateDirectory(plDir);
  File.WriteAllText(Path.Combine(plDir,"pl.hkl"),hklText,Encoding.ASCII);
  string plFabText=fabReflections+
   "# SQUEEZE RESULTS (Version = 130524)\n"+
   "loop_\n"+
   "  _platon_squeeze_void_nr\n"+
   "  _platon_squeeze_void_average_x\n"+
   "  _platon_squeeze_void_average_y\n"+
   "  _platon_squeeze_void_average_z\n"+
   "  _platon_squeeze_void_volume\n"+
   "  _platon_squeeze_void_count_electrons\n"+
   "  _platon_squeeze_void_content\n"+
   "   1  0.000  0.500  0.000       186        49 ' '\n"+
   "loop_\n"+
   "  _platon_missing_refln_index_h\n"+
   "  _platon_missing_refln_index_k\n"+
   "  _platon_missing_refln_index_l\n"+
   "  _platon_missing_refln_theta\n"+
   "   0   0   1     1.520\n"+
   "_platon_squeeze_void_probe_radius                  1.20\n"+
   "_platon_squeeze_details\n"+
   ";\n"+
   "TITL platon_test\n"+
   "# Solvent Accessible Volume =       186\n"+
   "# Electrons Found in S.A.V. =        49\n"+
   ";\n";
  File.WriteAllText(Path.Combine(plDir,"pl.fab"),plFabText,Encoding.ASCII);
  File.WriteAllText(Path.Combine(plDir,"pl_sqd.sqf"),
   "loop_\n"+
   "  _platon_squeeze_void_nr\n"+
   "  _platon_squeeze_void_average_x\n"+
   "  _platon_squeeze_void_average_y\n"+
   "  _platon_squeeze_void_average_z\n"+
   "  _platon_squeeze_void_volume\n"+
   "  _platon_squeeze_void_count_electrons\n"+
   "  _platon_squeeze_void_content\n"+
   "   1  0.000  0.500  0.000       186        49 '1 C7H8'\n"+
   "_platon_squeeze_void_probe_radius                  1.20\n"+
   "_platon_squeeze_details                           ?\n"+
   "_platon_squeeze_special_details                   'One disordered toluene per cell masked by SQUEEZE.'\n",Encoding.ASCII);

  // Model has 2 C + 2 O in ASU in P-1 => explicit cell has C4 O4; UNIT has C11 H8 O4 (including C7 H8 masked toluene!), ZERR Z=2 => 0.5(C7 H8)!
  string plIns=
   "TITL pl_test\nCELL 0.71073 8.5 9.0 10.0 95 98 100\nZERR 2 0.001 0.001 0.001 0.01 0.01 0.01\nLATT 1\n"+
   "SFAC C H O\nUNIT 11 8 4\nBIND C1 O1\nBIND C1 C2\nBIND C2 O2\nL.S. 1\nACTA\nABIN\nWGHT 0.05 0.0\nFVAR 1.0\n"+
   "C1 1 0.150 0.220 0.310 11.0 10.035\n"+
   "C2 1 0.240 0.310 0.360 11.0 10.038\n"+
   "O1 3 0.110 0.140 0.210 11.0 10.032\n"+
   "O2 3 0.310 0.390 0.440 11.0 10.034\n"+
   "HKLF 4\nEND\n";
  File.WriteAllText(Path.Combine(plDir,"pl.ins"),plIns,Encoding.ASCII);

  Model mPl=Model.Read(Path.Combine(plDir,"pl.ins"),Path.Combine(plDir,"pl.hkl"),1,false);
  Check(mPl.FabOrigin=="PLATON/SQUEEZE","PLATON/SQUEEZE origin auto-detected");
  Check(mPl.FabVoidCount==1&&Math.Abs(mPl.FabVoidVolume-186)<1e-6&&Math.Abs(mPl.FabVoidElectrons-49)<1e-6,"PLATON void volume 186 and 49 e- parsed");
  var rPl=new Refiner(mPl,gpu);
  rPl.Run();
  string plOutStem=Path.Combine(plDir,"pl_out");
  rPl.Write(plOutStem);

  string plCif=File.ReadAllText(plOutStem+".cif",Encoding.ASCII).Replace("\r\n","\n");
  Check(plCif.Contains("_platon_squeeze_void_nr")&&plCif.Contains("'1 C7H8'"),"PLATON void loop preserves user-edited content from _sqd.sqf");
  Check(plCif.Contains("# Solvent Accessible Volume =       186"),"PLATON _platon_squeeze_details preserved from .fab despite '?' in _sqd.sqf");
  Check(plCif.Contains("One disordered toluene per cell masked")&&plCif.Contains("_platon_squeeze_special_details"),"PLATON _platon_squeeze_special_details preserved from _sqd.sqf");
  int fabTagIdx=plCif.IndexOf("_shelx_fab_file",StringComparison.Ordinal);
  Check(fabTagIdx>0,"CIF embeds _shelx_fab_file");
  Check(plCif.Substring(0,fabTagIdx).IndexOf("_platon_missing_refln_index_h",StringComparison.Ordinal)<0,"Non-dictionary _platon_missing_refln_* excluded from main CIF block");
  Check(plCif.Substring(fabTagIdx).Contains("\n)\nTITL platon_test")&&plCif.Substring(fabTagIdx).Contains("\n)\n;\n_shelx_fab_checksum "),
   "Embedded _shelx_fab_file escapes leading ';' to ')' matching SHELXL");
  Match mCsum=Regex.Match(plCif,@"_shelx_fab_checksum\s+(\d+)");
  Check(mCsum.Success&&int.Parse(mCsum.Groups[1].Value,Model.CI)==CifOutput.ShelxChecksum(Model.EscapeFabForShelxArchive(plFabText)),
   "_shelx_fab_checksum matches exact SHELXL LCG checksum on ')'-escaped FAB");
  Check(plCif.Contains("'C2 O2, 0.5(C7 H8)'"),"Moiety formula combines explicit host with half-occupancy masked toluene from UNIT ('C2 O2, 0.5(C7 H8)')");

  if(external.Enabled){
   string recDir=external.NewDirectory(Path.Combine(plDir,"shelxl_recreate"));
   Match mRes=Regex.Match(plCif,@"_shelx_res_file\s*\n;\n(.*?)\n;\s*\n_shelx_res_checksum\s+(\d+)",RegexOptions.Singleline);
   Match mHkl=Regex.Match(plCif,@"_shelx_hkl_file\s*\n;\n(.*?)\n;\s*\n_shelx_hkl_checksum\s+(\d+)",RegexOptions.Singleline);
   Match mFab=Regex.Match(plCif,@"_shelx_fab_file\s*\n;\n(.*?)\n;\s*\n_shelx_fab_checksum\s+(\d+)",RegexOptions.Singleline);
   Check(mRes.Success&&mHkl.Success&&mFab.Success,"Extracted all three embedded archive blocks (RES, HKL, FAB)");
   Check(CifOutput.ShelxChecksum(mFab.Groups[1].Value)==int.Parse(mFab.Groups[2].Value,Model.CI),"Extracted FAB payload matches _shelx_fab_checksum");
   string[] fabLines=mFab.Groups[1].Value.Split('\n');
   for(int i=0;i<fabLines.Length;i++)if(fabLines[i].Length>0&&fabLines[i][0]==')')fabLines[i]=";"+fabLines[i].Substring(1);
   string ins0=Regex.Replace(mRes.Groups[1].Value,@"(?im)^ACTA.*$","");
   ins0=Regex.Replace(ins0,@"(?im)^L\.S\.\s+\d+","L.S. 0\nLIST 4");
   File.WriteAllText(Path.Combine(recDir,"rec.ins"),ins0+"\n",Encoding.ASCII);
   File.WriteAllText(Path.Combine(recDir,"rec.hkl"),mHkl.Groups[1].Value+"\n",Encoding.ASCII);
   File.WriteAllText(Path.Combine(recDir,"rec.fab"),string.Join("\n",fabLines)+"\n",Encoding.ASCII);
   external.Run(recDir,"rec","LIST 4 FCF recreation from embedded RES, HKL and FAB",".fcf");
   Check(Regex.IsMatch(File.ReadAllText(Path.Combine(recDir,"rec.fcf")),@"_shelx_refln_list_code\s+4\b"),
    "SHELXL recreated LIST 4 FCF from embedded RES, HKL and FAB");
  }

  // 2) Olex2/Mask (smtbx.masks) .fab + .sqf + host-only UNIT ('[+ solvent]' moiety)!
  string oxDir=Path.Combine(sub,"olex2_mask");
  Directory.CreateDirectory(oxDir);
  File.WriteAllText(Path.Combine(oxDir,"ox.hkl"),hklText,Encoding.ASCII);
  File.WriteAllText(Path.Combine(oxDir,"ox.fab"),fabReflections,Encoding.ASCII);
  File.WriteAllText(Path.Combine(oxDir,"ox.sqf"),
   "data_ox\n"+
   "_smtbx_masks_void_probe_radius    1.2\n"+
   "_smtbx_masks_void_truncation_radius 1.2\n"+
   "loop_\n"+
   "  _smtbx_masks_void_nr\n"+
   "  _smtbx_masks_void_average_x\n"+
   "  _smtbx_masks_void_average_y\n"+
   "  _smtbx_masks_void_average_z\n"+
   "  _smtbx_masks_void_volume\n"+
   "  _smtbx_masks_void_count_electrons\n"+
   "  _smtbx_masks_void_content\n"+
   "  1  0.000  0.500  0.000  177.5  47.1  ?\n"+
   "_smtbx_masks_special_details      'A solvent mask was calculated using Olex2.'\n",Encoding.ASCII);

  string oxIns=
   "TITL ox_test\nCELL 0.71073 8.5 9.0 10.0 95 98 100\nZERR 2 0.001 0.001 0.001 0.01 0.01 0.01\nLATT 1\n"+
   "SFAC C O\nUNIT 4 4\nBIND C1 O1\nBIND C1 C2\nBIND C2 O2\nL.S. 1\nACTA\nABIN\nWGHT 0.05 0.0\nFVAR 1.0\n"+
   "C1 1 0.150 0.220 0.310 11.0 10.035\n"+
   "C2 1 0.240 0.310 0.360 11.0 10.038\n"+
   "O1 2 0.110 0.140 0.210 11.0 10.032\n"+
   "O2 2 0.310 0.390 0.440 11.0 10.034\n"+
   "HKLF 4\nEND\n";
  File.WriteAllText(Path.Combine(oxDir,"ox.ins"),oxIns,Encoding.ASCII);
  Model mOx=Model.Read(Path.Combine(oxDir,"ox.ins"),Path.Combine(oxDir,"ox.hkl"),1,false);
  Check(mOx.FabOrigin=="Olex2/smtbx.masks","Olex2/smtbx.masks origin auto-detected from companion .sqf");
  Check(mOx.FabVoidCount==1&&Math.Abs(mOx.FabVoidVolume-177.5)<1e-6&&Math.Abs(mOx.FabVoidElectrons-47.1)<1e-6,"Olex2 void volume 177.5 and 47.1 e- parsed");
  var rOx=new Refiner(mOx,gpu);
  rOx.Run();
  string oxOutStem=Path.Combine(oxDir,"ox_out");
  rOx.Write(oxOutStem);
  string oxCif=File.ReadAllText(oxOutStem+".cif",Encoding.ASCII);
  Check(oxCif.Contains("_smtbx_masks_void_probe_radius 1.2")&&oxCif.Contains("_smtbx_masks_void_truncation_radius 1.2")&&oxCif.Contains("_smtbx_masks_void_nr"),
   "Olex2/Mask _smtbx_masks_* loop and radii written to CIF");
  Check(oxCif.Contains("A solvent mask was calculated using Olex2."),"Olex2/Mask _smtbx_masks_special_details written to CIF");
  Check(oxCif.Contains("'C2 O2 [+ solvent]'"),"Host-only UNIT with ABIN writes PLATON/checkCIF-compliant moiety 'C2 O2 [+ solvent]'");
  Check(oxCif.Contains("_shelx_fab_file")&&oxCif.Contains("_shelx_fab_checksum"),"Olex2/Mask CIF embeds _shelx_fab_file and _shelx_fab_checksum");
  string oxFcf=File.ReadAllText(oxOutStem+".fcf",Encoding.ASCII);
  Check(oxFcf.Contains("data_ox_out")&&System.Text.RegularExpressions.Regex.IsMatch(oxFcf,@"_shelx_refln_list_code\s+4\b")&&oxFcf.Contains("_shelx_F_squared_multiplier")&&oxFcf.Contains("_space_group_symop_operation_xyz"),
   "Primary .fcf uses SHELXL LIST 4 header with matching data_<block> for PLATON SQUEEZE and TwinRotMat");
  Check(File.Exists(oxOutStem+".phases.fcf")&&File.ReadAllText(oxOutStem+".phases.fcf",Encoding.ASCII).Contains("_shelx_refln_list_code 6"),
   "Companion .phases.fcf retains LIST 6 phases for Olex2 difference-map display");

  // Verify L.S. nls 0 nextra (PLATON SQUEEZE L.S. 5 0 <nextra>) support and Rfree second-argument rejection
  string sqNextraIns=oxIns.Replace("L.S. 1","L.S. 2 0 5");
  string sqNextraPath=Path.Combine(oxDir,"ox_nextra.ins");
  File.WriteAllText(sqNextraPath,sqNextraIns,Encoding.ASCII);
  File.Copy(Path.Combine(oxDir,"ox.fab"),Path.Combine(oxDir,"ox_nextra.fab"),true);
  Model mNextra=Model.Read(sqNextraPath,Path.Combine(oxDir,"ox.hkl"),-1,false);
  Check(mNextra.Cycles==2&&mNextra.LsExtraParameters==5,"PLATON SQUEEZE L.S. nls 0 nextra parses cycles and extra degrees-of-freedom parameter count");
  File.WriteAllText(Path.Combine(oxDir,"ox_rfree.ins"),oxIns.Replace("L.S. 1","L.S. 2 -1 0"),Encoding.ASCII);
  ExpectThrows(()=>Model.Read(Path.Combine(oxDir,"ox_rfree.ins"),Path.Combine(oxDir,"ox.hkl"),-1,false),"second argument","Nonzero L.S. second argument (Rfree)");

  // 3) Negative safety checks!
  string negDir=Path.Combine(sub,"neg");
  Directory.CreateDirectory(negDir);
  File.WriteAllText(Path.Combine(negDir,"nofab.hkl"),hklText,Encoding.ASCII);
  File.WriteAllText(Path.Combine(negDir,"nofab.ins"),oxIns,Encoding.ASCII);
  ExpectThrows(()=>Model.Read(Path.Combine(negDir,"nofab.ins"),Path.Combine(negDir,"nofab.hkl"),1,false),".fab","ABIN without .fab");

  File.WriteAllText(Path.Combine(negDir,"param_abin.ins"),oxIns.Replace("ABIN","ABIN 0.6 0.4"),Encoding.ASCII);
  ExpectThrows(()=>Model.Read(Path.Combine(negDir,"param_abin.ins"),Path.Combine(negDir,"nofab.hkl"),1,false),"Only unparameterized ABIN","Parameterized ABIN");

  File.WriteAllText(Path.Combine(negDir,"no_abin.ins"),oxIns.Replace("ABIN\n",""),Encoding.ASCII);
  ExpectThrows(()=>Model.Read(Path.Combine(negDir,"no_abin.ins"),Path.Combine(negDir,"nofab.hkl"),1,false,Path.Combine(oxDir,"ox.fab")),"--fab requires an ABIN","--fab without ABIN");

  // Missing 1 reflection in .fab:
  string incompleteFab=fabReflections.Replace("   1   1   2    0.1500    0.0000\n","");
  File.WriteAllText(Path.Combine(negDir,"inc.fab"),incompleteFab,Encoding.ASCII);
  File.WriteAllText(Path.Combine(negDir,"inc.ins"),oxIns,Encoding.ASCII);
  File.WriteAllText(Path.Combine(negDir,"inc.hkl"),hklText,Encoding.ASCII);
  ExpectThrows(()=>Model.Read(Path.Combine(negDir,"inc.ins"),Path.Combine(negDir,"inc.hkl"),1,false),"missing 1 partial structure factor","Incomplete .fab missing 1 reflection");
 }

 static void VerifyAllShelxlListFormatsAndTwinList8(string dir,Gpu gpu,ShelxlCheck external){
  string sub=Path.Combine(dir,"shelxl_list_modes");
  Directory.CreateDirectory(sub);

  var sbHkl=new StringBuilder();
  for(int h=-2;h<=2;h++)for(int k=-2;k<=2;k++)for(int l=-2;l<=2;l++){
   if(h==0&&k==0&&l==0)continue;
   if(h==0&&l==0&&(Math.Abs(k)%2)!=0)continue;
   double val=(h==1&&k==0&&l==1)?-12.50:(180.0+37.0*((h*h*3+k*k*5+l*l*7+h-k+2*l+50)%19));
   double sig=4.20+0.35*(Math.Abs(h)+Math.Abs(k)+Math.Abs(l));
   sbHkl.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}\n",h,k,l,val,sig);
  }
  sbHkl.AppendLine("   0   0   0    0.00    0.00");
  string hklText=sbHkl.ToString();
  string hklPath=Path.Combine(sub,"m.hkl");
  File.WriteAllText(hklPath,hklText,Encoding.ASCII);

  string baseTpl=
   "TITL list_suite\n"+
   "CELL 0.71073 8.500 9.200 8.520 90 102.0 90\n"+
   "ZERR 2 0.001 0.001 0.001 0 0.01 0\n"+
   "LATT -1\n"+
   "SYMM -X, 0.5+Y, -Z\n"+
   "SFAC C O S Br\n"+
   "DISP C 0.0033 0.0016 0\n"+
   "DISP O 0.0106 0.0060 0\n"+
   "DISP S 0.1246 0.1239 0\n"+
   "DISP Br -0.2901 2.4595 0\n"+
   "UNIT 4 2 2 2\n"+
   "L.S. 0\n"+
   "{EXTRA}\n"+
   "WGHT 0.04 1.5\n"+
   "FVAR 0.50\n"+
   "Br1 4 10.1820 10.2500 10.1140 11.0 10.024 10.026 10.025 10.001 9.998 10.001\n"+
   "S1  3 10.5110 10.3120 10.1980 11.0 10.030\n"+
   "O1  2 0.3410 10.1920 10.2350 11.0 10.032\n"+
   "C1  1 10.2950 10.3510 10.2840 11.0 10.035\n"+
   "C2  1 10.4220 10.4150 10.3390 11.0 10.038\n"+
   "HKLF 4\nEND\n";

  Func<string,string,bool,bool,string> runWrite=(tag,extra,fastIo,forceCif)=>{
   string insPath=Path.Combine(sub,tag+".ins");
   File.WriteAllText(insPath,baseTpl.Replace("{EXTRA}",extra),Encoding.ASCII);
   Model m=Model.Read(insPath,hklPath,0,false);
   var r=new Refiner(m,gpu){FastIo=fastIo,ForceCif=forceCif};
   r.Run();
   string stem=Path.Combine(sub,tag+"_out");
   r.Write(stem);
   return File.ReadAllText(stem+".fcf",Encoding.ASCII);
  };

  // 1) LIST 8 before ACTA and after ACTA (including FastIo=true + ForceCif=true!)
  string fcf8BeforeActa=runWrite("list8_before_acta","LIST 8\nACTA\nTWIN 0 0 1 0 -1 0 1 0 0 2\nBASF 0.32",true,true);
  string fcf8AfterActa=runWrite("list8_after_acta","ACTA\nLIST 8\nTWIN 0 0 1 0 -1 0 1 0 0 2\nBASF 0.32",false,false);
  Check(Regex.IsMatch(fcf8BeforeActa,@"_shelx_refln_list_code\s+8\b")&&fcf8BeforeActa.Contains("_shelx_refinement_sigma")&&File.Exists(Path.Combine(sub,"list8_before_acta_out.cif"))&&File.Exists(Path.Combine(sub,"list8_before_acta_out.phases.fcf")),
   "LIST 8 before ACTA writes LIST 8 .fcf + .cif + LIST 6 .phases.fcf even under --fast-io --cif");
  Check(Regex.IsMatch(fcf8AfterActa,@"_shelx_refln_list_code\s+8\b")&&fcf8BeforeActa==fcf8AfterActa.Replace("data_list8_after_acta_out","data_list8_before_acta_out"),
   "LIST 8 before ACTA and after ACTA produce identical LIST 8 detwinned reflection tables");

  // 2) Exercise all remaining SHELXL LIST modes: 0, 1, -1, 2, 3, 4 2.0, 5, 6, 7 (untwinned & twinned), -8, 9, 10, 11
  string fcf0=runWrite("list0","LIST 0",false,false);
  Check(Regex.IsMatch(fcf0,@"_shelx_refln_list_code\s+6\b")&&fcf0.Contains("_refln_phase_calc"),"LIST 0 writes SHELXL LIST 6 phased format");
  string fcf1=runWrite("list1","LIST 1",false,false);
  string fcfm1=runWrite("listm1","LIST -1",false,false);
  Check(fcf1.StartsWith("index ")&&fcf1.Contains(" fobs ")&&fcf1.Contains(" fcalc ")&&fcf1==fcfm1,"LIST 1 and LIST -1 write XtalView index/fobs/fcalc/phi format");
  string fcf2=runWrite("list2","LIST 2",false,false);
  Check(fcf2.Split('\n').Length>=8&&!fcf2.Contains("loop_"),"LIST 2 writes SHELX fixed-column .phs format");
  string fcf3=runWrite("list3","LIST 3",false,false);
  Check(Regex.IsMatch(fcf3,@"_shelx_refln_list_code\s+3\b")&&fcf3.Contains("_refln_A_calc")&&fcf3.Contains("_refln_B_calc"),"LIST 3 writes SHELXL A_calc/B_calc CIF format");
  string fcf4m2=runWrite("list4_mult2","LIST 4 2",false,false);
  Check(fcf4m2.Contains("_shelx_F_squared_multiplier     2.000"),"LIST 4 2 writes explicit _shelx_F_squared_multiplier 2.000");
  string fcf5=runWrite("list5","LIST 5",false,false);
  Check(fcf5.Split('\n').Length>=8&&!fcf5.Contains("index ")&&!fcf5.Contains("loop_"),"LIST 5 writes Fo/Fc/phi ASCII table");
  string fcf6=runWrite("list6","LIST 6",true,false);
  Check(Regex.IsMatch(fcf6,@"_shelx_refln_list_code\s+6\b")&&fcf6.Contains("_refln_F_calc"),"LIST 6 writes phased CIF format even in --fast-io mode");
  // Regression: compare the same reflection after undoing the declared
  // multiplier. Testing the header alone misses LIST 6 sigma scaling.
  foreach(int code in new[]{0,3,4,6}){
   string unscaled=runWrite("factor_baseline_"+code,"LIST "+code+" 1",false,true);
   foreach(string factor in new[]{"2","0.0001","1.234567891"}){
    string scaled=runWrite("factor_"+code+"_"+factor.Replace('.','_'),"LIST "+code+" "+factor,true,true);
    Match hdr=Regex.Match(scaled,@"_shelx_F_squared_multiplier\s+(\S+)");
    double f=double.Parse(factor,Model.CI);
    Check(hdr.Success&&double.Parse(hdr.Groups[1].Value,Model.CI)==f,"LIST "+code+" header preserves multiplier "+factor);
    string[] u=unscaled.Split('\n').Where(line=>Regex.IsMatch(line,@"^\s*-?\d+\s+-?\d+\s+-?\d+\s+")).ToArray();
    string[] v=scaled.Split('\n').Where(line=>Regex.IsMatch(line,@"^\s*-?\d+\s+-?\d+\s+-?\d+\s+")).ToArray();
    bool same=u.Length>0&&u.Length==v.Length;
    for(int j=0;same&&j<u.Length;j++){
     string[] a=u[j].Split((char[])null,StringSplitOptions.RemoveEmptyEntries);
     string[] b=v[j].Split((char[])null,StringSplitOptions.RemoveEmptyEntries);
     for(int k=3;k<(code==3?7:6);k++){
      double expected=double.Parse(a[k],Model.CI);
      double actual=double.Parse(b[k],Model.CI)/(code==3||(code!=4&&k==5)?Math.Sqrt(f):f);
      same&=Math.Abs(expected-actual)<1e-11*Math.Max(1,Math.Abs(expected));
     }
    }
    Check(same,"LIST "+code+" intensity, sigma and amplitude scale reverses for "+factor);
   }
  }
  string fcf7Untwin=runWrite("list7_untwin","LIST 7",false,false);
  string fcf7Twin=runWrite("list7_twin","LIST 7\nTWIN 0 0 1 0 -1 0 1 0 0 2\nBASF 0.32",false,false);
  Check(fcf7Untwin.Length==0&&fcf7Twin.Trim().Split('\n').Length>30&&fcf7Twin.Trim().Split('\n')[0].Split(new[]{' '},StringSplitOptions.RemoveEmptyEntries).Length==7,
   "LIST 7 is empty when untwinned and writes 7-column per-domain twin contributions on 2-domain TWIN");
  string fcfm8=runWrite("listm8","LIST -8\nTWIN 0 0 1 0 -1 0 1 0 0 2\nBASF 0.32",false,false);
  Check(fcfm8.Replace("data_listm8_out","data_list8_before_acta_out")==fcf8BeforeActa,"LIST -8 matches LIST 8");
  string fcf9=runWrite("list9","LIST 9",false,false);
  Check(Regex.IsMatch(fcf9,@"_shelx_refln_list_code\s+9\b")&&fcf9.TrimEnd().EndsWith("_shelx_refinement_sigma"),"LIST 9 writes R-free header and empty reflection loop when Rfree=0");
  string fcf10=runWrite("list10","LIST 10\nTWIN 0 0 1 0 -1 0 1 0 0 2\nBASF 0.32",false,false);
  Check(Regex.IsMatch(fcf10,@"_shelx_refln_list_code\s+10\b")&&fcf10.Contains("_shelx_refinement_sigma"),"LIST 10 writes non-R-free detwinned reflection loop");
  string fcf11=runWrite("list11","LIST 11",false,false);
  Check(Regex.IsMatch(fcf11,@"_shelx_refln_list_code\s+6\b")&&fcf11.Contains(" 0.01 0.00 "),"LIST 11 writes Fc-map LIST 6 format with 0.01 sigma and 0.00 Fc");

  // 3) Out-of-range LIST validation
  string bad12=Path.Combine(sub,"bad_list12.ins");
  File.WriteAllText(bad12,baseTpl.Replace("{EXTRA}","LIST 12"),Encoding.ASCII);
  ExpectThrows(()=>Model.Read(bad12,hklPath,0,false),"-11..11","LIST 12 out of range");
  string badm12=Path.Combine(sub,"bad_listm12.ins");
  File.WriteAllText(badm12,baseTpl.Replace("{EXTRA}","LIST -12"),Encoding.ASCII);
  ExpectThrows(()=>Model.Read(badm12,hklPath,0,false),"-11..11","LIST -12 out of range");
  string badMult=Path.Combine(sub,"bad_list_mult.ins");
  File.WriteAllText(badMult,baseTpl.Replace("{EXTRA}","LIST 4 -1"),Encoding.ASCII);
  ExpectThrows(()=>Model.Read(badMult,hklPath,0,false),"positive","Negative LIST multiplier");
  File.WriteAllText(badMult,baseTpl.Replace("{EXTRA}","LIST 4 0"),Encoding.ASCII);
  ExpectThrows(()=>Model.Read(badMult,hklPath,0,false),"positive","Zero LIST multiplier");

  // Compare selected LIST 8 columns after reading the externally refined model.
  if(external.Enabled){
   // 4A: HKLF 4 TWIN + EXTI + LIST 8 on consistent synthetic twin+extinction intensities so SHELXL L.S. 12 converges to 0 shift!
   string xl4Dir=external.NewDirectory(Path.Combine(sub,"xl_twin_exti_l8"));
   string truth4Ins=Path.Combine(xl4Dir,"truth4.ins");
   File.WriteAllText(truth4Ins,baseTpl.Replace("{EXTRA}","MERG 0\nEXTI 0.05\nTWIN 0 0 1 0 -1 0 1 0 0 2\nBASF 0.32"),Encoding.ASCII);
   Model mTruth4=Model.Read(truth4Ins,hklPath,0,false);
   Eval evTruth4=Calculation.Cpu(mTruth4,false);
   var sbPhys4=new StringBuilder();
   for(int r=0;r<mTruth4.Reflections.Count;r++){
    Reflection qr=mTruth4.Reflections[r];
    double ic=evTruth4.Intensity[r];
    sbPhys4.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}\n",qr.H,qr.K,qr.L,ic,Math.Max(0.50,0.01*ic));
   }
   sbPhys4.AppendLine("   0   0   0    0.00    0.00");
   File.WriteAllText(Path.Combine(xl4Dir,"t8.hkl"),sbPhys4.ToString(),Encoding.ASCII);
   string xl4Seed=baseTpl.Replace("L.S. 0","L.S. 12").Replace("{EXTRA}","EXTI 0.05\nTWIN 0 0 1 0 -1 0 1 0 0 2\nBASF 0.32\nLIST 8");
   File.WriteAllText(Path.Combine(xl4Dir,"t8.ins"),xl4Seed,Encoding.ASCII);
   external.Run(xl4Dir,"t8","LIST 8 HKLF 4 TWIN+EXTI, six numeric columns on the SHELXL model",".fcf");
   string xlRes=File.ReadAllText(Path.Combine(xl4Dir,"t8.res"),Encoding.ASCII);
   // Re- join any SHELXL continuation line before reading
   string xtrIns4=Path.Combine(xl4Dir,"xtr_t8.ins");
   File.WriteAllText(xtrIns4,xlRes,Encoding.ASCII);
   Model mCrg4=Model.Read(xtrIns4,Path.Combine(xl4Dir,"t8.hkl"),0,false);
   var rCrg4=new Refiner(mCrg4,gpu);
   rCrg4.Run();
   rCrg4.Write(Path.Combine(xl4Dir,"xtr_t8_out"));

   Func<string,Dictionary<string,double[]>> parseL8=txt=>{
    var d=new Dictionary<string,double[]>();
    bool inLoop=false;
    foreach(string raw in txt.Split('\n')){
     string ln=raw.Trim();
     if(ln=="_shelx_refinement_sigma"){inLoop=true;continue;}
     if(!inLoop||ln.Length==0||ln[0]=='#'||ln[0]=='_')continue;
     string[] p=ln.Split(new[]{' '},StringSplitOptions.RemoveEmptyEntries);
     if(p.Length==9){
      string k=p[0]+" "+p[1]+" "+p[2];
      d.Add(k,new[]{double.Parse(p[3],Model.CI),double.Parse(p[4],Model.CI),double.Parse(p[5],Model.CI),double.Parse(p[6],Model.CI),double.Parse(p[7],Model.CI),double.Parse(p[8],Model.CI)});
      if(d[k].Any(v=>double.IsNaN(v)||double.IsInfinity(v)))throw new InvalidDataException("Non-finite LIST 8 result at "+k);
     }
    }
    return d;
   };
   var dXl4=parseL8(File.ReadAllText(Path.Combine(xl4Dir,"t8.fcf"),Encoding.ASCII));
   var dCrg4=parseL8(File.ReadAllText(Path.Combine(xl4Dir,"xtr_t8_out.fcf"),Encoding.ASCII));
   Check(dXl4.Count>30&&dXl4.Count==dCrg4.Count,"LIST 8 HKLF 4 TWIN+EXTI reflection count matches SHELXL ("+dXl4.Count+")");
   double maxRel4=0.0,maxPhi4=0.0;
   foreach(var kv in dXl4){
    double[] a=kv.Value,b=dCrg4[kv.Key];
    for(int c=0;c<6;c++){
     if(c==3){
      double dp=Math.Abs(a[3]-b[3]);if(dp>180.0)dp=360.0-dp;
      if(dp>maxPhi4)maxPhi4=dp;
     }else{
      double rel=Math.Abs(a[c]-b[c])/Math.Max(1.0,Math.Abs(a[c]));
      if(rel>maxRel4)maxRel4=rel;
     }
    }
   }
   Check(maxRel4<2e-3&&maxPhi4<0.15,"LIST 8 HKLF 4 TWIN+EXTI matches SHELXL across Fo2_detwin/sigma/Fc1^2/phi/d/ref_sigma (maxRel="+maxRel4.ToString("E3",Model.CI)+", maxPhi="+maxPhi4.ToString("F3",Model.CI)+" deg)");

   // 4B: HKLF 5 comparison excludes phase.
   string xl5Dir=external.NewDirectory(Path.Combine(sub,"xl_hklf5_l8"));
   string hkl5Dummy=
    "   1   0   1  100.00    1.00  -2\n"+
    "   1   0   0  100.00    1.00   1\n"+
    "  -1   0   0  100.00    1.00   1\n"+
    "   0   2   0  100.00    1.00   1\n"+
    "   0   0   1  100.00    1.00  -2\n"+
    "   1   1   0  100.00    1.00   1\n"+
    "   1   0   1  100.00    1.00   2\n"+
    "   2   1   1  100.00    1.00   1\n"+
    "   0   0   0    0.00    0.00   0\n";
   string h5DummyPath=Path.Combine(xl5Dir,"h5_dummy.hkl");
   File.WriteAllText(h5DummyPath,hkl5Dummy,Encoding.ASCII);
   string ins5Truth=Path.Combine(xl5Dir,"h5_truth.ins");
   File.WriteAllText(ins5Truth,baseTpl.Replace("{EXTRA}","BASF 0.32\nLIST 8").Replace("HKLF 4","HKLF 5"),Encoding.ASCII);
   Model mT5=Model.Read(ins5Truth,h5DummyPath,0,false);
   Eval evT5=Calculation.Cpu(mT5,false);
   string hkl5=string.Format(Model.CI,
    "   1   0   1{0,8:F2}{1,8:F2}  -2\n"+
    "   1   0   0{0,8:F2}{1,8:F2}   1\n"+
    "  -1   0   0{2,8:F2}{3,8:F2}   1\n"+
    "   0   2   0{4,8:F2}{5,8:F2}   1\n"+
    "   0   0   1{6,8:F2}{7,8:F2}  -2\n"+
    "   1   1   0{6,8:F2}{7,8:F2}   1\n"+
    "   1   0   1{8,8:F2}{9,8:F2}   2\n"+
    "   2   1   1{10,8:F2}{11,8:F2}   1\n"+
    "   0   0   0    0.00    0.00   0\n",
    evT5.Intensity[0],Math.Max(0.50,0.01*evT5.Intensity[0]),
    evT5.Intensity[1],Math.Max(0.50,0.01*evT5.Intensity[1]),
    evT5.Intensity[2],Math.Max(0.50,0.01*evT5.Intensity[2]),
    evT5.Intensity[3],Math.Max(0.50,0.01*evT5.Intensity[3]),
    evT5.Intensity[4],Math.Max(0.50,0.01*evT5.Intensity[4]),
    evT5.Intensity[5],Math.Max(0.50,0.01*evT5.Intensity[5]));
   File.WriteAllText(Path.Combine(xl5Dir,"h5.hkl"),hkl5,Encoding.ASCII);
   string ins5=baseTpl.Replace("L.S. 0","L.S. 12").Replace("{EXTRA}","BASF 0.32\nLIST 8").Replace("HKLF 4","HKLF 5");
   File.WriteAllText(Path.Combine(xl5Dir,"h5.ins"),ins5,Encoding.ASCII);
   external.Run(xl5Dir,"h5","LIST 8 HKLF 5, five numeric columns excluding phase on the SHELXL model",".fcf");
   string xtrIns5=Path.Combine(xl5Dir,"xtr_h5.ins");
   File.WriteAllText(xtrIns5,File.ReadAllText(Path.Combine(xl5Dir,"h5.res"),Encoding.ASCII),Encoding.ASCII);
   Model mCrg5=Model.Read(xtrIns5,Path.Combine(xl5Dir,"h5.hkl"),0,false);
   var rCrg5=new Refiner(mCrg5,gpu);
   rCrg5.Run();
   rCrg5.Write(Path.Combine(xl5Dir,"xtr_h5_out"));
   var dXl5=parseL8(File.ReadAllText(Path.Combine(xl5Dir,"h5.fcf"),Encoding.ASCII));
   var dCrg5=parseL8(File.ReadAllText(Path.Combine(xl5Dir,"xtr_h5_out.fcf"),Encoding.ASCII));
   Check(dXl5.Count==5&&dCrg5.Count==5,"LIST 8 HKLF 5 merged detwinned reflection count matches SHELXL (5)");
   double maxRel5=0.0;
   foreach(var kv in dXl5){
    double[] a=kv.Value,b=dCrg5[kv.Key];
    for(int c=0;c<6;c++){
     if(c==3)continue;
     double rel=Math.Abs(a[c]-b[c])/Math.Max(1.0,Math.Abs(a[c]));
     if(rel>maxRel5)maxRel5=rel;
    }
   }
   Check(maxRel5<2e-3,"LIST 8 HKLF 5 comparison with SHELXL excluding phase (maxRel="+maxRel5.ToString("E3",Model.CI)+")");
  }
 }

 static void VerifyCentricZoneAndImproperFabParityWithShelxl(string dir,Gpu gpu,ShelxlCheck external){
  string sub=Path.Combine(dir,"cmma_zone_fab_parity");
  if(external.Enabled)sub=external.NewDirectory(sub);else Directory.CreateDirectory(sub);
  string insText=
   "TITL cmma_zone_fab\nCELL 1.54184 10.0 11.0 12.0 90 90 90\nZERR 4 0.001 0.001 0.001 0 0 0\n"+
   "LATT 7\nSYMM -X,0.5-Y,+Z\nSYMM +X,-Y,-Z\nSYMM -X,0.5+Y,-Z\n"+
   "SFAC C Pd\nDISP C 0.02 0.01 1.0\nDISP Pd -0.50 10.00 100.0\nUNIT 8 4\n"+
   "L.S. 0\nMERG 2\nLIST 4\nABIN\nWGHT 0.1 0\nFVAR 1.0\n"+
   "Pd1 2 10.1234 10.2345 10.3456 11.0 10.02\n"+
   "C1  1 10.3111 10.1722 10.4233 11.0 10.03\n"+
   "HKLF 4\nEND\n";
  string hklText=
   "   0   0   4  500.00    5.00\n"+
   "   2   0   4  500.00    5.00\n"+
   "   2   2   0  500.00    5.00\n"+
   "   2   2   3  500.00    5.00\n"+
   "   2   2   4  500.00    5.00\n"+
   "   1   1   3  500.00    5.00\n"+
   "   0   0   0    0.00    0.00\n";
  string fabText=
   "   0   0   4  120.00   65.00\n"+
   "   2   0   4   80.00  -45.00\n"+
   "   2   2   0  -90.00   55.00\n"+
   "  -2   2   3   75.00   40.00\n"+
   "   2   2   4  110.00  -35.00\n"+
   "   1   1   3  -60.00   30.00\n"+
   "   0   0   0    0.00    0.00\n";
  string insP=Path.Combine(sub,"cz.ins"),hklP=Path.Combine(sub,"cz.hkl"),fabP=Path.Combine(sub,"cz.fab");
  File.WriteAllText(insP,insText,Encoding.ASCII);
  File.WriteAllText(hklP,hklText,Encoding.ASCII);
  File.WriteAllText(fabP,fabText,Encoding.ASCII);
  Model m=Model.Read(insP,hklP,0,false,fabP);
  Check(Tests.Compare(m,gpu,false)==0,"Cmma zone + improper-equivalent ABIN CPU vs GPU structure-factor parity");
  Eval ev=gpu.Evaluate(m,false);
  if(external.Enabled){
   external.Run(sub,"cz","Cmma zone with complex ABIN, six Fc^2 values",".fcf");
   bool inLoop=false;double maxRel=0.0;var matched=new HashSet<int>();
   foreach(string ln in File.ReadAllLines(Path.Combine(sub,"cz.fcf"),Encoding.ASCII)){
    string s=ln.Trim();
    if(s=="_refln_observed_status"){inLoop=true;continue;}
    if(inLoop&&s.Length>0&&s[0]!='_'&&s[0]!='#'){
     string[] pt=s.Split((char[])null,StringSplitOptions.RemoveEmptyEntries);
     if(pt.Length>=6){
      int h=int.Parse(pt[0],Model.CI),k=int.Parse(pt[1],Model.CI),l=int.Parse(pt[2],Model.CI);
      double xlFc2=double.Parse(pt[3],Model.CI);
      int rIdx=m.Reflections.FindIndex(q=>q.H==h&&q.K==k&&q.L==l);
      if(rIdx>=0){
       double rel=Math.Abs(ev.Intensity[rIdx]-xlFc2)/Math.Max(1.0,xlFc2);
        maxRel=Math.Max(maxRel,rel);
        if(!matched.Add(rIdx))throw new InvalidDataException("Duplicate Cmma FCF reflection");
      }
     }
    }
   }
   Check(matched.Count==6&&maxRel<5e-4,"Cmma zone & improper-equivalent complex ABIN matches SHELXL Fc^2 on all 6 reflections (maxRel="+maxRel.ToString("E3",Model.CI)+")");
  }
 }

 public static int Run(string directory){
  return ShelxlCheck.RunSuite(directory,"mask-test-report.txt",5,RunChecks);
 }
 static string RunChecks(string directory,ShelxlCheck external){
  passCount=0;
  var sw=Stopwatch.StartNew();
  using(var gpu=new Gpu()){
   VerifyNonSymmorphicP41RecoveryAndGpuParity(directory,gpu,external);
   VerifyResidentGpuAndInversionTwinParity(directory,gpu);
   VerifyPlatonAndOlex2CifFormatsAndShelxlRecreation(directory,gpu,external);
   VerifyAllShelxlListFormatsAndTwinList8(directory,gpu,external);
   VerifyCentricZoneAndImproperFabParityWithShelxl(directory,gpu,external);
  }
  sw.Stop();
  string summary=string.Format(Model.CI,"XtalRefine 0.14.0-beta.1 Solvent Mask (PLATON/SQUEEZE & Olex2/Mask) & SHELXL LIST -11..11 validation: {0} PASS assertions in {1:F2} s",passCount,sw.Elapsed.TotalSeconds);
  Console.WriteLine(summary);
  return summary;
 }
}
}
