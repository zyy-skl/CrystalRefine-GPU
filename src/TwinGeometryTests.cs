using System;
using System.IO;
using System.Linq;
using System.Text;
using System.Text.RegularExpressions;
using System.Diagnostics;
using System.Globalization;
using System.Collections.Generic;

namespace XtalRefine {
public static class TwinGeometryTests {
 static int passCount;
 static void Check(bool cond,string msg){
  if(!cond)throw new Exception("Twin/Geometry test failed: "+msg);
  passCount++;
  Console.WriteLine("PASS twin-geom: "+msg);
 }

 static void WriteLf(string path,string text){
  File.WriteAllText(path,text.Replace("\r\n","\n"),new UTF8Encoding(false));
 }

 static double RelL2(double[] a,double[] b){
  double num=0,den=0;
  for(int i=0;i<a.Length;i++){double d=a[i]-b[i];num+=d*d;den+=a[i]*a[i];}
  return Math.Sqrt(num/Math.Max(den,1e-30));
 }

 static void CheckShelxlEmbeddedRecreation(string cifPath,string workDir,string tag,double expectedR1,double tolR1,ShelxlCheck external){
  if(!external.Enabled)return;
  workDir=external.NewDirectory(workDir);
  string stem=Path.Combine(workDir,"recreate");
  File.Copy(cifPath,stem+".cif",true);
  // Extract _shelx_res_file and _shelx_hkl_file directly as checkCIF 995 does, and run shelxl
  string raw=File.ReadAllText(cifPath).Replace("\r\n","\n");
  Match mRes=Regex.Match(raw,@"_shelx_res_file\n;\n(.*?)\n;\n_shelx_res_checksum\s+(\d+)",RegexOptions.Singleline);
  Match mHkl=Regex.Match(raw,@"_shelx_hkl_file\n;\n(.*?)\n;\n_shelx_hkl_checksum\s+(\d+)",RegexOptions.Singleline);
  Check(mRes.Success&&mHkl.Success,tag+": CIF contains valid _shelx_res_file and _shelx_hkl_file blocks");
  int csRes=CifOutput.ShelxChecksum(mRes.Groups[1].Value);
  int csHkl=CifOutput.ShelxChecksum(mHkl.Groups[1].Value);
  Check(csRes==int.Parse(mRes.Groups[2].Value,Model.CI)&&csHkl==int.Parse(mHkl.Groups[2].Value,Model.CI),tag+": embedded RES/HKL SHELX checksums match");
  // Set L.S. 0 (remove ACTA for L.S. 0 single-point FCF recreation in SHELXL)
  string res0=Regex.Replace(mRes.Groups[1].Value,@"(?m)^ACTA\b.*$","");
  res0=Regex.Replace(res0,@"(?m)^L\.S\.\s+\d+","L.S. 0\nLIST 4");
  WriteLf(stem+".ins",res0+"\n");
  WriteLf(stem+".hkl",mHkl.Groups[1].Value+"\n");
  external.Run(workDir,"recreate",tag+", LIST 4 FCF recreation and R1(all)",".fcf");
  Check(Regex.IsMatch(File.ReadAllText(stem+".fcf"),@"_shelx_refln_list_code\s+4\b"),
    tag+": SHELXL recreated LIST 4 FCF from embedded RES and HKL");
  string lst=File.ReadAllText(stem+".lst");
  Match mR1=Regex.Match(lst,@"R1\s*=\s*([0-9.]+)\s+for\s+\d+\s+Fo\s*>\s*4sig\(Fo\)\s+and\s+([0-9.]+)\s+for\s+all");
  Check(mR1.Success,tag+": SHELXL .lst reports R1");
  double shxR1=double.Parse(mR1.Groups[2].Value,Model.CI);
  Check(Math.Abs(shxR1-expectedR1)<=tolR1,tag+": SHELXL R1="+shxR1.ToString("F4",Model.CI)+" agrees with XtalRefine R1="+expectedR1.ToString("F4",Model.CI));
 }

 // 1. 3-domain rotational TWIN (>100 parameters for Resident GPU path) + EXTI + ABIN solvent mask
 static void TestThreeDomainResidentTwinWithExtiAndAbin(string root,Gpu gpu){
  string dir=Path.Combine(root,"01_twin3_resident_exti_abin");
  Directory.CreateDirectory(dir);
  // 13 anisotropic atoms in P 1 (3 fixed origin coords + 12*9 + 6 + 1 scale + 1 EXTI + 2 BASF = 118 independent parameters >= 96!)
  var sbTruth=new StringBuilder();
  var sbPert=new StringBuilder();
  string hdr="TITL 3-domain rotational twin + EXTI + ABIN\nCELL 0.71073 10.200 10.200 11.400 90 90 120\nZERR 1 0.001 0.001 0.002 0 0 0\nLATT -1\nSFAC C N O S\nUNIT 9 2 1 1\nWGHT 0.01 0\nEXTI 0.018\nABIN\nTWIN 0 -1 0 1 -1 0 0 0 1 3\nBASF 0.24 0.17\nACTA\nFVAR 1.12\n";
  sbTruth.Append(hdr).Append("L.S. 0\n");
  sbPert.Append(hdr.Replace("EXTI 0.018","EXTI 0.005").Replace("BASF 0.24 0.17","BASF 0.12 0.10").Replace("FVAR 1.12","FVAR 1.03")).Append("L.S. 18\n");
  string[] names={"S1","O1","N1","N2","C1","C2","C3","C4","C5","C6","C7","C8","C9"};
  int[] sfac={4,3,2,2,1,1,1,1,1,1,1,1,1};
  for(int i=0;i<13;i++){
   double x=0.11+0.063*i+0.021*Math.Sin(i*1.3);
   double y=0.17+0.057*i+0.024*Math.Cos(i*1.1);
   double z=0.09+0.068*i+0.019*Math.Sin(i*0.9+0.4);
   double u11=0.022+0.001*(i%4),u22=0.024+0.001*(i%3),u33=0.021+0.001*(i%5);
   sbTruth.AppendFormat(Model.CI,"{0} {1} {2:F6} {3:F6} {4:F6} 11 {5:F5} {6:F5} {7:F5} 0.0008 -0.0005 0.0090\n",names[i],sfac[i],x,y,z,u11,u22,u33);
   double dx=i==0?0.0:(0.0025*((i%2==0)?1:-1));
   double dy=i==0?0.0:(-0.0020*((i%3==0)?1:-1));
   double dz=i==0?0.0:(0.0022*((i%2==0)?-1:1));
   sbPert.AppendFormat(Model.CI,"{0} {1} {2:F6} {3:F6} {4:F6} 11 {5:F5} {6:F5} {7:F5} 0.0005 -0.0003 0.0085\n",names[i],sfac[i],x+dx,y+dy,z+dz,u11+0.0015,u22-0.001,u33+0.001);
  }
  sbTruth.Append("HKLF 4\nEND\n");
  sbPert.Append("HKLF 4\nEND\n");

  // Build reflection grid + .fab file covering all 3 twin-rotated indices!
  var hkl=new StringBuilder();
  var fabSet=new Dictionary<string,int[]>(StringComparer.Ordinal);
  int[,] rMat={{0,-1,0},{1,-1,0},{0,0,1}};
  for(int h=-5;h<=5;h++)for(int k=-5;k<=5;k++)for(int l=-5;l<=5;l++){
   if(h==0&&k==0&&l==0)continue;
   if(h*h+k*k+h*k+l*l>30)continue;
   hkl.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}\n",h,k,l,100.0,1.0);
   int ch=h,ck=k,cl=l;
   for(int c=0;c<3;c++){
    string key=ch+","+ck+","+cl;
    if(!fabSet.ContainsKey(key))fabSet[key]=new[]{ch,ck,cl};
    int nh=rMat[0,0]*ch+rMat[0,1]*ck+rMat[0,2]*cl;
    int nk=rMat[1,0]*ch+rMat[1,1]*ck+rMat[1,2]*cl;
    int nl=rMat[2,0]*ch+rMat[2,1]*ck+rMat[2,2]*cl;
    ch=nh;ck=nk;cl=nl;
   }
  }
  hkl.Append("   0   0   0    0.00    0.00\n");
  var fab=new StringBuilder();
  foreach(var kv in fabSet.Values){
   double a=2.5*Math.Cos(0.4*kv[0]+0.3*kv[1]+0.2*kv[2]);
   double b=1.8*Math.Sin(0.3*kv[0]-0.2*kv[1]+0.5*kv[2]);
   fab.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,10:F2}{4,10:F2}\n",kv[0],kv[1],kv[2],a,b);
  }
  fab.Append("   0   0   0      0.00      0.00\n");
  string truthStem=Path.Combine(dir,"truth");
  WriteLf(truthStem+".ins",sbTruth.ToString());
  WriteLf(truthStem+".hkl",hkl.ToString());
  WriteLf(truthStem+".fab",fab.ToString());

  Model truth=Model.Read(truthStem+".ins",truthStem+".hkl",0,false);
  Check(truth.Parameters.Count>=110,"3-domain twin model has "+truth.Parameters.Count+" parameters (>=96 Resident GPU path)");
  Tests.Compare(truth,gpu,true);

  Eval truthEval=gpu.Evaluate(truth,false);
  hkl.Clear();
  for(int i=0;i<truth.Reflections.Count;i++){
   Reflection q=truth.Reflections[i];
   double sig=Math.Max(0.25,0.01*truthEval.Intensity[i]);
   hkl.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,12:F4}{4,10:F4}\n",q.H,q.K,q.L,truthEval.Intensity[i],sig);
  }
  hkl.Append("   0   0   0    0.00    0.00\n");

  string gpuStem=Path.Combine(dir,"pert_gpu"),cpuStem=Path.Combine(dir,"pert_cpu");
  WriteLf(gpuStem+".ins",sbPert.ToString());WriteLf(gpuStem+".hkl",hkl.ToString());WriteLf(gpuStem+".fab",fab.ToString());
  WriteLf(cpuStem+".ins",sbPert.ToString());WriteLf(cpuStem+".hkl",hkl.ToString());WriteLf(cpuStem+".fab",fab.ToString());

  Model mGpu=Model.Read(gpuStem+".ins",gpuStem+".hkl",18,false);
  Tests.Compare(mGpu,gpu,true);
  var rGpu=new Refiner(mGpu,gpu);rGpu.Run();rGpu.Write(gpuStem+"_out");

  Model mCpu=Model.Read(cpuStem+".ins",cpuStem+".hkl",18,false);
  var rCpu=new Refiner(mCpu,null);rCpu.Run();rCpu.Write(cpuStem+"_out");

  Check(rGpu.FinalStats.R1<1e-6,"Resident GPU 3-domain TWIN+EXTI+ABIN converges to R1="+rGpu.FinalStats.R1.ToString("E3",Model.CI));
  double paramDiff=RelL2(mCpu.Parameters.Select(x=>x.Value).ToArray(),mGpu.Parameters.Select(x=>x.Value).ToArray());
  double suDiff=RelL2(rCpu.StandardUncertainties,rGpu.StandardUncertainties);
  Check(paramDiff<1e-8&&suDiff<1e-7,"Resident GPU vs CPU 118-param multi-twin parameter relL2="+paramDiff.ToString("E3",Model.CI)+", s.u. relL2="+suDiff.ToString("E3",Model.CI));
  double b1=mGpu.Parameters[mGpu.BasfParameterIndices[0]].Value;
  double b2=mGpu.Parameters[mGpu.BasfParameterIndices[1]].Value;
  double ext=mGpu.Parameters[mGpu.ExtinctionIndex].Value;
  Check(Math.Abs(b1-0.24)<1e-4&&Math.Abs(b2-0.17)<1e-4&&Math.Abs(ext-0.018)<1e-4,"Recovered BASF=(0.24, 0.17) and EXTI=0.018 accurately");

  Model rt=Model.Read(gpuStem+"_out.res",gpuStem+".hkl",0,false,gpuStem+".fab");
  Check(rt.IsMultiDomainTwin&&rt.TwinComponentCount==3&&Math.Abs(rt.Parameters[rt.BasfParameterIndices[0]].Value-b1)<1e-11,"3-domain TWIN/BASF round-trips through .res");
  string cifTxt=File.ReadAllText(gpuStem+"_out.cif");
  Check(cifTxt.Contains("_xtalrefine_twin_details")&&cifTxt.Contains("Refined as a 3-component twin"),"CIF records 3-component twin details");
 }

 // 2. Pseudo-merohedral non-orthogonal TWIN (1 0 0.5 0 -1 0 0 0 -1) and optional FCF recreation
 static void TestPseudoMerohedralAndCompositeInversionTwin(string root,Gpu gpu,ShelxlCheck external){
  string dir=Path.Combine(root,"02_pseudo_and_neg4");
  Directory.CreateDirectory(dir);

  // 2A: Pseudo-merohedral twin
  string pmIns="TITL Pseudo-merohedral twin\nCELL 0.71073 7.800 8.900 12.100 90 102.31 90\nZERR 2 0.001 0.001 0.002 0 0.01 0\nLATT 1\nSYMM -X, 0.5+Y, 0.5-Z\nSFAC C O Cl\nUNIT 8 4 4\nL.S. 12\nWGHT 0.01 0\nTWIN 1 0 0.5 0 -1 0 0 0 -1 2\nBASF 0.33\nACTA\nFVAR 1.0\nCl1 3 0.1450 0.2150 0.1180 11 0.025\nO1  2 0.2850 0.3420 0.2140 11 0.028\nC1  1 0.3620 0.1920 0.3120 11 0.030\nC2  1 0.4580 0.2780 0.4080 11 0.032\nHKLF 4\nEND\n";
  var hkl=new StringBuilder();
  for(int h=-4;h<=4;h++)for(int k=0;k<=4;k++)for(int l=0;l<=5;l++){
   if(h==0&&k==0&&l==0)continue;
   if(h==0&&l==0&&(k%2!=0))continue;
   if(k==0&&(l%2!=0))continue;
   hkl.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}\n",h,k,l,100.0,1.0);
  }
  hkl.Append("   0   0   0    0.00    0.00\n");
  string pmTruthStem=Path.Combine(dir,"pm_truth");
  WriteLf(pmTruthStem+".ins",pmIns.Replace("L.S. 12","L.S. 0"));
  WriteLf(pmTruthStem+".hkl",hkl.ToString());
  Model pmTruth=Model.Read(pmTruthStem+".ins",pmTruthStem+".hkl",0,false);
  Check(pmTruth.SubReflections.Length==2*pmTruth.Reflections.Count,"primitive half-index TWIN retains both domains");
  var centred=new Model{TwinLattice=7};int zh,zk,zl;
  var primitiveOverlap=new Model{TwinLattice=1};
  Check(!primitiveOverlap.TwinIndex(new[]{0.0,3,0,1.0/3,0,0,0,0,-1},1,0,0,out zh,out zk,out zl),"fractional twin cannot inject direct beam");
  Check(primitiveOverlap.TwinIndex(new[]{0.0,3,0,1.0/3,0,0,0,0,-1},3,0,0,out zh,out zk,out zl)&&zk==1,"integral nonzero secondary survives");
  double[] probe={1,0,0.90,0,-1,0,0,0,-1};
  Check(!centred.TwinIndex(probe,2,2,4,out zh,out zk,out zl)&&centred.TwinIndex(probe,2,2,2,out zh,out zk,out zl),"C-centred fractional domain overlap window");
  Check(centred.TwinIndex(new double[]{-1,0,0,0,-1,0,0.775,0,1},2,2,1,out zh,out zk,out zl),"C centring does not limit l");
  Tests.Compare(pmTruth,gpu,true);
  Eval pmEv=gpu.Evaluate(pmTruth,false);
  hkl.Clear();
  for(int i=0;i<pmTruth.Reflections.Count;i++){
   Reflection q=pmTruth.Reflections[i];
   double fo2=Math.Round(pmEv.Intensity[i],2);
   double sig=Math.Round(Math.Max(0.10,0.015*fo2),2);
   if(fo2>99999.0){fo2=99999.0;sig=999.0;}
   hkl.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}\n",q.H,q.K,q.L,fo2,sig);
  }
  hkl.Append("   0   0   0    0.00    0.00\n");
  string pmStem=Path.Combine(dir,"pm_fit");
  WriteLf(pmStem+".ins",pmIns.Replace("BASF 0.33","BASF 0.14").Replace("0.1450","0.1480").Replace("0.3620","0.3590"));
  WriteLf(pmStem+".hkl",hkl.ToString());
  Model pmFit=Model.Read(pmStem+".ins",pmStem+".hkl",12,false);
  var rPm=new Refiner(pmFit,gpu);rPm.Run();rPm.Write(pmStem+"_out");
  Check(rPm.FinalStats.R1<0.002&&Math.Abs(pmFit.Parameters[pmFit.BasfParameterIndices[0]].Value-0.33)<0.002,"Pseudo-merohedral TWIN recovers BASF=0.33 and converges to R1="+rPm.FinalStats.R1.ToString("F6",Model.CI));
  CheckShelxlEmbeddedRecreation(pmStem+"_out.cif",Path.Combine(dir,"pm_shx_recreate"),"Pseudo-merohedral TWIN",rPm.FinalStats.R1,0.002,external);

  // 2B: 4-component composite rotation + inversion TWIN (N = -4) in non-centrosymmetric P 41 with Br anomalous scatterer
  string neg4Ins="TITL Composite 4-component twin N=-4\nCELL 0.71073 7.600 7.600 10.400 90 90 90\nZERR 4 0.001 0.001 0.002 0 0 0\nLATT -1\nSYMM -Y, X, 0.25+Z\nSYMM -X, -Y, 0.5+Z\nSYMM Y, -X, 0.75+Z\nSFAC C O Br\nUNIT 8 4 4\nL.S. 14\nWGHT 0.01 0\nMERG 0\nTWIN 0 1 0 1 0 0 0 0 -1 -4\nBASF 0.18 0.22 0.14\nACTA\nFVAR 1.0\nBr1 3 0.1820 0.2940 0.1000 11 0.022\nO1  2 0.3410 0.1680 0.2140 11 0.026\nC1  1 0.2650 0.4320 0.2890 11 0.029\nC2  1 0.4180 0.3710 0.3720 11 0.031\nHKLF 4\nEND\n";
  hkl.Clear();
  for(int h=-4;h<=4;h++)for(int k=-4;k<=4;k++)for(int l=-4;l<=4;l++){
   if(h==0&&k==0&&l==0)continue;
   if(h==0&&k==0&&(l%4!=0))continue;
   if(h*h+k*k+l*l>22)continue;
   hkl.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}\n",h,k,l,100.0,1.0);
  }
  hkl.Append("   0   0   0    0.00    0.00\n");
  string n4TruthStem=Path.Combine(dir,"n4_truth");
  WriteLf(n4TruthStem+".ins",neg4Ins.Replace("L.S. 14","L.S. 0"));
  WriteLf(n4TruthStem+".hkl",hkl.ToString());
  Model n4Truth=Model.Read(n4TruthStem+".ins",n4TruthStem+".hkl",0,false);
  Tests.Compare(n4Truth,gpu,true);
  Eval n4Ev=gpu.Evaluate(n4Truth,false);
  hkl.Clear();
  for(int i=0;i<n4Truth.Reflections.Count;i++){
   Reflection q=n4Truth.Reflections[i];
   double fo2=Math.Round(n4Ev.Intensity[i],2);
   double sig=Math.Round(Math.Max(0.15,0.01*fo2),2);
   if(fo2>99999.0){fo2=99999.0;sig=999.0;}
   hkl.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}\n",q.H,q.K,q.L,fo2,sig);
  }
  hkl.Append("   0   0   0    0.00    0.00\n");
  string n4Stem=Path.Combine(dir,"n4_fit");
  WriteLf(n4Stem+".ins",neg4Ins.Replace("BASF 0.18 0.22 0.14","BASF 0.10 0.10 0.10").Replace("0.1820","0.1850"));
  WriteLf(n4Stem+".hkl",hkl.ToString());
  Model n4Fit=Model.Read(n4Stem+".ins",n4Stem+".hkl",14,false);
  var rN4=new Refiner(n4Fit,gpu);rN4.Run();rN4.Write(n4Stem+"_out");
  double k2=n4Fit.Parameters[n4Fit.BasfParameterIndices[0]].Value;
  double k3=n4Fit.Parameters[n4Fit.BasfParameterIndices[1]].Value;
  double k4=n4Fit.Parameters[n4Fit.BasfParameterIndices[2]].Value;
  Check(Math.Abs(k2-0.18)<0.01&&Math.Abs(k3-0.22)<0.01&&Math.Abs(k4-0.14)<0.01,"Composite TWIN N=-4 recovers all 3 BASF fractions");
  Check(rN4.Absolute!=null&&rN4.Absolute.HasFlack&&Math.Abs(rN4.Absolute.Flack-(k3+k4))<1e-12&&rN4.Absolute.FlackSu>0.0,"Composite TWIN N=-4 computes inverted-hand Flack sum (k3+k4) and positive full-covariance s.u.");
  Check(!rN4.Absolute.HasHooft,"Single-crystal Hooft y is suppressed on overlapped 4-component twin");
  CheckShelxlEmbeddedRecreation(n4Stem+"_out.cif",Path.Combine(dir,"n4_shx_recreate"),"Composite TWIN N=-4",rN4.FinalStats.R1,0.003,external);
 }

 // 3. 3-domain HKLF 5 overlap clusters + EXTI + detwinned difference Fourier map + SHELXL embedded recreation
 static void TestHklf5ThreeDomainOverlaps(string root,Gpu gpu,ShelxlCheck external){
  string dir=Path.Combine(root,"03_hklf5_overlaps");
  Directory.CreateDirectory(dir);
  string singleIns="TITL HKLF5 seed\nCELL 0.71073 8.200 9.100 10.500 90 97.40 90\nZERR 2 0.001 0.001 0.002 0 0.01 0\nLATT 1\nSYMM -X, 0.5+Y, 0.5-Z\nSFAC C N O S\nUNIT 8 2 2 2\nL.S. 0\nEXTI 0.012\nWGHT 0.01 0\nFVAR 1.0\nS1 4 0.1520 0.2240 0.1340 11 0.023\nO1 3 0.2780 0.3310 0.2150 11 0.027\nN1 2 0.3410 0.1680 0.3240 11 0.028\nC1 1 0.4320 0.2580 0.4120 11 0.030\nC2 1 0.2140 0.4120 0.3680 11 0.032\nHKLF 4\nEND\n";

  // Generate candidate reflection pool and evaluate exact single-domain extinguished intensities
  var pool=new List<int[]>();
  var rawHkl4=new StringBuilder();
  for(int h=-4;h<=4;h++)for(int k=0;k<=4;k++)for(int l=0;l<=5;l++){
   if(h==0&&k==0&&l==0)continue;
   if(h==0&&l==0&&(k%2!=0))continue;
   if(k==0&&(l%2!=0))continue;
   pool.Add(new[]{h,k,l});
   rawHkl4.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}\n",h,k,l,100.0,1.0);
  }
  rawHkl4.Append("   0   0   0    0.00    0.00\n");
  string seedStem=Path.Combine(dir,"seed");
  WriteLf(seedStem+".ins",singleIns.Replace("EXTI 0.012","").Replace("L.S. 0","L.S. 0\nMERG 0"));
  WriteLf(seedStem+".hkl",rawHkl4.ToString());
  Model seed=Model.Read(seedStem+".ins",seedStem+".hkl",0,false);
  Eval singleEv=Calculation.CpuSingle(seed,false);

  // True 3-domain weights: w1 = 0.53, w2 = 0.28, w3 = 0.19, EXTI = 0.012 (combined twin extinction at terminating observation g_obs!)
  double w1=0.53,w2=0.28,w3=0.19,trueExti=0.012;
  var hkl5=new StringBuilder();
  int nObs=seed.Reflections.Count;
  for(int i=0;i<nObs;i++){
   Reflection q0=seed.Reflections[i];
   int mod=i%4;
   if(mod==0){
    double uf2=w1*singleEv.Intensity[i];
    double fc2=Math.Round(uf2/Math.Sqrt(1.0+q0.ExtinctionG*trueExti*uf2),2);
    double sig=Math.Round(Math.Max(0.10,0.01*fc2),2);
    hkl5.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}{5,4}\n",q0.H,q0.K,q0.L,fc2,sig,1);
   }else if(mod==1){
    int j2=(i+7)%nObs;Reflection q2=seed.Reflections[j2];
    double uf2=w2*singleEv.Intensity[j2]+w1*singleEv.Intensity[i];
    double fc2=Math.Round(uf2/Math.Sqrt(1.0+q0.ExtinctionG*trueExti*uf2),2);
    double sig=Math.Round(Math.Max(0.10,0.01*fc2),2);
    hkl5.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}{5,4}\n",q2.H,q2.K,q2.L,fc2,sig,-2);
    hkl5.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}{5,4}\n",q0.H,q0.K,q0.L,fc2,sig,1);
   }else if(mod==2){
    int j2=(i+11)%nObs,j3=(i+19)%nObs;
    Reflection q2=seed.Reflections[j2],q3=seed.Reflections[j3];
    double uf2=w1*singleEv.Intensity[i]+w3*singleEv.Intensity[j3]+w2*singleEv.Intensity[j2];
    double fc2=Math.Round(uf2/Math.Sqrt(1.0+q2.ExtinctionG*trueExti*uf2),2);
    double sig=Math.Round(Math.Max(0.10,0.01*fc2),2);
    hkl5.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}{5,4}\n",q0.H,q0.K,q0.L,fc2,sig,-1);
    hkl5.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}{5,4}\n",q3.H,q3.K,q3.L,fc2,sig,-3);
    hkl5.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}{5,4}\n",q2.H,q2.K,q2.L,fc2,sig,2);
   }else{
    double uf2=w3*singleEv.Intensity[i];
    double fc2=Math.Round(uf2/Math.Sqrt(1.0+q0.ExtinctionG*trueExti*uf2),2);
    double sig=Math.Round(Math.Max(0.10,0.01*fc2),2);
    hkl5.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}{5,4}\n",q0.H,q0.K,q0.L,fc2,sig,3);
   }
  }
  hkl5.Append("   0   0   0    0.00    0.00   0\n");

  string h5Ins="TITL HKLF5 3-domain refinement\nCELL 0.71073 8.200 9.100 10.500 90 97.40 90\nZERR 2 0.001 0.001 0.002 0 0.01 0\nLATT 1\nSYMM -X, 0.5+Y, 0.5-Z\nSFAC C N O S\nUNIT 8 2 2 2\nL.S. 16\nEXTI 0.003\nWGHT 0.01 0\nBASF 0.15 0.12\nACTA\nFVAR 0.94\nS1 4 0.1550 0.2210 0.1360 11 0.025\nO1 3 0.2750 0.3340 0.2130 11 0.026\nN1 2 0.3430 0.1650 0.3260 11 0.029\nC1 1 0.4290 0.2610 0.4100 11 0.031\nC2 1 0.2160 0.4090 0.3700 11 0.030\nHKLF 5\nEND\n";
  string gStem=Path.Combine(dir,"h5_gpu"),cStem=Path.Combine(dir,"h5_cpu");
  WriteLf(gStem+".ins",h5Ins);WriteLf(gStem+".hkl",hkl5.ToString());
  WriteLf(cStem+".ins",h5Ins);WriteLf(cStem+".hkl",hkl5.ToString());

  Model mG=Model.Read(gStem+".ins",gStem+".hkl",16,false);
  Check(mG.IsHklf5&&mG.Merge==0&&mG.TwinComponentCount==3&&mG.Reflections.Count==nObs,"HKLF 5 forces MERG 0 and assembles "+nObs+" clusters across "+mG.SubReflections.Length+" sub-reflections");
  Tests.Compare(mG,gpu,true);

  var rG=new Refiner(mG,gpu);rG.Run();rG.Write(gStem+"_out");
  Model mC=Model.Read(cStem+".ins",cStem+".hkl",16,false);
  var rC=new Refiner(mC,null);rC.Run();rC.Write(cStem+"_out");

  double b1=mG.Parameters[mG.BasfParameterIndices[0]].Value;
  double b2=mG.Parameters[mG.BasfParameterIndices[1]].Value;
  double ext=mG.Parameters[mG.ExtinctionIndex].Value;
  Check(rG.FinalStats.R1<0.002&&Math.Abs(b1-0.28)<0.002&&Math.Abs(b2-0.19)<0.002&&Math.Abs(ext-0.012)<0.001,"HKLF 5 recovers BASF=(0.28, 0.19) and EXTI=0.012 on GPU");
  Check(RelL2(mC.Parameters.Select(x=>x.Value).ToArray(),mG.Parameters.Select(x=>x.Value).ToArray())<1e-8,"HKLF 5 GPU vs CPU refined parameter parity");
  Check(rG.Map!=null&&Math.Abs(rG.Map.Maximum)<0.08&&Math.Abs(rG.Map.Minimum)<0.08,"HKLF 5 detwinned difference Fourier map has near-zero residual peaks ("+rG.Map.Maximum.ToString("F4",Model.CI)+" e/A^3)");

  CifReflectionStatistics stats=CifReflectionStatistics.Calculate(mG);
  Check(stats.Details.Contains("twin component 1 only")&&stats.LaueMax>0.0&&stats.LaueMax<=1.0,"HKLF 5 CifReflectionStatistics evaluates domain-1 completeness");
  Model rt5=Model.Read(gStem+"_out.res",gStem+".hkl",0,false);
  Check(rt5.IsHklf5&&rt5.TwinComponentCount==3,"HKLF 5 round-trips cleanly through .res");
  CheckShelxlEmbeddedRecreation(gStem+"_out.cif",Path.Combine(dir,"h5_shx_recreate"),"HKLF 5 3-domain",rG.FinalStats.R1,0.002,external);
 }

 // 4. HTAB (riding vs freely refined H + EQIV), CONF (IUPAC signs + Blondel-Karplus FD gradient + ZERR cell s.u.), MPLA (plane eq, deviations, dihedral angle)
 static void TestGeometryTablesAndCifLoops(string root,Gpu gpu){
  string dir=Path.Combine(root,"04_geom_tables");
  Directory.CreateDirectory(dir);
  string seedIns="TITL Geom tables test\nCELL 0.71073 8.100 9.200 10.300 90 98.50 90\nZERR 4 0.002 0.003 0.004 0 0.02 0\nLATT 1\nSYMM -X, 0.5+Y, 0.5-Z\nSFAC C N O H\nUNIT 12 4 4 8\nL.S. 0\nWGHT 0.01 0\nFVAR 1.0\nO1  3  0.1200  0.2100  0.3400  11.0  0.030\nAFIX 83\nH1  4  0.1750  0.2580  0.3910  11.0 -1.50\nAFIX 0\nC1  1  0.2200  0.1600  0.2500  11.0  0.032\nC2  1  0.3600  0.2600  0.2450  11.0  0.034\nC3  1  0.4250  0.3550  0.3350  11.0  0.035\nN1  2 -0.2500 -0.1850  0.0350  11.0  0.031\nH2  4 -0.1850 -0.1350  0.0050  11.0  0.040\nHKLF 4\nEND\n";
  var hkl=new StringBuilder();
  for(int h=-5;h<=5;h++)for(int k=0;k<=5;k++)for(int l=0;l<=6;l++){
   if(h==0&&k==0&&l==0)continue;
   if(h==0&&l==0&&(k%2!=0))continue;
   if(k==0&&(l%2!=0))continue;
   hkl.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,8:F2}{4,8:F2}\n",h,k,l,100.0,1.0);
  }
  hkl.Append("   0   0   0    0.00    0.00\n");
  string sStem=Path.Combine(dir,"seed");
  WriteLf(sStem+".ins",seedIns);WriteLf(sStem+".hkl",hkl.ToString());
  Model seed=Model.Read(sStem+".ins",sStem+".hkl",0,false);
  Eval ev=gpu.Evaluate(seed,false);
  hkl.Clear();
  for(int i=0;i<seed.Reflections.Count;i++){
   Reflection q=seed.Reflections[i];
   double fc2=ev.Intensity[i],sig=Math.Max(0.20,0.015*fc2);
   double fo2=Math.Max(0.05,fc2+0.30*sig*Math.Sin(1.7*(i+1)));
   hkl.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}{3,10:F3}{4,10:F3}\n",q.H,q.K,q.L,fo2,sig);
  }
  hkl.Append("   0   0   0    0.00    0.00\n");

  // Add explicit HTAB for riding H (O1 -> N1_$1) AND freely refined H2 (N1 -> O1_$2 where $2 = -x, -0.5+y, 0.5-z maps O1=(0.12,0.21,0.34) -> (-0.12,-0.29,0.16) near H2=(-0.185,-0.135,0.005)!)
  string gIns="TITL Geom tables refine\nCELL 0.71073 8.100 9.200 10.300 90 98.50 90\nZERR 4 0.002 0.003 0.004 0 0.02 0\nLATT 1\nSYMM -X, 0.5+Y, 0.5-Z\nSFAC C N O H\nUNIT 12 4 4 8\nL.S. 8\nWGHT 0.01 0\nACTA\nEQIV $1 -x, 0.5+y, 0.5-z\nEQIV $2 -x, -0.5+y, 0.5-z\nCONF\nCONF N1_$1 O1 C1 C2\nHTAB\nHTAB O1 N1_$1\nHTAB N1 O1_$2\nMPLA 3 C1 C2 C3 O1 N1\nMPLA O1 C1 C2 C3\nFVAR 1.0\nO1  3  0.1200  0.2100  0.3400  11.0  0.030\nAFIX 83\nH1  4  0.1750  0.2580  0.3910  11.0 -1.50\nAFIX 0\nC1  1  0.2200  0.1600  0.2500  11.0  0.032\nC2  1  0.3600  0.2600  0.2450  11.0  0.034\nC3  1  0.4250  0.3550  0.3350  11.0  0.035\nN1  2 -0.2500 -0.1850  0.0350  11.0  0.031\nH2  4 -0.1850 -0.1350  0.0050  11.0  0.040\nHKLF 4\nEND\n";
  string gStem=Path.Combine(dir,"geom");
  WriteLf(gStem+".ins",gIns);WriteLf(gStem+".hkl",hkl.ToString());
  Model gm=Model.Read(gStem+".ins",gStem+".hkl",8,false);
  var gr=new Refiner(gm,gpu);gr.Run();gr.Write(gStem+"_out");

  GeometryAnalysisResult ga=gr.GeometryAnalysis;
  Check(ga!=null&&ga.Torsions.Count==2,"CONF produced 2 torsions (1 auto + 1 explicit EQIV 4-tuple)");
  TorsionTableEntry tAuto=ga.Torsions.First(x=>x.Label1=="O1"&&x.Label4=="C3");
  TorsionTableEntry tEqiv=ga.Torsions.First(x=>x.Label1=="N1"&&x.Sym1=="2_555");
  Check(tAuto.Angle>20.0&&tAuto.Angle<25.0&&tAuto.AngleSu>0.0,"Auto torsion O1-C1-C2-C3 has IUPAC angle +"+tAuto.Angle.ToString("F2",Model.CI)+" and positive s.u.");
  Check(tEqiv.Angle<-25.0&&tEqiv.Angle>-32.0&&tEqiv.AngleSu>0.0,"Explicit EQIV torsion N1_$1-O1-C1-C2 has IUPAC angle "+tEqiv.Angle.ToString("F2",Model.CI)+" and symmetry 2_555");

  // Verify IUPAC torsion sign inverts under spatial inversion (-x, -y, -z)
  string invIns=Regex.Replace(gIns,@"(?m)^(O1|H1|C1|C2|C3|N1|H2)\s+(\d+)\s+([+-]?[0-9.]+)\s+([+-]?[0-9.]+)\s+([+-]?[0-9.]+)",
   m=>{
    double x=-double.Parse(m.Groups[3].Value,Model.CI);
    double y=-double.Parse(m.Groups[4].Value,Model.CI);
    double z=-double.Parse(m.Groups[5].Value,Model.CI);
    return string.Format(Model.CI,"{0} {1} {2:F6} {3:F6} {4:F6}",m.Groups[1].Value,m.Groups[2].Value,x,y,z);
   }).Replace("L.S. 8","L.S. 0").Replace("CONF N1_$1 O1 C1 C2","").Replace("HTAB O1 N1_$1","").Replace("HTAB N1 O1_$2","");
  string invStem=Path.Combine(dir,"geom_inv");
  WriteLf(invStem+".ins",invIns);WriteLf(invStem+".hkl",hkl.ToString());
  Model invM=Model.Read(invStem+".ins",invStem+".hkl",0,false);
  var invR=new Refiner(invM,gpu){GenerateMap=false};invR.Run();
  TorsionTableEntry tInv=invR.GeometryAnalysis.Torsions.First(x=>x.Label1=="O1"&&x.Label4=="C3");
  Check(tInv.Angle<-20.0&&tInv.Angle>-25.0,"Inverting structure flips IUPAC torsion sign to "+tInv.Angle.ToString("F2",Model.CI));

  // Verify HTAB s.u. rules: riding H1 has DistanceDHSu==0, DistanceHASu==0, AngleDHASu==0, DistanceDASu>0; freely refined H2 has ALL FOUR s.u.s > 0!
  HbondTableEntry hbRide=ga.HydrogenBonds.FirstOrDefault(x=>x.DonorLabel=="O1"&&x.HydrogenLabel=="H1");
  HbondTableEntry hbFree=ga.HydrogenBonds.FirstOrDefault(x=>x.DonorLabel=="N1"&&x.HydrogenLabel=="H2");
  Check(hbRide!=null&&hbRide.HydrogenRidingOrFixed&&hbRide.DistanceDHSu==0.0&&hbRide.DistanceHASu==0.0&&hbRide.AngleDHASu==0.0&&hbRide.DistanceDASu>0.0&&hbRide.AcceptorSymCode=="2_555",
   "Riding H1 omits s.u. on D-H/H...A/<(DHA) and propagates full covariance+cell s.u. on D...A (2_555)");
  Check(hbFree!=null&&!hbFree.HydrogenRidingOrFixed&&hbFree.DistanceDHSu>0.0&&hbFree.DistanceHASu>0.0&&hbFree.AngleDHASu>0.0&&hbFree.DistanceDASu>0.0,
   "Freely refined H2 propagates full covariance+cell s.u. on all four D-H, H...A, D...A and <(DHA)");
  Check(ga.HydrogenBonds.Count(x=>x.DonorLabel=="O1"&&x.HydrogenLabel=="H1"&&x.AcceptorSymCode=="2_555")==1,
   "Explicit HTAB + bare HTAB deduplicates identical hydrogen bond");

  // Verify MPLA normalization m^T G^-1 m == 1, fitted deviation sum == 0, dihedral angle in [0,90], .planes.csv & CIF loops
  Check(ga.Planes.Count==2&&File.Exists(gStem+"_out.planes.csv"),"MPLA produced 2 planes and wrote .planes.csv");
  MplaPlaneResult pl1=ga.Planes[0],pl2=ga.Planes[1];
  double norm1=Model.Quadratic(gm.InverseMetric,pl1.M1,pl1.M2,pl1.M3);
  double norm2=Model.Quadratic(gm.InverseMetric,pl2.M1,pl2.M2,pl2.M3);
  double fitSum2=pl2.Deviations.Where(d=>d.IsFitted).Sum(d=>d.Deviation);
  Check(Math.Abs(norm1-1.0)<1e-12&&Math.Abs(norm2-1.0)<1e-12,"MPLA plane normals satisfy m^T G^-1 m == 1.000000000000");
  Check(Math.Abs(fitSum2)<1e-12&&pl2.RmsFitted>0.05,"MPLA 4-atom fitted deviations sum to zero with nonzero RMSD");
  Check(pl2.HasAngleToPrevious&&pl2.AngleToPrevious>10.0&&pl2.AngleToPrevious<20.0&&pl2.AngleToPreviousSu>0.0,"MPLA interplanar dihedral angle "+pl2.AngleToPrevious.ToString("F3",Model.CI)+"("+pl2.AngleToPreviousSu.ToString("F4",Model.CI)+") deg");

  string cif=File.ReadAllText(gStem+"_out.cif");
  Check(cif.Contains("\n_geom_torsion\n")&&!cif.Contains("_geom_torsion_angle"),"CIF uses official coreCIF 2.4.5 _geom_torsion tag");
  Check(cif.Contains("\n_geom_hbond_distance_DA\n")&&cif.Contains("_geom_special_details")&&cif.Contains("_xtalrefine_mpla_details"),
   "CIF emits _geom_hbond_*, _geom_special_details and _xtalrefine_mpla_details");
 }

 // 5. Strict validation of illegal TWIN / HKLF 5 / CONF / HTAB / MPLA combinations
 static void TestNegativeValidation(string root){
  string dir=Path.Combine(root,"05_negative");
  Directory.CreateDirectory(dir);
  string baseIns="TITL neg\nCELL 0.71073 8 8 8 90 90 90\nZERR 1 0 0 0 0 0 0\nLATT 1\nSFAC C\nUNIT 4\nL.S. 0\nFVAR 1.0\nC1 1 0.1 0.2 0.3 11 0.03\nC2 1 0.3 0.4 0.5 11 0.03\nHKLF 4\nEND\n";
  string hkl4Path=Path.Combine(dir,"b4.hkl");
  WriteLf(hkl4Path,"   1   0   0  100.00    1.00\n   0   0   0    0.00    0.00\n");
  string hkl5Path=Path.Combine(dir,"b5.hkl");
  WriteLf(hkl5Path,"   1   0   0  100.00    1.00   1\n   0   0   0    0.00    0.00   0\n");

  Action<string,string,string,string> expectFail=(name,insText,hklPath,substr)=>{
   string p=Path.Combine(dir,name+".ins");
   WriteLf(p,insText);
   bool failed=false;
   try{Model.Read(p,hklPath,0,false);}
   catch(Exception ex){if(ex.Message.IndexOf(substr,StringComparison.OrdinalIgnoreCase)>=0)failed=true;else throw new Exception("Unexpected error for "+name+": "+ex.Message);}
   Check(failed,"Rejected "+name+" ("+substr+")");
  };

  expectFail("twin_plus_hklf5",baseIns.Replace("HKLF 4","TWIN 0 1 0 1 0 0 0 0 -1 2\nBASF 0.2\nHKLF 5"),hkl5Path,"ILLEGAL TWIN/HKLF COMBINATION");
  expectFail("twin_neg2",baseIns.Replace("HKLF 4","TWIN 0 1 0 1 0 0 0 0 -1 -2\nHKLF 4"),hkl4Path,"out of range");
  expectFail("twin_singular",baseIns.Replace("HKLF 4","TWIN 1 0 0 1 0 0 0 0 1 2\nHKLF 4"),hkl4Path,"singular");
  expectFail("twin_wrong_basf",baseIns.Replace("HKLF 4","TWIN 0 -1 0 1 -1 0 0 0 1 3\nBASF 0.2\nHKLF 4"),hkl4Path,"requires 2 BASF");
  expectFail("conf_bad_arity",baseIns.Replace("HKLF 4","CONF C1 C2 C1\nHKLF 4"),hkl4Path,"multiples of 4");
  expectFail("htab_bad_args",baseIns.Replace("HKLF 4","HTAB C1 C2 C1\nHKLF 4"),hkl4Path,"HTAB expects");
  expectFail("mpla_too_few",baseIns.Replace("HKLF 4","MPLA 2 C1 C2\nHKLF 4"),hkl4Path,"at least 3");

  string untermHkl5=Path.Combine(dir,"unterm.hkl");
  WriteLf(untermHkl5,"   1   0   0  100.00    1.00  -1\n   0   0   0    0.00    0.00   0\n");
  expectFail("hklf5_unterminated",baseIns.Replace("HKLF 4","BASF 0.3\nHKLF 5"),untermHkl5,"unterminated");

  string oobHkl5=Path.Combine(dir,"oob.hkl");
  WriteLf(oobHkl5,"   1   0   0  100.00    1.00   3\n   0   0   0    0.00    0.00   0\n");
  expectFail("hklf5_domain_oob",baseIns.Replace("HKLF 4","BASF 0.3\nHKLF 5"),oobHkl5,"exceeds defined twin component count");

  TestCompleteClusters(dir);
 }

 static Model TwinFixture(string dir,string label,string ins,string hkl){
  string path=Path.Combine(dir,label);
  WriteLf(path+".ins",ins);WriteLf(path+".hkl",hkl);
  return Model.Read(path+".ins",path+".hkl",0,false);
 }

 static void TestCompleteClusters(string dir){
  const string ins="TITL selection\nCELL 0.71073 10 10 10 90 90 90\nZERR 2 0.001 0.001 0.001 0 0 0\nLATT 1\nSFAC Na C\nDISP Na 0.03 0.02 10.0\nDISP C 0.003 0.001 1.0\nUNIT 2 2\nL.S. 0\nLIST 4\nBASF 0.35\nWGHT 0.1 0\nFVAR 1.0\nNa1 1 10.15 10.22 10.31 11.0 10.02\nC1 2 10.41 10.11 10.27 11.0 10.03\nHKLF 5\nEND\n";
  const string start="2 1 1 200 5 1\n",tail="4 2 1 300 5 1\n6 1 1 250 5 1\n",end="0 0 0 0 0 0\n";
  // Selection must leave no orphan subcomponent, even at the end of file.
  int n=0;
  foreach(string instruction in new[]{"OMIT 8 0 0","OMIT -4 30","SHEL 99 1.35","HKLF 5 1 0.5 0 0 0 1 0 0 0 1"}){
   bool tx=instruction.StartsWith("HKLF");
   string text=tx?ins.Replace("HKLF 5",instruction):ins.Replace("L.S. 0",instruction+"\nL.S. 0");
   string bad=tx?"7":"8",label="selection_"+(++n);
   string first=bad+" 0 0 500 5 -2\n2 0 0 500 5 1\n",last="2 0 0 500 5 -1\n"+bad+" 0 0 500 5 2\n";
   Model refModel=TwinFixture(dir,label+"_control",text,start+tail+end);
   double[] expected=Calculation.Cpu(refModel,false).Intensity;
   foreach(bool reverse in new[]{false,true}){
    if(!tx){
     const string single="2 0 0 500 5 1\n";
     refModel=TwinFixture(dir,label+"_filtered"+reverse,text,start+(reverse?single+tail:tail+single)+end);
     expected=Calculation.Cpu(refModel,false).Intensity;
    }
    Model m=TwinFixture(dir,label+(reverse?"_b":"_a"),text,start+(reverse?first:last)+tail+(reverse?last:first)+end);
    Check(m.RawReflectionCount==5&&m.ExcludedInputCount==(tx?2:1)&&m.Reflections.Count==(tx?3:4)&&m.SubReflections.Length==(tx?3:4)&&
      m.ReflectionAudit.Count(r=>r.Reason!=null&&r.Reason.Contains("cluster_lines=")&&r.Input.InputLines.Count==2)==(tx?2:1)&&
      m.Reflections.Select(r=>r.Observed).SequenceEqual(tx?new[]{200.0,300.0,250.0}:reverse?new[]{200.0,500.0,300.0,250.0}:new[]{200.0,300.0,250.0,500.0})&&
      RelL2(expected,Calculation.Cpu(m,false).Intensity)<1e-12,"complete HKLF 5 selection "+instruction+", reverse="+reverse);
   }
  }
  string a="1 0 0 120 5 -2\n0 1 0 120 5 1\n",b="0 1 0 120 5 -1\n1 0 0 120 5 2\n";
  string c="-1 0 0 120 5 -2\n0 -1 0 120 5 1\n",d="1 0 0 120 5 -1\n0 1 0 120 5 2\n";
  Model duplicates=TwinFixture(dir,"duplicates",ins.Replace("LATT 1","LATT -1"),a+a+b+c+d+end);
  Check(duplicates.Reflections.Count==5&&LaueUncertaintyInfo.UniqueCount(duplicates,true)==2&&
   LaueUncertaintyInfo.Create(duplicates,new Stats()).RetainedLaueUniqueCount==2,
   "P1 HKLF 5 Laue count preserves domain assignment and ignores overlap order, duplicate lines and Friedel sign");
 }

 // Independent C 2/m closed form for the two fixed atoms below. C centering
 // cancels odd h+k. For even h+k each site gives 8 cos(hx+lz) cos(ky).
 static double CenteredIntensity(int h,int k,int l){
  if((h+k)%2!=0)return 0;
  double ss=0.25*((h*h+l*l)/100.0+k*k/144.0);
  double na=4.7626*Math.Exp(-3.285*ss)+3.1736*Math.Exp(-8.8422*ss)+1.2674*Math.Exp(-0.3136*ss)+1.1128*Math.Exp(-129.424*ss)+0.676+0.03;
  double ca=2.31*Math.Exp(-20.8439*ss)+1.02*Math.Exp(-10.2075*ss)+1.5886*Math.Exp(-0.5687*ss)+0.865*Math.Exp(-51.6512*ss)+0.2156+0.003;
  double twopi=2*Math.PI;
  double n=8*Math.Cos(twopi*(0.15*h+0.31*l))*Math.Cos(twopi*0.22*k)*Math.Exp(-8*Math.PI*Math.PI*0.02*ss);
  double c=8*Math.Cos(twopi*(0.41*h+0.27*l))*Math.Cos(twopi*0.11*k)*Math.Exp(-8*Math.PI*Math.PI*0.03*ss);
  double re=n*na+c*ca,im=n*0.02+c*0.001;
  return re*re+im*im;
 }
 static void TestCenteredTwin(string dir,Gpu gpu){
  string header="TITL C 2/m centering\nCELL 0.71073 10.0 12.0 10.0 90 90 90\nZERR 8 0.001 0.001 0.001 0 0 0\nLATT 7\nSYMM -X,Y,-Z\nSFAC Na C\nDISP Na 0.03 0.02 10.0\nDISP C 0.003 0.001 1.0\nUNIT 8 8\nL.S. 0\nLIST 4\nMERG 0\nWGHT 0.1 0\nFVAR 1.0\nNa1 1 10.15 10.22 10.31 11.0 10.02\nC1 2 10.41 10.11 10.27 11.0 10.03\n";
  foreach(int fmt in new[]{4,5})foreach(bool control in new[]{false,true}){
   string label="centering_"+fmt+(control?"_all_allowed":"_mixed");
   string ins=header+(fmt==4?"TWIN 0 0 1 0 -1 0 1 0 0\n":"")+"BASF 0.35\nHKLF "+fmt+"\nEND\n";
   var sb=new StringBuilder();
   for(int h=1;h<=4;h++)for(int k=h%2;k<=3;k+=2)for(int l=1;l<=4;l++){
    if(control&&(l-k)%2!=0)continue;
    if(fmt==5)sb.AppendFormat("{0,4}{1,4}{2,4}  250.00    5.00  -2\n",l,-k,h);
    sb.AppendFormat("{0,4}{1,4}{2,4}  250.00    5.00{3}\n",h,k,l,fmt==4?"":"   1");
   }
   if(!control){
    // C-forbidden primary, allowed second domain. Both forbidden control.
    if(fmt==5)sb.AppendLine("   1  -1   2  250.00    5.00  -2");
    sb.AppendLine("   2   1   1  250.00    5.00"+(fmt==4?"":"   1"));
    if(fmt==5)sb.AppendLine("   2  -1   2  250.00    5.00  -2");
    sb.AppendLine("   2   1   2  250.00    5.00"+(fmt==4?"":"   1"));
   }
   sb.AppendLine("   0   0   0    0.00    0.00"+(fmt==4?"":"   0"));
   Model m=TwinFixture(dir,label,ins,sb.ToString());
   int nf,inv;double weight;
   m.FoldedSymmetryPacked(out nf,out inv,out weight);
   Check(m.Reflections.Count==(control?16:33)&&weight==(control?2:1)&&inv==1,label+" centering multiplier");
   var target=m.Reflections.Select(q=>.65*CenteredIntensity(q.H,q.K,q.L)+.35*CenteredIntensity(q.L,-q.K,q.H)).ToArray();
   Check(RelL2(target,Calculation.Cpu(m,false).Intensity)<1e-10,label+" independent analytic intensities");
   Tests.Compare(m,gpu,true);
  }
 }

 public static int Run(string directory){
  return ShelxlCheck.RunSuite(directory,"twin-geometry-validation.txt",3,RunChecks);
 }
 static string RunChecks(string directory,ShelxlCheck external){
  var sw=Stopwatch.StartNew();
  passCount=0;
  using(var gpu=new Gpu()){
   TestCenteredTwin(directory,gpu);
   TestThreeDomainResidentTwinWithExtiAndAbin(directory,gpu);
   TestPseudoMerohedralAndCompositeInversionTwin(directory,gpu,external);
   TestHklf5ThreeDomainOverlaps(directory,gpu,external);
   TestGeometryTablesAndCifLoops(directory,gpu);
  }
  TestNegativeValidation(directory);
  sw.Stop();
  string summary=string.Format(Model.CI,"XtalRefine 0.14.0-beta.1 Complex Twin (TWIN/BASF/HKLF 5) & CIF Geometry Tables (HTAB/CONF/MPLA) validation: {0} PASS assertions in {1:F2} s",passCount,sw.Elapsed.TotalSeconds);
  Console.WriteLine(summary);
  return summary;
 }
}
}
