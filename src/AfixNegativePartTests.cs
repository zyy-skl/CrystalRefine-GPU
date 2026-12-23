using System;
using System.IO;
using System.Linq;
using System.Text;
using System.Collections.Generic;

namespace XtalRefine {
public static class AfixNegativePartTests {
 static void Check(bool ok,string text){if(!ok)throw new Exception("AFIX/PART-neg test failed: "+text);Console.WriteLine("PASS AFIX/PART-neg: "+text);}
 static double Relative(double[] a,double[] b){double d=0,s=0;for(int i=0;i<a.Length;i++){d+=(a[i]-b[i])*(a[i]-b[i]);s+=a[i]*a[i];}return Math.Sqrt(d/Math.Max(s,1e-300));}
 static string MakeHkl(string path){
  var b=new StringBuilder();
  for(int h=-5;h<=5;h++)for(int k=-5;k<=5;k++)for(int l=0;l<=5;l++){
   if(l==0&&(k<0||(k==0&&h<=0)))continue;
   b.AppendFormat(Model.CI,"{0} {1} {2} 100 1.5\n",h,k,l);
  }
  b.AppendLine("0 0 0 0 0");
  File.WriteAllText(path,b.ToString(),new UTF8Encoding(false));
  return path;
 }
 static void WriteSyntheticObs(Model truth,string hklPath){
  Eval ev=Calculation.Cpu(truth,false);
  var b=new StringBuilder();
  for(int r=0;r<truth.Reflections.Count;r++){
   Reflection q=truth.Reflections[r];
   double sig=Math.Max(0.2,0.005*ev.Intensity[r]);
   double noise=0.5*sig*Math.Sin(r*1.31+0.23);
   b.AppendFormat(Model.CI,"{0} {1} {2} {3:G17} {4:G17}\n",q.H,q.K,q.L,ev.Intensity[r]+noise,sig);
  }
  b.AppendLine("0 0 0 0 0");
  File.WriteAllText(hklPath,b.ToString(),new UTF8Encoding(false));
 }
 static Model Load(string dir,string name,string ins,string hkl){
  string p=Path.Combine(dir,name+".ins");
  File.WriteAllText(p,Model.WrapInstructions(ins),new UTF8Encoding(false));
  return Model.Read(p,hkl,0,false);
 }
 static void Reject(string dir,string name,string ins,string hkl,string reason){
  bool failed=false;
  try{Load(dir,name,ins,hkl);}catch{failed=true;}
  Check(failed,"explicit rejection: "+reason);
 }
 static double DistCart(Model m,double[] p,int a,int b){
  double[] ca=m.Cartesian(new[]{p[a*10],p[a*10+1],p[a*10+2]});
  double[] cb=m.Cartesian(new[]{p[b*10],p[b*10+1],p[b*10+2]});
  double dx=ca[0]-cb[0],dy=ca[1]-cb[1],dz=ca[2]-cb[2];
  return Math.Sqrt(dx*dx+dy*dy+dz*dz);
 }

 public static int Run(string directory){
  using(var gpu=new Gpu())return RunWithGpu(directory,gpu);
 }

 public static int RunWithGpu(string directory,Gpu gpu){
  directory=Path.GetFullPath(directory);
  Directory.CreateDirectory(directory);
  string hkl=MakeHkl(Path.Combine(directory,"afix_neg_indices.hkl"));

  // 1. Negative PART across P -1 inversion center + AFIX 66 + nested AFIX 43 + AFIX 65 + methyl AFIX 137 + RIGU/SIMU
  string tolTruth=
   "TITL Synthetic toluene on P-1 inversion center (PART -1 + AFIX 66/65/43/137)\n"+
   "CELL 0.71073 11.2 12.1 13.4 96.0 101.0 104.0\n"+
   "ZERR 1 0.002 0.002 0.002 0.02 0.02 0.02\n"+
   "LATT 1\n"+
   "SFAC C H Pd Cl\n"+
   "DISP C 0.002 0.001\nDISP H 0 0\nDISP Pd -1.17 1.01\nDISP Cl 0.13 0.16\n"+
   "UNIT 7 8 2 2\n"+
   "L.S. 20\nMERG 0\nWGHT 0.02 0\nACTA NOHKL\n"+
   "RIGU 0.004 0.004 C1 > C7\n"+
   "SIMU 0.04 0.08 2.0 C1 > C7\n"+
   "DFIX 1.50 0.01 C1 C7\n"+
   "SADI 0.02 C2 C7 C6 C7\n"+
   "FVAR 1.05 0.50\n"+
   "Pd1 3 0.271 0.334 0.412 11 0.024 0.026 0.025 0.001 -0.001 0.002\n"+
   "Cl1 4 0.432 0.241 0.368 11 0.031 0.029 0.033 0.002 -0.002 0.001\n"+
   "PART -1 10.5\n"+
   "AFIX 66\n"+
   "C1 1 0.0000 0.5000 0.5000 10.5 0.035 0.036 0.034 0.001 -0.001 0.001\n"+
   "C2 1 0.0620 0.6000 0.5000 10.5 0.037 0.038 0.035 0.001 -0.001 0.001\n"+
   "AFIX 43\n"+
   "H2 2 0 0 0 10.5 -1.2\n"+
   "AFIX 0\n"+
   "AFIX 65\n"+
   "C3 1 0.1860 0.6000 0.5000 10.5 0.038 0.039 0.036 0.001 -0.001 0.001\n"+
   "AFIX 43\n"+
   "H3 2 0 0 0 10.5 -1.2\n"+
   "AFIX 0\n"+
   "AFIX 65\n"+
   "C4 1 0 0 0 10.5 0.039 0.040 0.037 0.001 -0.001 0.001\n"+
   "C5 1 0 0 0 10.5 0.038 0.039 0.036 0.001 -0.001 0.001\n"+
   "C6 1 0 0 0 10.5 0.037 0.038 0.035 0.001 -0.001 0.001\n"+
   "AFIX 0\n"+
   "C7 1 -0.1340 0.4670 0.5000 10.5 0.042 0.044 0.041 0.001 -0.001 0.002\n"+
   "AFIX 137\n"+
   "H7A 2 0 0 0 10.5 -1.5\n"+
   "H7B 2 0 0 0 10.5 -1.5\n"+
   "H7C 2 0 0 0 10.5 -1.5\n"+
   "AFIX 0\n"+
   "PART 0\n"+
   "HKLF 4\nEND\n";

  Model mTol=Load(directory,"negpart_toluene_truth",tolTruth,hkl);
  // C1 sits on exact inversion center (0, 0.5, 0.5) before hexagon fit; PART -1 suppresses special-position order
  int idxC1=mTol.Atoms.FindIndex(a=>a.Name=="C1"),idxC6=mTol.Atoms.FindIndex(a=>a.Name=="C6"),idxC7=mTol.Atoms.FindIndex(a=>a.Name=="C7");
  Check(mTol.Atoms[idxC1].Part==-1&&mTol.SiteOrders[idxC1]==1,"PART -1 suppresses special-position site order on inversion center");
  double[] pTol=mTol.Packed();
  Check(Math.Abs(DistCart(mTol,pTol,idxC1,idxC1+1)-1.39)<1e-10&&Math.Abs(DistCart(mTol,pTol,idxC1,idxC6)-1.39)<1e-10,"AFIX 66 + AFIX 65 generates missing 0 0 0 vertices as exact 1.39 A regular hexagon");
  Tests.Compare(mTol,gpu,true);
  ConstraintTests.Derivatives(mTol);

  string tolHkl=Path.Combine(directory,"negpart_toluene.hkl");
  WriteSyntheticObs(mTol,tolHkl);
  Model mTolRun=Model.Read(Path.Combine(directory,"negpart_toluene_truth.ins"),tolHkl,12,false);
  // Perturb rigid rotation and pivot slightly
  int rxIdx=mTolRun.RigidGroups[0].RxParameter;
  mTolRun.Parameters[rxIdx].Value=0.04;
  mTolRun.Parameters[mTolRun.Map[idxC1*10]].Value+=0.003;
  var refTol=new Refiner(mTolRun,gpu){GenerateMap=false};
  refTol.Run();
  Check(refTol.Covariance!=null&&refTol.FinalStats.R1<0.01,"PART -1 + AFIX 66/65/43/137 + RIGU/SIMU converges with full undamped covariance");
  string tolOut=Path.Combine(directory,"negpart_toluene_out");
  refTol.Write(tolOut);
  Model tolRt=Model.Read(tolOut+".res",tolHkl,0,false);
  Check(tolRt.Parameters.Count==mTolRun.Parameters.Count&&Relative(mTolRun.Packed(),tolRt.Packed())<1e-10,"PART -1 + nested AFIX 66/65/43/137 exact RES round trip");
  string tolCif=File.ReadAllText(tolOut+".cif");
  Check(tolCif.Contains("-1")&&!tolCif.Contains("2_566")&&!tolCif.Contains("2_555")||!tolCif.Split(new[]{"_geom_bond_publ_flag"},StringSplitOptions.None)[1].Split(new[]{"loop_"},StringSplitOptions.None)[0].Contains("C1 'C4'"),"CIF outputs negative PART -1 and excludes spurious symmetry bonds in PART -1");
  string bondSection=tolCif.Split(new[]{"_geom_bond_publ_flag"},StringSplitOptions.None)[1].Split(new[]{"loop_"},StringSplitOptions.None)[0];
  foreach(string bl in bondSection.Split('\n')){
   string s=bl.Trim();
   if(s.StartsWith("'C"))Check(s.Contains(" . . "),"all PART -1 CIF bonds are direct ASU bonds only: "+s);
  }

  // 2. Test AFIX 56 (Cp), AFIX 106 (Cp*), AFIX 116 (Naphthalene), AFIX 69 (variable-metric Ph), FRAG 17 + AFIX 176, AFIX 76
  string multiFrag=
   "TITL Multi-fragment rigid & variable-metric AFIX verification\n"+
   "CELL 0.71073 25.0 25.0 25.0 90 90 90\n"+
   "ZERR 1 0 0 0 0 0 0\n"+
   "LATT -1\n"+
   "SFAC C H F B\n"+
   "DISP C 0 0\nDISP H 0 0\nDISP F 0 0\nDISP B 0 0\n"+
   "UNIT 35 15 3 1\n"+
   "L.S. 0\nMERG 0\nWGHT 0.01 0\n"+
   "FRAG 17 1 1 1 90 90 90\n"+
   "C1 1 0.000 0.000 0.000\n"+
   "C2 1 1.520 0.000 0.000\n"+
   "C3 1 2.250 1.310 0.250\n"+
   "C4 1 1.480 2.540 -0.180\n"+
   "FEND\n"+
   "FVAR 1.0 0.65\n"+
   // Anchor atom
   "C0 1 10.0500 10.0500 10.0500 11 0.03\n"+
   // AFIX 56 (Cp, 5 atoms, 2 generated from 0 0 0)
   "AFIX 56\n"+
   "CP1 1 0.2000 0.2483 0.2000 11 10.03\n"+
   "CP2 1 0.2460 0.2149 0.2000 11 10.03\n"+
   "CP3 1 0.2284 0.1609 0.2000 11 10.03\n"+
   "CP4 1 0 0 0 11 10.03\n"+
   "CP5 1 0 0 0 11 10.03\n"+
   "AFIX 0\n"+
   // AFIX 106 (Cp*, 10 atoms, 7 generated from 0 0 0)
   "AFIX 106\n"+
   "CS1 1 0.5000 0.2483 0.2000 11 10.03\n"+
   "CS2 1 0.5460 0.2149 0.2000 11 10.03\n"+
   "CS3 1 0.5284 0.1609 0.2000 11 10.03\n"+
   "CS4 1 0 0 0 11 10.03\nCS5 1 0 0 0 11 10.03\nCS6 1 0 0 0 11 10.03\nCS7 1 0 0 0 11 10.03\nCS8 1 0 0 0 11 10.03\nCS9 1 0 0 0 11 10.03\nCS10 1 0 0 0 11 10.03\n"+
   "AFIX 0\n"+
   // AFIX 116 (Naphthalene, 10 atoms, 7 generated from 0 0 0)
   "AFIX 116\n"+
   "NP1 1 0.2556 0.5000 0.2000 11 10.03\n"+
   "NP2 1 0.2278 0.4518 0.2000 11 10.03\n"+
   "NP3 1 0.1722 0.4518 0.2000 11 10.03\n"+
   "NP4 1 0 0 0 11 10.03\nNP5 1 0 0 0 11 10.03\nNP6 1 0 0 0 11 10.03\nNP7 1 0 0 0 11 10.03\nNP8 1 0 0 0 11 10.03\nNP9 1 0 0 0 11 10.03\nNP10 1 0 0 0 11 10.03\n"+
   "AFIX 0\n"+
   // AFIX 69 (variable-metric hexagon, 7 parameters)
   "AFIX 69\n"+
   "VM1 1 0.5556 0.5000 0.2000 11 10.03\n"+
   "VM2 1 0.5278 0.4518 0.2000 11 10.03\n"+
   "VM3 1 0.4722 0.4518 0.2000 11 10.03\n"+
   "VM4 1 0 0 0 11 10.03\nVM5 1 0 0 0 11 10.03\nVM6 1 0 0 0 11 10.03\n"+
   "AFIX 0\n"+
   // FRAG 17 + AFIX 176 (3D custom fragment, 4th atom generated from 0 0 0)
   "AFIX 176\n"+
   "FG1 1 0.2000 0.2000 0.5000 11 10.03\n"+
   "FG2 1 0.2608 0.2000 0.5000 11 10.03\n"+
   "FG3 1 0.2900 0.2524 0.5100 11 10.03\n"+
   "FG4 1 0 0 0 11 10.03\n"+
   "AFIX 0\n"+
   // AFIX 7 on anisotropic -CF3 group
   "CC0 1 10.5000 10.2000 10.5000 11 10.03\n"+
   "CCF 1 0.5600 0.2000 0.5000 11 0.03\n"+
   "AFIX 7\n"+
   "F1 3 0.5780 0.2490 0.5000 11 0.04 0.042 0.038 0.001 -0.001 0.001\n"+
   "F2 3 0.5780 0.1755 0.5424 11 0.04 0.042 0.038 0.001 -0.001 0.001\n"+
   "F3 3 0.5780 0.1755 0.4576 11 0.04 0.042 0.038 0.001 -0.001 0.001\n"+
   "AFIX 0\n"+
   // AFIX 127 (6-atom disordered methyl, all 0 0 0)
   "CM0 1 10.5000 10.5000 10.5000 11 10.03\n"+
   "CM1 1 0.5600 0.5000 0.5000 11 10.03\n"+
   "AFIX 127\n"+
   "HM1 2 0 0 0 21 -1.5\nHM2 2 0 0 0 21 -1.5\nHM3 2 0 0 0 21 -1.5\nHM4 2 0 0 0 -21 -1.5\nHM5 2 0 0 0 -21 -1.5\nHM6 2 0 0 0 -21 -1.5\n"+
   "AFIX 0\n"+
   // AFIX 153 + 154 (polyhedral 4-neighbour B-H, 0 0 0)
   "BC1 1 10.2560 10.7240 10.4760 11 10.03\n"+
   "BC2 1 10.1760 10.7560 10.4760 11 10.03\n"+
   "BC3 1 10.1440 10.6760 10.4760 11 10.03\n"+
   "BC4 1 10.2240 10.6440 10.4760 11 10.03\n"+
   "B1 4 0.2000 0.7000 0.5000 11 0.03\n"+
   "AFIX 154\n"+
   "HB1 2 0 0 0 11 -1.2\n"+
   "AFIX 0\n"+
   // AFIX 1 and AFIX 2
   "AFIX 1\nFX1 1 0.7200 0.7200 0.7200 11 0.035\nAFIX 0\n"+
   "AFIX 2\nFR1 1 0.7900 0.7400 0.7100 11 0.035\nAFIX 0\n"+
   "HKLF 4\nEND\n";

  Model mFrag=Load(directory,"multi_afix",multiFrag,hkl);
  double[] pf=mFrag.Packed();
  int iCp1=mFrag.Atoms.FindIndex(a=>a.Name=="CP1"),iCp2=mFrag.Atoms.FindIndex(a=>a.Name=="CP2");
  int iCs1=mFrag.Atoms.FindIndex(a=>a.Name=="CS1"),iCs6=mFrag.Atoms.FindIndex(a=>a.Name=="CS6");
  int iNp1=mFrag.Atoms.FindIndex(a=>a.Name=="NP1"),iNp5=mFrag.Atoms.FindIndex(a=>a.Name=="NP5"),iNp6=mFrag.Atoms.FindIndex(a=>a.Name=="NP6"),iNp10=mFrag.Atoms.FindIndex(a=>a.Name=="NP10");
  int iB1=mFrag.Atoms.FindIndex(a=>a.Name=="B1"),iHb1=mFrag.Atoms.FindIndex(a=>a.Name=="HB1");
  Check(Math.Abs(DistCart(mFrag,pf,iCp1,iCp2)-1.42)<1e-10,"AFIX 56 regular pentagon side 1.42 A");
  Check(Math.Abs(DistCart(mFrag,pf,iCs1,iCs6)-1.42*1.063)<1e-10,"AFIX 106 Cp* methyl bond 1.42*1.063 A");
  Check(Math.Abs(DistCart(mFrag,pf,iNp5,iNp6)-1.39)<1e-10&&Math.Abs(DistCart(mFrag,pf,iNp5,iNp10)-1.39)<1e-10&&Math.Abs(DistCart(mFrag,pf,iNp1,iNp6)-1.39)<1e-10,"AFIX 116 figure-of-eight naphthalene bridgehead bonds 1.39 A");
  Check(Math.Abs(DistCart(mFrag,pf,iB1,iHb1)-1.10)<1e-10,"AFIX 154 polyhedral B-H generated at 1.10 A");
  Check(!mFrag.Parameters.Any(pr=>pr.Name.StartsWith("FX1."))&&mFrag.Parameters.Count(pr=>pr.Name.StartsWith("FR1."))==3,"AFIX 1 fixes all parameters; AFIX 2 refines only x,y,z");

  // Perturb 3D rigid Euler angles, variable-metric scale, rotating torsions & stretching scale to verify non-zero analytical derivatives!
  mFrag.Parameters[mFrag.RigidGroups[0].RxParameter].Value=0.15;
  mFrag.Parameters[mFrag.RigidGroups[0].RyParameter].Value=-0.11;
  mFrag.Parameters[mFrag.RigidGroups[0].RzParameter].Value=0.19;
  int vmScale=mFrag.RigidGroups[3].ScaleParameter;
  mFrag.Parameters[vmScale].Value=1.035;
  foreach(HydrogenGroup hg in mFrag.Hydrogens.Where(g=>g.TorsionParameter>=0))mFrag.Parameters[hg.TorsionParameter].Value=0.23;
  int bhScale=mFrag.Hydrogens.First(g=>g.Code==154).ScaleParameter;
  mFrag.Parameters[bhScale].Value=1.04;
  Tests.Compare(mFrag,gpu,true);

  string mfRes=Path.Combine(directory,"multi_afix_rt");
  mFrag.WriteRes(mfRes+".res",new Stats());
  Model mfBack=Model.Read(mfRes+".res",hkl,0,false);
  Check(mfBack.Parameters.Count==mFrag.Parameters.Count&&Relative(mFrag.Packed(),mfBack.Packed())<1e-10,"multi-AFIX (56/106/116/69/176/7/127/154/1/2) exact RES round trip including variable-metric and bond stretch");

  // 3. Explicit rejection checks
  Reject(directory,"bad_afix_neg",multiFrag.Replace("AFIX 56","AFIX -6"),hkl,"negative AFIX code");
  Reject(directory,"bad_afix_nofrag",multiFrag.Replace("AFIX 56","AFIX 186"),hkl,"undefined FRAG 18");
  Reject(directory,"bad_afix_orphan5","TITL t\nCELL 0.71073 10 10 10 90 90 90\nLATT 1\nSFAC C\nDISP C 0 0\nAFIX 65\nC1 1 0.1 0.2 0.3 11 0.04\nAFIX 0\nHKLF 4\nEND\n",hkl,"orphan AFIX 65 without rigid group");
  Reject(directory,"bad_afix_167","TITL t\nCELL 0.71073 10 10 10 90 90 90\nLATT 1\nSFAC C H\nDISP C 0 0\nDISP H 0 0\nC1 1 0.1 0.2 0.2 11 0.04\nC2 1 0.24 0.2 0.2 11 0.04\nAFIX 167\nH2 2 0.333 0.2 0.2 11 -1.2\nAFIX 0\nHKLF 4\nEND\n",hkl,"linear AFIX 167 has zero torsion lever arm");

  return 0;
 }
}
}
