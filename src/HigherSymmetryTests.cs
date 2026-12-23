using System;
using System.IO;
using System.Linq;
using System.Text;
using System.Collections.Generic;
namespace XtalRefine {
public static class HigherSymmetryTests {
 static void Check(bool ok,string text){if(!ok)throw new Exception("Higher-symmetry test failed: "+text);Console.WriteLine("PASS higher: "+text);}
 static readonly int[] NoiseGroups={75,76,88,99,123,139,143,146,152,166,168,178,186,194,195,198,216,221,225,227,229,230};
 static readonly int[] DerivativeGroups={75,88,99,143,146,166,168,186,195,221,225,230};
 static List<SymOp> Closure(IEnumerable<SymOp> source){var generators=source.ToList();var group=new List<SymOp>{SymOp.Identity};var keys=new HashSet<string>{SymOp.Identity.Key};for(int i=0;i<group.Count;i++)foreach(var g in generators){SymOp next=group[i].Compose(g);if(keys.Add(next.Key))group.Add(next);if(group.Count>192)throw new Exception("Fixture generator closure exceeds 192 operations");}return group;}
 static int Lattice(List<SymOp> ops){var translations=ops.Where(o=>o.IsIdentityRotation&&o.T.Any(t=>t!=0)).ToList();if(translations.Count==0)return 1;if(translations.Count==2)return 3;if(translations.Count==3)return 4;int[] v=translations[0].T;return v.All(t=>t==12)?2:v[0]==0?5:v[1]==0?6:7;}
 public static void ExportChecks(string table,string directory){int cases=0,shifted=0;foreach(string row in File.ReadAllLines(table)){
  string[] f=row.Split('|');var operations=f[4].Split(';').Select(SymOp.Parse).ToList();int lattice=Lattice(operations);bool inversion=operations.Any(o=>o.IsInversion&&o.T.All(t=>t==0));
  foreach(int sign in inversion?new[]{-1,1}:new[]{-1}){
   var model=new Model();model.Symmetry=operations;model.Records.Add(new Record("LATT "+(sign*lattice)));List<SymOp> representatives=model.InstructionOperators();
   var centering=operations.Where(o=>o.IsIdentityRotation).ToList();var automatic=sign<0?centering:centering.Concat(centering.Select(c=>new SymOp(new[]{-1,-1,-1},c.T))).ToList();
   var expanded=new List<string>();foreach(var a in automatic)foreach(var r in new[]{SymOp.Identity}.Concat(representatives))expanded.Add(a.Compose(r).Key);
   var expected=new HashSet<string>(operations.Select(o=>o.Key));if(expanded.Count!=expected.Count||expanded.Distinct().Count()!=expected.Count||!expected.SetEquals(expanded))throw new Exception("Incomplete or duplicate primitive SYMM export: group "+f[0]+" "+f[3]+" LATT "+(sign*lattice));
   if(sign<0&&operations.Any(o=>o.IsInversion)&&!inversion)shifted++;cases++;
  }
 }
 Check(cases>=557&&shifted>0,"complete primitive SYMM exports across all557 settings, both LATT signs when valid and shifted inversion origins; "+cases+" representations");
 File.WriteAllText(Path.Combine(directory,"symmetry-export-validation.txt"),"PASS: "+cases+" complete primitive SYMM/LATT representations from all557 settings.\nNo closure is used in checking the emitted operations: automatic LATT operations times identity plus the exported representatives contain exactly the original group once.\nShifted-inversion-origin negative-LATT cases: "+shifted+".\n");
 }
 static string Build(string[] f,string special){int number=int.Parse(f[0]);var ops=f[4].Split(';').Select(SymOp.Parse).ToList();int lattice=Lattice(ops);bool inversion=ops.Any(o=>o.IsInversion&&o.T.All(t=>t==0));var auto=new List<SymOp>();
  if(lattice==2)auto.Add(new SymOp(new[]{1,1,1},new[]{12,12,12}));if(lattice==3){auto.Add(new SymOp(new[]{1,1,1},new[]{16,8,8}));auto.Add(new SymOp(new[]{1,1,1},new[]{8,16,16}));}if(lattice==4){auto.Add(new SymOp(new[]{1,1,1},new[]{0,12,12}));auto.Add(new SymOp(new[]{1,1,1},new[]{12,0,12}));}if(lattice==5)auto.Add(new SymOp(new[]{1,1,1},new[]{0,12,12}));if(lattice==6)auto.Add(new SymOp(new[]{1,1,1},new[]{12,0,12}));if(lattice==7)auto.Add(new SymOp(new[]{1,1,1},new[]{12,12,0}));if(inversion)auto.Add(new SymOp(new[]{-1,-1,-1},new int[3]));var generators=new List<SymOp>();var autoGroup=Closure(auto);var known=new HashSet<string>(autoGroup.Select(o=>o.Key));foreach(var op in ops)if(!known.Contains(op.Key)){generators.Add(op);foreach(var a in autoGroup)known.Add(a.Compose(op).Key);}
  string cell=number<=142?"12.7 12.7 15.1 90 90 90":number<=194?"12.7 12.7 15.1 90 90 120":"14.1 14.1 14.1 90 90 90";
  double[] first=special=="mirror"?new[]{.173,.173,.317}:special==null?new[]{.6911,.1257,.9421}:special=="cubic"||special=="hex_origin"?new[]{0.0,0.0,0.0}:new[]{0.0,0.0,.317};int order=ops.Count(o=>{double[] y=o.Apply(first);return Enumerable.Range(0,3).All(i=>Math.Abs(y[i]-first[i]-Math.Round(y[i]-first[i]))<1e-7);});
  var b=new StringBuilder("TITL Synthetic higher-symmetry verification; not experimental data\nCELL .71073 "+cell+"\nZERR "+ops.Count+" 0 0 0 0 0 0\nLATT "+(inversion?lattice:-lattice)+"\n");foreach(var op in generators)b.AppendLine("SYMM "+op.Xyz);b.AppendLine("SFAC C O S\nDISP C .003 .002 0\nDISP O .01 .006 0\nDISP S .12 .15 0\nUNIT "+(ops.Count/order)+" "+ops.Count+" "+ops.Count+"\nFVAR .01\nWGHT 0 0\nMERG 0\nL.S. 30\nLIST 4\nACTA NOHKL");string adp=special=="mirror"?".024 .024 .028 .001 .001 .003":special=="cubic"?".024 .024 .024 0 0 0":special=="hex"||special=="hex_origin"?".024 .024 .028 0 0 .012":special==null?".022 .025 .019 .0013 -.0007 .0009":".024 .024 .028 0 0 0";
  b.AppendLine("C1 1 "+string.Join(" ",first.Select(v=>v.ToString("G17",Model.CI)))+" "+(order==1?"11":(10+1.0/order).ToString("G17",Model.CI))+" "+adp);b.AppendLine("O2 2 .5558 .6157 .8225 11 .023 .021 .026 -.0008 .0011 -.0006\nS3 3 .9486 .1253 .1850 11 .028 .024 .022 .0009 -.0012 .0004\nHKLF 4\nEND");return Model.WrapInstructions(b.ToString());
 }
 static string RawData(int limit){var b=new StringBuilder();for(int h=-limit;h<=limit;h++)for(int k=-limit;k<=limit;k++)for(int l=-limit;l<=limit;l++)if(h!=0||k!=0||l!=0)b.AppendLine(h+" "+k+" "+l+" 100 1");return b+"0 0 0 0 0\n";}
 static void TruthData(string path,Model m,Eval e,bool noisy){var b=new StringBuilder();for(int i=0;i<m.Reflections.Count;i++){Reflection q=m.Reflections[i];double sigma=Math.Max(.001,.015*e.Intensity[i]),observed=e.Intensity[i]+(noisy?Math.Sqrt(2)*sigma*Math.Sin(i*1.7):0);b.AppendFormat(Model.CI,"{0} {1} {2} {3:G17} {4:G17}\n",q.H,q.K,q.L,observed,sigma);}b.AppendLine("0 0 0 0 0");File.WriteAllText(path,b.ToString());}
 static double[] Gradient(Model m,int slot){var d=m.Dependencies();var g=new double[m.Parameters.Count];for(int i=d.Starts[slot];i<d.Starts[slot+1];i++)g[d.Indices[i]]+=d.Values[i];return g;}
 static void Relation(Model m,int a,int b,double c,string description){double[] p=m.Packed(),ga=Gradient(m,a),gb=Gradient(m,b);Check(Math.Abs(p[a]-c*p[b])<1e-10&&ga.Zip(gb,(x,y)=>Math.Abs(x-c*y)).Max()<1e-10,description+" physical value and independent derivative relation");}
 static void MapCheck(Model m,Eval e,string label){for(int i=0;i<m.Reflections.Count;i++)m.Reflections[i].Observed*=1+.03*Math.Sin(i*.731);FourierMap map=FourierMap.Compute(m,e,0);double error=0;foreach(var op in m.Symmetry){double[] x={.123,.387,.624},y=op.Apply(x);error=Math.Max(error,Math.Abs(map.At(x[0],x[1],x[2])-map.At(y[0],y[1],y[2])));}Check(map.Rms>1e-8&&error<1e-8,label+" nonzero Fourier-map symmetry including non-diagonal rotations");}
 static void TestRoundedSites(string directory){
  string hkl=Path.Combine(directory,"thirds.hkl");
  File.WriteAllText(hkl,RawData(4));
  Func<string,string,string,string,Model> read=(name,xy,sof,part)=>{
   string path=Path.Combine(directory,"axis_"+name+".ins");
   string text="TITL rounded threefold axis\nCELL 0.71073 18.5221 18.5221 24.5922 90 90 120\nZERR 6 0.0045 0.0045 0.01 0 0 0\nLATT 3\nSYMM -Y,X-Y,Z\nSYMM Y-X,-X,Z\nSFAC Eu\nDISP Eu 0 0 0\nUNIT 6\nFVAR 1\n"+part+"Eu1 1 "+xy+" 0.823166 "+sof+" 0.04164 0.04164 0.05300 0 0 0.02082\nHKLF 4\nEND\n";
   File.WriteAllText(path,Model.WrapInstructions(text));
   return Model.Read(path,hkl,0,false);
  };
  for(int d=5;d<=12;d++){
   string xy=(1.0/3).ToString("F"+d,Model.CI)+" "+(2.0/3).ToString("F"+d,Model.CI);
   Model m=read(d.ToString(),xy,"10.33333","");
   double[] p=m.Packed();
   Check(m.SiteOrders[0]==3&&m.Parameters.Count==4&&Math.Abs(p[0]-1.0/3)<1e-12&&Math.Abs(p[1]-2.0/3)<1e-12,
    "threefold axis at "+d+" decimal places");
   Relation(m,9,4,.5,"rounded threefold U12=U11/2");
  }
  Model offset=read("offset",".33333340 .66666670","10.33333","");
  Check(offset.SiteOrders[0]==1&&offset.Parameters.Count==10&&Math.Abs(offset.Packed()[0]-.3333334)<1e-13,"resolved off-axis displacement remains free");
  Model split=read("negative",".333333 .666667","10.33333","PART -1\n");
  Check(split.SiteOrders[0]==1&&split.Parameters.Count==10&&Math.Abs(split.Packed()[0]-.333333)<1e-13,"negative PART suppresses rounded-site projection");
  Model partial=read("partial",".333333 .666667","10.20","");
  Check(partial.SiteOrders[0]==1&&partial.Parameters.Count==10&&partial.Notices.Any(n=>n.Contains("near a special position")),
   "ambiguous partial occupancy prompts review without projection");
  // Signed site-scaled coefficients use the code, not the present SOF.
  Func<string,string,string,string,string,Model> linkedSite=(name,xy,sof,part,u12)=>{
   string path=Path.Combine(directory,"axis_linked_"+name+".ins");
   string text="TITL synthetic split threefold axis\nCELL 0.71073 12 12 15 90 90 120\nLATT -1\nSYMM -Y,X-Y,Z\nSYMM Y-X,-X,Z\nSFAC O H\nDISP O 0 0 0\nDISP H 0 0 0\nUNIT 1 1\nFVAR 1 0.7\n"+part+
    "O1 1 "+xy+" 0.450000 "+sof+" 0.04000 0.04000 0.05300 0 0 "+u12+"\n"+
    (name=="positive"?"AFIX 3\nH1 2 0.400000 0.666667 0.450000 "+sof+" -1.5\nAFIX 0\n":"")+
    "HKLF 4\nEND\n";
   File.WriteAllText(path,Model.WrapInstructions(text));
   return Model.Read(path,hkl,0,false);
  };
  string thirds=".333333 .666667",pp="PART 1\n";
  Model lp=linkedSite("positive",thirds,"20.33333",pp,".020");
  Check(lp.SiteOrders[0]==3&&lp.SiteOrders[1]==1&&Math.Abs(lp.Packed()[3]-.33333*.7)<1e-9&&
    Math.Abs(lp.Packed()[13]-lp.Packed()[3])<1e-9,"rounded axis retains scaled FVAR and three alternative riding H positions");
  Model lm=linkedSite("negative",thirds,"-20.33333",pp,".020");
  Check(lm.SiteOrders[0]==3&&Math.Abs(lm.Packed()[3]-.33333*.3)<1e-9,"complementary fractional SOF retained");
  Check(linkedSite("coefficient",thirds,"20.25",pp,".020").SiteOrders[0]==1&&
    linkedSite("adp",thirds,"20.33333",pp,".025").SiteOrders[0]==1&&
    linkedSite("short",".33333 .66667","20.33333",pp,".020").SiteOrders[0]==1&&
    linkedSite("split",thirds,"20.33333","PART -1\n",".020").SiteOrders[0]==1,
    "partial site requires signed coefficient, ADP agreement, coordinate precision and nonnegative PART");
  Func<string,string,string,Model> freeSite=(name,xyzI,sof)=>{
   string path=Path.Combine(directory,"partial_iso_"+name+".ins");
   string a1="C1 1 .56 .12 .25 10.5 .02 .02 .02 0 0 .01\n";
   string a2="C2 1 .3 .15 .583333 10.5 .02 .02 .02 0 0 .01\n";
   string iso="C3 1 "+xyzI+" "+sof+" .03\n";
   string text="TITL synthetic partial twofold occupancy\nCELL 0.71073 12 12 15 90 90 120\nLATT -1\n"+
    "SYMM -Y,X-Y,1/3+Z\nSYMM -X+Y,-X,2/3+Z\nSYMM -X,-Y,1/2+Z\nSYMM Y,-X+Y,5/6+Z\nSYMM X-Y,X,1/6+Z\n"+
    "SYMM Y,X,1/3-Z\nSYMM X-Y,-Y,-Z\nSYMM -X,-X+Y,2/3-Z\nSYMM -Y,-X,5/6-Z\nSYMM -X+Y,Y,1/2-Z\nSYMM X,X-Y,1/6-Z\n"+
    "SFAC C\nDISP C 0 0 0\nUNIT 16\nFVAR 1\n"+iso+a1+(name=="isolated"?"":a2)+"HKLF 4\nEND\n";
   File.WriteAllText(path,Model.WrapInstructions(text));
   return Model.Read(path,hkl,0,false);
  };
  string axis=".260000 .130000 .083333";
  Model freeIso=freeSite("free",axis,".23000");
  Check(freeIso.SiteOrders[0]==2&&Math.Abs(freeIso.Packed()[3]-.23)<1e-12&&freeIso.Map[3]>=0,
    "two independent special positions support rounded isotropic site with a free SOF");
  Check(freeSite("isolated",axis,".23000").SiteOrders[0]==1&&freeSite("fixed",axis,"10.23000").SiteOrders[0]==1&&
   freeSite("resolved",".260000 .130002 .083333",".23000").SiteOrders[0]==1,
   "isolated, unsupported fixed or resolved isotropic sites not converted");
  // Jointly full EXYZ/EADP substitution is evidence for the rounded
  // site. Keep its component occupancies, and reject ambiguous variants.
  Func<string,string,string,string,string,Model> mixed=(name,links,xy,second,adp)=>{
   string path=Path.Combine(directory,"mixed_"+name+".ins");
   string text="TITL mixed threefold axis\nCELL 0.71073 18.5221 18.5221 24.5922 90 90 120\nZERR 6 0.0045 0.0045 0.01 0 0 0\nLATT 3\nSYMM -Y,X-Y,Z\nSYMM Y-X,-X,Z\nSFAC Eu Ce\nDISP Eu 0 0 0\nDISP Ce 0 0 0\nUNIT 3 3\n"+links+"FVAR 1\nEu1 1 "+xy+" 0.823166 10.20000 "+adp+"\nCe1 2 "+xy+" 0.823166 "+second+" "+adp+"\nHKLF 4\nEND\n";
   File.WriteAllText(path,Model.WrapInstructions(text));
   return Model.Read(path,hkl,0,false);
  };
  const string joint="EXYZ Eu1 Ce1\nEADP Eu1 Ce1\n",xy0=".333333 .666667",u0="0.04164 0.04164 0.05300 0 0 0.02082";
  Model mix=mixed("joint",joint,xy0,"10.13333",u0);
  double[] packed=mix.Packed();
  Check(mix.SiteOrders[0]==3&&mix.SiteOrders[1]==3&&mix.Parameters.Count==4&&
        Math.Abs(packed[3]-.2)<1e-12&&Math.Abs(packed[13]-.13333)<1e-12&&Math.Abs(packed[10]-1.0/3)<1e-12,
        "joint fixed mixed site retains both site-scaled occupancies");
  Check(mixed("under",joint,xy0,"10.10",u0).SiteOrders[0]==1,"underfilled mixed site remains ambiguous");
  Check(mixed("over",joint,xy0,"10.15",u0).SiteOrders[0]==1,"overfilled mixed site remains ambiguous");
  Check(mixed("xyz","EXYZ Eu1 Ce1\n",xy0,"10.13333",u0).SiteOrders[0]==1,"EXYZ alone is insufficient");
  Check(mixed("offset",joint,".3333334 .6666670","10.13333",u0).SiteOrders[0]==1,"resolved mixed site remains off axis");
  Check(mixed("parts",joint+"PART -1\n",xy0,"10.13333",u0).SiteOrders[0]==1,"negative PART suppresses mixed-site projection");
  Check(mixed("badadp",joint,xy0,"10.13333","0.04164 0.04164 0.05300 0 0 0.013").SiteOrders[0]==1,
        "mixed site requires compatible ADPs");
  // Rounding intervals touch at x=y-1=z-1=-0.1017825. The unconstrained
  // mean is outside the first interval, but the shared endpoint is valid.
  Func<string,string,string,Model> cubic=(name,y,u11)=>{
   string path=Path.Combine(directory,"diagonal_"+name+".ins");
   string text="TITL diagonal threefold axis\nCELL 0.71073 30.863 30.863 30.863 90 90 90\nZERR 4 .001 .001 .001 0 0 0\nLATT -1\nSYMM X,-Y,-Z\nSYMM -X,Y,-Z\nSYMM -X,-Y,Z\nSYMM Y,Z,X\nSFAC C\nDISP C .003 .001 1\nUNIT 4\nFVAR 1\nC1 1 -.101782 "+y+" .898217 10.33333 "+u11+" .02256 .02256 -.01004 -.01004 -.01004\nHKLF 4\nEND\n";
   File.WriteAllText(path,Model.WrapInstructions(text));
   return Model.Read(path,hkl,0,false);
  };
  Model touching=cubic("touching",".898217",".02256");
  double[] xyz=touching.Packed();
  Check(touching.SiteOrders[0]==3&&touching.Parameters.Count==4&&Math.Abs(xyz[0]+.1017825)<1e-12&&
   Math.Abs(xyz[1]-.8982175)<1e-12&&Math.Abs(xyz[2]-.8982175)<1e-12,
   "diagonal axis meets corner of coordinate rounding box");
  Model miss=cubic("miss",".898216",".02256");
  Check(miss.SiteOrders[0]==1&&miss.Parameters.Count==10,"disjoint intervals leave diagonal site free");
  Model badAdp=cubic("adp",".898217",".03500");
  Check(badAdp.SiteOrders[0]==1&&badAdp.Parameters.Count==10&&badAdp.Notices.Any(n=>n.Contains("near a special position")),
   "incompatible initial ADP prevents automatic projection");
 }
 public static int Run(string directory){directory=Path.GetFullPath(directory);Directory.CreateDirectory(directory);string table=Path.Combine(AppDomain.CurrentDomain.BaseDirectory,"spacegroups.dat"),factsPath=Path.Combine(AppDomain.CurrentDomain.BaseDirectory,"examples","higher_reference.dat");ExportChecks(table,directory);TestRoundedSites(directory);var rows=File.ReadAllLines(table).Where(s=>int.Parse(s.Split('|')[0])>=75).ToArray();string[] facts=File.ReadAllLines(factsPath);Check(rows.Length==183&&facts.Length==183,"183 conventional higher-symmetry settings; seven R:R settings intentionally excluded");var report=new StringBuilder();var cases=new StringBuilder("case|number|operations|kind\n");var tested=new HashSet<int>();var maps=new HashSet<string>();int setting=0;
  using(var gpu=new Gpu())foreach(string row in rows){string[] f=row.Split('|'),fact=facts[setting].Split('|');int number=int.Parse(f[0]);string label="high"+number.ToString("D3")+"_"+(++setting).ToString("D3"),stem=Path.Combine(directory,label);string text=Build(f,null);File.WriteAllText(stem+".ins",text);File.WriteAllText(stem+".hkl",RawData(number>=195?8:5));Model m=Model.Read(stem+".ins",stem+".hkl",0,false);string expected=number<=142?"tetragonal":number<=167?"trigonal":number<=194?"hexagonal":"cubic";Check(m.SpaceGroupNumber==number&&m.Symmetry.Count==int.Parse(fact[3])&&m.CrystalSystem==expected,label+" identification, exact closure and metric");int bit=0;for(int h=-4;h<=4;h++)for(int k=-4;k<=4;k++)for(int l=-4;l<=4;l++)if(h!=0||k!=0||l!=0)CheckAbsence(m,h,k,l,fact[4][bit++]== '1',label);Check(bit==728,label+" all Gemmi independent absence checks");if(number==146)for(int h=-3;h<=3;h++)for(int k=-3;k<=3;k++)for(int l=-3;l<=3;l++)CheckAbsence(m,h,k,l,(-h+k+l)%3!=0,label+" R centering");
   Eval truth=Calculation.Cpu(m,false);TruthData(stem+".hkl",m,truth,false);m=Model.Read(stem+".ins",stem+".hkl",0,false);bool first=tested.Add(number);Tests.Compare(m,gpu,first&&DerivativeGroups.Contains(number));var zero=new Refiner(m,gpu){GenerateMap=false};zero.Run();zero.Write(stem+"_gpu");Model rt=Model.Read(stem+"_gpu.res",stem+".hkl",0,false);Check(rt.SpaceGroupNumber==number&&rt.Parameters.Count==m.Parameters.Count&&rt.Symmetry.Count==m.Symmetry.Count,label+" RES independent-parameter/symmetry round trip");cases.AppendLine(label+"|"+number+"|"+m.Symmetry.Count+"|general");
   if(first&&NoiseGroups.Contains(number)){string noisy=stem+"_noisy";TruthData(noisy+".hkl",m,truth,true);for(int i=1;i<m.Parameters.Count;i++){string name=m.Parameters[i].Name;if(name.EndsWith(".0")||name.EndsWith(".1")||name.EndsWith(".2"))m.Parameters[i].Value+=(i%2==0?1:-1)*.0002;}m.Parameters[0].Value*=1.003;m.WriteRes(noisy+".ins",new Stats());Model fitModel=Model.Read(noisy+".ins",noisy+".hkl",30,false);var fit=new Refiner(fitModel,gpu){GenerateMap=false};fit.Run();fit.Write(noisy+"_gpu");Check(fit.Covariance!=null&&fit.FinalStats.R1<.035&&fit.FinalStats.GooF>.5&&fit.FinalStats.GooF<1.5,label+" noisy refinement and undamped full covariance");cases.AppendLine(label+"_noisy|"+number+"|"+fitModel.Symmetry.Count+"|noisy");string mapKind=number==146?"R_hex":expected;if(maps.Add(mapKind))MapCheck(fitModel,fit.Final,label);}
   if(first&&new[]{75,89,99,143,146,166,168,195,221,225}.Contains(number)){string kind=number==99?"mirror":number>=195?"cubic":number==166?"hex_origin":number>=143?"hex":"tetragonal";string special=stem+"_special_"+kind;File.WriteAllText(special+".ins",Build(f,kind));File.WriteAllText(special+".hkl",RawData(number>=195?8:5));Model sp=Model.Read(special+".ins",special+".hkl",0,false);Check(sp.SiteOrders[0]>1&&sp.Parameters.Count<m.Parameters.Count,label+" exact special-position reduction");Relation(sp,4,5,1,label+" U11=U22");if(kind=="hex"||kind=="hex_origin")Relation(sp,9,4,.5,label+" hexagonal U12=U11/2");if(kind=="cubic")Relation(sp,4,6,1,label+" cubic U11=U33");if(kind=="mirror"){Relation(sp,0,1,1,label+" mirror x=y");Relation(sp,7,8,1,label+" mirror U23=U13");}Eval se=Calculation.Cpu(sp,false);TruthData(special+".hkl",sp,se,true);sp=Model.Read(special+".ins",special+".hkl",12,false);Tests.Compare(sp,gpu,true);var sf=new Refiner(sp,gpu){GenerateMap=false};sf.Run();sf.Write(special+"_gpu");Check(sf.Covariance!=null,label+" special-site undamped covariance");Model srt=Model.Read(special+"_gpu.res",special+".hkl",0,false);Check(srt.Parameters.Count==sp.Parameters.Count&&srt.SiteOrders[0]==sp.SiteOrders[0],label+" special-site RES constraint round trip");Relation(srt,4,5,1,label+" reloaded U11=U22");if(kind=="hex"||kind=="hex_origin")Relation(srt,9,4,.5,label+" reloaded hexagonal U12=U11/2");if(kind=="mirror")Relation(srt,0,1,1,label+" reloaded x=y");cases.AppendLine(Path.GetFileName(special)+"|"+number+"|"+sp.Symmetry.Count+"|special");}
   report.AppendLine(label+"|"+f[1]+"|"+f[3]+"|"+m.Symmetry.Count+" operations|"+m.Reflections.Count+" reflections|PASS");
  }
  Check(tested.Count==156,"all156 space groups75..230, includingP trigonal andR:H");File.WriteAllText(Path.Combine(directory,"higher-validation.txt"),report.ToString());File.WriteAllText(Path.Combine(directory,"higher-cases.tsv"),cases.ToString());return 0;
 }
 static void CheckAbsence(Model m,int h,int k,int l,bool expected,string label){if(m.Absent(h,k,l)!=expected)throw new Exception(label+" independent Gemmi absence mismatch at "+h+","+k+","+l);}
}
}
