using System;
using System.IO;
using System.Linq;
using System.Text;

namespace XtalRefine {
public static class SimuCompatibilityTests {
 static void Check(bool value,string message){if(!value)throw new Exception("SIMU compatibility: "+message);Console.WriteLine("PASS SIMU: "+message);}
 static string Input(string instruction){return "TITL Synthetic SIMU component precision; not experimental data\nCELL .71073 20 21 22 90 90 90\nLATT -1\nSFAC C O\nDISP C 0 0\nDISP O 0 0\nUNIT 1 1\nFVAR 1\nWGHT 0 0\nMERG 0\nL.S. 0\n"+instruction+"\nC1 1 .2 .2 .2 11 .03 .03 .03 0 0 0\nO1 2 .27 .2 .2 11 .03 .03 .03 0 0 0\nHKLF 4\nEND\n";}
 static Model Read(string directory,string name,string instruction,string hkl){string path=Path.Combine(directory,name+".ins");File.WriteAllText(path,Input(instruction));return Model.Read(path,hkl,0,false);}
 public static int Run(string directory){directory=Path.GetFullPath(directory);Directory.CreateDirectory(directory);string hkl=Path.Combine(directory,"observations.hkl");var rows=new StringBuilder();for(int h=-2;h<=2;h++)for(int k=-2;k<=2;k++)for(int l=-2;l<=2;l++)if(h!=0||k!=0||l!=0)rows.AppendLine(h+" "+k+" "+l+" 100 1");rows.AppendLine("0 0 0 0 0");File.WriteAllText(hkl,rows.ToString());
  Model m=Read(directory,"simu","SIMU .04 .04 2 C1 O1",hkl);int n=m.Parameters.Count,a=m.Map[9],b=m.Map[19];double sigma=.04,delta=.006;Check(a>=0&&b>=0,"two independent U12 parameters");m.Parameters[a].Value=delta;
  double expected=delta*delta/(sigma*sigma);Check(Math.Abs(Calculation.RestraintTerms(m,null,null)-expected)<1e-11,"one U12 difference contributes (delta/sigma)^2, with no factor two");
  double w=1/(sigma*sigma),data=4*w;var normal=new double[n*n];var rhs=new double[n];for(int j=0;j<n;j++)normal[j*n+j]=data;Calculation.RestraintTerms(m,normal,rhs);Check(Math.Abs(normal[a*n+a]-(data+w))<1e-8&&Math.Abs(normal[b*n+b]-(data+w))<1e-8&&Math.Abs(normal[a*n+b]+w)<1e-8,"independent U12 normal block has precision 1/sigma^2");Check(Math.Abs(rhs[a]+delta*w)<1e-9&&Math.Abs(rhs[b]-delta*w)<1e-9,"independent U12 right-hand side uses the same precision");
  double[] covariance=Calculation.ParameterCovariance(m,normal,1);double diagonal=.5*(1/data+1/(data+2*w)),cross=.5*(1/data-1/(data+2*w));Check(covariance!=null&&Math.Abs(covariance[a*n+a]-diagonal)<1e-13&&Math.Abs(covariance[a*n+b]-cross)<1e-13,"covariance matches the independent two-parameter analytic inverse");
  for(int slot=4;slot<10;slot++){m.Parameters[a].Value=0;int index=m.Map[slot];double original=m.Parameters[index].Value;m.Parameters[index].Value=original+delta;Check(Math.Abs(Calculation.RestraintTerms(m,null,null)-expected)<1e-10,"Cartesian component "+slot+" has identical sigma");m.Parameters[index].Value=original;}
  m.Parameters[a].Value=delta;var equations=m.RestraintEquations(true);double[] analytical=new double[n];foreach(var equation in equations)for(int j=0;j<n;j++)analytical[j]+=2*equation.Value*equation.Gradient[j];double maximum=0;for(int j=0;j<n;j++){double saved=m.Parameters[j].Value,step=1e-6;m.Parameters[j].Value=saved+step;double plus=Calculation.RestraintTerms(m,null,null);m.Parameters[j].Value=saved-step;double minus=Calculation.RestraintTerms(m,null,null);m.Parameters[j].Value=saved;maximum=Math.Max(maximum,Math.Abs((plus-minus)/(2*step)-analytical[j]));}Check(maximum<1e-6,"full independent-parameter objective derivative agrees with central differences");
  string res=Path.Combine(directory,"simu-roundtrip.res");m.WriteRes(res,new Stats());Model reread=Model.Read(res,hkl,0,false);Check(Math.Abs(Calculation.RestraintTerms(reread,null,null)-expected)<1e-11,"RES roundtrip preserves the SIMU component objective");
  Model isor=Read(directory,"isor","ISOR .04 .04 C1",hkl);isor.Parameters[isor.Map[9]].Value=delta;
  Check(Math.Abs(Calculation.RestraintTerms(isor,null,null)-expected)<1e-11&&isor.RestraintEquationCount==6&&isor.RestraintCount==5,"ISOR compares each crystallographic Uij once with rank five");
  string tilted=Path.Combine(directory,"isor-monoclinic.ins");
  File.WriteAllText(tilted,Input("ISOR .04 .04 C1").Replace("90 90 90","90 120 90").Replace("11 .03 .03 .03 0 0 0","11 .03 .03 .03 0 .015 0"));
  Model mono=Model.Read(tilted,hkl,0,false);
  Check(Math.Abs(Calculation.RestraintTerms(mono,null,null))<1e-18,"Reciprocal beta 60 degrees gives isotropic U13 = Ueq / 2");
  mono.Parameters[mono.Map[8]].Value+=delta;
  // For beta 120 degrees, perturbing U13 by d changes Ueq by -4d/9.
  double tiltedExpected=expected*(3*16.0/81+121.0/81);
  Check(Math.Abs(Calculation.RestraintTerms(mono,null,null)-tiltedExpected)<1e-11,"ISOR projects the change of Ueq into the three diagonal entries and U13");
  ConstraintTests.Derivatives(mono);
  // Bond along a: U11 is longitudinal, U12 and U13 transverse.
  foreach(bool explicitP in new[]{false,true}){
   Model rigid=Read(directory,explicitP?"rigu-prig":"rigu-default",(explicitP?"PRIG .8\n":"")+"RIGU .004 .004 C1 O1",hkl);
   double q2=explicitP?1+.06/.64:1.4*1.4*(1+.06/.16);
   // ex = unit((1,0,0) x (.385,.618,.6854)). The two angular
   // components have powers q^2 and q^3, so their sum still has the
   // old orientation-averaged precision times two.
   double checkSum=0;
   foreach(int index in new[]{8,9}){
    int par=rigid.Map[index];rigid.Parameters[par].Value=delta;
    double frac=(index==8?.618*.618:.6854*.6854)/(.618*.618+.6854*.6854);
    double transverse=delta*delta/(.004*.004)*(frac/(q2*q2)+(1-frac)/(q2*q2*q2));
    checkSum+=Calculation.RestraintTerms(rigid,null,null);
    Check(Math.Abs(Calculation.RestraintTerms(rigid,null,null)-transverse)<1e-11,"RIGU projected transverse precision, slot "+index+", explicit PRIG "+explicitP);
    rigid.Parameters[par].Value=0;
   }
   Check(Math.Abs(checkSum-delta*delta/(.004*.004)*(1/(q2*q2)+1/(q2*q2*q2)))<1e-11,"RIGU transverse precision sum");
   rigid.Parameters[rigid.Map[4]].Value+=delta;
   double adjusted=explicitP?1+.062/.64:1.4*1.4*(1+.062/.16);
   Check(Math.Abs(Calculation.RestraintTerms(rigid,null,null)-delta*delta/(.004*.004*adjusted))<1e-11,"RIGU longitudinal precision includes updated Ueq, explicit PRIG "+explicitP);
   ConstraintTests.Derivatives(rigid);
  }
  // Independent checks for the RIGU contrast cutoff on either side of
  // |Z1-Z2| = 8. DELU remains present on both pairs.
  foreach(string symbol in new[]{"Al","Si"}){
   string test=Path.Combine(directory,"rigu_C_"+symbol+".ins");
   string s=Input("BIND C1 O1\nDELU .01 .02 C1 O1\nRIGU .004 .004 C1 O1")
      .Replace("SFAC C O","SFAC C "+symbol).Replace("DISP O","DISP "+symbol);
   File.WriteAllText(test,s);
   Model pair=Model.Read(test,hkl,0,false);
   Check(pair.AdpRestraints.Count==2&&pair.RestraintEquationCount==(symbol=="Al"?4:3),
      "DELU and RIGU longitudinal selection at C-"+symbol);
   pair.Parameters[pair.Map[9]].Value=.002;
   ConstraintTests.Derivatives(pair);
  }
  // Independent initial-scale check. Every observation is 100, so
  // residual 3 with w=2 gives an initial variance multiplier of 18.
  string wp=Path.Combine(directory,"weighted-initial.ins");
  File.WriteAllText(wp,Input("SIMU .04 .04 2 C1 O1").Replace("WGHT 0 0","WGHT .01 0"));
  Model wm=Model.Read(wp,hkl,3,false);
  wm.Parameters[wm.Map[9]].Value=delta;
  wm.ResetCycleWeights();
  int nw=wm.Reflections.Count;
  var ev=new Eval(nw,n,false){Intensity=Enumerable.Repeat(97.0,nw).ToArray()};
  double[] ww=Enumerable.Repeat(2.0,nw).ToArray();
  wm.InitializeCycleWeight(ev,ww);
  Check(Math.Abs(wm.cycleWeight-18)<1e-12,"first-cycle mean w(Fo2-Fc2)^2");
  ev.Intensity[0]=10;
  wm.InitializeCycleWeight(ev,ww);
  var wh=new double[n*n];var wb=new double[n];
  double obj=Calculation.RestraintTerms(wm,wh,wb);
  Check(Math.Abs(obj-18*expected)<1e-12&&Math.Abs(wh[a*n+a]-18*w)<1e-8&&Math.Abs(wb[a]+18*delta*w)<1e-9,
    "same held precision for objective, normal matrix and RHS");
  wm.SetCycleWeight(2.0*nw,nw);
  Check(Math.Abs(Calculation.RestraintTerms(wm,null,null)-2*expected)<1e-12,"next accepted residual updates multiplier");
  wm.ResetCycleWeights();
  wm.SetCycleWeight(200.0*nw,nw);
  Check(wm.cycleWeight==1,"gross starting-model residual does not inflate first-cycle precision");
  wm.SetCycleWeight(200.0*nw,nw);
  Check(wm.cycleWeight==200,"do not clip accepted-cycle variance");
  wm.WeightA=0;
  wm.ResetCycleWeights();
  wm.InitializeCycleWeight(ev,ww);
  Check(wm.cycleWeight==1,"sigma-only observations retain absolute scale");

  // A riding H Uiso neither drifts within a trial nor lags by a cycle
  // after the final parent value has changed.
  string hp=Path.Combine(directory,"ridingU.ins");
  string hs=Input("").Replace("SFAC C O","SFAC C O H").Replace("UNIT 1 1","DISP H 0 0\nUNIT 1 1 1")
    .Replace("O1 2 .27","AFIX 3\nH1 3 .15 .2 .2 11 -1.2\nAFIX 0\nO1 2 .27");
  File.WriteAllText(hp,hs);
  Model hm=Model.Read(hp,hkl,5,false);
  var initial=hm.Dependencies();
  Check(initial.Starts[15]>initial.Starts[14],"riding Uiso parent linkage outside a step");
  hm.ResetCycleWeights();
  double u0=hm.Packed()[14];
  hm.Parameters[hm.Map[4]].Value+=.009;
  var dep=hm.Dependencies();
  Check(Math.Abs(u0-.036)<1e-10&&Math.Abs(hm.Packed()[14]-u0)<1e-10&&dep.Starts[14]==dep.Starts[15],
    "riding Uiso and Jacobian held constant within one trial");
  hm.FreezeAdpFrame(null);
  Check(Math.Abs(hm.Packed()[14]-.0396)<1e-10,"riding Uiso refreshed from final anisotropic parent");
  // XTR 13.20. Use a genuinely anisotropic endpoint inside the PD cone.
  foreach(string type in new string[]{"ISOR","SIMU"}){
   string fp=Path.Combine(directory,"strong-"+type+".ins");
   File.WriteAllText(fp,Input(type+" .001 .001 C1"+(type=="SIMU"?" O1":"")));
   foreach(double shift in new double[]{-.015,-.010,-.005,.005,.010,.015}){
    Model z=Model.Read(fp,hkl,3,false);
    int iz=z.Map[9],nn=z.Parameters.Count;
    z.Parameters[iz].Value=shift;
    z.ResetCycleWeights();
    double[] h0=new double[nn*nn],b0=new double[nn];
    double start=Calculation.RestraintTerms(z,h0,b0);
    double limited=Math.Max(-.01,Math.Min(.01,shift));
    if(Math.Abs(start-shift*shift*1e6)>1e-7||Math.Abs(h0[iz*nn+iz]-1e6)>1e-6||Math.Abs(b0[iz]+limited*1e6)>1e-6)
     throw new Exception(type+" component anchor, normal or RHS mismatch");
    foreach(double offset in new double[]{0.0,.0008,-.0008}){
     z.Parameters[iz].Value=shift+offset;
     double[] hn=new double[nn*nn],bn=new double[nn];
     double trial=Calculation.RestraintTerms(z,hn,bn);
     if(Math.Abs(trial-start-1e6*(offset*offset+2*limited*offset))>1e-7)
      throw new Exception(type+" frozen-trial target not quadratic");
     for(int k=0;k<nn;k++){
      double v=z.Parameters[k].Value,step=1e-7;
      z.Parameters[k].Value=v+step;
      double plus=Calculation.RestraintTerms(z,null,null);
      z.Parameters[k].Value=v-step;
      double minus=Calculation.RestraintTerms(z,null,null);
      z.Parameters[k].Value=v;
      if(Math.Abs((plus-minus)/(2*step)+2*bn[k])>1e-5)
       throw new Exception(type+" frozen-trial derivative mismatch at parameter "+k);
     }
    }
    z.Parameters[iz].Value=shift*.5;
    z.FreezeAdpFrame(null);
    if(Math.Abs(Calculation.RestraintTerms(z,null,null)-start*.25)>1e-7)
     throw new Exception(type+" failed to restore raw model penalty after re-anchoring");
    Model zer=Model.Read(fp,hkl,0,false);
    zer.Parameters[iz].Value=shift;
    zer.ResetCycleWeights();
    double[] rhs0=new double[nn];
    Calculation.RestraintTerms(zer,new double[nn*nn],rhs0);
    if(Math.Abs(rhs0[iz]+shift*1e6)>1e-6)
     throw new Exception(type+" zero-cycle derivative mismatch");
   }
   Check(true,type+" signed 5/10/15 sigma anchors, trial RHS, curvature, finite differences and raw model penalties");
  }
  // A gross absolute distance violation changes the held precision, not
  // the target or the raw penalty. Check both signs around 100 sigma.
  foreach(string type in new string[]{"DFIX","DANG"}){
   foreach(double gap in new double[]{-.2,-.1,-.05,.05,.1,.2}){
    string fp=Path.Combine(directory,"gross-"+type+".ins");
    File.WriteAllText(fp,Input(type+" "+(1.4-gap).ToString("F4",Model.CI)+" .001 C1 O1"));
    Model z=Model.Read(fp,hkl,3,false);
    z.ResetCycleWeights();
    int iz=z.Map[10],nn=z.Parameters.Count;
    double[] h0=new double[nn*nn],b0=new double[nn];
    double start=Calculation.RestraintTerms(z,h0,b0);
    double mult=Math.Min(1,.1/Math.Abs(gap)),prec=1e6*mult*mult;
    if(Math.Abs(start-gap*gap*1e6)>1e-6||Math.Abs(h0[iz*nn+iz]-400*prec)>1e-4||Math.Abs(b0[iz]+gap*prec*20)>1e-5)
     throw new Exception(type+" held precision mismatch");
    foreach(double offset in new double[]{0.0,.0001,-.0001}){
     z.Parameters[iz].Value=.27+offset;
     double[] hn=new double[nn*nn],bn=new double[nn];
     double trial=Calculation.RestraintTerms(z,hn,bn);
     if(Math.Abs(trial-start-prec*(400*offset*offset+40*gap*offset))>1e-6)
      throw new Exception(type+" inconsistent trial target");
     for(int k=0;k<nn;k++){
      double v=z.Parameters[k].Value,step=1e-6;
      z.Parameters[k].Value=v+step;
      double plus=Calculation.RestraintTerms(z,null,null);
      z.Parameters[k].Value=v-step;
      double minus=Calculation.RestraintTerms(z,null,null);
      z.Parameters[k].Value=v;
      if(Math.Abs((plus-minus)/(2*step)+2*bn[k])>.001)
       throw new Exception(type+" frozen-trial derivative mismatch at parameter "+k);
     }
    }
    z.Parameters[iz].Value=.27-gap/40;
    z.FreezeAdpFrame(null);
    if(Math.Abs(Calculation.RestraintTerms(z,null,null)-start*.25)>1e-6)
     throw new Exception(type+" model penalty not refreshed");
   }
   Check(true,type+" signed 50/100/200 sigma held precision, normal equations, finite differences and refreshed penalties");
  }
  // An isotropic U contributes the reciprocal metric, including the
  // off-diagonal term cos(beta*) U. Reordering atoms cannot alter the cost.
  foreach(bool reverse in new[]{false,true}){
   string fp=Path.Combine(directory,reverse?"iso-first.ins":"aniso-first.ins");
   string ca="C1 1 .2 .2 .2 11 .030 .040 .050 .002 .015 .003";
   string oi="O1 2 .27 .2 .2 11 .040";
   string rawMixed=Input("SIMU .01 .01 2 C1 O1").Replace("90 90 90","90 120 90");
   string hdr=rawMixed.Substring(0,rawMixed.IndexOf("\nC1 1 ",StringComparison.Ordinal));
   File.WriteAllText(fp,hdr+"\n"+(reverse?oi+"\n"+ca:ca+"\n"+oi)+"\nHKLF 4\nEND\n");
   Model z=Model.Read(fp,hkl,2,false);z.ResetCycleWeights();
   int nz=z.Parameters.Count,ia=z.Map[reverse?18:8],ib=z.Map[reverse?4:14];
   double[] hn=new double[nz*nz],bn=new double[nz];
   double f0=Calculation.RestraintTerms(z,hn,bn);
   Check(Math.Abs(f0-2.38)<1e-10&&z.RestraintEquationCount==6,"mixed SIMU monoclinic objective, reversed="+reverse);
   Check(Math.Abs(hn[ia*nz+ib]+5000)<1e-7&&Math.Abs(hn[ib*nz+ib]-32500)<1e-7,
    "mixed SIMU reciprocal-metric normal block, reversed="+reverse);
   for(int j=0;j<nz;j++){
    double v=z.Parameters[j].Value,hstep=1e-7;
    z.Parameters[j].Value=v+hstep;double fp1=Calculation.RestraintTerms(z,null,null);
    z.Parameters[j].Value=v-hstep;double fm1=Calculation.RestraintTerms(z,null,null);
    z.Parameters[j].Value=v;
    if(Math.Abs((fp1-fm1)/(2*hstep)+2*bn[j])>1e-5)throw new Exception("mixed SIMU central difference");
   }
   Check(true,"mixed SIMU derivatives in both atom orders");
  }
  foreach(bool terminal in new[]{false,true}){
   string fp=Path.Combine(directory,terminal?"terminal-h.ins":"internal-h.ins");
   string htxt=Input("SIMU .02 .04 2 C1 H1").Replace("SFAC C O","SFAC C O H")
    .Replace("UNIT 1 1","DISP H 0 0\nUNIT 2 1 1").Replace("HKLF 4",
      "C2 1 "+(terminal?".43":".13")+" .2 .2 11 .03\nH1 3 .2 .24 .2 11 .04\nHKLF 4");
   File.WriteAllText(fp,htxt);
   Model zm=Model.Read(fp,hkl,0,false);
   Check(zm.AdpRestraints.Count==1&&Math.Abs(zm.AdpRestraints[0].Sigma-(terminal?.04:.02))<1e-11,
    "SIMU explicit H uses heavy-atom terminal status="+terminal);
  }
  // In P1 both endpoints can see the same neighbouring-cell pivot.
  // A different translation of that pivot does not complete a 1,3 path.
  foreach(bool sameCell in new[]{true,false}){
   string fp=Path.Combine(directory,sameCell?"common-image.ins":"different-images.ins");
   string header=Input("").Split(new[]{"\nC1 1 "},StringSplitOptions.None)[0];
   File.WriteAllText(fp,header+"\nSAME .02 .04 C3 C4\n"+
     "C1 1 .98 .20 .20 11 .03\nC2 1 "+(sameCell?".98":".11")+" .32 .20 11 .03\n"+
     "C3 1 .50 .20 .20 11 .03\nC4 1 .50 .31 .20 11 .03\nO1 2 .045 .26 .20 11 .03\nHKLF 4\nEND\n");
   Model z=Model.Read(fp,hkl,0,false);
   Check(z.SimilarityRestraints.Count==(sameCell?1:0),"SAME 1,3 path has one common image="+sameCell);
   if(sameCell){
    Check(Math.Abs(z.SimilarityRestraints[0].Sigma-.04)<1e-12,"SAME uses the 1,3 sigma for a symmetry bridge");
    ConstraintTests.Derivatives(z);
   }
  }
  foreach(double sof in new[]{.599,.600,.601}){
   string fp=Path.Combine(directory,"bump-"+sof.ToString("F3",Model.CI)+".ins");
   string header=Input("").Split(new[]{"\nC1 1 "},StringSplitOptions.None)[0];
   File.WriteAllText(fp,header+"\nBUMP\nC1 1 .1 .1 .1 10.5 .03\nC2 1 .255 .1 .1 "+
    (10+sof).ToString("F3",Model.CI)+" .03\nHKLF 4\nEND\n");
   Model z=Model.Read(fp,hkl,2,false);z.ResetCycleWeights();
   int expectedN=sof<.6?0:1;
   Check(z.RestraintEquationCount==expectedN&&
      Math.Abs(Calculation.RestraintTerms(z,null,null)-expectedN*100)<1e-7,
      "BUMP site SOF sum "+(.5+sof).ToString("F3",Model.CI));
   ConstraintTests.Derivatives(z);
  }
  {
   string fp=Path.Combine(directory,"bump-variable.ins");
   string header=Input("").Split(new[]{"\nC1 1 "},StringSplitOptions.None)[0];
   File.WriteAllText(fp,header.Replace("FVAR 1","FVAR 1 .65")+
    "\nBUMP\nC1 1 .1 .1 .1 10.5 .03\nC2 1 .255 .1 .1 21 .03\nHKLF 4\nEND\n");
   Model z=Model.Read(fp,hkl,2,false);z.ResetCycleWeights();
   z.Parameters[z.Map[13]].Value=.45;
   Check(z.RestraintEquationCount==1&&Calculation.RestraintTerms(z,null,null)>99,
     "BUMP retains the same SOF screen across trial shifts");
   z.FreezeAdpFrame(null);
   Check(z.RestraintEquationCount==0&&Calculation.RestraintTerms(z,null,null)==0,
     "BUMP refreshes SOF screen at the next accepted model");
  }
  File.WriteAllText(Path.Combine(directory,"simu-compatibility-validation.txt"),"PASS: independent analytic component objective, normal matrix/RHS, covariance, central derivatives, RES roundtrip and ISOR separation.\n");return 0;
 }
}
}
