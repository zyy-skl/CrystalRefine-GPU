using System;
using System.Text;
using System.Linq;
using System.Threading.Tasks;
using System.Collections.Generic;

namespace XtalRefine {
public sealed class XlParameterInfo {
 public int Index;
 public int PrimaryAtom;
 public string TypeTag;
 public string TargetTag;
 public string CompactLabel;
 public string TableLabel;
 public string OlexSelectAtom;
 public string ContextHint;
 public bool IsGlobal;
 public bool IsRebasedIncrement;
 public bool IsAdp;
}

public sealed class CycleShiftRecord {
 internal int ListStart,ListEnd;
 internal string ListTitle;
 public int Cycle;
 public int MaxRawParamIndex;
 public double MaxRawAbsShift;
 public double MaxRawSignedShift;
 public double MaxSiteShiftA;
 public int MaxSiteAtom;
 public double MaxSignedDu;
 public int MaxDuAtom;
 public int DampingAttempts;
 public double UsedDamping;
 public string FirstRejectReason;
 public double[] Step;
}

public struct CorrelationPair {
 public int I;
 public int J;
 public double Correlation;
}

public sealed class ShiftDiagnosticsResult {
 public double MeanShiftOverSu=double.NaN;
 public double MaxShiftOverSu=double.NaN;
 public double SignedMaxShiftOverSu=double.NaN;
 public int MaxShiftOverSuParameter=-1;
 public string MaxShiftOverSuLabel;
 public string MaxShiftOverSuAtom;
 public string MaxShiftOverSuCause;
 public double MaxSiteShiftAngstrom=double.NaN;
 public string MaxSiteShiftAtom;
 public double MaxAdpShift=double.NaN;
 public string MaxAdpShiftAtom;
 public string TableHeaderAndRows;
 public string LstTableHeaderAndRows;
 public bool ShowTableOnConsole;
 public string MeanMaxSummaryLine;
 public string MaxDetail;
 public int AboveLimit,ValidCount;
 public string SiteAdpSummaryLine;
 public string EarlyStopDiagnosticLine;
 public string CorrelationBlock;
 public bool ShowCorrelationOnConsole;
}

public sealed partial class Model {
 XlParameterInfo[] cachedXlParameters;

 public static string FormatXlAtomName(Atom a){
  if(a==null)return "";
  if(a.Part==0)return a.Name;
  int ap=Math.Abs(a.Part);
  if(ap>=1&&ap<=26)return a.Name+"^"+((char)('a'+ap-1)).ToString();
  return a.Name+"_"+a.Part.ToString(CI);
 }

 public string FormatXlAtomIndex(int atomIndex){
  if(atomIndex<0||atomIndex>=Atoms.Count)return "";
  return FormatXlAtomName(Atoms[atomIndex]);
 }

 public XlParameterInfo[] GetXlParameterInfos(){
  if(cachedXlParameters!=null&&cachedXlParameters.Length==Parameters.Count)return cachedXlParameters;
  int np=Parameters.Count,na=Atoms.Count;
  var infos=new XlParameterInfo[np];
  var atomByName=new Dictionary<string,int>(na,StringComparer.OrdinalIgnoreCase);
  for(int a=0;a<na;a++)atomByName[Atoms[a].Name]=a;

  // Map each parameter to all atoms whose slots depend linearly on it (for FVAR / EXYZ / EADP / special sites).
  var dependentAtoms=new List<int>[np];
  var dependentSofAtoms=new List<int>[np];
  for(int p=0;p<np;p++){
   dependentAtoms[p]=new List<int>();
   dependentSofAtoms[p]=new List<int>();
  }
  if(Map!=null&&Map.Length==na*10){
   for(int a=0;a<na;a++){
    int count=Atoms[a].Isotropic?5:10;
    for(int j=0;j<count;j++){
     int slot=a*10+j;
     if(siteLinear!=null&&slot<siteLinear.Length&&siteLinear[slot]!=null&&siteLinear[slot].Count>0){
      foreach(var kv in siteLinear[slot]){
       int pidx=kv.Key;
       if(pidx>=0&&pidx<np&&Math.Abs(kv.Value)>1e-14){
        if(!dependentAtoms[pidx].Contains(a))dependentAtoms[pidx].Add(a);
        if(j==3&&!dependentSofAtoms[pidx].Contains(a))dependentSofAtoms[pidx].Add(a);
       }
      }
     }else if(Map[slot]>=0&&Map[slot]<np&&Math.Abs(Coefficient[slot])>1e-14){
      int pidx=Map[slot];
      if(!dependentAtoms[pidx].Contains(a))dependentAtoms[pidx].Add(a);
      if(j==3&&!dependentSofAtoms[pidx].Contains(a))dependentSofAtoms[pidx].Add(a);
     }
    }
   }
  }

  var torsionGroupByParam=new Dictionary<int,HydrogenGroup>();
  var stretchGroupByParam=new Dictionary<int,HydrogenGroup>();
  for(int gi=0;gi<Hydrogens.Count;gi++){
   HydrogenGroup hg=Hydrogens[gi];
   if(hg.TorsionParameter>=0&&hg.TorsionParameter<np)torsionGroupByParam[hg.TorsionParameter]=hg;
   if(hg.ScaleParameter>=0&&hg.ScaleParameter<np)stretchGroupByParam[hg.ScaleParameter]=hg;
  }

  var rigidByParam=new Dictionary<int,Tuple<RigidGroup,string>>();
  for(int gi=0;gi<RigidGroups.Count;gi++){
   RigidGroup rg=RigidGroups[gi];
   if(rg.RxParameter>=0&&rg.RxParameter<np)rigidByParam[rg.RxParameter]=Tuple.Create(rg,"rotX");
   if(rg.RyParameter>=0&&rg.RyParameter<np)rigidByParam[rg.RyParameter]=Tuple.Create(rg,"rotY");
   if(rg.RzParameter>=0&&rg.RzParameter<np)rigidByParam[rg.RzParameter]=Tuple.Create(rg,"rotZ");
   if(rg.ScaleParameter>=0&&rg.ScaleParameter<np)rigidByParam[rg.ScaleParameter]=Tuple.Create(rg,"size");
  }

  var basfIndexByParam=new Dictionary<int,int>();
  if(BasfParameterIndices!=null){
   for(int bi=0;bi<BasfParameterIndices.Length;bi++){
    int pidx=BasfParameterIndices[bi];
    if(pidx>=0&&pidx<np)basfIndexByParam[pidx]=bi+1;
   }
  }

  string[] slotNames={"x","y","z","sof","U11","U22","U33","U23","U13","U12"};
  for(int p=0;p<np;p++){
   string rawName=Parameters[p].Name??("P"+(p+1).ToString(CI));
   var info=new XlParameterInfo{Index=p,PrimaryAtom=-1};
   HydrogenGroup hg;
   Tuple<RigidGroup,string> rgEntry;
   int basfNum;
   int fvNum;
   if(p==0&&string.Equals(rawName,"scale(F)",StringComparison.Ordinal)){
    info.TypeTag="OSF";
    info.TargetTag="";
    info.CompactLabel="OSF";
    info.TableLabel=" OSF";
    info.IsGlobal=true;
    info.ContextHint="overall scale factor";
   }else if(p==ExtinctionIndex||string.Equals(rawName,"EXTI",StringComparison.Ordinal)){
    info.TypeTag="EXTI";
    info.TargetTag="";
    info.CompactLabel="EXTI";
    info.TableLabel="EXTI";
    info.IsGlobal=true;
    info.ContextHint="isotropic extinction";
   }else if(p==FlackIndex){
    info.TypeTag="BASF";
    info.TargetTag="1";
    info.CompactLabel="BASF 1";
    info.TableLabel="BASF  1";
    info.IsGlobal=true;
    info.ContextHint="inversion-twin Flack x";
   }else if(basfIndexByParam.TryGetValue(p,out basfNum)){
    string bStr=basfNum.ToString(CI);
    info.TypeTag="BASF";
    info.TargetTag=bStr;
    info.CompactLabel="BASF "+bStr;
    info.TableLabel=basfNum<10?("BASF  "+bStr):("BASF "+bStr);
    info.IsGlobal=true;
    info.ContextHint="twin domain "+(basfNum+1).ToString(CI)+" fraction";
   }else if(rawName.StartsWith("FVAR",StringComparison.Ordinal)&&int.TryParse(rawName.Substring(4),System.Globalization.NumberStyles.Integer,CI,out fvNum)){
    string fStr=fvNum.ToString(CI);
    info.TypeTag="FVAR";
    info.TargetTag=fStr;
    info.CompactLabel="FVAR "+fStr;
    info.TableLabel=fvNum<10?("FVAR  "+fStr):("FVAR "+fStr);
    info.IsGlobal=true;
    List<int> sofList=dependentSofAtoms[p];
    List<int> anyList=sofList.Count>0?sofList:dependentAtoms[p];
    if(anyList.Count>0){
     int takeSel=Math.Min(6,anyList.Count);
     var selNames=new string[takeSel];
     for(int k=0;k<takeSel;k++)selNames[k]=FormatXlAtomName(Atoms[anyList[k]]);
     info.OlexSelectAtom=string.Join(" ",selNames);
     info.PrimaryAtom=anyList[0];
     int previewCount=Math.Min(4,anyList.Count);
     var preview=new string[previewCount];
     for(int k=0;k<previewCount;k++)preview[k]=FormatXlAtomName(Atoms[anyList[k]]);
     string kindDesc=sofList.Count>0?"disorder/free occupancy":"free variable";
     info.ContextHint=kindDesc+" ("+anyList.Count.ToString(CI)+" atom"+(anyList.Count==1?"":"s")+": "+string.Join(",",preview)+(anyList.Count>previewCount?",...":"")+")";
    }else{
     bool inRestr=false;
     for(int ri=0;ri<Restraints.Count;ri++)if(Restraints[ri].TargetParameter==p){inRestr=true;break;}
     info.ContextHint=inRestr?"DFIX/DANG free-variable target":"free variable";
    }
   }else if(torsionGroupByParam.TryGetValue(p,out hg)){
    int repAtom=hg.Atoms.Count>0?hg.Atoms[0]:hg.Parent;
    string atomXl=FormatXlAtomIndex(repAtom);
    string parentXl=FormatXlAtomIndex(hg.Parent);
    info.PrimaryAtom=repAtom;
    info.TypeTag="tors";
    info.TargetTag=atomXl;
    info.CompactLabel="tors "+atomXl;
    info.TableLabel="tors "+atomXl;
    info.OlexSelectAtom=atomXl;
    info.IsRebasedIncrement=true;
    info.ContextHint="rotating H torsion (AFIX "+hg.Code.ToString(CI)+" on "+parentXl+")";
   }else if(stretchGroupByParam.TryGetValue(p,out hg)){
    int repAtom=hg.Atoms.Count>0?hg.Atoms[0]:hg.Parent;
    string atomXl=FormatXlAtomIndex(repAtom);
    string parentXl=FormatXlAtomIndex(hg.Parent);
    info.PrimaryAtom=repAtom;
    info.TypeTag="dist";
    info.TargetTag=atomXl;
    info.CompactLabel="dist "+atomXl;
    info.TableLabel="dist "+atomXl;
    info.OlexSelectAtom=atomXl;
    info.ContextHint="X-H distance stretch (AFIX "+hg.Code.ToString(CI)+" on "+parentXl+")";
   }else if(rigidByParam.TryGetValue(p,out rgEntry)){
    RigidGroup rg=rgEntry.Item1;
    string rKind=rgEntry.Item2;
    string pivotXl=FormatXlAtomIndex(rg.Pivot);
    info.PrimaryAtom=rg.Pivot;
    info.TypeTag=rKind;
    info.TargetTag=pivotXl;
    info.CompactLabel=rKind+" "+pivotXl;
    info.TableLabel=rKind+" "+pivotXl;
    info.OlexSelectAtom=pivotXl;
    info.IsRebasedIncrement=(rKind!="size"&&rg.LocalFrame==null);
    info.ContextHint=(rKind=="size"?"variable-metric rigid scale":"rigid-group rotation")+" (AFIX "+rg.Code.ToString(CI)+" pivot "+pivotXl+")";
   }else{
    int dot=rawName.LastIndexOf('.');
    int slotNum;
    int ai=-1;
    if(dot>0&&int.TryParse(rawName.Substring(dot+1),System.Globalization.NumberStyles.Integer,CI,out slotNum)&&slotNum>=0&&slotNum<10&&atomByName.TryGetValue(rawName.Substring(0,dot),out ai)){
     string atomXl=FormatXlAtomName(Atoms[ai]);
     string sTag=(slotNum==4&&Atoms[ai].Isotropic)?"Uiso":slotNames[slotNum];
     info.PrimaryAtom=ai;
     info.TypeTag=sTag;
     info.TargetTag=atomXl;
     info.CompactLabel=sTag+" "+atomXl;
     if(sTag.Length==1)info.TableLabel="  "+sTag+"  "+atomXl;
     else if(sTag.Length==3)info.TableLabel=" "+sTag+" "+atomXl;
     else info.TableLabel=sTag+" "+atomXl;
     info.OlexSelectAtom=atomXl;
     info.IsAdp=(slotNum>=4);
     List<int> shared=dependentAtoms[p];
     if(shared.Count>1){
      int takeSh=Math.Min(3,shared.Count);
      var shNames=new string[takeSh];
      for(int k=0;k<takeSh;k++)shNames[k]=FormatXlAtomName(Atoms[shared[k]]);
      info.ContextHint=(info.IsAdp?"EADP":"EXYZ")+" shared ("+string.Join(",",shNames)+(shared.Count>takeSh?",...":"")+")";
     }else if(SiteOrders!=null&&ai<SiteOrders.Length&&SiteOrders[ai]>1){
      info.ContextHint="special position (order "+SiteOrders[ai].ToString(CI)+")";
     }
    }else{
     info.TypeTag="";
     info.TargetTag=rawName;
     info.CompactLabel=rawName;
     info.TableLabel=" "+rawName;
    }
   }
   infos[p]=info;
  }
  cachedXlParameters=infos;
  return infos;
 }

 public string DescribeInvalidState(){
  for(int i=0;i<Restraints.Count;i++){
   if(Restraints[i].TargetAt(this)<=0)return "DFIX/DANG FVAR target <= 0";
  }
  if(Parameters.Count>0&&Parameters[0].Value<=1e-12)return "OSF <= 0";
  if(ExtinctionIndex>=0&&Parameters[ExtinctionIndex].Value<0.0)return "EXTI < 0";
  XlParameterInfo[] infos=GetXlParameterInfos();
  for(int i=0;i<Parameters.Count;i++){
   double v=Parameters[i].Value;
   if(double.IsNaN(v)||double.IsInfinity(v))return "non-finite "+infos[i].CompactLabel;
  }
  if(BasfParameterIndices!=null){
   double sumBasf=0;
   for(int i=0;i<BasfParameterIndices.Length;i++){
    int idx=BasfParameterIndices[i];
    double bv=Parameters[idx].Value;
    if(bv<-0.75||bv>1.75)return infos[idx].CompactLabel+" out of bounds ("+bv.ToString("F3",CI)+")";
    sumBasf+=bv;
   }
   if(1.0-sumBasf<-0.75||1.0-sumBasf>1.75)return "primary twin domain fraction out of bounds ("+(1.0-sumBasf).ToString("F3",CI)+")";
  }
  for(int i=0;i<RigidGroups.Count;i++){
   int sp=RigidGroups[i].ScaleParameter;
   if(sp>=0){
    double sv=Parameters[sp].Value;
    if(sv<=0.1||sv>=10.0)return infos[sp].CompactLabel+" scale out of bounds ("+sv.ToString("F3",CI)+")";
   }
  }
  for(int i=0;i<Hydrogens.Count;i++){
   int sp=Hydrogens[i].ScaleParameter;
   if(sp>=0){
    double sv=Parameters[sp].Value;
    if(sv<=0.1||sv>=10.0)return infos[sp].CompactLabel+" stretch out of bounds ("+sv.ToString("F3",CI)+")";
   }
  }
  double[] p=Packed();
  for(int a=0;a<Atoms.Count;a++){
   int i=a*10;
   string axl=FormatXlAtomName(Atoms[a]);
   double maxSof=1.0/(SiteOrders==null?1:SiteOrders[a])+1e-5;
   if(p[i+3]<0)return "negative sof for "+axl;
   if(p[i+3]>maxSof)return "sof > site limit for "+axl;
   if(RecoverySite(a)){
    if(!AdpFeasible(p,a))return "ADP outside recovery bounds for "+axl;
    continue;
   }
   if(Atoms[a].Isotropic){
    if(p[i+4]<=0)return "NPD Uiso <= 0 for "+axl;
    if(p[i+4]>5)return "Uiso > 5 for "+axl;
   }else{
    double x=p[i+4],y=p[i+5],z=p[i+6],yz=p[i+7],xz=p[i+8],xy=p[i+9];
    if(x<=0||x*y-xy*xy<=0||x*y*z+2*xy*xz*yz-x*yz*yz-y*xz*xz-z*xy*xy<=0)return "NPD Uij for "+axl;
   }
  }
  return "invalid trial state";
 }

 internal void ComputePrincipalAdpValues(double[] packed,int atomIndex,out double uMin,out double uMid,out double uMax){
  if(atomIndex<0||atomIndex>=Atoms.Count||packed==null||packed.Length<(atomIndex+1)*10){
   uMin=uMid=uMax=double.NaN;return;
  }
  if(Atoms[atomIndex].Isotropic){
   double uIso=packed[atomIndex*10+4];
   uMin=uMid=uMax=uIso;return;
  }
  double[] u=Tensor(packed,atomIndex,AnisoTensorBasis(Orthogonal()));
  double a00=u[0],a01=0.5*(u[1]+u[3]),a02=0.5*(u[2]+u[6]),a11=u[4],a12=0.5*(u[5]+u[7]),a22=u[8];
  for(int sweep=0;sweep<12;sweep++){
   double off=Math.Abs(a01)+Math.Abs(a02)+Math.Abs(a12);
   if(off<1e-15)break;
   JacobiRotate3(ref a00,ref a11,ref a01,ref a02,ref a12);
   JacobiRotate3(ref a00,ref a22,ref a02,ref a01,ref a12);
   JacobiRotate3(ref a11,ref a22,ref a12,ref a01,ref a02);
  }
  double e0=a00,e1=a11,e2=a22,tmp;
  if(e0>e1){tmp=e0;e0=e1;e1=tmp;}
  if(e1>e2){tmp=e1;e1=e2;e2=tmp;}
  if(e0>e1){tmp=e0;e0=e1;e1=tmp;}
  uMin=e0;uMid=e1;uMax=e2;
 }

 static void JacobiRotate3(ref double app,ref double aqq,ref double apq,ref double apr,ref double aqr){
  if(Math.Abs(apq)<1e-16)return;
  double tau=(aqq-app)/(2.0*apq);
  double t=tau>=0.0?1.0/(tau+Math.Sqrt(1.0+tau*tau)):-1.0/(-tau+Math.Sqrt(1.0+tau*tau));
  double c=1.0/Math.Sqrt(1.0+t*t),s=t*c;
  double dpp=app-t*apq,dqq=aqq+t*apq;
  app=dpp;aqq=dqq;apq=0.0;
  double npr=c*apr-s*aqr,nqr=s*apr+c*aqr;
  apr=npr;aqr=nqr;
 }
}

public static class ShiftDiagnostics {
 // Thresholds aligned with Olex2 diagnostics.phil (grade1=0.001, grade2=0.005, grade3=0.010, grade4=0.015) and SHELXL MORE 1 (1.2).
 public const double OlexZeroDisplayCutoff=0.001;
 public const double NonConvergedCutoff=0.005;
 public const double ShelxlDefaultTableCutoff=1.2;
 public const double CorrelationCutoff=0.500;

 public static CycleShiftRecord MeasureAcceptedCycle(Model m,int cycleNumber,double[] packedBefore,double[] packedAfter,double[] step,int dampingAttempts,double usedDamping,string firstRejectReason){
  var rec=new CycleShiftRecord{
   Cycle=cycleNumber,
   DampingAttempts=dampingAttempts,
   UsedDamping=usedDamping,
   FirstRejectReason=firstRejectReason,
   Step=(double[])step.Clone(),
   MaxRawParamIndex=-1,
   MaxSiteAtom=-1,
   MaxDuAtom=-1
  };
  for(int i=0;i<step.Length;i++){
   double ax=Math.Abs(step[i]);
   if(ax>rec.MaxRawAbsShift||rec.MaxRawParamIndex<0){
    rec.MaxRawAbsShift=ax;
    rec.MaxRawSignedShift=step[i];
    rec.MaxRawParamIndex=i;
   }
  }
  int na=m.Atoms.Count;
  if(na>0&&packedBefore!=null&&packedAfter!=null&&packedBefore.Length>=na*10&&packedAfter.Length>=na*10){
   double[] metric=m.Metric;
   double[] ueqCoeff=m.UeqCoefficients();
   double maxAbsDu=-1.0;
   for(int a=0;a<na;a++){
    int o=a*10;
    double dx=packedAfter[o]-packedBefore[o];
    double dy=packedAfter[o+1]-packedBefore[o+1];
    double dz=packedAfter[o+2]-packedBefore[o+2];
    double distA=metric!=null?Math.Sqrt(Math.Max(0.0,Model.Quadratic(metric,dx,dy,dz))):Math.Sqrt(dx*dx+dy*dy+dz*dz);
    if(distA>rec.MaxSiteShiftA||rec.MaxSiteAtom<0){
     rec.MaxSiteShiftA=distA;
     rec.MaxSiteAtom=a;
    }
    if(m.Atoms[a].UParent<0){
     double du;
     if(m.Atoms[a].Isotropic){
      du=packedAfter[o+4]-packedBefore[o+4];
     }else if(ueqCoeff!=null){
      du=0.0;
      for(int j=0;j<6;j++)du+=ueqCoeff[j]*(packedAfter[o+4+j]-packedBefore[o+4+j]);
     }else{
      du=((packedAfter[o+4]-packedBefore[o+4])+(packedAfter[o+5]-packedBefore[o+5])+(packedAfter[o+6]-packedBefore[o+6]))/3.0;
     }
     double adu=Math.Abs(du);
     if(adu>maxAbsDu){
      maxAbsDu=adu;
      rec.MaxSignedDu=du;
      rec.MaxDuAtom=a;
     }
    }
   }
  }
  return rec;
 }

 internal static string RatioText(double value){
  // Keep the displayed value on the correct side of the convergence test.
  double a=Math.Abs(value);
  if(a>0.0&&a<0.00001)return value.ToString("E3",Model.CI);
  if(Math.Abs(a-NonConvergedCutoff)<0.000005&&a!=NonConvergedCutoff)
   return value.ToString(a.ToString("G9",Model.CI)=="0.005"?"R":"G9",Model.CI);
  return value.ToString("F5",Model.CI);
 }
 internal static string RatioLine(double mean,double maximum,string parameter,bool earlier){
  return string.Format(Model.CI,"Mean shift/{0} = {1,10}  Maximum = {2,11} for {3}",
   earlier?"final esd":"esd",RatioText(mean),RatioText(maximum),parameter);
 }
 internal static bool SummarizeStep(double[] step,double[] su,out double mean,out double signedMax,out int maxIndex){
  double sum=0.0;int count=0;
  signedMax=0.0;mean=double.NaN;maxIndex=-1;
  if(su==null||step==null)return false;
  for(int i=0;i<step.Length&&i<su.Length;i++){
   if(!(su[i]>0.0)||double.IsInfinity(su[i]))continue;
   double ratio=step[i]/su[i];
   if(double.IsInfinity(ratio)||double.IsNaN(ratio))continue;
   sum+=Math.Abs(ratio);count++;
   if(maxIndex<0||Math.Abs(ratio)>Math.Abs(signedMax)){maxIndex=i;signedMax=ratio;}
  }
  if(count==0)return false;
  mean=sum/count;return true;
 }
 internal static string SiteLine(Model m,CycleShiftRecord rec){
  string site=rec.MaxSiteAtom<0?"n/a":string.Format(Model.CI,"{0:F4} A for {1}",rec.MaxSiteShiftA,m.FormatXlAtomIndex(rec.MaxSiteAtom));
  string du=rec.MaxDuAtom<0?"n/a":string.Format(Model.CI,"{0,7:F4} for {1}",rec.MaxSignedDu,m.FormatXlAtomIndex(rec.MaxDuAtom));
  return string.Format(Model.CI,"Max. shift = {0,-23} Max. dU = {1}",site,du);
 }
 public static string FormatCycleInlineSummary(Model m,CycleShiftRecord rec){
  string damping=(rec.DampingAttempts>0&&!string.IsNullOrEmpty(rec.FirstRejectReason))?
    string.Format(Model.CI,"  [damped={0:G3}]",rec.UsedDamping):"";
  return "  |  "+SiteLine(m,rec)+damping;
 }

 public static ShiftDiagnosticsResult Analyze(Model m,List<CycleShiftRecord> cycles,double[] postLastCycleValues,double[] finalPacked,double[] su,double[] covariance,bool stoppedEarly,string earlyStopReason){
  var res=new ShiftDiagnosticsResult();
  XlParameterInfo[] infos=m.GetXlParameterInfos();
  int np=m.Parameters.Count;

  if(cycles!=null&&cycles.Count>0){
   CycleShiftRecord last=cycles[cycles.Count-1];
   if(last.MaxSiteAtom>=0){
    res.MaxSiteShiftAngstrom=last.MaxSiteShiftA;
    res.MaxSiteShiftAtom=m.FormatXlAtomIndex(last.MaxSiteAtom);
   }
   if(last.MaxDuAtom>=0){
    res.MaxAdpShift=last.MaxSignedDu;
    res.MaxAdpShiftAtom=m.FormatXlAtomIndex(last.MaxDuAtom);
   }
   if(res.MaxSiteShiftAtom!=null||res.MaxAdpShiftAtom!=null){
    res.SiteAdpSummaryLine=SiteLine(m,last);
   }
  }

  if(stoppedEarly&&!string.IsNullOrEmpty(earlyStopReason)){
   res.EarlyStopDiagnosticLine="Shift convergence halted: "+earlyStopReason;
  }

  if(cycles==null||cycles.Count==0){
   return res;
  }

  CycleShiftRecord finalCycle=cycles[cycles.Count-1];
  double[] lastStep=finalCycle.Step;

  if(su==null){
   if(finalCycle.MaxRawParamIndex>=0&&finalCycle.MaxRawParamIndex<infos.Length){
    XlParameterInfo rawInfo=infos[finalCycle.MaxRawParamIndex];
    res.MaxShiftOverSuLabel=rawInfo.CompactLabel;
    res.MaxShiftOverSuAtom=rawInfo.OlexSelectAtom;
    res.MaxShiftOverSuCause="s.u. unavailable (rank-deficient normal matrix)";
    res.MeanMaxSummaryLine=string.Format(Model.CI,"Largest raw parameter shift = {0:G6} for {1} [s.u. unavailable: check singular/unrestrained parameters]",finalCycle.MaxRawSignedShift,rawInfo.CompactLabel);
   }
   return res;
  }

  var signedShifts=new double[np];
  var absShifts=new double[np];
  double maxAbs=-1.0,signedMax=0.0,sumAbs=0.0;
  int maxIdx=-1,validCount=0;
  for(int i=0;i<np&&i<lastStep.Length;i++){
   if(su[i]>0.0&&!double.IsNaN(su[i])&&!double.IsInfinity(su[i])){
    double sr=lastStep[i]/su[i];
    double ar=Math.Abs(sr);
    signedShifts[i]=sr;
    absShifts[i]=ar;
    sumAbs+=ar;
    validCount++;
    if(ar>maxAbs){
     maxAbs=ar;
     signedMax=sr;
     maxIdx=i;
    }
   }
  }
  if(validCount==0||maxIdx<0)return res;

  res.ValidCount=validCount;
  res.AboveLimit=absShifts.Count(a=>a>=NonConvergedCutoff);
  res.MeanShiftOverSu=sumAbs/validCount;
  res.MaxShiftOverSu=maxAbs;
  res.SignedMaxShiftOverSu=signedMax;
  res.MaxShiftOverSuParameter=maxIdx;
  res.MaxShiftOverSuLabel=infos[maxIdx].CompactLabel;
  res.MaxShiftOverSuAtom=infos[maxIdx].OlexSelectAtom;

  // Extract top global correlation pairs (|corr| > 0.500), up to 24 pairs in SHELXL 3-column layout (.lst / spy.xtr.shifts()).
  List<CorrelationPair> topCorrelations=FindTopCorrelations(covariance,su,np,CorrelationCutoff,24);
  if(topCorrelations.Count>0){
   res.CorrelationBlock=FormatCorrelationBlock(infos,topCorrelations);
   res.ShowCorrelationOnConsole=false;
  }

  // Track peak damping across the run to detect slow recovery from early step rejection.
  double peakDamping=0.0;
  int peakDampingCycle=-1;
  string peakDampingReason=null;
  for(int c=0;c<cycles.Count;c++){
   if(cycles[c].UsedDamping>peakDamping){
    peakDamping=cycles[c].UsedDamping;
    peakDampingCycle=cycles[c].Cycle;
    peakDampingReason=cycles[c].FirstRejectReason;
   }
  }

  // Select parameters for the SHELXL-style parameter shift table:
  // 1) All global parameters (OSF, FVAR, BASF, EXTI), matching SHELXL;
  // 2) All parameters with |shift/s.u.| > 1.2 (SHELXL MORE 1);
  // 3) Up to top 16 non-converged parameters with |shift/s.u.| >= threshold (0.005 when non-converged, 0.001 for LST audit), plus maxIdx.
  var includeSet=new HashSet<int>();
  for(int i=0;i<np;i++){
   if(infos[i].IsGlobal)includeSet.Add(i);
   if(absShifts[i]>ShelxlDefaultTableCutoff)includeSet.Add(i);
  }
  includeSet.Add(maxIdx);

  double listCut=maxAbs>=NonConvergedCutoff?NonConvergedCutoff:OlexZeroDisplayCutoff;
  var nonConvCandidates=new List<int>();
  for(int i=0;i<np;i++){
   if(absShifts[i]>=listCut)nonConvCandidates.Add(i);
  }
  nonConvCandidates.Sort((a,b)=>absShifts[b].CompareTo(absShifts[a]));
  int takeTop=Math.Min(16,nonConvCandidates.Count);
  for(int k=0;k<takeTop;k++)includeSet.Add(nonConvCandidates[k]);

  int[] selectedRows=includeSet.ToArray();
  Array.Sort(selectedRows);

  // Diagnose physical/numerical non-convergence cause for maxIdx and every non-converged row in selectedRows.
  var rowCauses=new Dictionary<int,string>(selectedRows.Length);
  for(int r=0;r<selectedRows.Length;r++){
   int pidx=selectedRows[r];
   if(absShifts[pidx]>=OlexZeroDisplayCutoff||stoppedEarly){
    bool shortForRes=(pidx==maxIdx);
    string fullCause,briefCause;
    DiagnoseParameterCause(m,infos,pidx,cycles,su,covariance,np,finalPacked,peakDamping,peakDampingCycle,peakDampingReason,stoppedEarly,earlyStopReason,out fullCause,out briefCause);
    rowCauses[pidx]=fullCause;
    if(shortForRes)res.MaxShiftOverSuCause=briefCause;
   }
  }

  // Keep the XL columns together. Report the shared damping event once.
  bool notConverged=(maxAbs>=NonConvergedCutoff||stoppedEarly);
  res.ShowTableOnConsole=notConverged;
  var tb=new StringBuilder(selectedRows.Length*96+160);
  if(notConverged){
   tb.AppendLine(string.Format(Model.CI,"Parameter shift & non-convergence diagnostics (SHELXL style; {0} parameter(s) with |shift/s.u.| >= {1:F3}):",res.AboveLimit,NonConvergedCutoff));
  }else{
   tb.AppendLine("Parameter shift summary (SHELXL style):");
  }
  tb.AppendLine("     N       value         esd    shift/esd  parameter       diagnostic");
  for(int r=0;r<selectedRows.Length;r++){
   int i=selectedRows[r];
   double dispVal=(postLastCycleValues!=null&&i<postLastCycleValues.Length)?postLastCycleValues[i]:m.Parameters[i].Value;
   double dispEsd=su[i];
   double dispRatio=signedShifts[i];
   string causeTxt;
   if(!rowCauses.TryGetValue(i,out causeTxt)||string.IsNullOrEmpty(causeTxt)){
    causeTxt=absShifts[i]<0.0005?"small shift":"";
   }
   AppendTableRow(tb,i,dispVal,dispEsd,dispRatio,infos[i].TableLabel,causeTxt);
  }
  res.TableHeaderAndRows=tb.ToString().TrimEnd('\r','\n');
  if(m.MoreLevel>=3){
   var ltb=new StringBuilder(np*84+160);
   ltb.AppendLine(string.Format(Model.CI,"Parameter shift & non-convergence diagnostics (SHELXL MORE {0}; all {1} parameters):",m.MoreLevel,np));
   ltb.AppendLine("     N       value         esd    shift/esd  parameter       diagnostic");
   for(int i=0;i<np;i++){
    string causeTxt;
    if(!rowCauses.TryGetValue(i,out causeTxt)){
     if(absShifts[i]>=NonConvergedCutoff&&(absShifts[i]>=0.25||!string.IsNullOrEmpty(infos[i].ContextHint))){
      string fc,bc;
      DiagnoseParameterCause(m,infos,i,cycles,su,covariance,np,finalPacked,peakDamping,peakDampingCycle,peakDampingReason,stoppedEarly,earlyStopReason,out fc,out bc);
      causeTxt=fc;
     }else{
      causeTxt=absShifts[i]<0.0005?"small shift":"";
     }
    }
    double dispVal=(postLastCycleValues!=null&&i<postLastCycleValues.Length)?postLastCycleValues[i]:m.Parameters[i].Value;
    AppendTableRow(ltb,i,dispVal,su[i],signedShifts[i],infos[i].TableLabel,causeTxt);
   }
   res.LstTableHeaderAndRows=ltb.ToString().TrimEnd('\r','\n');
  }

  string maxCause;
  if(rowCauses.TryGetValue(maxIdx,out maxCause))res.MaxDetail=maxCause;
  res.MeanMaxSummaryLine=RatioLine(res.MeanShiftOverSu,res.SignedMaxShiftOverSu,res.MaxShiftOverSuLabel,false);
  return res;
 }

 static void AppendTableRow(StringBuilder table,int i,double value,double esd,double ratio,string label,string detail){
  bool valid=esd>0&&!double.IsInfinity(esd);
  // The same rejected trial belongs to the entire step, not to every site.
  if(detail!=null&&detail.StartsWith("step damped (",StringComparison.Ordinal)){
   int next=detail.IndexOf("; ",StringComparison.Ordinal);
   detail=next<0?null:detail.Substring(next+2);
  }
  if(detail=="small shift")detail=null;
  string error=!valid?"n/a":(esd<0.00001?esd.ToString("E3",Model.CI):esd.ToString("F5",Model.CI));
  table.AppendLine(string.Format(Model.CI,"{0,6} {1,11:F5} {2,11} {3,12}  {4,-15} {5}",
    i+1,value,error,valid?RatioText(ratio):"n/a",label,detail).TrimEnd());
 }

 static void DiagnoseParameterCause(
  Model m,XlParameterInfo[] infos,int pidx,List<CycleShiftRecord> cycles,
  double[] su,double[] covariance,int np,double[] finalPacked,
  double peakDamping,int peakDampingCycle,string peakDampingReason,
  bool stoppedEarly,string earlyStopReason,
  out string fullCause,out string briefCause)
 {
  var parts=new List<string>(4);
  var briefParts=new List<string>(3);
  int cCount=cycles.Count;
  CycleShiftRecord lastC=cycles[cCount-1];
  double suI=su[pidx];
  double currRatio=suI>0.0?(lastC.Step[pidx]/suI):0.0;

  // 1) Trajectory behavior across cycles: oscillation vs damping vs monotonic drift vs single cycle.
  if(stoppedEarly&&!string.IsNullOrEmpty(earlyStopReason)){
   parts.Add("step halted ("+earlyStopReason+")");
   briefParts.Add("halted: "+earlyStopReason);
  }else if(lastC.DampingAttempts>0&&!string.IsNullOrEmpty(lastC.FirstRejectReason)){
   parts.Add(string.Format(Model.CI,"step damped (lambda={0:G3}, first rejected trial: {1})",lastC.UsedDamping,lastC.FirstRejectReason));
   briefParts.Add("damped: "+lastC.FirstRejectReason);
  }else if(cCount>=2){
   double prevStep=cycles[cCount-2].Step[pidx];
   double currStep=lastC.Step[pidx];
   double prevRatio=suI>0.0?(prevStep/suI):0.0;
   int flips=0;
   int winStart=Math.Max(1,cCount-3);
   for(int t=winStart;t<cCount;t++){
    double s0=cycles[t-1].Step[pidx],s1=cycles[t].Step[pidx];
    if(s0*s1<0.0&&Math.Abs(s0)>0.0003*suI&&Math.Abs(s1)>0.0003*suI)flips++;
   }
   if(flips>0&&prevStep*currStep<0.0){
    parts.Add(string.Format(Model.CI,"oscillating (+/- reversal {0:+0.000;-0.000} -> {1:+0.000;-0.000} s.u.)",prevRatio,currRatio));
    briefParts.Add("oscillating (+/-)");
   }else if(flips>=2){
    parts.Add("oscillating across recent cycles");
    briefParts.Add("oscillating");
   }else if(peakDamping>=1.0&&lastC.UsedDamping>1e-5){
    string rsn=!string.IsNullOrEmpty(peakDampingReason)?(": "+peakDampingReason):"";
    parts.Add(string.Format(Model.CI,"recovering from heavy damping (cycle {0} lambda={1:G3}{2}); refine more cycles",peakDampingCycle,peakDamping,rsn));
    briefParts.Add("damping recovery; refine more cycles");
   }else if(prevStep*currStep>0.0){
    if(Math.Abs(currStep)<0.98*Math.Abs(prevStep)){
     parts.Add(string.Format(Model.CI,"monotonic drift ({0:+0.000;-0.000} -> {1:+0.000;-0.000} s.u.; refine more cycles)",prevRatio,currRatio));
     briefParts.Add("monotonic drift (need more cycles)");
    }else if(Math.Abs(currStep)>1.05*Math.Abs(prevStep)){
     parts.Add(string.Format(Model.CI,"growing shift ({0:+0.000;-0.000} -> {1:+0.000;-0.000} s.u.)",prevRatio,currRatio));
     briefParts.Add("growing shift");
    }else{
     parts.Add(string.Format(Model.CI,"persistent drift ({0:+0.000;-0.000} -> {1:+0.000;-0.000} s.u.)",prevRatio,currRatio));
     briefParts.Add("persistent drift");
    }
   }
  }else if(cCount==1&&Math.Abs(currRatio)>=NonConvergedCutoff){
   parts.Add("1 L.S. cycle only (increase cycles)");
   briefParts.Add("1 cycle only");
  }

  // 2) Strongest off-diagonal parameter correlation for pidx.
  if(covariance!=null&&suI>0.0){
   int bestJ=-1;
   double bestAbsCorr=0.0,bestSignedCorr=0.0;
   long rowOff=(long)pidx*np;
   for(int j=0;j<np;j++){
    if(j==pidx||su[j]<=0.0)continue;
    double cij=covariance[rowOff+j]/(suI*su[j]);
    if(cij>1.0)cij=1.0;else if(cij<-1.0)cij=-1.0;
    double ac=Math.Abs(cij);
    if(ac>bestAbsCorr){bestAbsCorr=ac;bestSignedCorr=cij;bestJ=j;}
   }
   if(bestJ>=0&&bestAbsCorr>=CorrelationCutoff){
    string corrPrefix=bestAbsCorr>=0.75?"strong corr=":"corr=";
    parts.Add(string.Format(Model.CI,"{0}{1:+0.000;-0.000} with {2}",corrPrefix,bestSignedCorr,infos[bestJ].CompactLabel));
    briefParts.Add(string.Format(Model.CI,"corr={0:+0.00;-0.00} w/ {1}",bestSignedCorr,infos[bestJ].CompactLabel));
   }
  }

  // 3) Structural / AFIX / FVAR / ADP ellipsoid health context.
  XlParameterInfo info=infos[pidx];
  if(!string.IsNullOrEmpty(info.ContextHint)){
   parts.Add(info.ContextHint);
   if(briefParts.Count<2)briefParts.Add(info.TypeTag=="tors"?"rotating H torsion":info.ContextHint);
  }
  if(info.PrimaryAtom>=0&&info.PrimaryAtom<m.Atoms.Count&&finalPacked!=null){
   Atom atom=m.Atoms[info.PrimaryAtom];
   double uMin,uMid,uMax;
   m.ComputePrincipalAdpValues(finalPacked,info.PrimaryAtom,out uMin,out uMid,out uMax);
   if(!double.IsNaN(uMin)){
    if(uMin<=0.0015){
     parts.Add(string.Format(Model.CI,"near-NPD ADP (U_min={0:F4} A^2)",uMin));
     if(briefParts.Count<2)briefParts.Add("near-NPD ADP");
    }else if(!atom.Isotropic&&uMin>0.0&&uMax/uMin>5.0&&uMax>0.08){
     parts.Add(string.Format(Model.CI,"elongated ADP (U_max/U_min={0:F1})",uMax/uMin));
    }else if(uMax>0.30&&(info.IsAdp||atom.RidingParent>=0)){
     parts.Add(string.Format(Model.CI,"large thermal motion (U_max={0:F3} A^2)",uMax));
    }
   }
  }

  fullCause=parts.Count>0?string.Join("; ",parts):"";
  var briefSb=new StringBuilder(56);
  for(int bi=0;bi<briefParts.Count;bi++){
   string cl=briefParts[bi];
   if(string.IsNullOrEmpty(cl))continue;
   if(briefSb.Length==0){
    briefSb.Append(cl.Length<=55?cl:cl.Substring(0,55).TrimEnd());
   }else if(briefSb.Length+2+cl.Length<=55){
    briefSb.Append("; ").Append(cl);
   }
  }
  if(briefSb.Length==0&&fullCause.Length>0){
   briefSb.Append(fullCause.Length<=55?fullCause:fullCause.Substring(0,55).TrimEnd());
  }
  briefCause=briefSb.ToString();
 }

 static List<CorrelationPair> FindTopCorrelations(double[] covariance,double[] su,int np,double cutoff,int maxPairs){
  var result=new List<CorrelationPair>();
  if(covariance==null||su==null||np<2||covariance.Length<(long)np*np)return result;
  int chunk=Math.Max(32,(np+11)/12);
  int nChunks=(np+chunk-1)/chunk;
  var locals=new List<CorrelationPair>[nChunks];
  Parallel.For(0,nChunks,ci=>{
   int i0=Math.Max(1,ci*chunk),i1=Math.Min(np,(ci+1)*chunk);
   var list=new List<CorrelationPair>();
   for(int i=i0;i<i1;i++){
    double sui=su[i];
    if(!(sui>0.0))continue;
    double threshI=cutoff*sui;
    long row=(long)i*np;
    for(int j=0;j<i;j++){
     double suj=su[j];
     if(!(suj>0.0))continue;
     double cov=covariance[row+j];
     if(Math.Abs(cov)>threshI*suj){
      double corr=cov/(sui*suj);
      if(corr>1.0)corr=1.0;else if(corr<-1.0)corr=-1.0;
      list.Add(new CorrelationPair{I=i,J=j,Correlation=corr});
     }
    }
   }
   locals[ci]=list;
  });
  for(int ci=0;ci<nChunks;ci++){
   if(locals[ci]!=null&&locals[ci].Count>0)result.AddRange(locals[ci]);
  }
  if(result.Count==0)return result;
  result.Sort((a,b)=>{
   int cmp=Math.Abs(b.Correlation).CompareTo(Math.Abs(a.Correlation));
   if(cmp!=0)return cmp;
   cmp=a.I.CompareTo(b.I);
   return cmp!=0?cmp:a.J.CompareTo(b.J);
  });
  if(result.Count>maxPairs)result.RemoveRange(maxPairs,result.Count-maxPairs);
  return result;
 }

 static string FormatCorrelationBlock(XlParameterInfo[] infos,List<CorrelationPair> pairs){
  int count=pairs.Count;
  if(count==0)return "";
  int rows=(count+2)/3;
  var sb=new StringBuilder(count*40+64);
  sb.AppendLine();
  sb.AppendLine("Largest correlation matrix elements");
  for(int r=0;r<rows;r++){
   var line=new StringBuilder(120);
   for(int col=0;col<3;col++){
    int idx=col*rows+r;
    if(idx>=count)continue;
    CorrelationPair cp=pairs[idx];
    string pairText=infos[cp.I].CompactLabel+" / "+infos[cp.J].CompactLabel;
    string cell=string.Format(Model.CI,"{0,8:F3} {1}",cp.Correlation,pairText);
    if(col<2&&idx+rows<count)line.Append(cell.PadRight(40));
    else line.Append(cell);
   }
   sb.AppendLine(line.ToString().TrimEnd());
  }
  return sb.ToString();
 }
}
}
