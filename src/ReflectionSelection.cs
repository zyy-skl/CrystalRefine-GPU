using System;
using System.IO;
using System.Linq;
using System.Text;
using System.Threading.Tasks;
using System.Collections.Generic;
using System.Security.Cryptography;
namespace XtalRefine {
public sealed class ReflectionAudit {public Reflection Input;public string Reason="";public int OutputIndex=-1;}
public sealed partial class Model {
 public double OmitThreshold=-2,OmitTwoTheta=180,LowResolution=double.PositiveInfinity,HighResolution=0;
 public readonly List<int[]> OmitIndices=new List<int[]>();
 public readonly List<ReflectionAudit> ReflectionAudit=new List<ReflectionAudit>();
 internal struct RawPoint {
  internal int H,K,L,Line;
  internal double OriginalObserved,Sigma,S2;
  internal bool Absent,Rejected;
  internal RawPoint(Reflection q){
   H=q.H;K=q.K;L=q.L;Line=q.Line;OriginalObserved=q.OriginalObserved;Sigma=q.Sigma;S2=q.S2;
   Absent=Rejected=false;
  }
 }
 internal RawPoint[] FastRows;
 public int RefinementReflectionCount {get{int c=0;for(int i=0;i<Reflections.Count;i++)if(Reflections[i].UseForRefinement)c++;return c;}}
 public int ClippedReflectionCount,ClippedMergedReflectionCount,ExcludedInputCount;
 void ReadSelectionInstruction(string key,string[] t,int line){
  if(key=="SHEL") {if(t.Length>3)throw Error(line,"SHEL takes [lowres [highres]] in Angstrom");double a=t.Length>1?Number(t[1]):double.PositiveInfinity,b=t.Length>2?Number(t[2]):0;if(a<0||b<0)throw Error(line,"SHEL resolutions must be nonnegative");LowResolution=Math.Max(a,b);HighResolution=Math.Min(a,b);}
  else if(t.Length==4){int h,k,l;if(!int.TryParse(t[1],out h)||!int.TryParse(t[2],out k)||!int.TryParse(t[3],out l))throw Error(line,"OMIT h k l needs integer reflection indices");OmitIndices.Add(new[]{h,k,l});}
  else {if(t.Length>3)throw Error(line,"OMIT takes h k l or [s [2theta]]; atom OMIT is not supported");double s,angle;try{s=t.Length>1?Number(t[1]):-2;angle=t.Length>2?Number(t[2]):180;}catch{throw Error(line,"Only reflection OMIT is supported; atom OMIT is not implemented");}if(angle<0||angle>180)throw Error(line,"OMIT 2theta must be in [0,180] degrees");OmitThreshold=s;OmitTwoTheta=angle;}
 }
 HklKey OmitKeyFast(int h,int k,int l){return Merge==0?new HklKey(h,k,l):EquivalentKey(h,k,l);}
 // HKLF 4: a forbidden primary index may carry an allowed twin signal.
 // Use the same domain matrices and rounding as BuildTwinSubReflections.
 internal bool AllDomainsAbsent(int h,int k,int l){
  if(!Absent(h,k,l))return false;
  if(IsMultiDomainTwin&&!IsHklf5)for(int i=1;i<TwinComponentCount;i++){
   double[] t=TwinDomainMatrices[i];
   int u,v,w;if(!TwinIndex(t,h,k,l,out u,out v,out w))continue;
   if((u!=0||v!=0||w!=0)&&SecondaryOverlaps(t,h,k,l,u,v,w)&&!Absent(u,v,w))return false;
  }
  return true;
 }
 internal int BeyondBraggCount;
 string BraggNotice(){
  return BeyondBraggCount==0?"":" WARNING: "+BeyondBraggCount+" raw observations excluded for sin(theta) > 1 at the declared wavelength. Verify CELL, wavelength and HKL indexing.";
 }
 void SelectRawReflections(List<Reflection> raw){
  if(OmitThreshold>0&&GenerateCif)throw new Exception("Positive OMIT intensity threshold is incompatible with ACTA; use explicit OMIT h k l for justified individual exclusions");
  if(Merge!=0)foreach(int[] index in OmitIndices){HklKey standard=EquivalentKey(index[0],index[1],index[2]);if(index[0]!=standard.H||index[1]!=standard.K||index[2]!=standard.L)Notices.Add("WARNING: Nonstandard merged OMIT does not match a standard index and is inactive. For this orbit use OMIT "+standard.H+" "+standard.K+" "+standard.L+" instead of "+string.Join(" ",index));}
  var omitted=OmitIndices.Count>0?new HashSet<HklKey>(OmitIndices.Select(q=>new HklKey(q[0],q[1],q[2]))):null;
  var window=new ResolutionWindow(this);
  bool hasShel=HighResolution>0||!double.IsPositiveInfinity(LowResolution);
  // A nominal 180 degree limit still has a finite Bragg sphere.
  double braggS2=1.0/(Cell[0]*Cell[0]);
  // EXTI has a singular denominator and retains its stricter exception.
  bool checkAngle=!ExtinctionRequested||OmitTwoTheta<180;
  RawPoint[] points=FastRows;
  int rc=points==null?raw.Count:points.Length;
  if(points==null)ReflectionAudit.Capacity=rc;
  // Test input rows in contiguous ranges, computing the equivalent index
  // once for both MERG 2/3 and the optional OMIT lookup.
  if(Merge>=2)PrepareMergeKeys(rc);
  EnsureFlatSymmetry();
  HklKey[] orbit=Merge>=2?mergeWork.Keys:null;
  var reasonsArr=points==null?new string[rc]:null;
  Action<int> examine=block=>{
   int end=Math.Min(rc,(block+1)*512);
   for(int i=block*512;i<end;i++){
    RawPoint q=points==null?new RawPoint(raw[i]):points[i];
    bool rAbs=AllDomainsAbsent(q.H,q.K,q.L);
    HklKey key=default(HklKey);
    if(orbit!=null)orbit[i]=key=EquivalentKey(q.H,q.K,q.L);
    bool rOmit=omitted!=null&&omitted.Contains(orbit!=null?key:OmitKeyFast(q.H,q.K,q.L));
    bool rShel=hasShel&&window.Excludes(q.H,q.K,q.L,1/(2*Math.Sqrt(q.S2)));
    bool rAng=checkAngle&&window.ExcludesAngle(q.H,q.K,q.L,q.S2);
    if(!rAbs&&!rOmit&&!rShel&&!rAng)continue;
    if(points!=null){
     points[i].Absent=rAbs;points[i].Rejected=true;continue;
    }
    string reason=rAbs?"systematic_absence":"";
    if(rOmit)reason=reason.Length==0?"OMIT_hkl":reason+";OMIT_hkl";
    if(rShel)reason=reason.Length==0?"SHEL":reason+";SHEL";
    if(rAng){
     string angular=q.S2>braggS2+1e-12?"sin_theta_gt_1":OmitTwoTheta>=180?"Bragg_boundary":"OMIT_2theta";
     reason=reason.Length==0?angular:reason+";"+angular;
    }
    reasonsArr[i]=reason;
   }
  };
  int blocks=(rc+511)/512;
  if(rc>=4096)Parallel.For(0,blocks,examine);
  else for(int b=0;b<blocks;b++)examine(b);
  if(points!=null){
   for(int i=0;i<rc;i++)if(points[i].Rejected){
    if(points[i].S2>braggS2+1e-12)BeyondBraggCount++;
    ExcludedInputCount++;
   }
   return;
  }
  // Compact only retained rows, in source order. The input audit keeps
  // references to every original observation including exclusions.
  int kept=0;
  for(int i=0;i<rc;i++){
   Reflection q=raw[i];string reason=reasonsArr[i];
   ReflectionAudit.Add(new ReflectionAudit{Input=q,Reason=reason??""});
   if(reason!=null){
    if(q.S2>braggS2+1e-12)BeyondBraggCount++;
    ExcludedInputCount++;
   }else{
    if(Merge==0){double floor=.5*(OmitThreshold<=0?OmitThreshold:-2)*q.Sigma;if(q.Observed<floor){q.Observed=floor;ClippedReflectionCount++;}}
    if(kept!=i){raw[kept]=q;if(orbit!=null)orbit[kept]=orbit[i];}
    kept++;
   }
  }
  if(kept!=rc)raw.RemoveRange(kept,rc-kept);
 }
 void ApplyMergedNegativeFloor(){foreach(Reflection q in Reflections){double floor=.5*(OmitThreshold<=0?OmitThreshold:-2)*q.Sigma;if(q.Observed<floor){q.Observed=floor;ClippedMergedReflectionCount++;}}}
 internal List<TwinSubReflection[]> SelectRawHklf5Clusters(List<Reflection> raw,List<TwinSubReflection[]> clusters){
  if(OmitThreshold>0&&GenerateCif)throw new Exception("Positive OMIT intensity threshold is incompatible with ACTA; use explicit OMIT h k l for justified individual exclusions");
  if(ReflectionAudit.Capacity<ReflectionAudit.Count+raw.Count)ReflectionAudit.Capacity=ReflectionAudit.Count+raw.Count;
  var kept=new List<Reflection>(raw.Count);
  var keptClusters=new List<TwinSubReflection[]>(raw.Count);
  for(int i=0;i<raw.Count;i++){
   Reflection q=raw[i];TwinSubReflection[] cl=clusters[i];
   bool allAbsent=true;
   for(int j=0;j<cl.Length;j++)if(!Absent(cl[j].H,cl[j].K,cl[j].L)){allAbsent=false;break;}
   string reasonStr=allAbsent?"systematic_absence":"";
   ReflectionAudit.Add(new ReflectionAudit{Input=q,Reason=reasonStr});
   if(allAbsent){
    ExcludedInputCount++;
   }else{
    double floor=.5*(OmitThreshold<=0?OmitThreshold:-2)*q.Sigma;
    if(q.Observed<floor){q.Observed=floor;ClippedReflectionCount++;}
    kept.Add(q);
    keptClusters.Add(cl);
   }
  }
  raw.Clear();raw.AddRange(kept);
  return keptClusters;
 }
 void FinishReflectionSelection(){
  if(FastRows!=null){
   for(int r=0;r<Reflections.Count;r++){
    Reflection q=Reflections[r];q.UseForRefinement=OmitThreshold<=0||q.Observed>=.5*OmitThreshold*q.Sigma;
   }
   return;
  }
  int maxLine=0;bool dense=true;
  for(int i=0;i<ReflectionAudit.Count;i++){
   int line=ReflectionAudit[i].Input.Line;
   if(line!=i+1)dense=false;
   if(line>maxLine)maxLine=line;
  }
  // Blank records and HKLF transformations can leave line-number gaps.
  var byLine=dense?null:new ReflectionAudit[maxLine+1];
  if(!dense)for(int i=0;i<ReflectionAudit.Count;i++)byLine[ReflectionAudit[i].Input.Line]=ReflectionAudit[i];
  for(int r=0;r<Reflections.Count;r++){
   Reflection q=Reflections[r];q.UseForRefinement=OmitThreshold<=0||q.Observed>=.5*OmitThreshold*q.Sigma;
   for(int i=0;i<q.InputLines.Count;i++){
    int line=q.InputLines[i];
    if(dense){if(line>0&&line<=maxLine)ReflectionAudit[line-1].OutputIndex=r;}
    else if(line>=0&&line<byLine.Length&&byLine[line]!=null)byLine[line].OutputIndex=r;
   }
  }
 }
 public string[] ReflectionSelectionInstructions(){return Records.Where(r=>r.Atom==null&&System.Text.RegularExpressions.Regex.IsMatch(r.Text,@"^(OMIT|SHEL)(?:\s|$)",System.Text.RegularExpressions.RegexOptions.IgnoreCase)).Select(r=>r.Text).ToArray();}
 public string ReflectionSelectionDetails(){string[] lines=ReflectionSelectionInstructions();return "[XTR_REFLECTION_SELECTION_BEGIN]\n"+ReflectionSelectionSummary()+"\nInstructions: "+(lines.Length==0?"default OMIT -2 180; no SHEL limits":string.Join("; ",lines))+".\nOMIT/SHEL affect least squares, maps and absolute-structure analysis. MERG 2 merges original measurements before negative-intensity flooring; the raw audit and merged pre-floor/used columns retain both stages. Outlier candidates have |sqrt(w)*(Fo2-Fc2)| >= 4 and are never automatically omitted. Companion CSV/HTML tables record indices and residuals.\n[XTR_REFLECTION_SELECTION_END]";}
 public string ReflectionSelectionSummary(){return "Reflection selection: raw="+RawReflectionCount+", excluded="+ExcludedInputCount+", retained/merged="+Reflections.Count+", least-squares="+RefinementReflectionCount+", threshold-unobserved="+(Reflections.Count-RefinementReflectionCount)+", raw negative intensities floored="+ClippedReflectionCount+", merged negative intensities floored="+ClippedMergedReflectionCount+". No automatic outlier omission."+BraggNotice();}
}
internal static class FastFmt {
 static readonly double[] Pow10=new[]{1.0,1e1,1e2,1e3,1e4,1e5,1e6,1e7,1e8,1e9,1e10,1e11,1e12,1e13,1e14,1e15,1e16,1e17,1e18};
 [ThreadStatic] static char[] numBuf;
 const string DigitPairs="00010203040506070809101112131415161718192021222324252627282930313233343536373839404142434445464748495051525354555657585960616263646566676869707172737475767778798081828384858687888990919293949596979899";
 public static void AppendInt(StringBuilder sb,int v){
  if(v>=0&&v<10){sb.Append((char)('0'+v));return;}
  char[] buf=numBuf;if(buf==null)numBuf=buf=new char[32];
  uint u;bool neg=v<0;
  if(neg)u=(uint)(-(long)v);else u=(uint)v;
  int pos=32;
  while(u>=10u){uint q=u/10u;buf[--pos]=(char)('0'+(u-q*10u));u=q;}
  buf[--pos]=(char)('0'+u);
  if(neg)buf[--pos]='-';
  sb.Append(buf,pos,32-pos);
 }
 public static void AppendObs(StringBuilder sb,double v){
  if(v==0.0){sb.Append('0');return;}
  double av=v<0.0?-v:v;
  if(av<1e12){
   long s2=(long)Math.Round(av*100.0);
   if((double)s2/100.0==av){
    char[] buf=numBuf;if(buf==null)numBuf=buf=new char[32];
    int pos=32;
    long whole=s2/100L,rem=s2-whole*100L;
    if(rem!=0){
     int d1=(int)(rem/10L),d2=(int)(rem-d1*10L);
     if(d2!=0)buf[--pos]=(char)('0'+d2);
     buf[--pos]=(char)('0'+d1);
     buf[--pos]='.';
    }
    ulong u=(ulong)whole;
    while(u>=10UL){ulong q=u/10UL;buf[--pos]=(char)('0'+(int)(u-q*10UL));u=q;}
    buf[--pos]=(char)('0'+(int)u);
    if(v<0.0)buf[--pos]='-';
    sb.Append(buf,pos,32-pos);
    return;
   }
  }
  AppendG15(sb,v);
 }
 public static void AppendG15(StringBuilder sb,double v){
  if(v==0.0){sb.Append('0');return;}
  double av=v<0.0?-v:v;
  if(!(av>=1e-4&&av<1e11)){sb.Append(v.ToString("G17",Model.CI));return;}
  int exp10;
  if(av>=1.0){
   if(av<1e4){exp10=av<1e2?(av<1e1?0:1):(av<1e3?2:3);}
   else if(av<1e8){exp10=av<1e6?(av<1e5?4:5):(av<1e7?6:7);}
   else{exp10=av<1e9?8:(av<1e10?9:10);}
  }else{
   exp10=av>=1e-2?(av>=1e-1?-1:-2):(av>=1e-3?-3:-4);
  }
  int fracDigits=14-exp10;
  ulong scaled=(ulong)Math.Round(av*Pow10[fracDigits]);
  if(scaled>=1000000000000000UL){
   scaled/=10UL;
   if(fracDigits>0)fracDigits--;
   else{sb.Append(v.ToString("G17",Model.CI));return;}
  }
  if(scaled>=100000000000000UL&&scaled<1000000000000000UL){
   // A normalized G15 mantissa has exactly 15 digits. Split once at
   // 10^8, then emit the remaining digits with 32-bit operations.
   char[] digits=numBuf;if(digits==null)numBuf=digits=new char[32];
   uint hi=(uint)(scaled/100000000UL),lo=(uint)(scaled-(ulong)hi*100000000UL);
   uint a=hi/10000U,b=hi-a*10000U,c=lo/10000U,d=lo-c*10000U;
   int i=(int)(a/100U),j=2*(int)(a%100U);
   digits[17]=(char)('0'+i);digits[18]=DigitPairs[j];digits[19]=DigitPairs[j+1];
   i=2*(int)(b/100U);j=2*(int)(b%100U);
   digits[20]=DigitPairs[i];digits[21]=DigitPairs[i+1];digits[22]=DigitPairs[j];digits[23]=DigitPairs[j+1];
   i=2*(int)(c/100U);j=2*(int)(c%100U);
   digits[24]=DigitPairs[i];digits[25]=DigitPairs[i+1];digits[26]=DigitPairs[j];digits[27]=DigitPairs[j+1];
   i=2*(int)(d/100U);j=2*(int)(d%100U);
   digits[28]=DigitPairs[i];digits[29]=DigitPairs[i+1];digits[30]=DigitPairs[j];digits[31]=DigitPairs[j+1];
   int first=16,last=32,decimalAt=32-fracDigits;
   while(last>decimalAt&&digits[last-1]=='0')last--;
   if(last==decimalAt||fracDigits==0)first=17;
   else{
    if(decimalAt>17){for(i=17;i<decimalAt;i++)digits[i-1]=digits[i];}
    else{first=decimalAt-2;digits[first]='0';for(i=decimalAt;i<17;i++)digits[i]='0';}
    digits[decimalAt-1]='.';
   }
   if(v<0.0)digits[--first]='-';
   sb.Append(digits,first,last-first);return;
  }
  while(fracDigits>0){
   ulong q=scaled/10UL;
   if(scaled-q*10UL!=0UL)break;
   scaled=q;fracDigits--;
  }
  char[] buf=numBuf;if(buf==null)numBuf=buf=new char[32];
  int pos=32;
  for(int f=0;f<fracDigits;f++){
   ulong q=scaled/10UL;
   buf[--pos]=(char)('0'+(int)(scaled-q*10UL));
   scaled=q;
  }
  if(fracDigits>0)buf[--pos]='.';
  while(scaled>=10UL){
   ulong q=scaled/10UL;
   buf[--pos]=(char)('0'+(int)(scaled-q*10UL));
   scaled=q;
  }
  buf[--pos]=(char)('0'+(int)scaled);
  if(v<0.0)buf[--pos]='-';
  sb.Append(buf,pos,32-pos);
 }
}
public sealed class ReflectionDiagnostic {public int Index;public Reflection Reflection;public double Calculated,DeltaSigma,WeightedDelta;}
public sealed class ReflectionReport {
 public const double Threshold=4;
 public readonly List<ReflectionDiagnostic> Ranked=new List<ReflectionDiagnostic>();
 public int OutlierCount {get{int c=0;for(int i=0;i<Ranked.Count;i++)if(Math.Abs(Ranked[i].WeightedDelta)>=Threshold)c++;return c;}}
 public static ReflectionReport Create(Model m,Eval final){return Create(m,final,false);}
 internal static ReflectionReport Create(Model m,Eval final,bool compact){
  // Fast CLI reports need every threshold crossing and the top 20 for
  // the log. Maintain the best subthreshold rows in descending order.
  // The public API and full CSV path always retain all rows.
  var result=new ReflectionReport();result.Ranked.Capacity=compact?64:m.Reflections.Count;
  const int limit=20;
  var top=compact?new List<ReflectionDiagnostic>(limit+1):null;
  for(int i=0;i<m.Reflections.Count;i++){
   Reflection q=m.Reflections[i];double delta=q.Observed-final.Intensity[i];
   double wd=delta*Math.Sqrt(Calculation.ReflectionWeight(m,final,i)),score=Math.Abs(wd);
   bool candidate=!compact||score>=Threshold;
   if(!candidate&&top.Count==limit&&score.CompareTo(Math.Abs(top[limit-1].WeightedDelta))<=0)continue;
   var row=new ReflectionDiagnostic{Index=i,Reflection=q,Calculated=final.Intensity[i],DeltaSigma=delta/q.Sigma,WeightedDelta=wd};
   if(candidate)result.Ranked.Add(row);
   else{
    int j=top.Count;
    while(j>0&&score.CompareTo(Math.Abs(top[j-1].WeightedDelta))>0)j--;
    top.Insert(j,row);if(top.Count>limit)top.RemoveAt(limit);
   }
  }
  if(compact)result.Ranked.AddRange(top);
  result.Ranked.Sort((a,b)=>{int c=Math.Abs(b.WeightedDelta).CompareTo(Math.Abs(a.WeightedDelta));return c!=0?c:a.Index.CompareTo(b.Index);});
  return result;
 }
 static string N(double x){return x.ToString("G17",Model.CI);}
 static string H(string s){return s.Replace("&","&amp;").Replace("<","&lt;").Replace(">","&gt;").Replace("\"","&quot;");}
 static string J(string s){string escaped=s.Replace("\\","\\\\").Replace("\"","\\\"");return "\""+System.Text.RegularExpressions.Regex.Replace(escaped,@"[\x00-\x1f]",q=>"\\u"+((int)q.Value[0]).ToString("x4"))+"\"";}
 public IEnumerable<string> LogLines(){yield return "Most disagreeable reflections (weighted delta = sqrt(w)*(Fo2-Fc2); diagnostic only; no automatic OMIT):";yield return " h k l   Fo2   Fc2   sigma(Fo2)   delta/sigma   weighted_delta   status";foreach(var row in Ranked.Take(20)){Reflection q=row.Reflection;yield return string.Format(Model.CI,"{0,4} {1,4} {2,4} {3,12:G7} {4,12:G7} {5,11:G6} {6,10:F3} {7,10:F3} {8}",q.H,q.K,q.L,q.Observed,row.Calculated,q.Sigma,row.DeltaSigma,row.WeightedDelta,q.UseForRefinement?"used":"OMIT_threshold_unobserved");}yield return "Outlier candidates with |weighted delta| >= 4: "+OutlierCount+"; complete CSV and HTML tables saved with this result.";}
 static void AppendRankedRow(StringBuilder sb,int rank,ReflectionDiagnostic row,MergeGroupStatistics mergedStats,bool isOutlier){
  Reflection q=row.Reflection;
  FastFmt.AppendInt(sb,rank);sb.Append(',');
  FastFmt.AppendInt(sb,q.H);sb.Append(',');
  FastFmt.AppendInt(sb,q.K);sb.Append(',');
  FastFmt.AppendInt(sb,q.L);sb.Append(',');
  FastFmt.AppendG15(sb,1.0/(2.0*Math.Sqrt(q.S2)));sb.Append(',');
  FastFmt.AppendObs(sb,q.OriginalObserved);sb.Append(',');
  FastFmt.AppendObs(sb,q.Observed);sb.Append(',');
  FastFmt.AppendObs(sb,q.Sigma);sb.Append(',');
  FastFmt.AppendG15(sb,row.Calculated);sb.Append(',');
  FastFmt.AppendG15(sb,q.Observed-row.Calculated);sb.Append(',');
  FastFmt.AppendG15(sb,row.DeltaSigma);sb.Append(',');
  FastFmt.AppendG15(sb,row.WeightedDelta);sb.Append(',');
  sb.Append(q.UseForRefinement?'1':'0').Append(',').Append(isOutlier?'1':'0').Append(",\"");
  if(q.InputLines!=null&&q.InputLines.Count>0){
   for(int i=0;i<q.InputLines.Count;i++){if(i>0)sb.Append(';');FastFmt.AppendInt(sb,q.InputLines[i]);}
  }else FastFmt.AppendInt(sb,q.Line);
  sb.Append("\",");
  if(mergedStats==null){
   sb.Append("1,");FastFmt.AppendObs(sb,q.Sigma);sb.Append(",0,");FastFmt.AppendObs(sb,q.OriginalObserved);sb.AppendLine();
  }else{
   FastFmt.AppendInt(sb,mergedStats.InputCount);sb.Append(',');
   FastFmt.AppendG15(sb,mergedStats.ExternalSigma);sb.Append(',');
   FastFmt.AppendG15(sb,mergedStats.InternalSigma);sb.Append(',');
   FastFmt.AppendG15(sb,mergedStats.GaussianMean);sb.AppendLine();
  }
 }
 public static string[] BuildSelectionAuditChunks(Model m){
  int mCount=m.Reflections.Count;
  var mergedTails=new string[mCount];
  int mChunk=Math.Max(256,(mCount+11)/12),mChunks=(mCount+mChunk-1)/mChunk;
  Parallel.For(0,mChunks,ci=>{
   int s0=ci*mChunk,s1=Math.Min(mCount,s0+mChunk);
   var tb=new StringBuilder(96);
   for(int r=s0;r<s1;r++){
    Reflection mr=m.Reflections[r];
    tb.Length=0;
    FastFmt.AppendInt(tb,mr.H);tb.Append(',');
    FastFmt.AppendInt(tb,mr.K);tb.Append(',');
    FastFmt.AppendInt(tb,mr.L);tb.Append(',');
    FastFmt.AppendObs(tb,mr.OriginalObserved);tb.Append(',');
    FastFmt.AppendObs(tb,mr.Observed);tb.Append(',');
    FastFmt.AppendObs(tb,mr.Sigma);
    mergedTails[r]=tb.ToString();
   }
  });
  const string auditHeader="input_line,h,k,l,d_A,Fo2_original,Fo2_after_floor,sigma_Fo2,status,reason,merged_h,merged_k,merged_l,merged_Fo2_before_floor,merged_Fo2_used,merged_sigma_Fo2\n";
  int na=m.ReflectionAudit.Count;
  int aChunk=Math.Max(512,(na+11)/12);
  int aChunks=(na+aChunk-1)/aChunk;
  var aParts=new string[Math.Max(1,aChunks)];
  Parallel.For(0,aChunks,ci=>{
   int s0=ci*aChunk,s1=Math.Min(na,s0+aChunk);
   var sb=new StringBuilder((s1-s0)*120+(ci==0?auditHeader.Length:0));
   if(ci==0)sb.Append(auditHeader);
   for(int i=s0;i<s1;i++){
    ReflectionAudit a=m.ReflectionAudit[i];Reflection q=a.Input;int oi=a.OutputIndex;Reflection merged=oi<0?null:m.Reflections[oi];
    FastFmt.AppendInt(sb,q.Line);sb.Append(',');
    FastFmt.AppendInt(sb,q.H);sb.Append(',');
    FastFmt.AppendInt(sb,q.K);sb.Append(',');
    FastFmt.AppendInt(sb,q.L);sb.Append(',');
    FastFmt.AppendG15(sb,1.0/(2.0*Math.Sqrt(q.S2)));sb.Append(',');
    FastFmt.AppendObs(sb,q.OriginalObserved);sb.Append(',');
    FastFmt.AppendObs(sb,q.Observed);sb.Append(',');
    FastFmt.AppendObs(sb,q.Sigma);sb.Append(',');
    sb.Append(a.Reason.Length>0?"excluded":merged.UseForRefinement?"used":"unobserved").Append(',').Append(a.Reason).Append(',');
    if(merged==null)sb.AppendLine(",,,,,");
    else sb.AppendLine(mergedTails[oi]);
   }
   aParts[ci]=sb.ToString();
  });
  return aParts;
 }
 public static void WriteSelectionAuditCsv(string stem,Model m,string[] prebuiltAuditParts=null){
  string[] aParts=prebuiltAuditParts??BuildSelectionAuditChunks(m);
  using(var sw=new StreamWriter(stem+".reflection_selection.csv",false,new UTF8Encoding(false),65536)){
   for(int c=0;c<aParts.Length;c++)if(aParts[c]!=null)sw.Write(aParts[c]);
  }
 }
 public void Write(string stem,Model m,string[] prebuiltAuditParts=null,string precomputedResSha256=null,bool skipSelectionCsv=false,bool skipReflectionsCsv=false){
  const string header="rank,h,k,l,d_A,Fo2_original,Fo2_used,sigma_Fo2,Fc2,Fo2_minus_Fc2,delta_over_sigma,weighted_delta,used_in_refinement,outlier_candidate,input_lines,merge_input_count,merge_external_sigma,merge_internal_sigma,merge_gaussian_mean\n";
  int nr=Ranked.Count;
  var utf8=new UTF8Encoding(false);
  if(!skipReflectionsCsv){
   int rChunk=Math.Max(256,(nr+11)/12);
   int rChunks=(nr+rChunk-1)/rChunk;
   var rParts=new string[Math.Max(1,rChunks)];
   Parallel.For(0,rChunks,ci=>{
    int s0=ci*rChunk,s1=Math.Min(nr,s0+rChunk);
    var sb=new StringBuilder((s1-s0)*200+(ci==0?header.Length:0));
    if(ci==0)sb.Append(header);
    for(int i=s0;i<s1;i++){
     ReflectionDiagnostic row=Ranked[i];
     bool isOut=Math.Abs(row.WeightedDelta)>=Threshold;
     AppendRankedRow(sb,i+1,row,m.MergeStatistics(row.Reflection),isOut);
    }
    rParts[ci]=sb.ToString();
   });
   using(var sw=new StreamWriter(stem+".reflections.csv",false,utf8,65536)){for(int c=0;c<rChunks;c++)if(rParts[c]!=null)sw.Write(rParts[c]);}
  }
  var outliers=new StringBuilder(header);
  int outlierTotal=0;
  for(int i=0;i<nr;i++){
   ReflectionDiagnostic row=Ranked[i];
   if(Math.Abs(row.WeightedDelta)>=Threshold){outlierTotal++;AppendRankedRow(outliers,i+1,row,m.MergeStatistics(row.Reflection),true);}
  }
  File.WriteAllText(stem+".outliers.csv",outliers.ToString(),utf8);

  if(!skipSelectionCsv)WriteSelectionAuditCsv(stem,m,prebuiltAuditParts);

  string hash=precomputedResSha256;
  if(hash==null){using(var sha=SHA256.Create())hash=BitConverter.ToString(sha.ComputeHash(File.ReadAllBytes(stem+".res"))).Replace("-","").ToLowerInvariant();}
  string hklHash=m.GetCurrentHklSha256();
  string fabExtra=m.HasAbIn?(",\n  \"abin\": true,\n  \"fab_sha256\": "+J(m.GetCurrentFabSha256()??"")+",\n  \"fab_source\": "+J(m.PublishedFabPath??m.FabPath??"")):"";
  string[] instructions=m.ReflectionSelectionInstructions();
  int refinedCount=m.RefinementReflectionCount;
  var json=new StringBuilder("{\n  \"version\": \"0.14.0-beta.1\",\n  \"input_sha256\": "+J(m.InsSha256??"")+",\n  \"sqf_sha256\": "+J(m.SqfSha256??"")+",\n  \"res_sha256\": "+J(hash)+",\n  \"hkl_sha256\": "+J(hklHash)+fabExtra+",\n  \"raw_reflections\": "+m.RawReflectionCount+",\n  \"excluded_input_rows\": "+m.ExcludedInputCount+",\n  \"retained_reflections\": "+m.Reflections.Count+",\n  \"refined_reflections\": "+refinedCount+",\n  \"threshold_unobserved\": "+(m.Reflections.Count-refinedCount)+",\n  \"floored_raw_intensities\": "+m.ClippedReflectionCount+",\n  \"floored_merged_intensities\": "+m.ClippedMergedReflectionCount+",\n  \"floored_reflections\": "+(m.ClippedReflectionCount+m.ClippedMergedReflectionCount)+",\n  \"outlier_weighted_delta_threshold\": 4,\n  \"outlier_candidates\": "+outlierTotal+",\n  \"automatic_outlier_omission\": false,\n  \"selection_details\": "+J(m.ReflectionSelectionDetails())+",\n  \"instructions\": ["+string.Join(",",instructions.Select(J))+"]\n}\n");
  File.WriteAllText(stem+".reflection-summary.json",json.ToString(),utf8);
  var html=new StringBuilder("<!DOCTYPE html><html><head><meta charset=\"utf-8\"><title>Reflection diagnostics</title><style>body{font:15px Arial;margin:24px;color:#17212d}table{border-collapse:collapse;width:100%}th,td{border:1px solid #cad2dc;padding:5px;text-align:right}th{background:#edf2f7}code{white-space:pre-wrap}</style></head><body><!--XTR-REFLECTIONS-BEGIN--><section id=\"xtr-reflection-diagnostics\" data-xtr-res-sha256=\""+hash+"\"><h2>XtalRefine: reflection selection and outlier candidates</h2><p>"+H(m.ReflectionSelectionSummary())+"</p><p><code>"+H(instructions.Length==0?"Default OMIT -2 180; no SHEL limits":string.Join("\n",instructions))+"</code></p><p>All intensities are on the observed-data scale. Ranking: |sqrt(w)*(Fo2-Fc2)|; candidate threshold >=4. These are diagnostic residuals, not studentized residuals or probabilities. No reflection is automatically omitted. Threshold-unobserved rows are marked and have zero least-squares weight. The displayed weighted delta uses the unmasked diagnostic weight.</p><p>"+outlierTotal+" candidates. First 100 candidates shown; CSV contains all candidates. Full retained reflection and raw-input selection audit tables are supplied separately.</p><table><tr><th>Rank</th><th>h</th><th>k</th><th>l</th><th>d (A)</th><th>Fo2 used</th><th>Fc2</th><th>sigma(Fo2)</th><th>Delta/sigma</th><th>Weighted delta</th><th>Used</th></tr>");
  int rank=0;foreach(var row in Ranked.Where(q=>Math.Abs(q.WeightedDelta)>=Threshold).Take(100)){Reflection q=row.Reflection;html.Append("<tr><td>"+(++rank)+"</td><td>"+q.H+"</td><td>"+q.K+"</td><td>"+q.L+"</td>");foreach(double v in new[]{1/(2*Math.Sqrt(q.S2)),q.Observed,row.Calculated,q.Sigma,row.DeltaSigma,row.WeightedDelta})html.Append("<td>"+v.ToString("G7",Model.CI)+"</td>");html.AppendLine("<td>"+(q.UseForRefinement?"yes":"OMIT threshold")+"</td></tr>");}
  if(outlierTotal==0)html.AppendLine("<tr><td colspan=\"11\">No candidates at this threshold.</td></tr>");
  html.AppendLine("</table></section><!--XTR-REFLECTIONS-END--></body></html>");
  File.WriteAllText(stem+".outliers.html",html.ToString(),utf8);
 }
}
}
