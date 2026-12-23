using System;
using System.Linq;
using System.Collections.Generic;

namespace XtalRefine {
public sealed partial class Model {
 // Each positive m closes one physical observation. Always determine that
 // boundary in the original file, before any selection or index transform.
 bool TransformHklf5(ref RawHklRow r) {
  r.Intensity*=HklfScale;
  r.Sigma*=HklfScale*HklfWeightScale;
  if(HklfMatrix==null)return true;
  double[] t=HklfMatrix;
  double h=t[0]*r.H+t[1]*r.K+t[2]*r.L,k=t[3]*r.H+t[4]*r.K+t[5]*r.L,l=t[6]*r.H+t[7]*r.K+t[8]*r.L;
  int ih=(int)Math.Round(h),ik=(int)Math.Round(k),il=(int)Math.Round(l);
  if(Math.Abs(h-ih)>0.01||Math.Abs(k-ik)>0.01||Math.Abs(l-il)>0.01||(ih==0&&ik==0&&il==0))return false;
  r.H=ih;r.K=ik;r.L=il;
  return true;
 }
 // Only the isolated CLI worker may reuse a read-only cluster selection.
 // INS digest includes all symmetry, SFAC/DISP, transform and selection
 // instructions. Always re-read ABIN and redo all model-dependent work.
 internal bool NormalScatteringInput;
 internal sealed class ClusterSelection {
  public int BraggCount;
  internal string Key;
  internal int Raw,Excluded,Clipped;
  internal int[] Limits,Starts;
  internal List<Reflection> Kept,DomainOne;
  internal TwinSubReflection[] Subs;
  internal double[] Scatter;
  internal string[] Notices;
  internal ReflectionAudit[] Audit;
  internal int[] Counts;
 }
 internal ClusterSelection Selection;
 static readonly LinkedList<ClusterSelection> clusterLru=new LinkedList<ClusterSelection>();
 internal bool FixedSeparateDomains;
 void LoadClusterSelection(RawHklRow[] rows){
  // If there are no BASF and no overlap rows, the independent domain
  // observations share a single scale and a fixed 1/N intensity fraction.
  // Require a complete positive label series. Never extrapolate across
  // missing domains, signed overlap records or explicit BASF.
  if(TwinComponentCount==1&&(!TwstSpecified||TwinStatisticsDomain==0)&&
     rows.Length>0&&rows.All(x=>x.HasBatchM&&x.BatchM>0&&x.BatchM<=16)){
   int n=rows.Max(x=>x.BatchM);
   if(n>1&&rows.Select(x=>x.BatchM).Distinct().Count()==n){
    TwinComponentCount=n;FixedSeparateDomains=true;TwinStatisticsDomain=0;
    Notices.Add("WARNING: HKLF 5 without BASF, no overlaps and contiguous positive domain labels. Using fixed equal fractions 1/"+n+". Check domain scaling or specify BASF.");
   }
  }
  if(!WorkerInput||rows.Length>60000||HasAbIn){ReadHklf5Clusters(rows);return;}
  string key=InsSha256+"|"+HklSha256+"|"+NormalScatteringInput;
  lock(hklCacheLock){
   for(var it=clusterLru.First;it!=null;it=it.Next)if(it.Value.Key==key){
    Selection=it.Value;clusterLru.Remove(it);clusterLru.AddFirst(it);break;
   }
  }
  if(Selection!=null){
   var c=Selection;
   BeyondBraggCount=c.BraggCount;RawReflectionCount=c.Raw;ExcludedInputCount=c.Excluded;ClippedReflectionCount=c.Clipped;
   RawReflectionLimits=c.Limits;ObsSubStarts=c.Starts;Reflections=c.Kept;
   Hklf5Domain1RawRows=c.DomainOne;SubReflections=c.Subs;SubScattering=c.Scatter;
   ReflectionAudit.AddRange(c.Audit);Notices.AddRange(c.Notices);
   ModelLimits.SubReflections(SubReflections.Length,Parameters.Count);
   ModelLimits.Reflections(Reflections.Count,Parameters.Count,RefinementReflectionCount);
   return;
  }
  int start=Notices.Count;
  ReadHklf5Clusters(rows);
  if(SubScattering.Length>2000000)return;
  Selection=new ClusterSelection{BraggCount=BeyondBraggCount,Key=key,Raw=RawReflectionCount,Excluded=ExcludedInputCount,Clipped=ClippedReflectionCount,
   Limits=RawReflectionLimits,Starts=ObsSubStarts,Kept=Reflections,DomainOne=Hklf5Domain1RawRows,
   Subs=SubReflections,Scatter=SubScattering,Audit=ReflectionAudit.ToArray(),Notices=Notices.Skip(start).ToArray()};
  lock(hklCacheLock){
   clusterLru.AddFirst(Selection);
   if(clusterLru.Count>4)clusterLru.RemoveLast();
  }
 }
 void ReadHklf5Clusters(RawHklRow[] rows) {
  if(OmitThreshold>0&&GenerateCif)throw new Exception("Positive OMIT intensity threshold is incompatible with ACTA; use explicit OMIT h k l for justified individual exclusions");
  var omitted=OmitIndices.Count>0?new HashSet<HklKey>(OmitIndices.Select(q=>new HklKey(q[0],q[1],q[2]))):null;
  double braggS2=1.0/(Cell[0]*Cell[0]);
  var window=new ResolutionWindow(this);
  bool hasShel=HighResolution>0||!double.IsPositiveInfinity(LowResolution);
  var raw=new List<Reflection>(rows.Length);
  var clusters=new List<TwinSubReflection[]>(rows.Length);
  Hklf5Domain1RawRows=new List<Reflection>(rows.Length);
  int start=0,discarded=0,discardedMulti=0,filteredComponents=0,reindexed=0;
  int minH=int.MaxValue,maxH=int.MinValue,minK=int.MaxValue,maxK=int.MinValue,minL=int.MaxValue,maxL=int.MinValue;
  for(int end=0;end<rows.Length;end++){
   RawHklRow input=rows[end];
   if(!input.HasBatchM||input.BatchM==0)throw new Exception("HKL line "+input.Line+": HKLF 5 requires a nonzero integer twin component column m (6th field)");
   long absM=Math.Abs((long)input.BatchM);
   if(absM>TwinComponentCount)throw new Exception("HKL line "+input.Line+": HKLF 5 component |m|="+absM+" exceeds defined twin component count "+TwinComponentCount+" (specify "+(absM-1)+" BASF parameter(s))");
   if(input.BatchM<0)continue;
   int count=end-start+1;
   RawReflectionCount++;
   var cluster=new TwinSubReflection[count];
   var lines=new List<int>(count);
   bool badTransform=false,badIndex=false,badResolution=false,badAngle=false,beyond=false;
   Reflection q=null;
   for(int j=0;j<count;j++){
    RawHklRow r=rows[start+j]; // Local copy, never mutate cached input.
    lines.Add(r.Line);
    bool validIndex=TransformHklf5(ref r);
    double s2=Quadratic(InverseMetric,r.H,r.K,r.L)*0.25;
    if(s2<=0)throw new Exception("HKL line "+r.Line+": Invalid reciprocal vector");
    int domain=Math.Abs(r.BatchM);
    if(r.BatchM>0)q=new Reflection{H=r.H,K=r.K,L=r.L,Observed=r.Intensity,OriginalObserved=r.Intensity,Sigma=r.Sigma,S2=s2,Line=r.Line,InputLines=lines,PrimaryDomain=domain};
    if(!validIndex){badTransform=true;continue;}
    if(HasHklfTransform){
     minH=Math.Min(minH,r.H);maxH=Math.Max(maxH,r.H);
     minK=Math.Min(minK,r.K);maxK=Math.Max(maxK,r.K);
     minL=Math.Min(minL,r.L);maxL=Math.Max(maxL,r.L);
    }
    if(TwinStatisticsDomain==0||domain==TwinStatisticsDomain)Hklf5Domain1RawRows.Add(new Reflection{H=r.H,K=r.K,L=r.L,Observed=r.Intensity,OriginalObserved=r.Intensity,Sigma=r.Sigma,S2=s2,Line=r.Line});
    bool excluded=omitted!=null&&omitted.Contains(new HklKey(r.H,r.K,r.L));
    double d=0.5/Math.Sqrt(s2);
    bool outside=hasShel&&window.Excludes(r.H,r.K,r.L,d);
    bool angle=(!ExtinctionRequested||OmitTwoTheta<180)&&window.ExcludesAngle(r.H,r.K,r.L,s2);
    // Selection applies to components. Keep the measured intensity only
    // when its positive closing row survived. Never carry an orphan into
    // the next observation, even if several consecutive closures failed.
    if(r.BatchM<0&&s2<=braggS2+1e-12&&(excluded||outside||angle))continue;
    badIndex|=excluded;badResolution|=outside;badAngle|=angle;
    if(angle&&s2>braggS2+1e-12)beyond=true;
    cluster[j]=new TwinSubReflection{H=r.H,K=r.K,L=r.L,Domain=domain-1,S2=s2};
   }
   start=end+1;
   // Discard the entire integrated intensity if its closing row
   // is outside the selection. A systematic absence is handled separately:
   // a mixed cluster can contain both an allowed and a zero contribution.
   if(badTransform||badIndex||badResolution||badAngle){
    var reasons=new List<string>(4);
    if(badTransform)reasons.Add("HKLF_transform");
    if(badIndex)reasons.Add("OMIT_hkl");
    if(badResolution)reasons.Add("SHEL");
    if(badAngle)reasons.Add(beyond?"sin_theta_gt_1":OmitTwoTheta>=180?"Bragg_boundary":"OMIT_2theta");
    if(beyond)BeyondBraggCount++;
    if(count>1){discardedMulti++;reasons.Add("cluster_lines="+string.Join("+",lines));}
    ReflectionAudit.Add(new ReflectionAudit{Input=q,Reason=string.Join(";",reasons)});
    ExcludedInputCount++;discarded++;
    continue;
   }
   int retained=0;
   for(int j=0;j<count;j++)if(cluster[j].S2>0){
    cluster[j].ExtinctionG=ComputeExtinctionGForS2(cluster[j].S2,lines[j]);
    cluster[retained++]=cluster[j];
   }
   if(retained<count){filteredComponents+=count-retained;Array.Resize(ref cluster,retained);}
   q.ExtinctionG=cluster[retained-1].ExtinctionG;
   // Keep the observed intensity, sigma and raw input line. Pick the last
   // non-extinct component to identify a mixed observation in reports.
   if(retained>1&&Absent(q.H,q.K,q.L)){
    for(int j=retained-2;j>=0;j--){
     TwinSubReflection h=cluster[j];if(Absent(h.H,h.K,h.L))continue;
     q.ReportHkl=new[]{h.H,h.K,h.L};reindexed++;break;
    }
   }
   raw.Add(q);clusters.Add(cluster);
  }
  if(start!=rows.Length)throw new Exception("HKL line "+rows[rows.Length-1].Line+": Unterminated HKLF 5 overlap cluster (negative component m not followed by positive m)");
  if(HasHklfTransform)RawReflectionLimits=minH<=maxH?new[]{minH,maxH,minK,maxK,minL,maxL}:null;
  if(discarded>0)Notices.Add("HKLF 5: "+discarded+" complete observations ("+discardedMulti+" overlaps) excluded by closure selection, invalid transform or Bragg limit. No contribution is carried to the next observation.");
  if(filteredComponents>0)Notices.Add("WARNING: HKLF 5: "+filteredComponents+" negative components removed by SHEL/OMIT from retained clusters. Inspect partial overlaps at the resolution boundary.");
  if(reindexed>0)Notices.Add("HKLF 5: "+reindexed+" mixed overlaps indexed by last non-absent component.");
  var kept=SelectRawHklf5Clusters(raw,clusters);
  Reflections=raw;
  FinishReflectionSelection();
  BuildTwinSubReflections(kept);
  ModelLimits.Reflections(Reflections.Count,Parameters.Count,RefinementReflectionCount);
 }
}
}
