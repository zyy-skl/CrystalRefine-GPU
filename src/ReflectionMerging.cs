using System;
using System.IO;
using System.Linq;
using System.Collections.Generic;
namespace XtalRefine {
public sealed class MergeGroupStatistics {
 public int InputCount;public double WeightedMean,GaussianMean,ExternalSigma,InternalSigma,Sigma;
}
public static class ReflectionMerging {
 static readonly double Log3=Math.Log(3.0);
 public static MergeGroupStatistics Statistics(IList<Reflection> group){
  int n=group.Count;
  if(n==0)throw new Exception("Cannot merge an empty equivalent group");
  if(n==1){
   Reflection only=group[0];
   if(!AbsoluteResult.Finite(only.Observed)||!AbsoluteResult.Finite(only.Sigma)||only.Sigma<=0)throw new Exception("Non-finite merged intensity or standard uncertainty");
   return new MergeGroupStatistics{InputCount=1,WeightedMean=only.Observed,GaussianMean=only.Observed,ExternalSigma=only.Sigma,InternalSigma=0,Sigma=only.Sigma};
  }
  double minimumSigma=double.PositiveInfinity,maximumSigma=0,maximumIntensity=0;
  for(int i=0;i<n;i++){
   Reflection q=group[i];
   if(q.Sigma<minimumSigma)minimumSigma=q.Sigma;
   if(q.Sigma>maximumSigma)maximumSigma=q.Sigma;
   double a=Math.Abs(q.Observed);if(a>maximumIntensity)maximumIntensity=a;
  }
  double maxSignal=Math.Max(maximumIntensity,3.0*maximumSigma);
  double weightSum=0,meanNumerator=0,gaussianSum=0,gaussianNumerator=0;
  bool useFast=(minimumSigma>1e-120&&maxSignal>0&&maxSignal<1e120&&(maximumSigma/minimumSigma)<1e100);
  if(useFast){
   double invMaxSig=1.0/maxSignal;
   for(int i=0;i<n;i++){
    Reflection q=group[i];
    double r=minimumSigma/q.Sigma,gaussian=r*r;
    double sigFloor=3.0*q.Sigma;
    double num=q.Observed>sigFloor?q.Observed:sigFloor;
    double weight=(num*invMaxSig)*gaussian;
    double value=maximumIntensity==0?0:q.Observed/maximumIntensity;
    weightSum+=weight;meanNumerator+=weight*value;gaussianSum+=gaussian;gaussianNumerator+=gaussian*value;
   }
   if(!(weightSum>1e-250)){weightSum=0;meanNumerator=0;gaussianSum=0;gaussianNumerator=0;useFast=false;}
  }
  if(!useFast){
   var logWeights=new double[n];double maximumLogWeight=double.NegativeInfinity;
   for(int i=0;i<n;i++){
    Reflection q=group[i];double ls=Math.Log(q.Sigma);
    double lw=Math.Max(q.Observed>0?Math.Log(q.Observed)-ls:double.NegativeInfinity,Log3)-ls;
    logWeights[i]=lw;if(lw>maximumLogWeight)maximumLogWeight=lw;
   }
   for(int i=0;i<n;i++){
    Reflection q=group[i];
    double weight=Math.Exp(logWeights[i]-maximumLogWeight),value=maximumIntensity==0?0:q.Observed/maximumIntensity,r=minimumSigma/q.Sigma,gaussian=r*r;
    weightSum+=weight;meanNumerator+=weight*value;gaussianSum+=gaussian;gaussianNumerator+=gaussian*value;
   }
  }
  double normalizedMean=Math.Max(-1,Math.Min(1,meanNumerator/weightSum)),mean=normalizedMean*maximumIntensity;
  double sigmaExternal=minimumSigma/Math.Sqrt(gaussianSum),sigmaInternal=0;
  if(maximumIntensity>0){
   double absoluteSum=0;
   for(int i=0;i<n;i++)absoluteSum+=Math.Abs(group[i].Observed/maximumIntensity-normalizedMean);
   sigmaInternal=absoluteSum/n/Math.Sqrt(n-1.0)*maximumIntensity;
  }
  double sigma=Math.Max(sigmaExternal,sigmaInternal);
  if(!AbsoluteResult.Finite(mean)||!AbsoluteResult.Finite(sigma)||sigma<=0)throw new Exception("Non-finite merged intensity or standard uncertainty");
  return new MergeGroupStatistics{InputCount=n,WeightedMean=mean,GaussianMean=maximumIntensity*(gaussianNumerator/gaussianSum),ExternalSigma=sigmaExternal,InternalSigma=sigmaInternal,Sigma=sigma};
 }
}
public sealed partial class Model {
 // Direct immutable summary avoids rehashing every merged row when writing output.
 public double MergingRint=double.NaN,MergingRsigma=double.NaN;
 public MergeGroupStatistics MergeStatistics(Reflection q){return q.GroupStatistics;}
 // Scratch contains no model references. Keep at most 65536 indices on
 // the worker thread. The current job exclusively owns the scratch until
 // merging completes, even when the key calculations run in parallel.
 sealed class MergeWorkspace {
  internal HklKey[] Keys;
  internal int[] Heads,Next,Tails;
 }
 [ThreadStatic] static MergeWorkspace spareMerge;
 MergeWorkspace mergeWork;
 void PrepareMergeKeys(int n){
  if(WorkerInput&&n<=65536){mergeWork=spareMerge;spareMerge=null;}
  if(mergeWork==null)mergeWork=new MergeWorkspace();
  if(mergeWork.Keys==null||mergeWork.Keys.Length<n)mergeWork.Keys=new HklKey[n];
 }
 static int[] MergeBuffer(int[] prior,int size){
  if(prior==null||prior.Length<size)return new int[size];
  Array.Clear(prior,0,size);return prior;
 }
 void MergeReflections(List<Reflection> raw){
  RawPoint[] points=FastRows;
  int rawCount=points==null?raw.Count:points.Length;
  // First occurrence defines the output order. Use a flat hash table
  // of head indices and keep a linked list of raw indices per orbit.
  int capacity=16;
  while(capacity<rawCount*1.5)capacity=checked(capacity*2);
  int mask=capacity-1;
  var heads=mergeWork.Heads=MergeBuffer(mergeWork.Heads,capacity);
  var next=mergeWork.Next=MergeBuffer(mergeWork.Next,rawCount);
  var tails=mergeWork.Tails=MergeBuffer(mergeWork.Tails,rawCount);
  var keys=mergeWork.Keys;
  int groups=0;
  for(int i=0;i<rawCount;i++){
   if(points!=null&&points[i].Rejected)continue;
   HklKey key=keys[i];
   int slot=unchecked(key.H*73856093+key.K*19349663+key.L*83492791)&mask;
   while(heads[slot]!=0&&!keys[heads[slot]-1].Equals(key))slot=(slot+1)&mask;
   if(heads[slot]==0){
    heads[slot]=i+1;tails[i]=i+1;groups++;
   }else{
    int head=heads[slot]-1;
    next[tails[head]-1]=i+1;tails[head]=i+1;
   }
  }
  double intNumerator=0,intDenominator=0,sigmaSum=0,intensitySum=0;
  Reflections.Capacity=Math.Max(Reflections.Capacity,groups);
  var group=new List<Reflection>(4);
  // Scratch slots are local and may be reused only after the mean, sigma,
  // Rint and original input-line references have been consumed in order.
  var slots=points==null?null:new List<Reflection>(16);
  for(int head=0;head<rawCount;head++){
   if(tails[head]==0)continue;
   group.Clear();
   if(points==null){
    for(int row=head;row>=0;row=next[row]-1)group.Add(raw[row]);
   }else{
    for(int row=head;row>=0;row=next[row]-1){
     int s=group.Count;
     if(s==slots.Count)slots.Add(new Reflection());
     Reflection q=slots[s];
     q.Observed=points[row].OriginalObserved;q.Sigma=points[row].Sigma;
     q.S2=points[row].S2;q.Line=points[row].Line;
     group.Add(q);
    }
   }
   Reflection first=group[0];HklKey index=keys[head];
   MergeGroupStatistics statistics=ReflectionMerging.Statistics(group);
   var lines=new List<int>(group.Count);
   for(int i=0;i<group.Count;i++){if(group[i].InputLines!=null)lines.AddRange(group[i].InputLines);else lines.Add(group[i].Line);}
   var merged=new Reflection{H=index.H,K=index.K,L=index.L,Observed=statistics.WeightedMean,OriginalObserved=statistics.WeightedMean,Sigma=statistics.Sigma,S2=first.S2,ExtinctionG=first.ExtinctionG,Line=first.Line,InputLines=lines};
   merged.GroupStatistics=statistics;Reflections.Add(merged);
   sigmaSum+=statistics.Sigma;intensitySum+=statistics.WeightedMean;
   if(group.Count>1){for(int i=0;i<group.Count;i++){Reflection q=group[i];intNumerator+=Math.Abs(q.Observed-statistics.WeightedMean);intDenominator+=q.Observed;}}
  }
  if(WorkerInput&&keys.Length<=65536)spareMerge=mergeWork;
  mergeWork=null;
  if(intDenominator>0)MergingRint=intNumerator/intDenominator;if(intensitySum>0)MergingRsigma=sigmaSum/intensitySum;
 }
}
}
