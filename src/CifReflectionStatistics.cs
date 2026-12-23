using System;
using System.Linq;
using System.Threading;
using System.Threading.Tasks;
using System.Collections.Generic;
namespace XtalRefine {
// Collection statistics are calculated from the input audit, before OMIT/SHEL
// selection or intensity flooring. They are not experimental metadata guesses.
public sealed class CifReflectionStatistics {
 public int Number;public int[] Limits;
 public double MinS2=double.NaN,MaxS2=double.NaN,FullS2=double.NaN,REquivalents=double.NaN,RSigma=double.NaN;
 public double LaueMax=double.NaN,LaueFull=double.NaN,PointGroupMax=double.NaN,PointGroupFull=double.NaN;
 public int LaueExpectedMax,LaueExpectedFull,LaueMeasuredMax,LaueMeasuredFull;
 public string Details="";
 struct Index : IEquatable<Index> {
  public int H,K,L;public Index(int h,int k,int l){H=h;K=k;L=l;}
  public bool Equals(Index q){return H==q.H&&K==q.K&&L==q.L;}
  public override bool Equals(object q){return q is Index&&Equals((Index)q);}
  public override int GetHashCode(){unchecked{return (H*397^K)*397^L;}}
  public bool Greater(Index q){return L>q.L||L==q.L&&(K>q.K||K==q.K&&H>q.H);}
 }
 static Index Canonical(int[] rotFlat,int rotCount,int h,int k,int l,bool friedel){
  int bh=h,bk=k,bl=l;
  if(friedel){
   int nh=-h,nk=-k,nl=-l;
   if(nl>bl||(nl==bl&&(nk>bk||(nk==bk&&nh>bh)))){bh=nh;bk=nk;bl=nl;}
  }
  for(int i=1;i<rotCount;i++){
   int ro=i*9;
   int qh=rotFlat[ro]*h+rotFlat[ro+3]*k+rotFlat[ro+6]*l;
   int qk=rotFlat[ro+1]*h+rotFlat[ro+4]*k+rotFlat[ro+7]*l;
   int ql=rotFlat[ro+2]*h+rotFlat[ro+5]*k+rotFlat[ro+8]*l;
   if(ql>bl||(ql==bl&&(qk>bk||(qk==bk&&qh>bh)))){bh=qh;bk=qk;bl=ql;}
   if(friedel){
    qh=-qh;qk=-qk;ql=-ql;
    if(ql>bl||(ql==bl&&(qk>bk||(qk==bk&&qh>bh)))){bh=qh;bk=qk;bl=ql;}
   }
  }
  return new Index(bh,bk,bl);
 }
 static bool IsCanonicalPoint(int[] rotFlat,int rotCount,int h,int k,int l){
  for(int i=1;i<rotCount;i++){
   int ro=i*9;
   int qh=rotFlat[ro]*h+rotFlat[ro+3]*k+rotFlat[ro+6]*l;
   int qk=rotFlat[ro+1]*h+rotFlat[ro+4]*k+rotFlat[ro+7]*l;
   int ql=rotFlat[ro+2]*h+rotFlat[ro+5]*k+rotFlat[ro+8]*l;
   if(ql>l||(ql==l&&(qk>k||(qk==k&&qh>h))))return false;
  }
  return true;
 }
 static double Quadratic(double[] g,int h,int k,int l){return g[0]*h*h+g[1]*k*k+g[2]*l*l+2*(g[3]*h*k+g[4]*h*l+g[5]*k*l);}
 static bool Finite(double v){return !double.IsNaN(v)&&!double.IsInfinity(v);}
 static readonly Dictionary<string,CifReflectionStatistics> statsCache=new Dictionary<string,CifReflectionStatistics>();
 static readonly Queue<string> insertionOrder=new Queue<string>();
 CifReflectionStatistics Snapshot(){
  var r=(CifReflectionStatistics)MemberwiseClone();if(Limits!=null)r.Limits=(int[])Limits.Clone();return r;
 }
 static readonly object statsCacheLock=new object();
 // View over either the full input audit or the fast immutable HKLF 4
 // snapshot. Keep the original row order, signs and unscreened indices.
 sealed class CollectionRows {
  readonly List<Reflection> rows;
  readonly Model.RawPoint[] points;
  readonly int[] order;
  int used;
  internal CollectionRows(Model model){
   points=model.FastRows;
   if(points!=null){
    order=new int[points.Length];
    for(int i=0;i<points.Length;i++)if(!points[i].Absent)order[used++]=i;
   }else rows=new List<Reflection>(model.ReflectionAudit.Count>0?model.ReflectionAudit.Count:model.Reflections.Count);
  }
  internal void Add(Reflection q){rows.Add(q);}
  internal int Count{get{return points==null?rows.Count:used;}}
  internal Model.RawPoint this[int i]{get{return points==null?new Model.RawPoint(rows[i]):points[order[i]];}}
 }
 public static CifReflectionStatistics Calculate(Model m){
  double twoThetaKey=double.NaN;
  foreach(Record record in m.Records){
   if(record.Atom!=null)continue;
   string txt=record.Text;
   if(txt.Length>=4&&txt.StartsWith("ACTA",StringComparison.OrdinalIgnoreCase)&&(txt.Length==4||txt[4]<=' ')){
    string[] tokens=txt.Trim().Split((char[])null,StringSplitOptions.RemoveEmptyEntries);
    double parsed;if(tokens.Length>1&&double.TryParse(tokens[1],System.Globalization.NumberStyles.Float,Model.CI,out parsed)&&parsed>0&&parsed<=180)twoThetaKey=parsed;
   }
  }
  string cacheKey=null;
  if(!m.IsMultiDomainTwin&&!string.IsNullOrEmpty(m.HklSha256)&&m.ExcludedInputCount>=0){
   cacheKey=m.HklSha256+"|"+m.HklfCacheKey()+"|"+string.Join(";",m.Symmetry.Select(o=>o.Xyz))+"|"+m.SpaceGroupNumber+"|"+m.Setting+"|"+m.Symmetry.Count+"|"+string.Join(",",m.Cell.Select(x=>x.ToString("G17",Model.CI)))+"|"+twoThetaKey.ToString("G17",Model.CI)+"|"+(m.FastRows==null?m.ReflectionAudit.Count:m.FastRows.Length)+"|"+m.Reflections.Count;
   lock(statsCacheLock){
    CifReflectionStatistics cached;if(statsCache.TryGetValue(cacheKey,out cached))return cached.Snapshot();
   }
  }
  var result=new CifReflectionStatistics();
  m.EnsureFlatSymmetry();
  int[] rotFlat=m.pointRotFlat;
  int rotCount=m.pointRotCount;
  bool isCentric=m.Centric;
  var raw=new CollectionRows(m);
  if(m.FastRows!=null){
   // Already filled using each original row's systematic-absence bit.
  }else if(m.IsHklf5&&m.Hklf5Domain1RawRows!=null){
   int srcN=m.Hklf5Domain1RawRows.Count;
   if(srcN>=4096){
    var keep=new bool[srcN];
    Parallel.For(0,srcN,i=>{Reflection q=m.Hklf5Domain1RawRows[i];keep[i]=!m.Absent(q.H,q.K,q.L);});
    for(int i=0;i<srcN;i++)if(keep[i])raw.Add(m.Hklf5Domain1RawRows[i]);
   }else{
    for(int i=0;i<srcN;i++){Reflection q=m.Hklf5Domain1RawRows[i];if(!m.Absent(q.H,q.K,q.L))raw.Add(q);}
   }
  }else if(m.ReflectionAudit.Count>0){
   int srcN=m.ReflectionAudit.Count;
   if(srcN>=4096){
    var keep=new bool[srcN];
    Parallel.For(0,srcN,i=>{Reflection q=m.ReflectionAudit[i].Input;keep[i]=!m.Absent(q.H,q.K,q.L);});
    for(int i=0;i<srcN;i++)if(keep[i])raw.Add(m.ReflectionAudit[i].Input);
   }else{
    for(int i=0;i<srcN;i++){Reflection q=m.ReflectionAudit[i].Input;if(!m.Absent(q.H,q.K,q.L))raw.Add(q);}
   }
  }else{
   for(int i=0;i<m.Reflections.Count;i++){Reflection q=m.Reflections[i];if(!m.Absent(q.H,q.K,q.L))raw.Add(q);}
  }
  result.Number=m.IsHklf5?(m.ReflectionAudit.Count>0?m.ReflectionAudit.Count:m.Reflections.Count):raw.Count;
  result.Details="Collection statistics calculated from the supplied HKL intensities before OMIT/SHEL refinement selection and negative-intensity flooring; systematic absences and 0,0,0 are excluded."+(m.IsHklf5?" HKLF 5 completeness and equivalent statistics refer to single and composite reflections for "+(m.TwinStatisticsDomain==0?"all twin components":"twin component "+m.TwinStatisticsDomain+" only")+".":"")+" No collection temperature, crystal habit, wavelength source or cell-measurement metadata are inferred. ";
  if(m.IsMultiDomainTwin&&!m.IsHklf5){
   // Completeness uses the first component's reciprocal lattice. Count a
   // measured spot only once even if it is only allowed in another domain.
   result.Number=m.ReflectionAudit.Count(a=>!m.AllDomainsAbsent(a.Input.H,a.Input.K,a.Input.L));
   result.Details+="HKLF 4 twin: measured count includes spots allowed only in another domain. Completeness and equivalents refer to the primary domain. ";
  }
  if(raw.Count==0){result.Details+="No non-absent input reflections are available.";return result;}
  double minS2=double.PositiveInfinity,maxS2=double.NegativeInfinity;
  int minH=int.MaxValue,maxH=int.MinValue,minK=int.MaxValue,maxK=int.MinValue,minL=int.MaxValue,maxL=int.MinValue;
  for(int i=0;i<raw.Count;i++){
   Model.RawPoint q=raw[i];
   if(q.S2<minS2)minS2=q.S2;if(q.S2>maxS2)maxS2=q.S2;
   if(q.H<minH)minH=q.H;if(q.H>maxH)maxH=q.H;
   if(q.K<minK)minK=q.K;if(q.K>maxK)maxK=q.K;
   if(q.L<minL)minL=q.L;if(q.L>maxL)maxL=q.L;
  }
  result.MinS2=minS2;result.MaxS2=maxS2;
  result.Limits=new[]{minH,maxH,minK,maxK,minL,maxL};
  double twoTheta=double.NaN;foreach(Record record in m.Records){if(record.Atom!=null)continue;string[] tokens=System.Text.RegularExpressions.Regex.Split(record.Text.Trim(),@"\s+");double parsed;if(tokens.Length>1&&tokens[0].Equals("ACTA",StringComparison.OrdinalIgnoreCase)&&double.TryParse(tokens[1],System.Globalization.NumberStyles.Float,Model.CI,out parsed)&&parsed>0&&parsed<=180)twoTheta=parsed;}
  result.FullS2=Finite(twoTheta)?Math.Pow(Math.Sin(twoTheta*Math.PI/360)/m.Cell[0],2):Math.Min(.36,result.MaxS2);
  result.FullS2=Math.Min(result.FullS2,result.MaxS2);
  result.Details+=Finite(twoTheta)?"Theta-full uses the explicit ACTA 2theta-full parameter (limited to measured theta-max). ":"Theta-full uses min(measured theta-max, sin(theta)/lambda=0.6 A^-1), the conventional ACTA completeness limit. ";
  int rc=raw.Count;
  var measuredPointFull=new HashSet<Index>();
  HashSet<Index> measuredLaue=isCentric?null:new HashSet<Index>();
  HashSet<Index> measuredLaueFull=isCentric?null:new HashSet<Index>();
  var groupIds=new Dictionary<Index,int>(rc/2+16);
  var gHead=new int[rc];
  var gTail=new int[rc];
  var gNext=new int[rc];
  for(int i=0;i<rc;i++)gNext[i]=-1;
  int gCount=0;
  double tolerance=1e-10*Math.Max(1,result.MaxS2);
  double fullS2Lim0=result.FullS2+tolerance;
  if(rc>=4096){
   var ptArr=new Index[rc];
   Index[] laArr=isCentric?null:new Index[rc];
   Parallel.For(0,rc,i=>{
    Model.RawPoint q=raw[i];
    ptArr[i]=Canonical(rotFlat,rotCount,q.H,q.K,q.L,false);
    if(!isCentric)laArr[i]=Canonical(rotFlat,rotCount,q.H,q.K,q.L,true);
   });
   for(int i=0;i<rc;i++){
    Model.RawPoint q=raw[i];
    Index point=ptArr[i];
    bool inFull=(q.S2<=fullS2Lim0);
    if(inFull)measuredPointFull.Add(point);
    if(!isCentric){
     Index laue=laArr[i];
     measuredLaue.Add(laue);
     if(inFull)measuredLaueFull.Add(laue);
    }
    int gid;
    if(!groupIds.TryGetValue(point,out gid)){
     gid=gCount++;
     groupIds.Add(point,gid);
     gHead[gid]=i;gTail[gid]=i;
    }else{
     gNext[gTail[gid]]=i;gTail[gid]=i;
    }
   }
  }else{
   for(int i=0;i<rc;i++){
    Model.RawPoint q=raw[i];
    Index point=Canonical(rotFlat,rotCount,q.H,q.K,q.L,false);
    bool inFull=(q.S2<=fullS2Lim0);
    if(inFull)measuredPointFull.Add(point);
    if(!isCentric){
     Index laue=Canonical(rotFlat,rotCount,q.H,q.K,q.L,true);
     measuredLaue.Add(laue);
     if(inFull)measuredLaueFull.Add(laue);
    }
    int gid;
    if(!groupIds.TryGetValue(point,out gid)){
     gid=gCount++;
     groupIds.Add(point,gid);
     gHead[gid]=i;gTail[gid]=i;
    }else{
     gNext[gTail[gid]]=i;gTail[gid]=i;
    }
   }
  }
  int measuredPointCount=gCount;
  int measuredPointFullCount=measuredPointFull.Count;
  int measuredLaueCount=isCentric?measuredPointCount:measuredLaue.Count;
  int measuredLaueFullCount=isCentric?measuredPointFullCount:measuredLaueFull.Count;
  double numerator=0,denominator=0,sigmaSum=0,intensitySum=0;int redundant=0;
  var scratchGroup=new List<Reflection>(32);
  var slotPool=new List<Reflection>(32);
  for(int g=0;g<gCount;g++){
   int firstIdx=gHead[g];
   int secondIdx=gNext[firstIdx];
   if(secondIdx<0){
    Model.RawPoint only=raw[firstIdx];
    double obs0=only.OriginalObserved,sig0=only.Sigma;
    if(!AbsoluteResult.Finite(obs0)||!AbsoluteResult.Finite(sig0)||sig0<=0)throw new Exception("Non-finite merged intensity or standard uncertainty");
    sigmaSum+=sig0;intensitySum+=obs0;
   }else{
    scratchGroup.Clear();
    int k=0;
    for(int cur=firstIdx;cur>=0;cur=gNext[cur]){
     if(k>=slotPool.Count)slotPool.Add(new Reflection());
     Reflection slot=slotPool[k++];
     Model.RawPoint src=raw[cur];
     slot.Observed=src.OriginalObserved;slot.Sigma=src.Sigma;
     scratchGroup.Add(slot);
    }
    MergeGroupStatistics stat=ReflectionMerging.Statistics(scratchGroup);
    sigmaSum+=stat.Sigma;intensitySum+=stat.WeightedMean;
    double mean=stat.WeightedMean;
    for(int i=0;i<k;i++){Reflection q=scratchGroup[i];numerator+=Math.Abs(q.Observed-mean);denominator+=q.Observed;}
    redundant+=k;
   }
  }
  if(denominator>0)result.REquivalents=numerator/denominator;
  if(intensitySum>0)result.RSigma=sigmaSum/intensitySum;
  result.Details+="Equivalent R uses sum|I-<I>|/sum(I) over repeated crystal-point-group equivalent measurements, with the MERG 2 signal-dependent mean and original signed intensities; Friedel mates remain separate unless symmetry relates them. "+redundant+" measurements belong to repeated groups. An already merged HKL cannot recover the original data-reduction R factor. ";
  double radius=2*Math.Sqrt(result.MaxS2);int[] limits=Enumerable.Range(1,3).Select(j=>(int)Math.Ceiling(m.Cell[j]*radius+1e-8)).ToArray();
  long candidates=(2L*limits[0]+1)*(2L*limits[1]+1)*(2L*limits[2]+1);
  if(candidates>25000000){result.Details+="Completeness unavailable: reciprocal-grid enumeration exceeds the 25 million candidate safety limit.";return result;}
  int hSpan=2*limits[0]+1;
  List<Index>[] sliceLaue=isCentric?null:new List<Index>[hSpan];
  List<Index>[] sliceLaueFull=isCentric?null:new List<Index>[hSpan];
  int expectedPoint=0,expectedPointFull=0;
  double maxS2Limit=result.MaxS2+tolerance,fullS2Limit=result.FullS2+tolerance;
  double[] invM=m.InverseMetric;
  int lMin=isCentric?0:-limits[2];
  Parallel.For(0,hSpan,hi=>{
   int h=hi-limits[0],localPoint=0,localPointFull=0;
   List<Index> locLaue=isCentric?null:new List<Index>(256);
   List<Index> locLaueFull=isCentric?null:new List<Index>(256);
   for(int k=-limits[1];k<=limits[1];k++){
    for(int l=lMin;l<=limits[2];l++){
     if(l==0&&(isCentric?(k<0||(k==0&&h<=0)):(k==0&&h==0)))continue;
     double s2=Quadratic(invM,h,k,l)*0.25;
     if(s2<=0||s2>maxS2Limit)continue;
     if(!IsCanonicalPoint(rotFlat,rotCount,h,k,l)||m.Absent(h,k,l))continue;
     localPoint++;
     bool isFull=(s2<=fullS2Limit);
     if(isFull)localPointFull++;
     if(!isCentric){
      Index laue=Canonical(rotFlat,rotCount,h,k,l,true);
      locLaue.Add(laue);
      if(isFull)locLaueFull.Add(laue);
     }
    }
   }
   if(!isCentric){sliceLaue[hi]=locLaue;sliceLaueFull[hi]=locLaueFull;}
   if(localPoint>0)Interlocked.Add(ref expectedPoint,localPoint);
   if(localPointFull>0)Interlocked.Add(ref expectedPointFull,localPointFull);
  });
  int expectedLaueCount,expectedLaueFullCount;
  if(isCentric){
   expectedLaueCount=expectedPoint;
   expectedLaueFullCount=expectedPointFull;
  }else{
   var expectedLaue=new HashSet<Index>();
   var expectedLaueFull=new HashSet<Index>();
   for(int hi=0;hi<hSpan;hi++){
    List<Index> a=sliceLaue[hi],b=sliceLaueFull[hi];
    if(a!=null)for(int i=0;i<a.Count;i++)expectedLaue.Add(a[i]);
    if(b!=null)for(int i=0;i<b.Count;i++)expectedLaueFull.Add(b[i]);
   }
   expectedLaueCount=expectedLaue.Count;
   expectedLaueFullCount=expectedLaueFull.Count;
  }
  result.LaueExpectedMax=expectedLaueCount;result.LaueExpectedFull=expectedLaueFullCount;result.LaueMeasuredMax=measuredLaueCount;result.LaueMeasuredFull=measuredLaueFullCount;
  if(expectedPoint>0)result.PointGroupMax=(double)measuredPointCount/expectedPoint;if(expectedPointFull>0)result.PointGroupFull=(double)measuredPointFullCount/expectedPointFull;
  if(expectedLaueCount>0)result.LaueMax=(double)measuredLaueCount/expectedLaueCount;if(expectedLaueFullCount>0)result.LaueFull=(double)measuredLaueFullCount/expectedLaueFullCount;
  result.Details+="Completeness enumerates all non-absent reciprocal-lattice reflections from the origin to the indicated resolution (including unmeasured low-angle reflections); Laue counts merge Friedel opposites, point-group counts keep them separate. Laue measured/expected at theta-full="+measuredLaueFullCount+"/"+expectedLaueFullCount+", at theta-max="+measuredLaueCount+"/"+expectedLaueCount+".";
  if(cacheKey!=null){
   lock(statsCacheLock){
    if(!statsCache.ContainsKey(cacheKey))insertionOrder.Enqueue(cacheKey);
    statsCache[cacheKey]=result.Snapshot();
    if(insertionOrder.Count>64)statsCache.Remove(insertionOrder.Dequeue());
   }
  }
  return result;
 }
}
}
