using System;
using System.Linq;
using System.Globalization;
using System.Text.RegularExpressions;
using System.Collections.Generic;
namespace XtalRefine {
public sealed class AtomReference {
 public int Atom;public int[] Rotation={1,0,0,0,1,0,0,0,1};public double[] Translation=new double[3];public bool Explicit;
 public string Key {get{return Atom+":"+string.Join(",",Rotation)+":"+string.Join(",",Translation.Select(v=>v.ToString("G17",Model.CI)));}}
}
public sealed class SimilarDistances {
 public List<Restraint> Pairs=new List<Restraint>();public double Sigma;
 // Sigma describes the difference between two distances. Normalized Helmert
 // contrasts have variance sigma^2 / 2 for every group size, so the objective
 // is 2 * sum((d_i - mean)^2) / sigma^2, or 2/n times all pair differences.
 public const double CenteredWeight=2.0;
 public double ContrastScale(int k){return Math.Sqrt(CenteredWeight/(k*(k+1.0)))/Sigma;}
}
public sealed class RestraintEquation {
 public double Value;
 public int ParameterCount;
 public int[] Indices;
 public double[] Coeffs;
 double[] gradient;
 public double[] Gradient {
  get {
   if(gradient==null&&Indices!=null){
    gradient=new double[ParameterCount];
    for(int i=0;i<Indices.Length;i++)gradient[Indices[i]]+=Coeffs[i];
   }
   return gradient;
  }
  set { gradient=value; }
 }
}
internal sealed class SparseRestraintBuffer {
 public int ParameterCount;
 public double[] HWork,Rhs,FlatValues;
 public int[] Touched,FlatIndices;
 public bool[] Mask;
 public int TouchedCount;
 public void Reset(int n){
  if(ParameterCount!=n||HWork==null){
   ParameterCount=n;
   HWork=new double[n*n];Rhs=new double[n];
   Touched=new int[n*n];Mask=new bool[n*n];
   FlatIndices=new int[Math.Min(n*n,8192)];
   FlatValues=new double[Math.Min(n*n,8192)];
   TouchedCount=0;
   return;
  }
  for(int k=0;k<TouchedCount;k++){int idx=Touched[k];HWork[idx]=0.0;Mask[idx]=false;}
  TouchedCount=0;
  Array.Clear(Rhs,0,n);
 }
 public void Pack(){
  if(FlatIndices.Length<TouchedCount){
   int cap=Math.Max(TouchedCount,FlatIndices.Length*2);
   FlatIndices=new int[cap];FlatValues=new double[cap];
  }
  for(int k=0;k<TouchedCount;k++){
   int idx=Touched[k];
   FlatIndices[k]=idx;
   FlatValues[k]=HWork[idx];
  }
 }
}
internal sealed class SparseAccumulator {
 readonly double[] values;readonly int[] indices;readonly bool[] active;int count;
 public readonly int ParameterCount;
 public double RootWeight=1;
 public SparseRestraintBuffer SparseTarget;
 public SparseAccumulator(int n){ParameterCount=n;values=new double[n];indices=new int[n];active=new bool[n];}
 public void Add(int index,double delta){
  if(delta==0)return;
  if(!active[index]){active[index]=true;indices[count++]=index;values[index]=delta;}
  else values[index]+=delta;
 }
 public void AddSlot(DependencyMap deps,int slot,double factor){
  if(factor==0)return;
  for(int k=deps.Starts[slot];k<deps.Starts[slot+1];k++)Add(deps.Indices[k],factor*deps.Values[k]);
 }
 public void Extract(out int[] idx,out double[] val){
  int nz=0;for(int i=0;i<count;i++)if(values[indices[i]]!=0)nz++;
  idx=new int[nz];val=new double[nz];int pos=0;
  for(int i=0;i<count;i++){int p=indices[i];double v=values[p];values[p]=0;active[p]=false;if(v!=0){idx[pos]=p;val[pos]=v;pos++;}}
  count=0;
 }
 public RestraintEquation Build(double residual){
  int[] idx;double[] val;Extract(out idx,out val);
  return new RestraintEquation{Value=residual,ParameterCount=ParameterCount,Indices=idx,Coeffs=val};
 }
 public void Scale(double factor){
  for(int i=0;i<count;i++)values[indices[i]]*=factor;
 }
 public void FlushToNormal(double residual,double[] h,double[] rhs){
  int n=ParameterCount;
  if(RootWeight!=1){Scale(RootWeight);residual*=RootWeight;}
  SparseRestraintBuffer sb=SparseTarget;
  if(sb!=null){
   double[] hw=sb.HWork,rw=sb.Rhs;bool[] mk=sb.Mask;int[] tc=sb.Touched;int tcnt=sb.TouchedCount;
   for(int i=0;i<count;i++){
    int ia=indices[i];double ga=values[ia];
    if(ga==0)continue;
    rw[ia]-=ga*residual;
    int rowA=ia*n;
    int diagFlat=rowA+ia;
    if(!mk[diagFlat]){mk[diagFlat]=true;tc[tcnt++]=diagFlat;}
    hw[diagFlat]+=ga*ga;
    for(int j=0;j<i;j++){
     int ib=indices[j];double gb=values[ib];
     if(gb!=0){
      double prod=ga*gb;
      int f1=rowA+ib,f2=ib*n+ia;
      if(!mk[f1]){mk[f1]=true;tc[tcnt++]=f1;}
      hw[f1]+=prod;
      if(!mk[f2]){mk[f2]=true;tc[tcnt++]=f2;}
      hw[f2]+=prod;
     }
    }
   }
   sb.TouchedCount=tcnt;
  }else{
   for(int i=0;i<count;i++){
    int ia=indices[i];double ga=values[ia];
    if(ga==0)continue;
    rhs[ia]-=ga*residual;
    int rowA=ia*n;
    h[rowA+ia]+=ga*ga;
    for(int j=0;j<i;j++){
     int ib=indices[j];double gb=values[ib];
     if(gb!=0){
      double prod=ga*gb;
      h[rowA+ib]+=prod;
      h[ib*n+ia]+=prod;
     }
    }
   }
  }
  for(int i=0;i<count;i++){int p=indices[i];values[p]=0;active[p]=false;}
  count=0;
 }
}
public sealed partial class Model {

 // DELU and RIGU compare tensors along an observed bond. Its direction
 // and the RIGU variance are data for a single linearization, not new
 // coordinate restraints. The same snapshot is used by CPU, GPU, rank
 // estimation, trial evaluation and the undamped covariance calculation.
 internal double cycleWeight=1;
 bool directionalAdp;
 // A riding hydrogen's Uiso is reset from its parent between cycles.
 // Its value, like the rigid bond frame, is held fixed within a trial.
 double[] heldRidingU;
 int[] ridingUAtoms;
 void RefreshRidingU(double[] p){
   if(ridingUAtoms==null||ridingUAtoms.Length==0)return;
   if(heldRidingU==null){
    heldRidingU=new double[Atoms.Count];depTemplateStarts=null;
   }
   var eq=UeqCoefficients();
   foreach(int i in ridingUAtoms){
    int b=Atoms[i].UParent,j=10*b+4;
    double u=p[j];
    if(!Atoms[b].Isotropic){
     u=0;
     for(int k=0;k<6;k++)u+=eq[k]*p[j+k];
    }
    heldRidingU[i]=p[10*i+4]=Atoms[i].UMultiplier*u;
   }
 }
 double[] fixedFrame,fixedUeq,heldDistances;
 internal bool NeedInitialWeight;
 internal void ResetCycleWeights(){
   NeedInitialWeight=Cycles>0&&(WeightA!=0||WeightB!=0)&&(Restraints.Count!=0||SimilarityRestraints.Count!=0||AdpRestraints.Count!=0||HasExtendedRestraints);
   cycleWeight=1;
   fixedFrame=null;
   heldBumpFrame=null;
   heldDistances=Cycles>0&&Restraints.Count>0?new double[Restraints.Count]:null;
   if(heldRidingU!=null){heldRidingU=null;depTemplateStarts=null;}
   // An extrapolating inversion law subtracts one domain intensity.
   // For an unrestrained fit in this regime use the full chain rule
   // for riding H Uiso, including in the final covariance. Select once
   // at entry, so that every iteration uses the same parameterization.
   bool fullHydrogenDerivative=FlackIndex>=0&&(Parameters[FlackIndex].Value<0||
      Parameters[FlackIndex].Value>1)&&RestraintEquationCount==0;
   ridingUAtoms=Cycles>0&&!fullHydrogenDerivative?Enumerable.Range(0,Atoms.Count).Where(i=>Atoms[i].UParent>=0&&IsHydrogen(i)).ToArray():null;
   directionalAdp=AdpRestraints.Any(r=>r.Kind=="RIGU"||r.Kind=="DELU"||r.Kind=="ISOR"||r.Kind=="SIMU");
   if(Cycles>0)FreezeAdpFrame(null);
 }
 internal void FreezeAdpFrame(double[] p){
  bool holdBump=BumpEnabled&&BumpCandidates.Count!=0;
  if(!holdBump&&heldDistances==null&&!directionalAdp&&(ridingUAtoms==null||ridingUAtoms.Length==0))return;
  if(p==null)p=Packed();
  RefreshRidingU(p);
  if(holdBump)heldBumpFrame=p;
  if(heldDistances!=null){
   for(int i=0;i<Restraints.Count;i++){
    Restraint rest=Restraints[i];
    heldDistances[i]=rest.Sigma<=1e-6?0:(DistanceAccumulate(rest,p,null,null)-rest.TargetAt(this))/rest.Sigma;
   }
  }
  if(!directionalAdp)return;
  fixedFrame=p;
  double[] co=UeqCoefficients();
  if(fixedUeq==null||fixedUeq.Length!=Atoms.Count)fixedUeq=new double[Atoms.Count];
  for(int i=0;i<Atoms.Count;i++){
   double u=0;
   for(int j=0;j<6;j++)u+=co[j]*fixedFrame[10*i+4+j];
   fixedUeq[i]=u;
  }
 }
 internal void InitializeCycleWeight(Eval eval,double[] weights){
  if(!NeedInitialWeight)return;
  double sum=0;
  for(int i=0;i<weights.Length;i++){
   double residual=Reflections[i].Observed-eval.Intensity[i];
   sum+=weights[i]*residual*residual;
  }
  SetCycleWeight(sum,RefinementReflectionCount);
 }
 internal void SetCycleWeight(double residual,int count){
  bool first=NeedInitialWeight;
  NeedInitialWeight=false;
  if(Restraints.Count==0&&SimilarityRestraints.Count==0&&AdpRestraints.Count==0&&!HasExtendedRestraints)return;
  // For empirical WGHT, use the last accepted mean weighted residual
  // as a variance estimate, initialized from the input. Sigma-only data
  // and invalid scales keep absolute input-sigma weights. Hold this
  // multiplier fixed over all backtracks and the complete normal matrix.
  if(count<=0||(WeightA==0&&WeightB==0))return;
  double v=residual/count;
  // A grossly displaced starting model estimates model error, not noise.
  // Above ten times the nominal weighted RMS retain the absolute input
  // precision until the first accepted step. Never clip accepted values.
  cycleWeight=v>0&&!double.IsInfinity(v)&&(!first||v<=100.0)?v:1.0;
 }
 public List<SimilarDistances> SimilarityRestraints=new List<SimilarDistances>();
 public int RestraintEquationCount {get{return Restraints.Count+SimilarityRestraints.Sum(g=>g.Pairs.Count-1)+AdpRestraints.Sum(r=>r.Equations(this))+ExtendedRestraintEquationCount(null);}}
 static int CompRoot(int[] uf,int x){while(uf[x]!=x){uf[x]=uf[uf[x]];x=uf[x];}return x;}
 struct RankRow {
  public int First,Last;
  public int[] Cols;
  public double[] Vals;
 }
 struct RankBasis {
  public int First,Last;
  public double[] Vec;
 }
 static int[] BuildRcmOrder(int mDim,List<RestraintEquation> list,int[] globalToLocal){
  var adj=new List<int>[mDim];
  for(int i=0;i<mDim;i++)adj[i]=new List<int>(8);
  var tmpCols=new int[64];
  for(int ei=0;ei<list.Count;ei++){
   RestraintEquation eq=list[ei];
   int k=eq.Indices!=null?eq.Indices.Length:0;
   if(k<=1)continue;
   if(tmpCols.Length<k)tmpCols=new int[Math.Max(k,tmpCols.Length*2)];
   for(int i=0;i<k;i++)tmpCols[i]=globalToLocal[eq.Indices[i]];
   int hub=tmpCols[0];
   for(int i=1;i<k;i++){
    int u=hub,w=tmpCols[i];
    if(u!=w){
     List<int> au=adj[u],aw=adj[w];
     if(!au.Contains(w))au.Add(w);
     if(!aw.Contains(u))aw.Add(u);
    }
    int prev=tmpCols[i-1];
    if(prev!=w&&prev!=hub){
     List<int> ap=adj[prev],aw=adj[w];
     if(!ap.Contains(w))ap.Add(w);
     if(!aw.Contains(prev))aw.Add(prev);
    }
   }
  }
  var deg=new int[mDim];
  for(int i=0;i<mDim;i++){
   deg[i]=adj[i].Count;
   adj[i].Sort((a,b)=>adj[a].Count.CompareTo(adj[b].Count));
  }
  var visited=new bool[mDim];
  var order=new int[mDim];
  int head=0,tail=0;
  for(int s=0;s<mDim;s++){
   if(tail>=mDim)break;
   int start=-1,bestDeg=int.MaxValue;
   for(int i=0;i<mDim;i++){
    if(!visited[i]&&deg[i]<bestDeg){bestDeg=deg[i];start=i;}
   }
   if(start<0)break;
   visited[start]=true;
   order[tail++]=start;
   while(head<tail){
    int u=order[head++];
    List<int> nb=adj[u];
    for(int j=0;j<nb.Count;j++){
     int w=nb[j];
     if(!visited[w]){visited[w]=true;order[tail++]=w;}
    }
   }
  }
  var perm=new int[mDim];
  for(int i=0;i<mDim;i++)perm[order[mDim-1-i]]=i;
  return perm;
 }
 static int ComputeFastComponentRank(int mDim,int nGlobal,List<RestraintEquation> list,int[] globalToLocal){
  int[] rcm=BuildRcmOrder(mDim,list,globalToLocal);
  var rows=new List<RankRow>(list.Count);
  for(int ei=0;ei<list.Count;ei++){
   RestraintEquation eq=list[ei];
   int[] cols;double[] vals;
   double norm2=0;
   if(eq.Indices!=null){
    int k=eq.Indices.Length;
    cols=new int[k];vals=new double[k];
    for(int i=0;i<k;i++){
     cols[i]=rcm[globalToLocal[eq.Indices[i]]];
     double cf=eq.Coeffs[i];vals[i]=cf;norm2+=cf*cf;
    }
   }else{
    double[] g=eq.Gradient;
    int nz=0;for(int i=0;i<nGlobal;i++)if(g[i]!=0)nz++;
    cols=new int[nz];vals=new double[nz];int pos=0;
    for(int i=0;i<nGlobal;i++){double cf=g[i];if(cf!=0){cols[pos]=rcm[globalToLocal[i]];vals[pos]=cf;norm2+=cf*cf;pos++;}}
   }
   double norm=Math.Sqrt(norm2);
   if(norm<1e-12||cols.Length==0)continue;
   double inv=1.0/norm;
   for(int i=0;i<cols.Length;i++)vals[i]*=inv;
   for(int i=1;i<cols.Length;i++){
    int kc=cols[i];double kv=vals[i];
    int j=i-1;
    while(j>=0&&cols[j]>kc){cols[j+1]=cols[j];vals[j+1]=vals[j];j--;}
    cols[j+1]=kc;vals[j+1]=kv;
   }
   rows.Add(new RankRow{First=cols[0],Last=cols[cols.Length-1],Cols=cols,Vals=vals});
  }
  if(rows.Count==0)return 0;
  rows.Sort((a,b)=>a.First!=b.First?a.First.CompareTo(b.First):a.Last.CompareTo(b.Last));

  // Stage 1: Orthogonal Banded Givens QR compression (rows.Count -> <= mDim upper-triangular banded rows R)
  var rRows=new double[mDim][];
  var rLen=new int[mDim];
  var w=new double[mDim];
  for(int ri=0;ri<rows.Count;ri++){
   RankRow rr=rows[ri];
   int wFirst=rr.First,wLast=rr.Last;
   for(int i=0;i<rr.Cols.Length;i++)w[rr.Cols[i]]=rr.Vals[i];
   for(int p=wFirst;p<=wLast;p++){
    double b=w[p];
    if(b==0.0)continue;
    if(Math.Abs(b)<=1e-15){w[p]=0.0;continue;}
    double[] rp=rRows[p];
    if(rp==null){
     double rem2=0.0;
     for(int j=p;j<=wLast;j++)rem2+=w[j]*w[j];
     if(rem2<=1e-26){
      for(int j=p;j<=wLast;j++)w[j]=0.0;
      break;
     }
     int trimLast=wLast;
     while(trimLast>p&&Math.Abs(w[trimLast])<=1e-15){w[trimLast]=0.0;trimLast--;}
     int len=trimLast-p+1;
     var nr=new double[Math.Max(len,16)];
     if(b>=0.0){
      for(int k=0;k<len;k++){nr[k]=w[p+k];w[p+k]=0.0;}
     }else{
      for(int k=0;k<len;k++){nr[k]=-w[p+k];w[p+k]=0.0;}
     }
     rRows[p]=nr;
     rLen[p]=len;
     break;
    }else{
     int needLen=Math.Max(rLen[p],wLast-p+1);
     if(rp.Length<needLen){
      var grown=new double[Math.Max(needLen+16,rp.Length*2)];
      Array.Copy(rp,0,grown,0,rLen[p]);
      rp=grown;
      rRows[p]=rp;
     }
     double a=rp[0];
     double ma=Math.Abs(a),mb=Math.Abs(b);
     double mx=ma>=mb?ma:mb;
     double ra=a/mx,rb=b/mx;
     double h=mx*Math.Sqrt(ra*ra+rb*rb);
     double cs=a/h,sn=b/h;
     rp[0]=h;
     w[p]=0.0;
     int k=1,lim4=needLen-3;
     for(;k<lim4;k+=4){
      double rk0=rp[k],wk0=w[p+k],rk1=rp[k+1],wk1=w[p+k+1],rk2=rp[k+2],wk2=w[p+k+2],rk3=rp[k+3],wk3=w[p+k+3];
      rp[k]=cs*rk0+sn*wk0;w[p+k]=cs*wk0-sn*rk0;
      rp[k+1]=cs*rk1+sn*wk1;w[p+k+1]=cs*wk1-sn*rk1;
      rp[k+2]=cs*rk2+sn*wk2;w[p+k+2]=cs*wk2-sn*rk2;
      rp[k+3]=cs*rk3+sn*wk3;w[p+k+3]=cs*wk3-sn*rk3;
     }
     for(;k<needLen;k++){
      double rk=rp[k],wk=w[p+k];
      rp[k]=cs*rk+sn*wk;
      w[p+k]=cs*wk-sn*rk;
     }
     int rotEnd=p+needLen-1;
     if(rotEnd>wLast)wLast=rotEnd;
     while(needLen>1&&Math.Abs(rp[needLen-1])<=1e-15){rp[needLen-1]=0.0;needLen--;}
     rLen[p]=needLen;
     while(wLast>p&&Math.Abs(w[wLast])<=1e-15){w[wLast]=0.0;wLast--;}
    }
   }
  }

  // Stage 2: Exact rank via bottom-to-top compact-slice DGKS on compressed banded R
  // Fast check: if R has no tiny diagonal (< 1e-4 * rowNorm), R is already strictly rank-revealing!
  bool anyWeakDiag=false;
  int nzRows=0;
  for(int p=0;p<mDim;p++){
   double[] rp=rRows[p];
   if(rp==null)continue;
   int len=rLen[p];
   double n2=0.0;
   for(int k=0;k<len;k++)n2+=rp[k]*rp[k];
   double rn=Math.Sqrt(n2);
   if(rn<=1e-8){rRows[p]=null;continue;}
   nzRows++;
   if(rp[0]<1e-3*rn||rp[0]<1e-5)anyWeakDiag=true;
  }
  if(!anyWeakDiag)return nzRows;

  var basis=new List<RankBasis>(nzRows);
  var v=new double[mDim];
  var nzBi=new int[mDim];
  var nzDot=new double[mDim];
  for(int p=mDim-1;p>=0;p--){
   double[] rp=rRows[p];
   if(rp==null)continue;
   int len=rLen[p];
   int rEnd=p+len-1;
   double norm0Sq=0.0;
   for(int k=0;k<len;k++){double val=rp[k];v[p+k]=val;norm0Sq+=val*val;}
   double norm0=Math.Sqrt(norm0Sq);
   int bCount=basis.Count,nzCount=0;
   for(int bi=0;bi<bCount;bi++){
    RankBasis qb=basis[bi];
    if(qb.First>rEnd)continue;
    int qf=qb.First,ql=qb.Last;
    int hi=rEnd<ql?rEnd:ql;
    double[] q=qb.Vec;
    int span=hi-qf+1,t=0,tLim=span-3;
    double d0=0.0,d1=0.0,d2=0.0,d3=0.0;
    for(;t<tLim;t+=4){
     int vj=qf+t;
     d0+=v[vj]*q[t];d1+=v[vj+1]*q[t+1];d2+=v[vj+2]*q[t+2];d3+=v[vj+3]*q[t+3];
    }
    double d=(d0+d1)+(d2+d3);
    for(;t<span;t++)d+=v[qf+t]*q[t];
    if(Math.Abs(d)>1e-16*norm0){nzBi[nzCount]=bi;nzDot[nzCount]=d;nzCount++;}
   }
   int vEnd=rEnd;
   for(int ni=0;ni<nzCount;ni++){
    RankBasis qb=basis[nzBi[ni]];
    double d=nzDot[ni];
    int qf=qb.First,qLen=qb.Vec.Length;
    double[] q=qb.Vec;
    if(qb.Last>vEnd)vEnd=qb.Last;
    int j=0,jLim=qLen-3;
    for(;j<jLim;j+=4){
     int vj=qf+j;
     v[vj]-=d*q[j];v[vj+1]-=d*q[j+1];v[vj+2]-=d*q[j+2];v[vj+3]-=d*q[j+3];
    }
    for(;j<qLen;j++)v[qf+j]-=d*q[j];
   }
   double norm1Sq=0.0;
   for(int j=p;j<=vEnd;j++)norm1Sq+=v[j]*v[j];
   double norm1=Math.Sqrt(norm1Sq);
   if(norm1<0.7*norm0&&bCount>0&&norm1>1e-14){
    for(int bi=0;bi<bCount;bi++){
     RankBasis qb=basis[bi];
     if(qb.First>vEnd)continue;
     int qf=qb.First,ql=qb.Last,qLen=qb.Vec.Length;
     int hi=vEnd<ql?vEnd:ql;
     double[] q=qb.Vec;
     int span=hi-qf+1,t=0,tLim=span-3;
     double d0=0.0,d1=0.0,d2=0.0,d3=0.0;
     for(;t<tLim;t+=4){
      int vj=qf+t;
      d0+=v[vj]*q[t];d1+=v[vj+1]*q[t+1];d2+=v[vj+2]*q[t+2];d3+=v[vj+3]*q[t+3];
     }
     double d=(d0+d1)+(d2+d3);
     for(;t<span;t++)d+=v[qf+t]*q[t];
     if(Math.Abs(d)>1e-16*norm1){
      if(ql>vEnd)vEnd=ql;
      int j=0,jLim=qLen-3;
      for(;j<jLim;j+=4){
       int vj=qf+j;
       v[vj]-=d*q[j];v[vj+1]-=d*q[j+1];v[vj+2]-=d*q[j+2];v[vj+3]-=d*q[j+3];
      }
      for(;j<qLen;j++)v[qf+j]-=d*q[j];
     }
    }
    norm1Sq=0.0;
    for(int j=p;j<=vEnd;j++)norm1Sq+=v[j]*v[j];
    norm1=Math.Sqrt(norm1Sq);
   }
   if(norm1>1e-8){
    double trimEps=1e-14*norm1;
    int tFirst=p,tLast=vEnd;
    while(tFirst<tLast&&Math.Abs(v[tFirst])<=trimEps){v[tFirst]=0.0;tFirst++;}
    while(tLast>tFirst&&Math.Abs(v[tLast])<=trimEps){v[tLast]=0.0;tLast--;}
    double inv=1.0/norm1;
    int uLen=tLast-tFirst+1;
    var unit=new double[uLen];
    for(int j=0;j<uLen;j++){unit[j]=v[tFirst+j]*inv;v[tFirst+j]=0.0;}
    basis.Add(new RankBasis{First=tFirst,Last=tLast,Vec=unit});
   }else{
    Array.Clear(v,p,vEnd-p+1);
   }
  }
  return basis.Count;
 }
 List<RestraintEquation> RestraintEquationsForRank(){
  return RestraintEquationsForRank(Packed(),Dependencies());
 }
 List<RestraintEquation> RestraintEquationsForRank(double[] p,DependencyMap deps){
  var acc=new SparseAccumulator(Parameters.Count);
  var result=new List<RestraintEquation>(RestraintEquationCount);
  for(int ri=0;ri<Restraints.Count;ri++){
   Restraint rest=Restraints[ri];
   double d;int[] idx;double[] val;
   DistanceSparse(rest,p,deps,acc,out d,out idx,out val);
   double inv=1.0/rest.Sigma;
   for(int j=0;j<idx.Length;j++)acc.Add(idx[j],val[j]*inv);
   if(rest.TargetParameter>=0)acc.Add(rest.TargetParameter,-rest.TargetCoefficient*inv);
   result.Add(acc.Build((d-rest.TargetAt(this))*inv));
  }
  int adjacentStart=result.Count;
  for(int gi=0;gi<SimilarityRestraints.Count;gi++){
   SimilarDistances group=SimilarityRestraints[gi];
   int count=group.Pairs.Count;
   var distances=new double[count];
   var pIdx=new int[count][];
   var pVal=new double[count][];
   for(int i=0;i<count;i++)DistanceSparse(group.Pairs[i],p,deps,acc,out distances[i],out pIdx[i],out pVal[i]);
   double invSig=1.0/group.Sigma;
   double meanFixed=0,sse=0;int q=0;
   for(int i=0;i<count;i++)if(pIdx[i].Length==0){
    double delta=distances[i]-meanFixed;meanFixed+=delta/(++q);sse+=delta*(distances[i]-meanFixed);
   }
   if(q>1){ConstantRows+=q-1;ConstantPenalty+=SimilarDistances.CenteredWeight*invSig*invSig*sse;}
   for(int k=1;k<count;k++){
    int[] iPrev=pIdx[k-1],iCur=pIdx[k];
    double[] vPrev=pVal[k-1],vCur=pVal[k];
    for(int j=0;j<iCur.Length;j++)acc.Add(iCur[j],invSig*vCur[j]);
    for(int j=0;j<iPrev.Length;j++)acc.Add(iPrev[j],-invSig*vPrev[j]);
    result.Add(acc.Build((distances[k]-distances[k-1])*invSig));
   }
  }
  int adjacentEnd=result.Count;
  AddExtendedEquations(result,p,deps,acc);
  AddAdpEquations(result,p,deps,acc,true);
  for(int i=0;i<result.Count;i++){
   if(i==adjacentStart&&adjacentEnd>i){i=adjacentEnd-1;continue;}
   RestraintEquation e=result[i];
   if(e.Indices!=null&&e.Indices.Length==0){ConstantPenalty+=e.Value*e.Value;ConstantRows++;}
  }
  return result;
 }
 public int RestraintCount {get{
  if(RestraintEquationCount==0)return 0;
  return ComputeRestraintRank(Packed(),Dependencies());
 }}
 internal int ComputeRestraintRank(double[] packedP,DependencyMap deps){
  ConstantPenalty=0;ConstantRows=0;
  if(RestraintEquationCount==0)return 0;
  int n=Parameters.Count;
  List<RestraintEquation> eqs=RestraintEquationsForRank(packedP,deps);
  // Keep the raw penalty. The rank task overlaps initialization of the weight.
  if(eqs.Count==0||n==0)return 0;
  var uf=new int[n];
  var touchedParam=new bool[n];
  for(int i=0;i<n;i++)uf[i]=i;
  var validEqs=new List<RestraintEquation>(eqs.Count);
  var firstParam=new List<int>(eqs.Count);
  for(int ei=0;ei<eqs.Count;ei++){
   RestraintEquation eq=eqs[ei];
   if(eq.Indices!=null){
    int k=eq.Indices.Length;
    if(k==0)continue;
    double n2=0;for(int i=0;i<k;i++)n2+=eq.Coeffs[i]*eq.Coeffs[i];
    if(Math.Sqrt(n2)<1e-12)continue;
    int p0=eq.Indices[0];
    touchedParam[p0]=true;
    int r0=CompRoot(uf,p0);
    for(int i=1;i<k;i++){
     int pi=eq.Indices[i];touchedParam[pi]=true;
     int ri=CompRoot(uf,pi);
     if(r0!=ri){if(r0<ri)uf[ri]=r0;else{uf[r0]=ri;r0=ri;}}
    }
    validEqs.Add(eq);firstParam.Add(p0);
   }else{
    double[] g=eq.Gradient;
    int p0=-1;double n2=0;
    for(int i=0;i<n;i++){
     double c=g[i];
     if(c!=0){
      n2+=c*c;touchedParam[i]=true;
      if(p0<0)p0=i;
      else{int r0=CompRoot(uf,p0),ri=CompRoot(uf,i);if(r0!=ri){if(r0<ri)uf[ri]=r0;else uf[r0]=ri;}}
     }
    }
    if(p0<0||Math.Sqrt(n2)<1e-12)continue;
    validEqs.Add(eq);firstParam.Add(p0);
   }
  }
  if(validEqs.Count==0)return 0;
  var rootToComp=new int[n];
  for(int i=0;i<n;i++)rootToComp[i]=-1;
  int numComps=0;
  for(int i=0;i<n;i++){
   if(!touchedParam[i])continue;
   int r=CompRoot(uf,i);
   if(rootToComp[r]<0)rootToComp[r]=numComps++;
  }
  var compParamCount=new int[numComps];
  var globalToLocal=new int[n];
  for(int i=0;i<n;i++){
   if(!touchedParam[i])continue;
   int c=rootToComp[CompRoot(uf,i)];
   globalToLocal[i]=compParamCount[c]++;
  }
  var compEqs=new List<RestraintEquation>[numComps];
  for(int c=0;c<numComps;c++)compEqs[c]=new List<RestraintEquation>();
  for(int ei=0;ei<validEqs.Count;ei++){
   int c=rootToComp[CompRoot(uf,firstParam[ei])];
   compEqs[c].Add(validEqs[ei]);
  }
  var compRanks=new int[numComps];
  System.Threading.Tasks.Parallel.For(0,numComps,c=>{
   int mDim=compParamCount[c];
   List<RestraintEquation> list=compEqs[c];
   if(mDim>48){
    compRanks[c]=ComputeFastComponentRank(mDim,n,list,globalToLocal);
    return;
   }
   var basis=new List<double[]>(Math.Min(mDim,list.Count));
   var v=new double[mDim];
   for(int ei=0;ei<list.Count;ei++){
    if(basis.Count>=mDim)break;
    RestraintEquation eq=list[ei];
    Array.Clear(v,0,mDim);
    double norm2=0;
    if(eq.Indices!=null){
     int k=eq.Indices.Length;
     for(int i=0;i<k;i++){double cf=eq.Coeffs[i];norm2+=cf*cf;v[globalToLocal[eq.Indices[i]]]=cf;}
    }else{
     double[] g=eq.Gradient;
     for(int i=0;i<n;i++){double cf=g[i];if(cf!=0){norm2+=cf*cf;v[globalToLocal[i]]=cf;}}
    }
    double norm=Math.Sqrt(norm2);
    if(norm<1e-12)continue;
    double inv=1.0/norm;
    for(int j=0;j<mDim;j++)v[j]*=inv;
    for(int pass=0;pass<2;pass++){
     for(int bi=0;bi<basis.Count;bi++){
      double[] q=basis[bi];
      double dot=0;for(int j=0;j<mDim;j++)dot+=v[j]*q[j];
      if(dot!=0)for(int j=0;j<mDim;j++)v[j]-=dot*q[j];
     }
    }
    norm2=0;for(int j=0;j<mDim;j++)norm2+=v[j]*v[j];
    norm=Math.Sqrt(norm2);
    if(norm>1e-8){
     var unit=new double[mDim];double inv2=1.0/norm;
     for(int j=0;j<mDim;j++)unit[j]=v[j]*inv2;
     basis.Add(unit);
    }
   }
   compRanks[c]=basis.Count;
  });
  int totalRank=0;
  for(int c=0;c<numComps;c++)totalRank+=compRanks[c];
  return totalRank;
 }
 AtomReference Reference(string token,int line,Dictionary<int,AtomReference> equivalents){
  Match match=Regex.Match(token,@"^(.+)_\$(\d+)$");if(!match.Success)return new AtomReference{Atom=Label(token,line)};
  AtomReference op;int n=int.Parse(match.Groups[2].Value);if(!equivalents.TryGetValue(n,out op))throw Error(line,"Undefined EQIV $"+n);
  return new AtomReference{Atom=Label(match.Groups[1].Value,line),Rotation=(int[])op.Rotation.Clone(),Translation=(double[])op.Translation.Clone(),Explicit=true};
 }
 string PairKey(Restraint pair){string a=pair.First.Key,b=pair.Second.Key;return string.CompareOrdinal(a,b)<=0?a+"/"+b:b+"/"+a;}
 readonly List<Restraint> explicitAntiBumps=new List<Restraint>();
 // SHELXL collects numeric arguments in order even when written after labels.
 // Restrict this rearrangement to distance instructions, whose selectors cannot
 // be plain numbers. Preserve the original instruction for the RES round trip.
 string[] DistanceTokens(string[] tokens,int line){
  var args=new List<string>{tokens[0]};var labels=new List<string>();
  foreach(string token in tokens.Skip(1).SelectMany(x=>x.Split(new[]{','},StringSplitOptions.RemoveEmptyEntries))){
   double val;
   if(double.TryParse(token.Replace('D','E').Replace('d','e'),NumberStyles.Float,CI,out val))args.Add(token.Replace('D','E').Replace('d','e'));
   else labels.Add(token);
  }
  args.AddRange(labels);
  if(!args.SequenceEqual(tokens))Notices.Add("INS line "+line+": parsed "+string.Join(" ",args));
  return args.ToArray();
 }
 void ReadGeometryInstructions(List<Tuple<int,string[]>> rows){
  var byDistance=new Dictionary<string,List<Restraint>>(StringComparer.Ordinal);
  foreach(var priorPair in Restraints){
   string k0=PairKey(priorPair);
   List<Restraint> bucket0;
   if(!byDistance.TryGetValue(k0,out bucket0))byDistance.Add(k0,bucket0=new List<Restraint>());
   bucket0.Add(priorPair);
  }
  var byGroup=new Dictionary<string,SimilarDistances>(StringComparer.Ordinal);
  foreach(var item in SimilarityRestraints){
   string sig=SameSignature(item.Pairs.Select(PairKey).Distinct(StringComparer.Ordinal));
   if(!byGroup.ContainsKey(sig))byGroup.Add(sig,item);
  }
  Dictionary<int,AtomReference> equivalents=Equivalents;
  foreach(var row in rows){string[] t=DistanceTokens(row.Item2,row.Item1);bool anti=false;bool sadi=t[0].Equals("SADI",StringComparison.OrdinalIgnoreCase);bool dang=t[0].Equals("DANG",StringComparison.OrdinalIgnoreCase);double target=0,sigma=dang?.04:.02,targetCoeff=0,targetOffset=0;int targetParameter=-1,pos=1;double value;
   if(sadi&&row.Item2.Length==1){
    Notices.Add("WARNING: INS line "+row.Item1+": empty SADI has no atom pairs. No restraint generated. Check for an incomplete instruction.");
    continue;
   }
   if(!sadi){if(t.Length<2)throw Error(row.Item1,"DFIX/DANG needs a target distance");target=Number(t[pos++]);
    // Literal negative DFIX is an inequality. Negative free-variable codes
    // such as -21.9 instead denote a complementary variable target.
    if(!dang&&target<0&&target>-15){anti=true;target=-target;}
    if(target<=0||target>=15){int code=(int)Math.Round(target/10,MidpointRounding.AwayFromZero),fv=Math.Abs(code);if(fv<2||fv>FreeVariables.Count)throw Error(row.Item1,"DFIX/DANG needs a positive literal <15 or a defined FVAR target");targetCoeff=target-10*code;targetOffset=code<0?-targetCoeff:0;if(!fvMap.TryGetValue(fv,out targetParameter)){targetParameter=Parameters.Count;Parameters.Add(new Parameter("FVAR"+fv,FreeVariables[fv-1]));fvMap[fv]=targetParameter;ModelLimits.Parameters(Parameters.Count,"DFIX/DANG target free variable at INS line "+row.Item1);}if(targetOffset+targetCoeff*Parameters[targetParameter].Value<=0)throw Error(row.Item1,"DFIX/DANG FVAR target must initially be positive");}}
   if(pos<t.Length&&double.TryParse(t[pos],NumberStyles.Float,CI,out value)){sigma=Number(t[pos++]);}
   if(sigma<=0||(t.Length-pos)%2!=0||t.Length-pos<(sadi?4:2))throw Error(row.Item1,t[0]+" needs positive sigma and "+(sadi?"at least two":"one or more")+" explicit atom pairs");
   var group=new SimilarDistances{Sigma=sigma};var keys=new HashSet<string>();for(;pos<t.Length;pos+=2){var a=Reference(t[pos],row.Item1,equivalents);var b=Reference(t[pos+1],row.Item1,equivalents);if(a.Key==b.Key)throw Error(row.Item1,"Identical atom references in distance pair");var pair=new Restraint{SourceLine=row.Item1,SourceKind=t[0].ToUpperInvariant(),A=a.Atom,B=b.Atom,First=a,Second=b,Target=target,Sigma=sigma,DirectImage=true,TargetParameter=targetParameter,TargetCoefficient=targetCoeff,TargetOffset=targetOffset};string key=PairKey(pair);if(!keys.Add(key))continue;
    if(!anti&&!PartsCompatible(a.Atom,b.Atom)){
     Notices.Add("INS line "+row.Item1+": "+pair.SourceKind+" "+t[pos]+" "+t[pos+1]+" is inactive: mutually exclusive PART numbers "+Atoms[a.Atom].Part+" and "+Atoms[b.Atom].Part+" (SHELXL compatibility).");
     continue;
    }
    if(anti){
     pair.SourceKind="DFIX-";
     var prior=explicitAntiBumps.Find(r=>PairKey(r)==key&&Math.Abs(r.Target-target)<1e-10);
     if(prior==null)explicitAntiBumps.Add(pair);else prior.Sigma=Math.Min(prior.Sigma,sigma);
    }else if(sadi){
     // Members of the same SADI group may still belong to different PARTs.
     group.Pairs.Add(pair);
    }else {
     List<Restraint> pairBucket;
     if(!byDistance.TryGetValue(key,out pairBucket))byDistance.Add(key,pairBucket=new List<Restraint>());
     var duplicate=pairBucket.Find(r=>r.SourceKind==pair.SourceKind&&Math.Abs(r.Target-target)<=1e-10&&r.TargetParameter==targetParameter);
     if(duplicate!=null){
      duplicate.Sigma=Math.Min(sigma,duplicate.Sigma);
     }else{
      var conflict=pairBucket.Find(r=>r.SourceKind==pair.SourceKind);
      if(conflict!=null){
       if(pair.SourceKind!="DFIX"||conflict.TargetParameter>=0||targetParameter>=0)
        throw Error(row.Item1,"Conflicting "+pair.SourceKind+" targets for the same pair");
       Notices.Add("WARNING: INS lines "+conflict.SourceLine+" and "+row.Item1+": conflicting DFIX targets on "+t[pos]+" "+t[pos+1]+". Both observations retained with their own sigmas ("+conflict.Target.ToString("G",CI)+" +/- "+conflict.Sigma.ToString("G",CI)+", "+target.ToString("G",CI)+" +/- "+sigma.ToString("G",CI)+"). Check the structural model before using the result.");
      }
      // SHELXL counts DFIX and DANG independently even for the same atom pair.
      // Do not merge the two observations or silently choose a single target.
      var overlap=pairBucket.Find(r=>r.SourceKind!=pair.SourceKind);
      if(overlap!=null)
       Notices.Add("WARNING: INS lines "+overlap.SourceLine+" and "+row.Item1+": both DFIX and DANG constrain "+t[pos]+" "+t[pos+1]+". Both targets retained ("+overlap.Target.ToString("G",CI)+", "+target.ToString("G",CI)+"). Check for conflicting geometry before using the result.");
      Restraints.Add(pair);pairBucket.Add(pair);
     }
    }
   }
   if(sadi){
    if(keys.Count<2)throw Error(row.Item1,"SADI needs at least two distinct distance pairs");
    if(group.Pairs.Count<2){
     Notices.Add("INS line "+row.Item1+": no SADI equations after excluding mutually exclusive PART contacts. Check the disorder model.");
     continue;
    }
    keys=new HashSet<string>(group.Pairs.Select(PairKey));
    string signature=SameSignature(keys);
    SimilarDistances identical;
    if(byGroup.TryGetValue(signature,out identical)){identical.Sigma=Math.Min(identical.Sigma,sigma);continue;}
    SimilarityRestraints.Add(group);byGroup.Add(signature,group);}
  }
 }
 double DistanceAccumulate(Restraint rest,double[] p,DependencyMap deps,SparseAccumulator acc){
  AtomReference a=rest.First??new AtomReference{Atom=rest.A},b=rest.Second??new AtomReference{Atom=rest.B};
  int offA=a.Atom*10,offB=b.Atom*10;
  double d0=(a.Rotation[0]*p[offA]+a.Rotation[1]*p[offA+1]+a.Rotation[2]*p[offA+2])
           -(b.Rotation[0]*p[offB]+b.Rotation[1]*p[offB+1]+b.Rotation[2]*p[offB+2])
           +a.Translation[0]-b.Translation[0];
  double d1=(a.Rotation[3]*p[offA]+a.Rotation[4]*p[offA+1]+a.Rotation[5]*p[offA+2])
           -(b.Rotation[3]*p[offB]+b.Rotation[4]*p[offB+1]+b.Rotation[5]*p[offB+2])
           +a.Translation[1]-b.Translation[1];
  double d2=(a.Rotation[6]*p[offA]+a.Rotation[7]*p[offA+1]+a.Rotation[8]*p[offA+2])
           -(b.Rotation[6]*p[offB]+b.Rotation[7]*p[offB+1]+b.Rotation[8]*p[offB+2])
           +a.Translation[2]-b.Translation[2];
  if(!rest.DirectImage&&!a.Explicit&&!b.Explicit){
   double best=double.PositiveInfinity,nx=0,ny=0,nz=0;
   double q0=d0-Math.Round(d0),q1=d1-Math.Round(d1),q2=d2-Math.Round(d2);
   for(int x=-1;x<=1;x++)for(int y=-1;y<=1;y++)for(int z=-1;z<=1;z++){
    double d=Quadratic(Metric,q0+x,q1+y,q2+z);if(d<best){best=d;nx=q0+x;ny=q1+y;nz=q2+z;}
   }
   d0=nx;d1=ny;d2=nz;
  }
  double distance=Math.Sqrt(Quadratic(Metric,d0,d1,d2));
  if(distance<1e-10)throw new Exception("Zero-length distance restraint pair");
  if(deps==null||acc==null)return distance;
  double g0=(Metric[0]*d0+Metric[3]*d1+Metric[4]*d2)/distance;
  double g1=(Metric[3]*d0+Metric[1]*d1+Metric[5]*d2)/distance;
  double g2=(Metric[4]*d0+Metric[5]*d1+Metric[2]*d2)/distance;
  for(int j=0;j<3;j++){
   double fa=g0*a.Rotation[j]+g1*a.Rotation[3+j]+g2*a.Rotation[6+j];
   double fb=g0*b.Rotation[j]+g1*b.Rotation[3+j]+g2*b.Rotation[6+j];
   acc.AddSlot(deps,offA+j,fa);
   acc.AddSlot(deps,offB+j,-fb);
  }
  return distance;
 }
 void DistanceSparse(Restraint rest,double[] p,DependencyMap deps,SparseAccumulator acc,out double distance,out int[] idx,out double[] val){
  distance=DistanceAccumulate(rest,p,deps,acc);
  if(deps==null||acc==null){idx=null;val=null;return;}
  acc.Extract(out idx,out val);
 }
 internal double AccumulateRestraintNormal(double[] h,double[] rhs){
  if(Restraints.Count==0&&SimilarityRestraints.Count==0&&AdpRestraints.Count==0&&!HasExtendedRestraints)return 0.0;
  double[] p=Packed();
  DependencyMap deps=h!=null?Dependencies():null;
  return AccumulateRestraintNormal(p,deps,h,rhs);
 }
 internal double AccumulateRestraintNormal(double[] p,DependencyMap deps,double[] h,double[] rhs,SparseRestraintBuffer sparseBuf=null){
  if(Restraints.Count==0&&SimilarityRestraints.Count==0&&AdpRestraints.Count==0&&!HasExtendedRestraints)return 0.0;
  if(p==null)p=Packed();
  bool buildDerivs=(h!=null||sparseBuf!=null);
  if(buildDerivs&&deps==null)deps=Dependencies();
  SparseAccumulator acc=buildDerivs?new SparseAccumulator(Parameters.Count){SparseTarget=sparseBuf,RootWeight=Math.Sqrt(cycleWeight)}:null;
  if(sparseBuf!=null&&h==null){h=sparseBuf.HWork;rhs=sparseBuf.Rhs;}
  double total=0.0;
  for(int ri=0;ri<Restraints.Count;ri++){
   Restraint rest=Restraints[ri];
   double d=DistanceAccumulate(rest,p,deps,acc);
   double inv=1.0/rest.Sigma;
   double res=(d-rest.TargetAt(this))*inv;
   if(heldDistances!=null&&Math.Abs(heldDistances[ri])>100){
    // Keep a fixed weight in the normal equations and all line searches.
    // At the anchor the printed restraint and penalty stay unmodified.
    double anchor=heldDistances[ri],factor=100/Math.Abs(anchor);
    total+=anchor*anchor-10000;
    inv*=factor;
    res*=factor;
   }
   total+=res*res;
   if(h==null)continue;
   acc.Scale(inv);
   if(rest.TargetParameter>=0)acc.Add(rest.TargetParameter,-rest.TargetCoefficient*inv);
   if(InverseRows!=null&&rest.Sigma<=1e-6){
    double root=Math.Sqrt(cycleWeight);
    acc.Scale(root);
    var eq=acc.Build(res*root);
    if(eq.Indices.Length>0){
     InverseRows.Add(eq);
     for(int j=0;j<eq.Indices.Length;j++)rhs[eq.Indices[j]]-=eq.Coeffs[j]*eq.Value;
    }
   }else acc.FlushToNormal(res,h,rhs);
  }
  for(int gi=0;gi<SimilarityRestraints.Count;gi++){
   SimilarDistances group=SimilarityRestraints[gi];
   int count=group.Pairs.Count;
   if(h==null){
    // Trial steps only need the centered sum of squares. Welford's update
    // avoids a quadratic sequence of partial sums and loss of precision.
    double mean=0,sse=0;
    for(int i=0;i<count;i++){
     double d=DistanceAccumulate(group.Pairs[i],p,null,null);
     double diff=d-mean;mean+=diff/(i+1);sse+=diff*(d-mean);
    }
    total+=SimilarDistances.CenteredWeight*sse/(group.Sigma*group.Sigma);
   }else{
    var distances=new double[count];
    var pIdx=new int[count][];var pVal=new double[count][];
    for(int i=0;i<count;i++)DistanceSparse(group.Pairs[i],p,deps,acc,out distances[i],out pIdx[i],out pVal[i]);
    for(int k=1;k<count;k++){
     double factor=group.ContrastScale(k),v=0;
     for(int i=0;i<=k;i++){
      double c=i==k?-k:1;v+=c*distances[i];
      double fc=factor*c;int[] ii=pIdx[i];double[] vv=pVal[i];
      for(int j=0;j<ii.Length;j++)acc.Add(ii[j],fc*vv[j]);
     }
     double res=factor*v;total+=res*res;
     acc.FlushToNormal(res,h,rhs);
    }
   }
  }
  total+=AccumulateExtendedNormal(p,deps,acc,h,rhs);
  total+=AccumulateAdpNormal(p,deps,acc,h,rhs);
  return total*cycleWeight;
 }
 public List<RestraintEquation> RestraintEquations(bool derivatives){
  double[] p=Packed();DependencyMap deps=derivatives?Dependencies():null;
  var acc=derivatives?new SparseAccumulator(Parameters.Count):null;
  var result=new List<RestraintEquation>(RestraintEquationCount);
  foreach(var rest in Restraints){
   double d;int[] idx;double[] val;
   DistanceSparse(rest,p,deps,acc,out d,out idx,out val);
   double inv=1.0/rest.Sigma;
   if(!derivatives){result.Add(new RestraintEquation{Value=(d-rest.TargetAt(this))*inv,ParameterCount=Parameters.Count});continue;}
   for(int j=0;j<idx.Length;j++)acc.Add(idx[j],val[j]*inv);
   if(rest.TargetParameter>=0)acc.Add(rest.TargetParameter,-rest.TargetCoefficient*inv);
   result.Add(acc.Build((d-rest.TargetAt(this))*inv));
  }
  foreach(var group in SimilarityRestraints){
   int count=group.Pairs.Count;
   var distances=new double[count];
   var pIdx=derivatives?new int[count][]:null;
   var pVal=derivatives?new double[count][]:null;
   int[] unusedIdx;double[] unusedVal;
   for(int i=0;i<count;i++){
    if(derivatives)DistanceSparse(group.Pairs[i],p,deps,acc,out distances[i],out pIdx[i],out pVal[i]);
    else DistanceSparse(group.Pairs[i],p,null,null,out distances[i],out unusedIdx,out unusedVal);
   }
   for(int k=1;k<count;k++){
    double factor=group.ContrastScale(k),v=0;
    for(int i=0;i<=k;i++){
     double c=i==k?-k:1;v+=c*distances[i];
     if(derivatives){double fc=factor*c;int[] ii=pIdx[i];double[] vv=pVal[i];for(int j=0;j<ii.Length;j++)acc.Add(ii[j],fc*vv[j]);}
    }
    if(derivatives)result.Add(acc.Build(factor*v));
    else result.Add(new RestraintEquation{Value=factor*v,ParameterCount=Parameters.Count});
   }
  }
  AddExtendedEquations(result,p,deps,acc);
  AddAdpEquations(result,p,deps,acc);
  if(cycleWeight!=1.0){
   double root=Math.Sqrt(cycleWeight);
   foreach(var eq in result){
    eq.Value*=root;
    if(eq.Coeffs!=null)for(int j=0;j<eq.Coeffs.Length;j++)eq.Coeffs[j]*=root;
   }
  }
  return result;
 }
}
}
