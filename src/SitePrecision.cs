using System;
using System.Linq;
using System.Collections.Generic;
using System.Globalization;

namespace XtalRefine {
public sealed partial class Model {
 // Do not let short tokens such as ".3" attract a nearby split position.
 // The widest accepted rounding interval is half a unit at five decimals.
 static double CoordinateHalfUnit(string token){
  int pos=token.IndexOfAny(ExponentMarks),exponent=0;
  if(pos>=0&&!int.TryParse(token.Substring(pos+1),NumberStyles.Integer,CI,out exponent))return 0;
  int last=pos<0?token.Length:pos,dot=token.IndexOf('.');
  int places=(dot<0?0:last-dot-1)-exponent;
  return 0.5*Math.Pow(10,-Math.Max(5,Math.Min(15,places)));
 }
 static readonly char[] ExponentMarks={'D','d','E','e'};

 const double PrecisionEps=2e-13;
 static bool InsidePrecisionBox(double[] d,double[] half){
  for(int j=0;j<3;j++)if(Math.Abs(d[j])>half[j]+PrecisionEps)return false;
  return true;
 }

 // The orthogonal projection may miss a rounding interval even when the
 // common site cuts a corner of the box. Enumerate the active box faces
 // in 3D. P = average(R) projects onto the site's tangent space. Restrict
 // the inverse metric P G^-1 P^T successively to each active face, keeping
 // every previous equality satisfied, then select the nearest feasible point.
 double[] ConstrainedSiteShift(List<SymOp> site,double[] center,double[] half){
  if(InsidePrecisionBox(center,half))return center;
  double[] g=InverseMetric;
  double[,] gi={{g[0],g[3],g[4]},{g[3],g[1],g[5]},{g[4],g[5],g[2]}};
  var p=new double[3,3];var freedom=new double[3,3];
  foreach(var op in site)for(int i=0;i<3;i++)for(int j=0;j<3;j++)
   p[i,j]+=(double)op.R[3*i+j]/site.Count;
  for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int a=0;a<3;a++)for(int b=0;b<3;b++)
   freedom[i,j]+=p[i,a]*gi[a,b]*p[j,b];
  double[] best=null;double bestSq=double.PositiveInfinity;
  for(int mask=1;mask<27;mask++){
   var d=(double[])center.Clone();var w=(double[,])freedom.Clone();
   int bits=mask;
   for(int k=0;k<3;k++,bits/=3){
    int side=bits%3;
    if(side==0||w[k,k]<=1e-12*g[k])continue;
    double delta=(side==1?-half[k]:half[k])-d[k];
    double[] direction={w[0,k],w[1,k],w[2,k]};
    double factor=1.0/w[k,k];
    for(int i=0;i<3;i++){
     d[i]+=delta*factor*direction[i];
     for(int j=0;j<3;j++)w[i,j]-=factor*direction[i]*direction[j];
    }
   }
   if(!InsidePrecisionBox(d,half))continue;
   double sq=Quadratic(Metric,d[0],d[1],d[2]);
   if(sq<bestSq){best=d;bestSq=sq;}
  }
  return best;
 }
 bool SiteAdpCompatible(int ai,List<SymOp> site){
  if(Atoms[ai].Isotropic)return true;
  foreach(double[] row in SiteEquations(ai,site)){
   double residual=0;
   for(int j=4;j<10;j++)residual+=row[j]*Initial(Atoms[ai],j);
   // Preserve the original 1e-5 tolerance at its floating-point boundary.
   if(Math.Abs(residual)>1e-5+PrecisionEps)return false;
  }
  return true;
 }

 // Test the residual of (R-I)x+t modulo integer translations against
 // the actual independent rounding errors of the three input coordinates.
 // Isolated partial occupancies are ambiguous. Require corroboration by
 // independent, anisotropic sites with different stabilizers before
 // permitting a framework of rounded, partially occupied special sites.
 bool? partialFramework;
 bool HasPartialFramework(){
  if(partialFramework.HasValue)return partialFramework.Value;
  var groups=new HashSet<string>();
  for(int k=0;k<Atoms.Count;k++){
   Atom t=Atoms[k];
   if(t.Isotropic||t.Part!=0||t.Raw[3]<=10||t.Raw[3]>=11||adpSource[k]!=k||xyzSource[k]!=k)continue;
   var trial=SiteAtInputPrecision(k,Enumerable.Range(0,3).Select(j=>Initial(t,j)).ToArray(),true);
   if(trial==null)continue;
   groups.Add(string.Join(";",trial.Select(op=>op.Key)));
   if(groups.Count>=2)break;
  }
  partialFramework=groups.Count>=2;return partialFramework.Value;
 }
 // Substitutional atoms may jointly fill a rounded special site. Use
 // their sum only as corroboration when both coordinates and anisotropic
 // displacements are constrained equal, and every site-scaled SOF is
 // fixed. Never rewrite their occupancies or merge nearby independent sites.
 bool FullFixedSubstitution(int ai,int order){
  int count=0;double sum=0;
  for(int k=0;k<Atoms.Count;k++){
   if(xyzSource[k]!=xyzSource[ai])continue;
   Atom a=Atoms[k];
   if(adpSource[k]!=adpSource[ai]||a.Isotropic||a.Part!=0||a.Raw[3]<=10||a.Raw[3]>=11||
      a.RidingParent>=0||a.RigidGroup>=0||a.HasConstrainedXyz||IsHydrogen(k))return false;
   double sof=Initial(a,3);
   if(!(sof>0&&sof<1.0/order))return false;
   count++;sum+=sof;
  }
  return count>1&&Math.Abs(sum-1.0/order)<=1.0001e-5;
 }
 // Extra evidence for isotropic partial sites cannot come from Uij.
 // Require two independently occupied, anisotropic special positions.
 bool HasFullSpecialFramework(){
  var groups=new HashSet<string>();
  for(int k=0;k<Atoms.Count;k++){
   Atom t=Atoms[k];
   if(t.Isotropic||t.Part!=0||t.Raw[3]<=10||t.Raw[3]>=11||adpSource[k]!=k||xyzSource[k]!=k)continue;
   var trial=siteStabilizers[k]??SiteAtInputPrecision(k,Enumerable.Range(0,3).Select(j=>Initial(t,j)).ToArray(),true,true);
   if(trial==null||trial.Count<2||Math.Abs(Initial(t,3)-1.0/trial.Count)>1.0001e-5||!SiteAdpCompatible(k,trial))continue;
   groups.Add(string.Join(";",trial.Select(op=>op.Key)));
   if(groups.Count>=2)return true;
  }
  return false;
 }
 List<SymOp> SiteAtInputPrecision(int ai,double[] x,bool probe=false,bool probeFull=false){
  Atom atom=Atoms[ai];
  double[] half=Atoms[xyzSource[ai]].CoordinateHalfUnits;
  const double eps=PrecisionEps;
  var site=new List<SymOp>(4);
  bool rounded=false;
  foreach(SymOp op in Symmetry){
   bool match=true,approximate=false;
   for(int j=0;j<3;j++){
    int off=3*j;
    int a=op.R[off]-(j==0?1:0),b=op.R[off+1]-(j==1?1:0),c=op.R[off+2]-(j==2?1:0);
    double v=a*x[0]+b*x[1]+c*x[2]+op.T[j]/24.0;
    double miss=Math.Abs(v-Math.Round(v));
    if(miss<=eps)continue;
    if(half==null||miss>eps+Math.Abs(a)*half[0]+Math.Abs(b)*half[1]+Math.Abs(c)*half[2]){
     match=false;break;
    }
    approximate=true;
   }
   if(match){site.Add(op);rounded|=approximate;}
  }
  if(!rounded||site.Count<=1)return probe&&!probeFull?null:site;
  // A putative stabilizer must close before it can impose constraints.
  var keys=new HashSet<string>(site.Select(o=>o.Key));
  foreach(SymOp a in site)foreach(SymOp b in site)
   if(!keys.Contains(a.Compose(b).Key))
    throw Error(atom.Line,"Ambiguous special-position symmetry for "+atom.Name+" at the input precision. Supply more coordinate digits or use negative PART for an intentional split site.");
  // The Reynolds average of the locally unwrapped images is the metric
  // projection onto the common fixed subspace for these isometries.
  var dx=new double[3];
  foreach(SymOp op in site){
   double[] y=op.Apply(x);
   for(int j=0;j<3;j++){double d=y[j]-x[j];dx[j]+=(d-Math.Round(d))/site.Count;}
  }
  dx=ConstrainedSiteShift(site,dx,half);
  double dist=dx==null?double.PositiveInfinity:Math.Sqrt(Math.Max(0,Quadratic(Metric,dx[0],dx[1],dx[2])));
  bool plausible=dist<=0.001;

  // Never silently convert a near-axis split model into a full site.
  // Full, site-scaled SOF is corroborating evidence for a rounded site.
  double sof=Initial(atom,3);
  // A fixed partial SOF can also describe a genuine special site. Require
  // six or more coordinate decimals, no disorder group, an invariant ADP,
  // a closed stabilizer and a solution inside the rounding box. Never
  // promote the SOF to full occupancy or infer it from the multiplicity.
  bool full=Math.Abs(sof-1.0/site.Count)<=1.0001e-5;
  bool partialFixed=atom.Part==0&&atom.Raw[3]>10&&atom.Raw[3]<11&&sof>0&&sof<1.0/site.Count
    &&half!=null&&half.All(q=>q>0&&q<=5.000001e-7)&&dist<=0.00002&&atom.RidingParent<0
    &&atom.RigidGroup<0&&!atom.HasConstrainedXyz&&!IsHydrogen(ai);
  if(probeFull)return full&&plausible?site:null;
  if(probe)return !full&&partialFixed&&SiteAdpCompatible(ai,site)?site:null;
  bool sharedFull=!full&&partialFixed&&FullFixedSubstitution(ai,site.Count);
  // For FVAR-linked disorder the multiplicity appears in the coefficient,
  // not the current SOF. Require a signed +/- 1/order coefficient,
  // physical fractional SOF, invariant ADP and a six-place coordinate box.
  int codeSof=(int)Math.Round(atom.Raw[3]/10,MidpointRounding.AwayFromZero);
  bool preciseSite=atom.Part>=0&&sof>0&&sof<1.0/site.Count
    &&half!=null&&half.All(q=>q>0&&q<=5.000001e-7)&&dist<=0.00002
    &&atom.RidingParent<0&&atom.RigidGroup<0&&!atom.HasConstrainedXyz&&!IsHydrogen(ai);
  bool linked=preciseSite&&!atom.Isotropic&&Math.Abs((long)codeSof)>=2
    &&Math.Abs(atom.Raw[3]-10.0*codeSof-Math.Sign(codeSof)/(double)site.Count)<=5e-6+PrecisionEps;
  // A fixed isotropic fragment must carry a corroborating, independently
  // validated rider orbit. For freely refined occupancy require a special
  // line/point (at least two constrained coordinates), not just a plane.
  bool supportedIso=preciseSite&&atom.Part==0&&atom.Isotropic&&(
    (partialFixed&&Hydrogens.Any(g=>g.Parent==ai))||
    (codeSof==0&&site.Sum(op=>op.R[0]+op.R[4]+op.R[8])<=site.Count))&&HasFullSpecialFramework();
  if(!plausible||(!full&&!linked&&!supportedIso&&(!partialFixed||(!sharedFull&&!HasPartialFramework())))||!SiteAdpCompatible(ai,site)){
   Notices.Add("Review "+atom.Name+": near a special position but input precision, displacement, SOF or ADP does not support projection. Only exact site restrictions applied.");
   return site.Where(op=>{var y=op.Apply(x);for(int j=0;j<3;j++){double d=y[j]-x[j];if(Math.Abs(d-Math.Round(d))>eps)return false;}return true;}).ToList();
  }
  if(linked)Notices.Add("Review "+atom.Name+": FVAR coefficient supports the rounded special position. Original variable SOF retained.");
  else if(supportedIso)Notices.Add("Review "+atom.Name+": independent special positions support a rounded partial isotropic site. Verify the retained SOF.");
  else if(sharedFull)Notices.Add("Review "+atom.Name+": joint fixed EXYZ/EADP occupancy supports the rounded special position. Individual SOFs retained.");
  else if(!full)Notices.Add("Review fixed partial special site "+atom.Name+": input rounding supports the site. Original site-scaled SOF retained. Verify disorder assignment.");
  for(int j=0;j<3;j++){
   if(Math.Abs(dx[j])<=eps)continue;
   int code=(int)Math.Round(atom.Raw[j]/10,MidpointRounding.AwayFromZero);
   if(code!=0&&code!=1)throw Error(atom.Line,"Rounded special-position coordinate linked to FVAR. Supply explicit site coordinates.");
   x[j]+=dx[j];
   atom.Raw[j]=10*code+x[j];
  }
  // ConstrainSites and PhysicalSiteRows validate the full ADP tensor.
  Notices.Add("Special position "+atom.Name+": order "+site.Count+", rounded coordinates projected by "+dist.ToString("G4",CI)+" A within the input precision. Check SOF and PART.");
  return site;
 }
}
}
