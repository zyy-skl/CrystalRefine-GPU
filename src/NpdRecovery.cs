using System;
using System.Collections.Generic;
using System.Linq;

namespace XtalRefine {
public sealed partial class Model {
 internal bool XnpdSpecified;
 // Null for the normal positive-definite path. NaN keeps a positive atom strict.
 double[] recoveryFloor;
 double growthFloor;
 internal bool RecoveryActive { get { return recoveryFloor!=null; } }
 internal bool RecoverySite(int a){
  return recoveryFloor!=null && !double.IsNaN(recoveryFloor[a]);
 }
 internal double TrialFloor(int a){return RecoverySite(a)?recoveryFloor[a]:UisoFloor;}
 static bool FiniteAdp(double v){return !double.IsInfinity(v)&&!double.IsNaN(v);}
 internal bool AdpFeasible(double[] p,int a){
  int i=10*a+4;
  bool allow=RecoverySite(a);
  if(Atoms[a].Isotropic){
   double u=p[i];
   return u<=5 && (allow?u>=recoveryFloor[a]-1e-12:u>0 && u>=UisoFloor);
  }
  double x=p[i],y=p[i+1],z=p[i+2],yz=p[i+3],xz=p[i+4],xy=p[i+5];
  double det=x*y*z+2*xy*xz*yz-x*yz*yz-y*xz*xz-z*xy*xy;
  if(!FiniteAdp(det))return false;
  bool pd=x>0&&x*y-xy*xy>0&&det>0;
  if(!pd&&!allow)return false;
  if(pd&&UisoFloor<=0)return true;
  double low,mid,high;ComputePrincipalAdpValues(p,a,out low,out mid,out high);
  return FiniteAdp(low)&&FiniteAdp(mid)&&FiniteAdp(high)&&low>=TrialFloor(a)-1e-12;
 }
 // A riding Uiso may be held fixed during a trial. Also bound its value
 // after the next parent refresh; never turn a riding H into a free atom.
 bool NextRidingUFeasible(double[] p){
  if(heldRidingU==null||ridingUAtoms==null)return true;
  var eq=UeqCoefficients();
  foreach(int a in ridingUAtoms){
   int parent=Atoms[a].UParent,o=parent*10+4;
   double u=p[o];
   if(!Atoms[parent].Isotropic){
    u=0;for(int j=0;j<6;j++)u+=eq[j]*p[o+j];
   }
   u*=Atoms[a].UMultiplier;
   if(!(u<=5&&(RecoverySite(a)?u>=TrialFloor(a)-1e-12:u>0&&u>=UisoFloor)))return false;
  }
  return true;
 }
 // XNPD is an explicit request to bound the physical principal values.
 // Compute the increment in Cartesian space and convert each eigenvector
 // back into the crystallographic Uij basis, including oblique cells.
 double[] PrincipalLift(double[] packed,int a,double floor){
  double[] u=Tensor(packed,a,AnisoTensorBasis(Orthogonal()));
  double[] v={1,0,0,0,1,0,0,0,1};
  for(int sweep=0;sweep<16;sweep++){
   double off=Math.Abs(u[1])+Math.Abs(u[2])+Math.Abs(u[5]);
   if(off<1e-15)break;
   for(int i=0;i<2;i++)for(int j=i+1;j<3;j++){
    double z=u[i*3+j];if(Math.Abs(z)<1e-16)continue;
    double tau=(u[j*3+j]-u[i*3+i])/(2*z);
    double t=(tau>=0?1:-1)/(Math.Abs(tau)+Math.Sqrt(1+tau*tau));
    double c=1/Math.Sqrt(1+t*t),s=t*c;
    u[3*i+i]-=t*z;u[3*j+j]+=t*z;u[3*i+j]=u[3*j+i]=0;
    int k=3-i-j;
    double x=u[k*3+i],y=u[k*3+j];
    u[k*3+i]=u[i*3+k]=c*x-s*y;u[k*3+j]=u[j*3+k]=s*x+c*y;
    for(int r=0;r<3;r++){
     x=v[r*3+i];y=v[r*3+j];
     v[r*3+i]=c*x-s*y;v[r*3+j]=s*x+c*y;
    }
   }
  }
  var delta=new double[6];
  for(int k=0;k<3;k++){
   double amount=floor-u[k*3+k];if(amount<=0)continue;
   double[] vector=Fractional(new double[]{v[k],v[3+k],v[6+k]});
   for(int j=0;j<3;j++)vector[j]/=Reciprocal[j];
   double x=vector[0],y=vector[1],z=vector[2];
   delta[0]+=amount*x*x;delta[1]+=amount*y*y;delta[2]+=amount*z*z;
   delta[3]+=amount*y*z;delta[4]+=amount*x*z;delta[5]+=amount*x*y;
  }
  return delta;
 }
 void ApplyExplicitAdpBound(double[] p){
  // Each free parameter has a direct representative in the site-reduced
  // map. Verify every dependent component after reconstruction, including
  // exact site symmetry and EADP. Never modify a FVAR or a fixed atom.
  double[] target=(double[])p.Clone();
  var change=new Dictionary<int,double>();
  for(int a=0;a<Atoms.Count;a++){
   if(Atoms[a].UParent>=0)continue;
   double lo,mid,hi;ComputePrincipalAdpValues(p,a,out lo,out mid,out hi);
   if(!FiniteAdp(lo)||!FiniteAdp(mid)||!FiniteAdp(hi))throw Error(Atoms[a].Line,"Non-finite initial ADP");
   bool iso=Atoms[a].Isotropic;
   if(lo>=UisoFloor-(iso?0:1e-12))continue;
   double goal=UisoFloor>0?UisoFloor+1e-12:UisoFloor;
   var lift=iso?new[]{goal-lo}:PrincipalLift(p,a,goal);
   for(int j=0;j<lift.Length;j++){
    int slot=10*a+4+j;
    target[slot]+=lift[j];
    int k=Map[slot];
    if(k<0||Math.Abs(Coefficient[slot])<1e-14||fvMap.ContainsValue(k))continue;
    double step=lift[j]/Coefficient[slot],saved;
    if(change.TryGetValue(k,out saved)&&Math.Abs(saved-step)>1e-9)
     throw Error(Atoms[a].Line,"XNPD incompatible with shared ADP constraints on "+Atoms[a].Name);
    change[k]=step;
   }
   Notices.Add("XNPD: "+FormatXlAtomIndex(a)+" minimum U "+lo.ToString("G8",CI)+" adjusted to "+UisoFloor.ToString("G8",CI)+" A^2 at entry. Check the model.");
  }
  foreach(var kv in change)Parameters[kv.Key].Value+=kv.Value;
  var result=Packed();
  for(int a=0;a<Atoms.Count;a++){
   if(Atoms[a].UParent<0){
    for(int j=4;j<(Atoms[a].Isotropic?5:10);j++){
     int slot=a*10+j;
     if(!(Math.Abs(result[slot]-target[slot])<=1e-9))
      throw Error(Atoms[a].Line,"XNPD cannot change fixed, FVAR-linked or incompatible ADP on "+FormatXlAtomIndex(a)+". Edit the independent parameter.");
    }
   }
   double lo,mid,hi;ComputePrincipalAdpValues(result,a,out lo,out mid,out hi);
   if(!(lo>=UisoFloor-1e-12))
    throw Error(Atoms[a].Line,"XNPD conflicts with linked or fixed ADP on "+FormatXlAtomIndex(a)+". Check the parent or constraint.");
  }
 }
 bool PrepareNpdInput(){
  // Keep the existing validation, projections and trajectory for an ordinary
  // positive model. Explicit zero is distinct from an omitted XNPD.
  double[] p;
  if(Valid(out p)&&(!XnpdSpecified||UisoFloor>0))return true;
  if(p==null)return false; // invalid scale, fraction or another pre-ADP condition
  if(XnpdSpecified){
   bool legacy=UisoFloor>0;
   for(int a=0;legacy&&a<Atoms.Count;a++){
    double lo,mid,hi;ComputePrincipalAdpValues(p,a,out lo,out mid,out hi);
    if(lo<UisoFloor&&(Atoms[a].Isotropic||lo<=0||UisoFloor-lo>1.5e-5||SiteOrders[a]!=1))legacy=false;
   }
   if(legacy)RestoreAnisotropicFloor();else ApplyExplicitAdpBound(p);
   if(UisoFloor>0)return Valid();
   p=Packed();
  }
  // Limit possible growth of exp(-8*pi^2*s^2*U) on the actual reflection
  // set. Account for all HKLF 5 components and transformed twin domains.
  double maxS2=0;
  foreach(var h in Reflections)maxS2=Math.Max(maxS2,h.S2);
  if(SubReflections!=null)foreach(var h in SubReflections)maxS2=Math.Max(maxS2,h.S2);
  growthFloor=-Math.Min(.499999,20/(8*Math.PI*Math.PI*Math.Max(1e-12,maxS2)));
  recoveryFloor=Enumerable.Repeat(double.NaN,Atoms.Count).ToArray();
  for(int a=0;a<Atoms.Count;a++){
   double lo,mid,hi;ComputePrincipalAdpValues(p,a,out lo,out mid,out hi);
   if(!FiniteAdp(lo)||!FiniteAdp(mid)||!FiniteAdp(hi)||lo<growthFloor-1e-12)
    throw Error(Atoms[a].Line,"Unsafe ADP for "+FormatXlAtomIndex(a)+". Check values or specify a positive XNPD before refinement.");
   if(XnpdSpecified||lo<=1e-12){
    recoveryFloor[a]=Math.Max(growthFloor,XnpdSpecified?UisoFloor:Math.Min(-.001,lo));
    if(lo<=1e-12)Notices.Add("WARNING: starting NPD "+FormatXlAtomIndex(a)+" minimum U "+lo.ToString("G9",CI)+" A^2. Refinement for model repair; check ADP, SOF and element assignment.");
   }
  }
  // A linked child's lower bound follows its parent in automatic mode.
  if(!XnpdSpecified)for(int a=0;a<Atoms.Count;a++){
   var atom=Atoms[a];if(atom.UParent<0||!RecoverySite(atom.UParent))continue;
   recoveryFloor[a]=Math.Max(growthFloor,TrialFloor(atom.UParent)*atom.UMultiplier);
  }
  return Valid();
 }
}
}
