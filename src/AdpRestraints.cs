using System;
using System.Linq;
using System.Collections.Generic;
using System.Text;
using System.IO;
namespace XtalRefine {
public sealed class AdpRestraint {
 internal bool TransverseOnly;
 public string Kind;public int A,B=-1,Order;public double Sigma;
 public int Equations(Model m){return Kind=="DELU"?1:Kind=="RIGU"?(TransverseOnly?2:3):Kind=="ISOR"?6:(m.Atoms[A].Isotropic&&m.Atoms[B].Isotropic?1:6);}
}
public sealed partial class Model {
 public readonly List<AdpRestraint> AdpRestraints=new List<AdpRestraint>();
 internal bool LiteralRigu;
 double riguP=.4;
 bool explicitPrig;
 public double RiguP {get{return riguP;}set{riguP=value;explicitPrig=true;}}
 // q = d * sqrt(1 + (UeqA + UeqB) / .4^2). Explicit PRIG p uses
 // sqrt(1 + (UeqA + UeqB) / p^2), independent of bond length.
 // The longitudinal, first transverse and second transverse standard
 // deviations are s*q, s*q^2 and s*q^3. The transverse frame is not unique.
 // The two transverse RIGU precisions are unequal. Keep a deterministic
 // Cartesian frame with e = unit(n cross axis), f = n cross e. The axis
 // was estimated from printed RIGU component residuals. Near its pole
 // switch to a well-conditioned alternate axis. For a frozen trial the
 // direction and both endpoint Ueq values are held at the current iterate.
 double RiguTerms(double[] p,AdpRestraint rest,double[] o,double[] ua,double[] ub,double[] delta,double[][] basis,
   DependencyMap deps,SparseAccumulator acc,double[] h,double[] rhs,List<RestraintEquation> equations,bool forRank=false){
  int a=rest.A*10,b=rest.B*10;
  p=fixedFrame??p;
  double dx=p[b]-p[a],dy=p[b+1]-p[a+1],dz=p[b+2]-p[a+2];
  double vx=o[0]*dx+o[1]*dy+o[2]*dz,vy=o[3]*dy+o[4]*dz,vz=o[5]*dz;
  double d=Math.Sqrt(vx*vx+vy*vy+vz*vz);
  if(d<1e-8)throw new Exception("Zero-length RIGU bond");
  double n0=vx/d,n1=vy/d,n2=vz/d;
  double u0=delta[0]*n0+delta[1]*n1+delta[2]*n2;
  double u1=delta[3]*n0+delta[4]*n1+delta[5]*n2;
  double u2=delta[6]*n0+delta[7]*n1+delta[8]*n2;
  double den=riguP*riguP+(fixedFrame==null?(ua[0]+ua[4]+ua[8]+ub[0]+ub[4]+ub[8])/3.0:fixedUeq[rest.A]+fixedUeq[rest.B]);
  if(!(den>0)||double.IsInfinity(den))throw new Exception("RIGU requires PRIG^2 + Ueq(A) + Ueq(B) > 0 for "+FormatXlAtomIndex(rest.A)+" and "+FormatXlAtomIndex(rest.B)+". Review the ADPs or supply a positive XNPD.");
  double iq=riguP/(Math.Sqrt(den)*(explicitPrig?1:d)),wp=iq/rest.Sigma;
  double x=.385,y=.618,z=.6854;
  double e0=n1*z-n2*y,e1=n2*x-n0*z,e2=n0*y-n1*x;
  double len=Math.Sqrt(e0*e0+e1*e1+e2*e2);
  if(len<1e-5){
   x=1;y=z=0;e0=0;e1=n2;e2=-n1;
   len=Math.Sqrt(e1*e1+e2*e2);
  }
  e0/=len;e1/=len;e2/=len;
  double f0=n1*e2-n2*e1,f1=n2*e0-n0*e2,f2=n0*e1-n1*e0;
  double total=0;
  bool frameDerivative=!forRank&&fixedFrame==null;
  for(int j=rest.TransverseOnly?1:0;j<3;j++){
   double t0=j==0?n0:j==1?e0:f0,t1=j==0?n1:j==1?e1:f1,t2=j==0?n2:j==1?e2:f2;
   double inv=j==0?wp:j==1?wp*iq:wp*iq*iq;
   double r=inv*(t0*u0+t1*u1+t2*u2);total+=r*r;
   if(h==null&&(equations==null||deps==null)){
    if(equations!=null)equations.Add(new RestraintEquation{Value=r,ParameterCount=Parameters.Count});
    continue;
   }
   double logDeriv=-(j+1)*r;
   for(int k=0;k<6;k++){
    double[] mat=basis[k];
    double z0=mat[0]*n0+mat[1]*n1+mat[2]*n2,z1=mat[3]*n0+mat[4]*n1+mat[5]*n2,z2=mat[6]*n0+mat[7]*n1+mat[8]*n2;
    double linear=inv*(t0*z0+t1*z1+t2*z2);
    double scale=frameDerivative?logDeriv*(mat[0]+mat[4]+mat[8])/(6.0*den):0;
    acc.AddSlot(deps,a+4+k,linear+scale);acc.AddSlot(deps,b+4+k,-linear+scale);
   }
   if(frameDerivative){
    double g0=delta[0]*t0+delta[1]*t1+delta[2]*t2;
    double g1=delta[3]*t0+delta[4]*t1+delta[5]*t2;
    double g2=delta[6]*t0+delta[7]*t1+delta[8]*t2;
    if(j==0){g0+=u0;g1+=u1;g2+=u2;}
    else{
     // Differentiate the two cross products and the normalization of e.
     double b0=u0,b1=u1,b2=u2;
     if(j==2){
      g0+=e1*u2-e2*u1;g1+=e2*u0-e0*u2;g2+=e0*u1-e1*u0;
      b0=u1*n2-u2*n1;b1=u2*n0-u0*n2;b2=u0*n1-u1*n0;
     }
     double proj=b0*e0+b1*e1+b2*e2;
     b0-=proj*e0;b1-=proj*e1;b2-=proj*e2;
     g0+=(y*b2-z*b1)/len;g1+=(z*b0-x*b2)/len;g2+=(x*b1-y*b0)/len;
    }
    g0*=inv;g1*=inv;g2*=inv;
    double radial=(explicitPrig?0:logDeriv)-(n0*g0+n1*g1+n2*g2);
    g0=(g0+radial*n0)/d;g1=(g1+radial*n1)/d;g2=(g2+radial*n2)/d;
    double h0=o[0]*g0,h1=o[1]*g0+o[3]*g1,h2=o[2]*g0+o[4]*g1+o[5]*g2;
    acc.AddSlot(deps,a,-h0);acc.AddSlot(deps,b,h0);
    acc.AddSlot(deps,a+1,-h1);acc.AddSlot(deps,b+1,h1);
    acc.AddSlot(deps,a+2,-h2);acc.AddSlot(deps,b+2,h2);
   }
   if(h!=null)acc.FlushToNormal(r,h,rhs);
   if(equations!=null)equations.Add(acc.Build(r));
  }
  return total;
 }

 static readonly Dictionary<string,int> RiguElements=new Dictionary<string,int>(StringComparer.OrdinalIgnoreCase);
 static readonly Dictionary<string,double> AdpRadii=MakeAdpRadii();
 static Dictionary<string,double> MakeAdpRadii(){string[] names=("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu").Split(' ');double[] values={.32,1.5,1.52,1.11,.82,.77,.70,.66,.64,1.5,1.86,1.60,1.25,1.17,1.10,1.03,.99,1.5,2.27,1.97,1.61,1.45,1.31,1.24,1.37,1.24,1.25,1.25,1.28,1.33,1.26,1.22,1.21,1.17,1.14,1.5,2.48,2.15,1.78,1.59,1.43,1.36,1.35,1.33,1.35,1.38,1.44,1.49,1.44,1.40,1.41,1.37,1.33,1.5,2.65,2.17,1.87,1.83,1.82,1.81,1.81,1.80,2.00,1.79,1.76,1.75,1.74,1.73,1.72,1.94,1.72,1.56,1.43,1.37,1.37,1.34,1.36,1.37,1.44,1.50,1.64,1.60,1.60,1.60,1.60,1.80,2.80,2.20,1.90,1.85,1.80,1.80,1.80,1.80};var result=new Dictionary<string,double>(StringComparer.OrdinalIgnoreCase);for(int i=0;i<names.Length;i++){result[names[i]]=values[i];RiguElements[names[i]]=i+1;}return result;}
 // ISOR has six crystallographic residuals but five independent directions.
 // The isotropic target is Ueq times the normalized reciprocal metric.
 // Project the trace derivative too; a uniform isotropic change costs zero.
 double[][] cachedIsorProjection;
 double[][] IsorProjection(){
  if(cachedIsorProjection!=null)return cachedIsorProjection;
  double[] eq=UeqCoefficients();
  double[] iso={1,1,1,InverseMetric[5]/(Reciprocal[1]*Reciprocal[2]),
   InverseMetric[4]/(Reciprocal[0]*Reciprocal[2]),InverseMetric[3]/(Reciprocal[0]*Reciprocal[1])};
  double[][] result=new double[6][];
  for(int j=0;j<6;j++){
   result[j]=new double[6];
   for(int k=0;k<6;k++)result[j][k]=(j==k?1:0)-iso[j]*eq[k];
  }
  return cachedIsorProjection=result;
 }
 // SHELXL-compatible trust target for an extreme ISOR/SIMU component:
 // at the cycle start keep J'J, limiting the requested correction to 10
 // input sigmas. Freeze this target during all trials. The constant restores
 // the original squared error at the anchor (also the final model), so the
 // covariance scaling, reported residual and sensitivity rank are uncut.
 internal static double AdpTrialResidual(double value,double anchor,ref double total){
  if(Math.Abs(anchor)<=10.0)return value;
  total+=anchor*anchor-100.0;
  return (value-anchor)+(anchor>0?10.0:-10.0);
 }
 // Mixed SIMU in the same crystallographic frame as ISOR and Uij-Uij.
 // Uiso maps to Uii=Uiso and Uij=cos(angle*ij) Uiso.
 double MixedSimuTerms(double[] p,AdpRestraint rest,DependencyMap deps,SparseAccumulator acc,
                  double[] h,double[] rhs,List<RestraintEquation> equations){
  int a=rest.A,b=rest.B;
  bool isoFirst=Atoms[a].Isotropic;
  int iso=(isoFirst?a:b)*10+4,aniso=(isoFirst?b:a)*10+4;
  double inv=1.0/rest.Sigma,total=0;
  for(int k=0;k<6;k++){
   double c=k<3?1.0:k==3?InverseMetric[5]/(Reciprocal[1]*Reciprocal[2]):
    k==4?InverseMetric[4]/(Reciprocal[0]*Reciprocal[2]):InverseMetric[3]/(Reciprocal[0]*Reciprocal[1]);
   if(Math.Abs(c)<1e-14)c=0;
   double value=(p[aniso+k]-c*p[iso])*inv;
   if(fixedFrame!=null&&equations==null){
    double anchor=(fixedFrame[aniso+k]-c*fixedFrame[iso])*inv;
    value=AdpTrialResidual(value,anchor,ref total);
   }
   total+=value*value;
   if(h!=null||(equations!=null&&deps!=null)){
    acc.AddSlot(deps,aniso+k,inv);
    if(c!=0)acc.AddSlot(deps,iso,-c*inv);
   }
   if(h!=null)acc.FlushToNormal(value,h,rhs);
   if(equations!=null)equations.Add(deps==null?new RestraintEquation{Value=value,ParameterCount=Parameters.Count}:acc.Build(value));
  }
  return total;
 }
 double IsorTerms(double[] p,AdpRestraint rest,DependencyMap deps,SparseAccumulator acc,
                  double[] h,double[] rhs,List<RestraintEquation> equations){
  int start=rest.A*10+4;
  double inv=1.0/rest.Sigma,total=0;
  foreach(double[] row in IsorProjection()){
   double value=0;
   for(int k=0;k<6;k++)value+=row[k]*p[start+k];
   value*=inv;
   if(fixedFrame!=null&&equations==null){
    double anchor=0;
    for(int k=0;k<6;k++)anchor+=row[k]*fixedFrame[start+k];
    value=AdpTrialResidual(value,anchor*inv,ref total);
   }
   total+=value*value;
   if(h!=null||(equations!=null&&deps!=null))
    for(int k=0;k<6;k++)acc.AddSlot(deps,start+k,inv*row[k]);
   if(h!=null)acc.FlushToNormal(value,h,rhs);
   if(equations!=null)equations.Add(deps==null?new RestraintEquation{Value=value,ParameterCount=Parameters.Count}:acc.Build(value));
  }
  return total;
 }
 static readonly double[][] IsoBasis=new[]{new[]{1.0,0,0,0,1,0,0,0,1}};
 bool IsHydrogen(int a){string s=Elements[Atoms[a].Element].Name;return s.Equals("H",StringComparison.OrdinalIgnoreCase)||s.Equals("D",StringComparison.OrdinalIgnoreCase);}
 List<int> SelectAdpAtoms(string[] t,int pos,int line){return SelectAtomsFlexible(t,pos,line,!NeutronProbe,!NeutronProbe);}
 void ReadAdpInstructions(List<Tuple<int,string[]>> rows){if(rows.Count==0)return;double[] p=Packed();List<ResolvedBond>[] links=BuildBondGraph(p,NeutronProbe,true);
  foreach(var row in rows){string[] t=row.Item2;string kind=t[0].ToUpperInvariant();int pos=1;var numbers=new List<double>();double value;while(pos<t.Length&&double.TryParse(t[pos],System.Globalization.NumberStyles.Float,CI,out value)){numbers.Add(Number(t[pos++]));}int max=kind=="SIMU"?3:2;if(numbers.Count>max||numbers.Any(q=>q<0))throw Error(row.Item1,kind+" has invalid sigma arguments");double s=numbers.Count>0?numbers[0]:kind=="SIMU"?.04:kind=="ISOR"?.1:kind=="DELU"?.01:.004;double terminal=numbers.Count>1?numbers[1]:(kind=="SIMU"||kind=="ISOR"?2*s:s);
   // Reference-program RIGU sigmas saturate at .001 for positive
   // values. Preserve zero (disabled) and the literal-input option.
   if(kind=="RIGU"&&!LiteralRigu&&((s>0&&s<.001)||(terminal>0&&terminal<.001))){
    double a12=s>0?Math.Max(s,.001):s,a13=terminal>0?Math.Max(terminal,.001):terminal;
    Notices.Add(string.Format(CI,"RIGU line {0}: effective sigmas {1:G8}, {2:G8} (input {3:G8}, {4:G8}). Use --literal-rigu for the original positive sigmas.",row.Item1,a12,a13,s,terminal));
    s=a12;terminal=a13;
   }
   double dmax=numbers.Count>2?numbers[2]:2.0;if(kind=="SIMU"&&dmax<=0)throw Error(row.Item1,"SIMU dmax must be positive");List<int> selected=SelectAdpAtoms(t,pos,row.Item1);var chosen=new HashSet<int>(selected);
   if(kind=="ISOR"){foreach(int a in selected){double sigma=links[a].Count<=1?terminal:s;if(!Atoms[a].Isotropic&&sigma>0)AddAdp(kind,a,-1,0,sigma);}}
   // X-ray connectivity omits H/D. An expressly selected H/D must not
   // turn an internal heavy site into a terminal pair merely because its
   // bond list is absent. An actual single link remains terminal.
   else if(kind=="SIMU"){for(int u=0;u<selected.Count;u++)for(int v=u+1;v<selected.Count;v++){int a=selected[u],b=selected[v];double d=Quadratic(Metric,p[a*10]-p[b*10],p[a*10+1]-p[b*10+1],p[a*10+2]-p[b*10+2]);if(d>=dmax*dmax)continue;double sigma=(links[a].Count<=1&&(links[a].Count!=0||!IsHydrogen(a)))||(links[b].Count<=1&&(links[b].Count!=0||!IsHydrogen(b)))?terminal:s;if(sigma>0)AddAdp(kind,a,b,0,sigma);}}
   else {
    if(selected.Any(a=>!Atoms[a].Isotropic&&!links[a].Any(d=>d.Direct&&chosen.Contains(d.Atom))&&links[a].Any(l=>!l.Direct&&l.Atom!=a&&chosen.Contains(l.Atom))))throw Error(row.Item1,kind+" needs an explicitly assembled ASU fragment; a selected bond crosses a symmetry/lattice image. EQIV selectors are not supported for ADP instructions");
    for(int u=0;u<selected.Count;u++)for(int v=u+1;v<selected.Count;v++){int a=selected[u],b=selected[v];if(Atoms[a].Isotropic||Atoms[b].Isotropic||!PartsCompatible(a,b))continue;bool bond=links[a].Any(l=>l.Direct&&l.Atom==b);bool angle=!bond&&links[a].Where(l=>l.Direct&&!Atoms[l.Atom].Isotropic&&chosen.Contains(l.Atom)).Any(l=>links[l.Atom].Any(n=>n.Direct&&n.Atom==b));double sigma=bond?s:angle?terminal:0;if(sigma>0)AddAdp(kind,a,b,bond?12:13,sigma);}
   }

  }
 }
 // Only transverse RIGU equations are used across a large atomic-number
 // difference. A separately requested DELU remains independent.
 bool TransverseRigu(int a,int b){
  // For a nuclear H-X pair the large mass difference makes a common
  // longitudinal displacement inappropriate. Keep both transverse terms.
  if(NeutronProbe&&IsHydrogen(a)!=IsHydrogen(b))return true;
  int za,zb;
  return RiguElements.TryGetValue(Absorption.Symbol(Elements[Atoms[a].Element].Name),out za)
    &&RiguElements.TryGetValue(Absorption.Symbol(Elements[Atoms[b].Element].Name),out zb)
    &&Math.Abs(za-zb)>=8;
 }
 void AddAdp(string kind,int a,int b,int order,double sigma){
  if((kind=="DELU"||kind=="RIGU")&&xyzSource[a]==xyzSource[b]&&adpSource[a]==adpSource[b]){
   // Both the distance and the tensor difference are identically zero.
   // Do not try to normalize a zero direction or drop any independent data.
   Notices.Add("WARNING: "+kind+" "+Atoms[a].Name+" "+Atoms[b].Name+" has identical EXYZ and EADP masters. The redundant zero-distance identity was omitted.");
   return;
  }
  if(b>=0&&a>b){int temp=a;a=b;b=temp;}var existing=AdpRestraints.Find(r=>r.Kind==kind&&r.A==a&&r.B==b);if(existing==null)AdpRestraints.Add(new AdpRestraint{Kind=kind,A=a,B=b,Order=order,Sigma=sigma,TransverseOnly=kind=="RIGU"&&TransverseRigu(a,b)});else existing.Sigma=Math.Min(sigma,existing.Sigma);}
 double[][] cachedAnisoBasis;
 double[][] AnisoTensorBasis(double[] o){
  if(cachedAnisoBasis!=null)return cachedAnisoBasis;
  var result=new double[6][];
  double[,] m={{o[0]*Reciprocal[0],o[1]*Reciprocal[1],o[2]*Reciprocal[2]},{0,o[3]*Reciprocal[1],o[4]*Reciprocal[2]},{0,0,o[5]*Reciprocal[2]}};
  int[] aa={0,1,2,1,0,0},bb={0,1,2,2,2,1};
  for(int k=0;k<6;k++){
   result[k]=new double[9];
   int ak=aa[k],bk=bb[k];
   for(int i=0;i<3;i++)for(int j=0;j<3;j++)result[k][i*3+j]=m[i,ak]*m[j,bk]+(ak==bk?0:m[i,bk]*m[j,ak]);
  }
  cachedAnisoBasis=result;
  return result;
 }
 double[][] TensorBasis(int atom){return Atoms[atom].Isotropic?IsoBasis:AnisoTensorBasis(Orthogonal());}
 static void FillTensor(double[] p,int a,double[][] basis,double[] u){
  for(int j=0;j<9;j++)u[j]=0;
  int off=a*10+4;
  for(int k=0;k<basis.Length;k++){double pk=p[off+k];double[] bk=basis[k];for(int j=0;j<9;j++)u[j]+=pk*bk[j];}
 }
 double[] Tensor(double[] p,int a,double[][] basis){
  var u=new double[9];FillTensor(p,a,basis,u);return u;
 }
 static double[] TensorVector(double[] u,double[] v){return new[]{u[0]*v[0]+u[1]*v[1]+u[2]*v[2],u[3]*v[0]+u[4]*v[1]+u[5]*v[2],u[6]*v[0]+u[7]*v[1]+u[8]*v[2]};}
 static double Dot9(double[] a,double[] b){double s=0;for(int j=0;j<9;j++)s+=a[j]*b[j];return s;}
 internal double AccumulateAdpNormal(double[] p,DependencyMap deps,SparseAccumulator acc,double[] h,double[] rhs){
  if(AdpRestraints.Count==0)return 0.0;
  double total=0.0;
  double[] o=Orthogonal();
  double[][] aniso=AnisoTensorBasis(o);
  var ua=new double[9];var ub=new double[9];var delta=new double[9];
  for(int ri=0;ri<AdpRestraints.Count;ri++){
   AdpRestraint rest=AdpRestraints[ri];
   int a=rest.A,b=rest.B;
   if(rest.Kind=="SIMU"&&Atoms[a].Isotropic!=Atoms[b].Isotropic){total+=MixedSimuTerms(p,rest,deps,acc,h,rhs,null);continue;}
   if(rest.Kind=="ISOR"){total+=IsorTerms(p,rest,deps,acc,h,rhs,null);continue;}
   // For two anisotropic sites SHELXL SIMU compares the six crystallographic
   // Uij entries, including each off-diagonal once. In an oblique cell this
   // differs from comparing orthogonal Cartesian tensor components.
   if(rest.Kind=="SIMU"&&!Atoms[a].Isotropic&&!Atoms[b].Isotropic){
    double weight=1.0/rest.Sigma;
    for(int j=4;j<10;j++){
     int ia=a*10+j,ib=b*10+j;
     double r=(p[ia]-p[ib])*weight;
     if(fixedFrame!=null)r=AdpTrialResidual(r,(fixedFrame[ia]-fixedFrame[ib])*weight,ref total);
     total+=r*r;
     if(h!=null){
      acc.AddSlot(deps,ia,weight);
      acc.AddSlot(deps,ib,-weight);
      acc.FlushToNormal(r,h,rhs);
     }
    }
    continue;
   }
   double[][] ba=Atoms[a].Isotropic?IsoBasis:aniso;
   double[][] bb=b<0?null:(Atoms[b].Isotropic?IsoBasis:aniso);
   FillTensor(p,a,ba,ua);
   if(b<0)for(int j=0;j<9;j++)ub[j]=0;
   else FillTensor(p,b,bb,ub);
   for(int j=0;j<9;j++)delta[j]=ua[j]-ub[j];
   if(rest.Kind=="RIGU"){total+=RiguTerms(p,rest,o,ua,ub,delta,aniso,deps,acc,h,rhs,null);continue;}
   double inv=1.0/rest.Sigma;
   if(rest.Kind=="SIMU"&&Atoms[a].Isotropic&&Atoms[b].Isotropic){
    double res=(p[a*10+4]-p[b*10+4])*inv;
    if(fixedFrame!=null)res=AdpTrialResidual(res,(fixedFrame[a*10+4]-fixedFrame[b*10+4])*inv,ref total);
    total+=res*res;
    if(h!=null){acc.AddSlot(deps,a*10+4,inv);acc.AddSlot(deps,b*10+4,-inv);acc.FlushToNormal(res,h,rhs);}
    continue;
   }
   double[] fpos=fixedFrame??p;
   double dx=fpos[b*10]-fpos[a*10],dy=fpos[b*10+1]-fpos[a*10+1],dz=fpos[b*10+2]-fpos[a*10+2];
   double vx=o[0]*dx+o[1]*dy+o[2]*dz,vy=o[3]*dy+o[4]*dz,vz=o[5]*dz;
   double d=Math.Sqrt(vx*vx+vy*vy+vz*vz);
   if(d<1e-8)throw new Exception("Zero-length "+rest.Kind+" bond");
   double n0=vx/d,n1=vy/d,n2=vz/d;
   double un0=delta[0]*n0+delta[1]*n1+delta[2]*n2;
   double un1=delta[3]*n0+delta[4]*n1+delta[5]*n2;
   double un2=delta[6]*n0+delta[7]*n1+delta[8]*n2;
   double parallel=n0*un0+n1*un1+n2*un2;
   // Only DELU reaches this point.
   double deluResidual=inv*parallel;
   total+=deluResidual*deluResidual;
   if(h==null)continue;
   for(int k=0;k<6;k++){
    double[] bak=ba[k];
    double an0=bak[0]*n0+bak[1]*n1+bak[2]*n2,an1=bak[3]*n0+bak[4]*n1+bak[5]*n2,an2=bak[6]*n0+bak[7]*n1+bak[8]*n2;
    double deluWeight=inv*(n0*an0+n1*an1+n2*an2);
    acc.AddSlot(deps,a*10+4+k,deluWeight);
    acc.AddSlot(deps,b*10+4+k,-deluWeight);
   }
   if(fixedFrame==null){
    double g0=inv*2.0*(un0-parallel*n0)/d,g1=inv*2.0*(un1-parallel*n1)/d,g2=inv*2.0*(un2-parallel*n2)/d;
    double f0=o[0]*g0,f1=o[1]*g0+o[3]*g1,f2=o[2]*g0+o[4]*g1+o[5]*g2;
    acc.AddSlot(deps,a*10,-f0);acc.AddSlot(deps,b*10,f0);
    acc.AddSlot(deps,a*10+1,-f1);acc.AddSlot(deps,b*10+1,f1);
    acc.AddSlot(deps,a*10+2,-f2);acc.AddSlot(deps,b*10+2,f2);
   }
   acc.FlushToNormal(deluResidual,h,rhs);
  }
  return total;
 }
 void AddAdpEquations(List<RestraintEquation> result,double[] p,DependencyMap deps){
  AddAdpEquations(result,p,deps,deps==null?null:new SparseAccumulator(Parameters.Count));
 }
 void AddAdpEquations(List<RestraintEquation> result,double[] p,DependencyMap deps,SparseAccumulator acc,bool forRank=false){
  if(AdpRestraints.Count==0)return;
  double[] o=Orthogonal();
  double[][] aniso=AnisoTensorBasis(o);
  var delta=new double[9];
  var zero9=new double[9];
  foreach(var rest in AdpRestraints){
   int a=rest.A,b=rest.B;
   if(rest.Kind=="SIMU"&&Atoms[a].Isotropic!=Atoms[b].Isotropic){MixedSimuTerms(p,rest,deps,acc,null,null,result);continue;}
   if(rest.Kind=="ISOR"){IsorTerms(p,rest,deps,acc,null,null,result);continue;}
   if(rest.Kind=="SIMU"&&!Atoms[a].Isotropic&&!Atoms[b].Isotropic){
    double weight=1.0/rest.Sigma;
    for(int j=4;j<10;j++){
     int ia=a*10+j,ib=b*10+j;
     double r=(p[ia]-p[ib])*weight;
     if(deps==null)result.Add(new RestraintEquation{Value=r,ParameterCount=Parameters.Count});
     else{
      acc.AddSlot(deps,ia,weight);
      acc.AddSlot(deps,ib,-weight);
      result.Add(acc.Build(r));
     }
    }
    continue;
   }
   double[][] ba=Atoms[a].Isotropic?IsoBasis:aniso;
   double[][] bb=b<0?null:(Atoms[b].Isotropic?IsoBasis:aniso);
   double[] ua=Tensor(p,a,ba),ub=b<0?zero9:Tensor(p,b,bb);
   for(int j=0;j<9;j++)delta[j]=ua[j]-ub[j];
   if(rest.Kind=="RIGU"){RiguTerms(p,rest,o,ua,ub,delta,aniso,deps,acc,null,null,result,forRank);continue;}
   double inv=1.0/rest.Sigma;
   if(rest.Kind=="SIMU"&&Atoms[a].Isotropic&&Atoms[b].Isotropic){
    double res=(p[a*10+4]-p[b*10+4])*inv;
    if(deps==null){result.Add(new RestraintEquation{Value=res,ParameterCount=Parameters.Count});continue;}
    acc.AddSlot(deps,a*10+4,inv);acc.AddSlot(deps,b*10+4,-inv);
    result.Add(acc.Build(res));continue;
   }
   double[] fpos=fixedFrame??p;
   double dx=fpos[b*10]-fpos[a*10],dy=fpos[b*10+1]-fpos[a*10+1],dz=fpos[b*10+2]-fpos[a*10+2];
   double vx=o[0]*dx+o[1]*dy+o[2]*dz,vy=o[3]*dy+o[4]*dz,vz=o[5]*dz;
   double d=Math.Sqrt(vx*vx+vy*vy+vz*vz);
   if(d<1e-8)throw new Exception("Zero-length "+rest.Kind+" bond");
   double[] n={vx/d,vy/d,vz/d},un=TensorVector(delta,n);
   double parallel=Dot(n,un),deluResidual=inv*parallel;
   if(deps==null){result.Add(new RestraintEquation{Value=deluResidual,ParameterCount=Parameters.Count});continue;}
   for(int k=0;k<6;k++){
    double deluWeight=inv*Dot(n,TensorVector(ba[k],n));
    acc.AddSlot(deps,a*10+4+k,deluWeight);
    acc.AddSlot(deps,b*10+4+k,-deluWeight);
   }
   if(!forRank&&fixedFrame==null){
    double g0=inv*2.0*(un[0]-parallel*n[0])/d,g1=inv*2.0*(un[1]-parallel*n[1])/d,g2=inv*2.0*(un[2]-parallel*n[2])/d;
    double f0=o[0]*g0,f1=o[1]*g0+o[3]*g1,f2=o[2]*g0+o[4]*g1+o[5]*g2;
    acc.AddSlot(deps,a*10,-f0);acc.AddSlot(deps,b*10,f0);
    acc.AddSlot(deps,a*10+1,-f1);acc.AddSlot(deps,b*10+1,f1);
    acc.AddSlot(deps,a*10+2,-f2);acc.AddSlot(deps,b*10+2,f2);
   }
   result.Add(acc.Build(deluResidual));
  }
 }
 public bool HasAdpRestraint(int atom){return AdpRestraints.Any(r=>r.A==atom||r.B==atom);}
 public void WriteRestraintDiagnostics(string path){
  var text=new StringBuilder("kind,atom_1,atom_2,connectivity_order,sigma,equations,ins_line,distance_A,target_or_mean_A,penalty,group\n");
  AppendDistanceDiagnostics(text);
  foreach(var r in AdpRestraints)text.AppendLine(r.Kind+","+Atoms[r.A].Name+","+(r.B<0?"":Atoms[r.B].Name)+","+r.Order+","+r.Sigma.ToString("G17",CI)+","+r.Equations(this)+",,,,,");
  foreach(var fr in FlatRestraints)text.AppendLine("FLAT,"+Atoms[fr.Atoms[0].Atom].Name+","+Atoms[fr.Atoms[fr.Atoms.Length-1].Atom].Name+",0,"+fr.Sigma.ToString("G17",CI)+","+fr.Equations+",,,,,");
  foreach(var cr in ChivRestraints)text.AppendLine("CHIV,"+Atoms[cr.Center].Name+",,0,"+cr.Sigma.ToString("G17",CI)+",1"+",,,,,");
  foreach(var sr in SumpRestraints)text.AppendLine("SUMP,FVAR"+sr.FvarNumbers[0]+",FVAR"+sr.FvarNumbers[sr.FvarNumbers.Length-1]+",0,"+sr.Sigma.ToString("G17",CI)+",1"+",,,,,");
  if(BumpEnabled&&BumpCandidates.Count>0){
   double[] p=Packed();
   for(int i=0;i<BumpCandidates.Count;i++){
    Restraint bc=BumpCandidates[i];
    if(!BumpOccupancyAllowed(bc,p))continue;
    double d=DistanceAccumulate(bc,p,null,null);
    if(bc.SourceKind=="DFIX-"){
     double z=Math.Max(0,bc.Target-d)/bc.Sigma;
     text.AppendFormat(CI,"DFIX-,{0},{1},0,{2:G17},{3},{4},{5:G12},{6:G12},{7:G12},\n",Atoms[bc.A].Name,Atoms[bc.B].Name,bc.Sigma,d<bc.Target?1:0,bc.SourceLine,d,bc.Target,z*z);
    }else if(d>1e-4&&d<bc.Target)text.AppendLine("BUMP,"+Atoms[bc.A].Name+","+Atoms[bc.B].Name+",0,"+bc.Sigma.ToString("G17",CI)+",1"+",,,,,");
   }
  }
  File.WriteAllText(path,text.ToString());
 }
}
}
