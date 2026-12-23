using System;
using System.IO;
using System.Linq;
using System.Text;
using System.Text.RegularExpressions;
using System.Collections.Generic;
namespace XtalRefine {
public struct HklKey : IEquatable<HklKey> {
 public readonly int H,K,L;
 public HklKey(int h,int k,int l){H=h;K=k;L=l;}
 public bool Equals(HklKey q){return H==q.H&&K==q.K&&L==q.L;}
 public override bool Equals(object o){return o is HklKey&&Equals((HklKey)o);}
 public override int GetHashCode(){unchecked{return ((H*397)^K)*397^L;}}
}
// Fractional-coordinate integral rotation and exact translations in units 1/24.
public sealed class SymOp {
 public int[] R,T;
 public SymOp(int[] rotation,int[] t){if(rotation.Length==3)R=new[]{rotation[0],0,0,0,rotation[1],0,0,0,rotation[2]};else if(rotation.Length==9)R=(int[])rotation.Clone();else throw new Exception("Rotation requires 3 diagonal or 9 matrix entries");if(t.Length!=3)throw new Exception("Translation requires 3 entries");T=t.Select(Mod).ToArray();}
 public static int Mod(int x){return (x%24+24)%24;}
 string cachedKey;
 public string Key {get{if(cachedKey==null)cachedKey=string.Join(",",R)+":"+string.Join(",",T);return cachedKey;}}
 public bool IsIdentityRotation {get{return R[0]==1&&R[1]==0&&R[2]==0&&R[3]==0&&R[4]==1&&R[5]==0&&R[6]==0&&R[7]==0&&R[8]==1;}}
 public bool IsInversion {get{return R[0]==-1&&R[1]==0&&R[2]==0&&R[3]==0&&R[4]==-1&&R[5]==0&&R[6]==0&&R[7]==0&&R[8]==-1;}}
 public bool IsDiagonal {get{return R[1]==0&&R[2]==0&&R[3]==0&&R[5]==0&&R[6]==0&&R[7]==0;}}
 public static SymOp Identity {get{return new SymOp(new[]{1,1,1},new int[3]);}}
 public SymOp Compose(SymOp b){var r=new int[9];var t=new int[3];for(int i=0;i<3;i++){t[i]=T[i];for(int j=0;j<3;j++){t[i]+=R[i*3+j]*b.T[j];for(int k=0;k<3;k++)r[i*3+k]+=R[i*3+j]*b.R[j*3+k];}}return new SymOp(r,t);}
 public int[] Reciprocal(int h,int k,int l){return new[]{R[0]*h+R[3]*k+R[6]*l,R[1]*h+R[4]*k+R[7]*l,R[2]*h+R[5]*k+R[8]*l};}
 public double[] Reciprocal(double[] h){return new[]{R[0]*h[0]+R[3]*h[1]+R[6]*h[2],R[1]*h[0]+R[4]*h[1]+R[7]*h[2],R[2]*h[0]+R[5]*h[1]+R[8]*h[2]};}
 public double[] ApplyVector(double[] x){return new[]{R[0]*x[0]+R[1]*x[1]+R[2]*x[2],R[3]*x[0]+R[4]*x[1]+R[5]*x[2],R[6]*x[0]+R[7]*x[1]+R[8]*x[2]};}
 public double[] Apply(double[] x){return new[]{R[0]*x[0]+R[1]*x[1]+R[2]*x[2]+T[0]/24.0,R[3]*x[0]+R[4]*x[1]+R[5]*x[2]+T[1]/24.0,R[6]*x[0]+R[7]*x[1]+R[8]*x[2]+T[2]/24.0};}
 public string Xyz {get{var parts=new string[3];for(int i=0;i<3;i++){var b=new StringBuilder();for(int j=0;j<3;j++){int n=R[i*3+j];if(n==0)continue;if(n<0)b.Append('-');else if(b.Length>0)b.Append('+');if(Math.Abs(n)!=1)b.Append(Math.Abs(n));b.Append("xyz"[j]);}if(T[i]!=0){if(b.Length>0)b.Append('+');b.Append(Fraction(T[i]));}parts[i]=b.Length==0?"0":b.ToString();}return string.Join(",",parts);}}
 static string Fraction(int n){int d=24;for(int i=24;i>=2;i--)if(n%i==0&&d%i==0){n/=i;d/=i;}return d==1?n.ToString():n+"/"+d;}
 static readonly Regex TermRegex=new Regex(@"[+-]?[^+-]+");
 static readonly Regex AxisVarRegex=new Regex(@"^(\d+)?\*?([xyz])$");
 public static SymOp Parse(string expression){string[] axes=expression.ToLowerInvariant().Replace(" ","").Split(',');if(axes.Length!=3)throw new Exception("SYMM needs three coordinates");var r=new int[9];var t=new int[3];for(int i=0;i<3;i++){if(axes[i].Length==0)throw new Exception("Empty SYMM coordinate");foreach(Match m in TermRegex.Matches(axes[i])){string token=m.Value;int sign=token.StartsWith("-")?-1:1;token=token.TrimStart('+','-');Match v=AxisVarRegex.Match(token);if(v.Success){int coeff=v.Groups[1].Success?int.Parse(v.Groups[1].Value):1;r[i*3+"xyz".IndexOf(v.Groups[2].Value)]+=sign*coeff;}else {if(token.IndexOfAny(new[]{'x','y','z'})>=0)throw new Exception("Invalid SYMM rotation term: "+token);string[] f=token.Split('/');if(f.Length>2)throw new Exception("Invalid SYMM translation");double q=f.Length==2?double.Parse(f[0],Model.CI)/double.Parse(f[1],Model.CI):double.Parse(token,Model.CI);if(double.IsNaN(q)||double.IsInfinity(q)||Math.Abs(q*24)>1000000)throw new Exception("Invalid SYMM translation");int n=(int)Math.Round(q*24);if(Math.Abs(q*24-n)>0.01)throw new Exception("SYMM translations must be multiples of 1/24");t[i]+=sign*n;}}}
  int det=r[0]*(r[4]*r[8]-r[5]*r[7])-r[1]*(r[3]*r[8]-r[5]*r[6])+r[2]*(r[3]*r[7]-r[4]*r[6]);if(Math.Abs(det)!=1||r.Any(v=>Math.Abs(v)>4))throw new Exception("SYMM rotation must be an integral unimodular crystallographic matrix");return new SymOp(r,t);
 }
}
public sealed partial class Model {
 public List<SymOp> Symmetry=new List<SymOp>{SymOp.Identity};
 internal List<SymOp> ShelxBaseSymOps=new List<SymOp>{SymOp.Identity};
 public int SpaceGroupNumber=1;public string SpaceGroupName="P 1",HallSymbol="P 1",Setting="";
 public int[] SiteOrders;
 int[] flatSymR,flatSymT;
 internal int[] pointRotFlat,pointTransFlat,laueRotFlat,latTransFlat;
 internal int pointRotCount,laueRotCount,latTransCount;
 internal int[] shelxBaseRotFlat,shelxBaseTransFlat;
 internal int shelxBaseCount;
 internal bool hasGlideOrScrew;
 static readonly double[] Cos24=MakeTrig(true),Sin24=MakeTrig(false);
 static double[] MakeTrig(bool cosine){var a=new double[24];for(int i=0;i<24;i++){double ang=2*Math.PI*i/24.0;a[i]=cosine?Math.Cos(ang):Math.Sin(ang);}return a;}
 static bool SameRot(int[] a,int ao,int[] b,int bo,int sign){
  for(int k=0;k<9;k++)if(a[ao+k]!=sign*b[bo+k])return false;
  return true;
 }
 static Dictionary<int,List<string[]>> rawGroupsByOrder;
 static Dictionary<int,Dictionary<string,string[]>> parsedGroupsByOrder;
 static readonly object groupMetadataLock=new object();
 static string Signature(IEnumerable<SymOp> operations){return string.Join(";",operations.Select(x=>x.Key).Distinct().OrderBy(x=>x,StringComparer.Ordinal));}
 static Dictionary<string,string[]> GroupMetadataForOrder(int order){
  lock(groupMetadataLock){
   if(rawGroupsByOrder==null){
    rawGroupsByOrder=new Dictionary<int,List<string[]>>();
    parsedGroupsByOrder=new Dictionary<int,Dictionary<string,string[]>>();
    foreach(string row in File.ReadLines(Path.Combine(AppDomain.CurrentDomain.BaseDirectory,"spacegroups.dat"))){
     if(string.IsNullOrWhiteSpace(row)||row[0]=='#')continue;
     string[] f=row.Split('|');if(f.Length<5)throw new Exception("Invalid spacegroups.dat row");
     int count=1;string ops=f[4];for(int i=0;i<ops.Length;i++)if(ops[i]==';')count++;
     List<string[]> bucket;if(!rawGroupsByOrder.TryGetValue(count,out bucket)){bucket=new List<string[]>();rawGroupsByOrder[count]=bucket;}
     bucket.Add(f);
    }
   }
   Dictionary<string,string[]> parsed;
   if(!parsedGroupsByOrder.TryGetValue(order,out parsed)){
    parsed=new Dictionary<string,string[]>();
    List<string[]> bucket;
    if(rawGroupsByOrder.TryGetValue(order,out bucket)){
     foreach(string[] f in bucket){string sig=Signature(f[4].Split(';').Select(SymOp.Parse));if(!parsed.ContainsKey(sig))parsed[sig]=f;}
    }
    parsedGroupsByOrder[order]=parsed;
   }
   return parsed;
  }
 }
 public string CrystalSystem {get{return SpaceGroupNumber<=2?"triclinic":SpaceGroupNumber<=15?"monoclinic":SpaceGroupNumber<=74?"orthorhombic":SpaceGroupNumber<=142?"tetragonal":SpaceGroupNumber<=167?"trigonal":SpaceGroupNumber<=194?"hexagonal":"cubic";}}
 void RebuildFlatSymmetry(){
  int ns=Symmetry.Count;flatSymR=new int[ns*9];flatSymT=new int[ns*3];
  for(int i=0;i<ns;i++){Array.Copy(Symmetry[i].R,0,flatSymR,i*9,9);Array.Copy(Symmetry[i].T,0,flatSymT,i*3,3);}
  var latT=new List<int>(12);
  var ptR=new List<int>(ns*9);
  var ptT=new List<int>(ns*3);
  var laR=new List<int>(ns*9);
  int ptCnt=0,laCnt=0;
  bool glide=false;
  for(int i=0;i<ns;i++){
   SymOp op=Symmetry[i];
   if(op.IsIdentityRotation){
    if(op.T[0]!=0||op.T[1]!=0||op.T[2]!=0){latT.Add(op.T[0]);latT.Add(op.T[1]);latT.Add(op.T[2]);}
   }
   bool dupPt=false;
   for(int p=0;p<ptCnt;p++){
    bool eq=true;
    for(int k=0;k<9;k++){if(ptR[p*9+k]!=op.R[k]){eq=false;break;}}
    if(eq){dupPt=true;break;}
   }
   if(!dupPt){
    for(int k=0;k<9;k++)ptR.Add(op.R[k]);
    ptT.Add(op.T[0]);ptT.Add(op.T[1]);ptT.Add(op.T[2]);
    if(!op.IsIdentityRotation&&(op.T[0]!=0||op.T[1]!=0||op.T[2]!=0))glide=true;
    ptCnt++;
   }
   bool dupLa=false;
   for(int l=0;l<laCnt;l++){
    bool eqPos=true,eqNeg=true;
    for(int k=0;k<9;k++){
     int rk=laR[l*9+k];
     if(rk!=op.R[k])eqPos=false;
     if(rk!=-op.R[k])eqNeg=false;
    }
    if(eqPos||eqNeg){dupLa=true;break;}
   }
   if(!dupLa){
    for(int k=0;k<9;k++)laR.Add(op.R[k]);
    laCnt++;
   }
  }
  latTransFlat=latT.ToArray();latTransCount=latTransFlat.Length/3;
  pointRotFlat=ptR.ToArray();pointTransFlat=ptT.ToArray();pointRotCount=ptCnt;
  laueRotFlat=laR.ToArray();laueRotCount=laCnt;
  hasGlideOrScrew=glide;
 }
 internal void EnsureShelxBaseFlat(){
  if(ShelxBaseSymOps==null||ShelxBaseSymOps.Count==0)ShelxBaseSymOps=new List<SymOp>{SymOp.Identity};
  int nb=ShelxBaseSymOps.Count;
  if(shelxBaseRotFlat!=null&&shelxBaseCount==nb&&shelxBaseRotFlat.Length==nb*9)return;
  shelxBaseCount=nb;
  shelxBaseRotFlat=new int[nb*9];
  shelxBaseTransFlat=new int[nb*3];
  for(int i=0;i<nb;i++){
   Array.Copy(ShelxBaseSymOps[i].R,0,shelxBaseRotFlat,i*9,9);
   Array.Copy(ShelxBaseSymOps[i].T,0,shelxBaseTransFlat,i*3,3);
  }
 }
 internal void MapToShelxCanonical(int h,int k,int l,bool lastWinsOnTie,out int hu,out int ku,out int lu,out int bestOp,out bool bestFriedel){
  EnsureShelxBaseFlat();
  hu=int.MinValue;ku=int.MinValue;lu=int.MinValue;bestOp=0;bestFriedel=false;
  for(int i=0;i<shelxBaseCount;i++){
   int ro=i*9;
   int qh=shelxBaseRotFlat[ro]*h+shelxBaseRotFlat[ro+3]*k+shelxBaseRotFlat[ro+6]*l;
   int qk=shelxBaseRotFlat[ro+1]*h+shelxBaseRotFlat[ro+4]*k+shelxBaseRotFlat[ro+7]*l;
   int ql=shelxBaseRotFlat[ro+2]*h+shelxBaseRotFlat[ro+5]*k+shelxBaseRotFlat[ro+8]*l;
   bool winPos=lastWinsOnTie
    ?(ql>lu||(ql==lu&&(qk>ku||(qk==ku&&qh>=hu))))
    :(ql>lu||(ql==lu&&(qk>ku||(qk==ku&&qh>hu))));
   if(winPos){hu=qh;ku=qk;lu=ql;bestOp=i;bestFriedel=false;}
   int nqh=-qh,nqk=-qk,nql=-ql;
   bool winNeg=lastWinsOnTie
    ?(nql>lu||(nql==lu&&(nqk>ku||(nqk==ku&&nqh>=hu))))
    :(nql>lu||(nql==lu&&(nqk>ku||(nqk==ku&&nqh>hu))));
   if(winNeg){hu=nqh;ku=nqk;lu=nql;bestOp=i;bestFriedel=true;}
  }
 }
 static void AddShelxBaseCoset(List<SymOp> list,SymOp cand,bool hasOriginCenter){
  for(int i=0;i<list.Count;i++){
   int[] r=list[i].R,c=cand.R;
   if(SameRot(r,0,c,0,1))return;
   if(hasOriginCenter&&SameRot(r,0,c,0,-1))return;
  }
  list.Add(cand);
 }
 // Equality on the integer operation itself avoids allocating a serialized
 // signature for each trial product during group closure.
 sealed class ExactOperation : IEqualityComparer<SymOp> {
  public bool Equals(SymOp a,SymOp b){
   for(int i=0;i<9;i++)if(a.R[i]!=b.R[i])return false;
   for(int i=0;i<3;i++)if(a.T[i]!=b.T[i])return false;
   return true;
  }
  public int GetHashCode(SymOp a){
   unchecked{
    int code=17;
    for(int i=0;i<9;i++)code=code*31+a.R[i];
    for(int i=0;i<3;i++)code=code*31+a.T[i];
    return code;
   }
  }
 }
 public void InitializeSymmetry(int lattice,IEnumerable<string> operators){
  var rawSymm=operators.Select(SymOp.Parse).ToList();
  var generators=new List<SymOp>(rawSymm);int[] c=null;
  TwinLattice=Math.Abs(lattice);
  switch(Math.Abs(lattice)){case 1:break;case 2:c=new[]{12,12,12};break;case 3:c=new[]{16,8,8};generators.Add(new SymOp(new[]{1,1,1},new[]{8,16,16}));break;case 4:c=new[]{0,12,12};generators.Add(new SymOp(new[]{1,1,1},new[]{12,0,12}));break;case 5:c=new[]{0,12,12};break;case 6:c=new[]{12,0,12};break;case 7:c=new[]{12,12,0};break;default:throw new Exception("Supported LATT: +/-1..7 (P/I/R/F/A/B/C); R uses hexagonal axes");}
  if(c!=null)generators.Add(new SymOp(new[]{1,1,1},c));if(lattice>0)generators.Add(new SymOp(new[]{-1,-1,-1},new int[3]));
  Symmetry=new List<SymOp>{SymOp.Identity};var keys=new HashSet<SymOp>(new ExactOperation()){SymOp.Identity};for(int i=0;i<Symmetry.Count;i++)foreach(var op in generators){var next=Symmetry[i].Compose(op);if(keys.Add(next))Symmetry.Add(next);if(Symmetry.Count>192)throw new Exception("SYMM generates more than 192 operations; unsupported or noncrystallographic setting");}
  RebuildFlatSymmetry();
  string[] fields;if(!GroupMetadataForOrder(Symmetry.Count).TryGetValue(Signature(Symmetry),out fields))throw new Exception("Unrecognised space group/origin setting; supported conventional settings of groups 1..230, R in hexagonal axes");SpaceGroupNumber=int.Parse(fields[0]);SpaceGroupName=fields[1];HallSymbol=fields[2];Setting=fields[3];
  Centric=Symmetry.Any(x=>x.IsInversion);
  ShelxBaseSymOps=new List<SymOp>{SymOp.Identity};
  for(int i=0;i<rawSymm.Count;i++)AddShelxBaseCoset(ShelxBaseSymOps,rawSymm[i],Centric);
  for(int i=0;i<Symmetry.Count;i++)AddShelxBaseCoset(ShelxBaseSymOps,Symmetry[i],Centric);
  shelxBaseRotFlat=null;EnsureShelxBaseFlat();
  double[,] g={{Metric[0],Metric[3],Metric[4]},{Metric[3],Metric[1],Metric[5]},{Metric[4],Metric[5],Metric[2]}};foreach(var op in Symmetry)for(int i=0;i<3;i++)for(int j=0;j<3;j++){double value=0;for(int a=0;a<3;a++)for(int b=0;b<3;b++)value+=op.R[a*3+i]*g[a,b]*op.R[b*3+j];if(Math.Abs(value-g[i,j])>2e-5*Math.Sqrt(g[i,i]*g[j,j]))throw new Exception("CELL metric is inconsistent with SYMM rotation matrix");}
 }
 double Initial(Atom a,int j){double raw=a.Raw[j];int code=(int)Math.Round(raw/10,MidpointRounding.AwayFromZero);if(code==0)return raw;if(code==1)return raw-10;int fv=Math.Abs(code);if(fv>FreeVariables.Count)throw new Exception("Undefined coordinate/occupancy free variable");double coefficient=raw-10*code;return coefficient*FreeVariables[fv-1]+(code<0?-coefficient:0);}
 List<SymOp>[] siteStabilizers;
 void ConstrainSites(){SiteOrders=new int[Atoms.Count];siteStabilizers=new List<SymOp>[Atoms.Count];for(int ai=0;ai<Atoms.Count;ai++){Atom atom=Atoms[ai];
   ValidatePartUeq(atom);
   if(atom.Part<0){siteStabilizers[ai]=new List<SymOp>{SymOp.Identity};SiteOrders[ai]=1;continue;}
   double[] x=Enumerable.Range(0,3).Select(j=>Initial(atom,j)).ToArray();var site=SiteAtInputPrecision(ai,x);siteStabilizers[ai]=site;SiteOrders[ai]=site.Count;
   if(site.Count==1)continue;
   if((atom.RigidGroup>=0&&!SpecialWaterPivot(ai,site,x))||(atom.HasConstrainedXyz&&atom.RidingParent<0&&!(atom.AfixFixedXyz&&atom.AfixFixedSofU)))throw Error(atom.Line,"Riding or rigid AFIX groups on special positions require negative PART (e.g. PART -1) to suppress special-site symmetry");
   if(Hydrogens.Any(g=>g.Parent==ai)){
    foreach(HydrogenGroup hg in Hydrogens.Where(g=>g.Parent==ai)){
     if(SpecialRiderOrbit(hg,site,x))continue;
     if(hg.Code%10!=3)throw Error(atom.Line,"Rotating/stretching AFIX "+hg.Code+" on special position requires negative PART (e.g. PART -1)");
     foreach(int hi in hg.Atoms){
      double[] xh=Enumerable.Range(0,3).Select(j=>Initial(Atoms[hi],j)).ToArray();
      double[] dx={xh[0]-x[0],xh[1]-x[1],xh[2]-x[2]};
      dx[0]-=Math.Round(dx[0]);dx[1]-=Math.Round(dx[1]);dx[2]-=Math.Round(dx[2]);
      foreach(SymOp op in site){
       double rx0=op.R[0]*dx[0]+op.R[1]*dx[1]+op.R[2]*dx[2];
       double rx1=op.R[3]*dx[0]+op.R[4]*dx[1]+op.R[5]*dx[2];
       double rx2=op.R[6]*dx[0]+op.R[7]*dx[1]+op.R[8]*dx[2];
       if(Math.Abs(rx0-dx[0])>1e-3||Math.Abs(rx1-dx[1])>1e-3||Math.Abs(rx2-dx[2])>1e-3)
        throw Error(Atoms[hi].Line,"Riding H "+Atoms[hi].Name+" offset violates parent "+atom.Name+" special-position symmetry; use negative PART");
      }
     }
    }
   }
   if(Initial(atom,3)>1.0/site.Count+1e-5)throw Error(atom.Line,string.Format(CI,"Special-position SOF exceeds 1/site-order for {0} (order {1}). If fully occupied use fixed SOF {2:G10}. Check the atom, occupancy and UNIT.",atom.Name,site.Count,10.0+1.0/site.Count));
   if(atom.RidingParent>=0)continue;
   if(site.All(op=>op.IsDiagonal)){
    for(int j=0;j<3;j++)if(site.Any(op=>op.R[j*3+j]==-1)){int code=(int)Math.Round(atom.Raw[j]/10,MidpointRounding.AwayFromZero);if(code!=0&&code!=1)throw Error(atom.Line,"Special-position coordinates linked to FVAR require explicit fixed coordinates");atom.Raw[j]=10+x[j];atom.Anchor[j]=false;}
    if(!atom.Isotropic&&!SharedTensorOrbit(ai)){int[] a={0,0,1},b={1,2,2},slots={9,8,7};for(int j=0;j<3;j++)if(site.Any(op=>op.R[a[j]*3+a[j]]*op.R[b[j]*3+b[j]]==-1)){if(Math.Abs(Initial(atom,slots[j]))>1e-5)throw Error(atom.Line,"Special-position ADP violates site symmetry");atom.Raw[slots[j]]=10;}}
   }else for(int j=0;j<(atom.Isotropic?3:10);j++)if(j!=3){int code=(int)Math.Round(atom.Raw[j]/10,MidpointRounding.AwayFromZero);if(code!=0&&code!=1)throw Error(atom.Line,"FVAR-coded coordinates/ADPs on coupled special positions require explicit unencoded symmetry-compatible values");}

  }}
 public bool Absent(int h,int k,int l){
  if(flatSymR==null||flatSymR.Length!=Symmetry.Count*9)RebuildFlatSymmetry();
  if(Symmetry.Count<=1)return false;
  for(int c=0;c<latTransCount;c++){
   int co=c*3;
   if(((h*latTransFlat[co]+k*latTransFlat[co+1]+l*latTransFlat[co+2])%24)!=0)return true;
  }
  if(!hasGlideOrScrew)return false;
  double re=1.0,im=0.0;
  bool anyHit=false;
  for(int oi=1;oi<pointRotCount;oi++){
   int ro=oi*9;
   if(pointRotFlat[ro]*h+pointRotFlat[ro+3]*k+pointRotFlat[ro+6]*l!=h)continue;
   if(pointRotFlat[ro+1]*h+pointRotFlat[ro+4]*k+pointRotFlat[ro+7]*l!=k)continue;
   if(pointRotFlat[ro+2]*h+pointRotFlat[ro+5]*k+pointRotFlat[ro+8]*l!=l)continue;
   anyHit=true;
   int to=oi*3;
   int m=(h*pointTransFlat[to]+k*pointTransFlat[to+1]+l*pointTransFlat[to+2])%24;
   if(m<0)m+=24;
   re+=Cos24[m];im+=Sin24[m];
  }
  if(!anyHit)return false;
  return Math.Abs(re)+Math.Abs(im)<1e-7;
 }
 public HklKey EquivalentKey(int h,int k,int l){
  if(flatSymR==null||flatSymR.Length!=Symmetry.Count*9)RebuildFlatSymmetry();
  int bh=h,bk=k,bl=l;
  for(int oi=1;oi<pointRotCount;oi++){
   int ro=oi*9;
   int qh=pointRotFlat[ro]*h+pointRotFlat[ro+3]*k+pointRotFlat[ro+6]*l;
   int qk=pointRotFlat[ro+1]*h+pointRotFlat[ro+4]*k+pointRotFlat[ro+7]*l;
   int ql=pointRotFlat[ro+2]*h+pointRotFlat[ro+5]*k+pointRotFlat[ro+8]*l;
   if(ql>bl||(ql==bl&&(qk>bk||(qk==bk&&qh>bh)))){bh=qh;bk=qk;bl=ql;}
  }
  return new HklKey(bh,bk,bl);
 }
 internal void EnsureFlatSymmetry(){
  if(flatSymR==null||flatSymR.Length!=Symmetry.Count*9)RebuildFlatSymmetry();
 }
 public int[] EquivalentIndex(int h,int k,int l){HklKey q=EquivalentKey(h,k,l);return new[]{q.H,q.K,q.L};}
 public double[] SymmetryPacked(){
  int ns=Symmetry.Count;var packed=new double[ns*12];
  for(int i=0;i<ns;i++){SymOp op=Symmetry[i];int o=i*12;for(int j=0;j<9;j++)packed[o+j]=op.R[j];for(int j=0;j<3;j++)packed[o+9+j]=op.T[j]/24.0;}
  return packed;
 }
 public double[] FoldedSymmetryPacked(out int nFold,out int centricPair,out double latWeight){
  int ns=Symmetry.Count;
  var latOps=new List<SymOp>(4);
  for(int i=0;i<ns;i++)if(Symmetry[i].IsIdentityRotation)latOps.Add(Symmetry[i]);
  if(latOps.Count>1){
   bool allAllowed=true;
   for(int r=0;r<Reflections.Count&&allAllowed;r++){
    Reflection q=Reflections[r];
    for(int c=0;c<latOps.Count;c++){
     int[] t=latOps[c].T;
     if(((q.H*t[0]+q.K*t[1]+q.L*t[2])%24)!=0){allAllowed=false;break;}
    }
   }
   // A rotation twin can map an allowed primary reflection to a
   // centering absence. Folding is valid only for ALL evaluated indices.
   if(SubReflections!=null)for(int r=0;r<SubReflections.Length&&allAllowed;r++){
    TwinSubReflection q=SubReflections[r];
    for(int c=0;c<latOps.Count;c++){
     int[] t=latOps[c].T;
     if((q.H*t[0]+q.K*t[1]+q.L*t[2])%24!=0){allAllowed=false;break;}
    }
   }
   if(!allAllowed){latOps.Clear();latOps.Add(SymOp.Identity);}
  }
  SymOp invOrigin=new SymOp(new[]{-1,-1,-1},new int[3]);
  string invKey=invOrigin.Key;
  bool hasOriginInv=false;
  for(int i=0;i<ns;i++)if(Symmetry[i].Key==invKey){hasOriginInv=true;break;}
  var visited=new HashSet<string>(StringComparer.Ordinal);
  var reps=new List<SymOp>(ns);
  for(int i=0;i<ns;i++){
   SymOp op=Symmetry[i];
   if(visited.Contains(op.Key))continue;
   reps.Add(op);
   for(int c=0;c<latOps.Count;c++){
    SymOp cm=latOps[c].Compose(op);
    visited.Add(cm.Key);
    if(hasOriginInv)visited.Add(invOrigin.Compose(cm).Key);
   }
  }
  int mult=latOps.Count*(hasOriginInv?2:1);
  if(reps.Count*mult!=ns){
   nFold=ns;centricPair=0;latWeight=1.0;return SymmetryPacked();
  }
  nFold=reps.Count;
  centricPair=hasOriginInv?1:0;
  latWeight=(double)latOps.Count;
  var packed=new double[nFold*12];
  for(int i=0;i<nFold;i++){
   SymOp op=reps[i];int o=i*12;
   for(int j=0;j<9;j++)packed[o+j]=op.R[j];
   for(int j=0;j<3;j++)packed[o+9+j]=op.T[j]/24.0;
  }
  return packed;
 }
}
}
