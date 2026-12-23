using System;
using System.IO;
using System.Linq;
using System.Text;
using System.Globalization;
using System.Collections.Generic;

namespace XtalRefine {
public sealed class ConfInstruction {
 public int Line;
 public double MaxDistance=1.9,MaxAngle=170.0;
 public bool ExplicitTuples;
 public AtomReference[] Tuples;
 public string[] TupleTokens;
 public HashSet<int> AllowedAtoms;
}

public sealed class HtabInstruction {
 public int Line;
 public bool AutoSearch;
 public double ExtraRadius=2.0;
 public AtomReference Donor,Acceptor;
 public string DonorToken,AcceptorToken;
}

public sealed class MplaInstruction {
 public int Line,FittedCount;
 public AtomReference[] Atoms;
 public string[] AtomTokens;
}

public sealed class TorsionTableEntry {
 public int Atom1,Atom2,Atom3,Atom4;
 public string Label1,Label2,Label3,Label4;
 public string Display1,Display2,Display3,Display4;
 public string Sym1,Sym2,Sym3,Sym4;
 public double Angle,AngleSu;
 public string PublFlag="?";
}

public sealed class HbondTableEntry {
 public int DonorAtom,HydrogenAtom,AcceptorAtom;
 public string DonorLabel,HydrogenLabel,AcceptorLabel;
 public string AcceptorDisplay,AcceptorSymCode,AcceptorSymXyz;
 public bool HydrogenRidingOrFixed;
 public double DistanceDH,DistanceDHSu;
 public double DistanceHA,DistanceHASu;
 public double DistanceDA,DistanceDASu;
 public double AngleDHA,AngleDHASu;
 public string PublFlag="yes";
}

public sealed class MplaAtomDeviation {
 public int Atom;
 public string Label,Display,SymCode;
 public bool IsFitted;
 public double Deviation,DeviationSu;
}

public sealed class MplaPlaneResult {
 public int Index,FittedCount;
 public double M1,M2,M3,D;
 public double M1Su,M2Su,M3Su,DSu;
 public double RmsFitted;
 public bool HasAngleToPrevious;
 public double AngleToPrevious,AngleToPreviousSu;
 public readonly List<MplaAtomDeviation> Deviations=new List<MplaAtomDeviation>();
 internal double[] BaseNormal;
}

public sealed class GeometryAnalysisResult {
 public readonly List<TorsionTableEntry> Torsions=new List<TorsionTableEntry>();
 public readonly List<HbondTableEntry> HydrogenBonds=new List<HbondTableEntry>();
 public readonly List<MplaPlaneResult> Planes=new List<MplaPlaneResult>();
 public string LstSummary="";
 public string MplaTextSummary="";

 public void WritePlanesCsv(string path){
  var sb=new StringBuilder();
  sb.AppendLine("plane_index,fitted_count,m1,m1_su,m2,m2_su,m3,m3_su,d,d_su,rms_fitted,angle_to_prev_deg,angle_to_prev_su,atom_role,atom_label,symmetry,deviation_A,deviation_su_A");
  for(int i=0;i<Planes.Count;i++){
   MplaPlaneResult pl=Planes[i];
   string ang=pl.HasAngleToPrevious?pl.AngleToPrevious.ToString("G12",Model.CI):"";
   string angSu=pl.HasAngleToPrevious&&!double.IsNaN(pl.AngleToPreviousSu)?pl.AngleToPreviousSu.ToString("G12",Model.CI):"";
   for(int k=0;k<pl.Deviations.Count;k++){
    MplaAtomDeviation dv=pl.Deviations[k];
    sb.Append(pl.Index.ToString(Model.CI)).Append(',')
      .Append(pl.FittedCount.ToString(Model.CI)).Append(',')
      .Append(pl.M1.ToString("G12",Model.CI)).Append(',').Append(FmtCsvNum(pl.M1Su)).Append(',')
      .Append(pl.M2.ToString("G12",Model.CI)).Append(',').Append(FmtCsvNum(pl.M2Su)).Append(',')
      .Append(pl.M3.ToString("G12",Model.CI)).Append(',').Append(FmtCsvNum(pl.M3Su)).Append(',')
      .Append(pl.D.ToString("G12",Model.CI)).Append(',').Append(FmtCsvNum(pl.DSu)).Append(',')
      .Append(pl.RmsFitted.ToString("G12",Model.CI)).Append(',')
      .Append(ang).Append(',').Append(angSu).Append(',')
      .Append(dv.IsFitted?"fitted":"target").Append(',')
      .Append(dv.Label).Append(',').Append(dv.SymCode).Append(',')
      .Append(dv.Deviation.ToString("G12",Model.CI)).Append(',').Append(FmtCsvNum(dv.DeviationSu))
      .AppendLine();
   }
  }
  File.WriteAllText(path,sb.ToString(),new UTF8Encoding(false));
 }
 static string FmtCsvNum(double v){
  return double.IsNaN(v)||double.IsInfinity(v)?"":v.ToString("G12",Model.CI);
 }
}

public sealed partial class Model {
 public readonly List<ConfInstruction> ConfInstructions=new List<ConfInstruction>();
 public readonly List<HtabInstruction> HtabInstructions=new List<HtabInstruction>();
 public readonly List<MplaInstruction> MplaInstructions=new List<MplaInstruction>();
 public bool HasGeometryTables {
  get{return ConfInstructions.Count>0||HtabInstructions.Count>0||MplaInstructions.Count>0;}
 }

 static bool TryParseTableNumber(string token,out double value){
  string s=token;
  if(s.IndexOf('D')>=0||s.IndexOf('d')>=0){
   // Guard against atom labels like D1 or Dy1: only treat D/d as exponent if token starts with digit/sign/dot
   char c0=s[0];
   if((c0>='0'&&c0<='9')||c0=='+'||c0=='-'||c0=='.')s=s.Replace('D','E').Replace('d','e');
  }
  return double.TryParse(s,NumberStyles.Float,CI,out value)&&!double.IsNaN(value)&&!double.IsInfinity(value);
 }

 internal void ReadGeometryTableInstructions(List<Tuple<int,string[]>> confLines,List<Tuple<int,string[]>> htabLines,List<Tuple<int,string[]>> mplaLines){
  for(int i=0;i<confLines.Count;i++){
   int line=confLines[i].Item1;string[] t=confLines[i].Item2;
   double vTail;
   if(t.Length==6&&TryParseTableNumber(t[5],out vTail)&&!TryParseTableNumber(t[1],out vTail))
    t=new[]{t[0],t[5],t[1],t[2],t[3],t[4]};
   var ci=new ConfInstruction{Line=line};
   int pos=1;double v1,v2;
   if(pos<t.Length&&TryParseTableNumber(t[pos],out v1)){
    if(v1<0){v1=-v1;Notices.Add("INS line "+line+" CONF: absolute search distance used for output only. Verify torsion table.");}
    if(v1<=0.0||v1>20.0)throw Error(line,"CONF max_d="+t[pos]+" must be in (0, 20]");
    ci.MaxDistance=v1;pos++;
    if(pos<t.Length&&TryParseTableNumber(t[pos],out v2)){
     if(v2<=0.0||v2>180.0)throw Error(line,"CONF max_ang="+t[pos]+" must be in (0, 180]");
     ci.MaxAngle=v2;pos++;
    }
   }
   if(pos<t.Length){
    bool hasSelector=false;
    for(int j=pos;j<t.Length;j++){
     string tj=t[j];
     if(tj==">"||tj=="<"||tj.StartsWith("$",StringComparison.Ordinal)){hasSelector=true;break;}
    }
    if(hasSelector){
     List<AtomReference> sel=SelectAtomReferencesFlexible(t,pos,line);
     for(int j=0;j<sel.Count;j++)if(sel[j].Explicit)throw Error(line,"CONF range/selector search expects base asymmetric-unit atoms; list explicit 4-atom tuples for EQIV references");
     ci.AllowedAtoms=new HashSet<int>(sel.Select(x=>x.Atom));
    }else{
     int rem=t.Length-pos;
     if(rem<4||(rem%4)!=0)throw Error(line,"CONF with explicit atom names requires multiples of 4 atoms (got "+rem+")");
     ci.ExplicitTuples=true;
     ci.Tuples=new AtomReference[rem];
     ci.TupleTokens=new string[rem];
     for(int j=0;j<rem;j++){
      ci.TupleTokens[j]=t[pos+j];
      ci.Tuples[j]=Reference(t[pos+j],line,Equivalents);
     }
    }
   }
   ConfInstructions.Add(ci);
  }

  for(int i=0;i<htabLines.Count;i++){
   int line=htabLines[i].Item1;string[] t=htabLines[i].Item2;
   if(t.Length==1){
    HtabInstructions.Add(new HtabInstruction{Line=line,AutoSearch=true,ExtraRadius=2.0});
   }else if(t.Length==2){
    double dh;
    if(!TryParseTableNumber(t[1],out dh))throw Error(line,"HTAB with one argument expects numeric dh cutoff offset, or specify donor and acceptor: HTAB D A");
    if(dh<0){dh=-dh;Notices.Add("INS line "+line+" HTAB: absolute search offset used. Check generated contact table.");}
    if(dh<=0.0||dh>10.0)throw Error(line,"HTAB dh="+t[1]+" must be in (0, 10]");
    HtabInstructions.Add(new HtabInstruction{Line=line,AutoSearch=true,ExtraRadius=dh});
   }else if(t.Length==3){
    string donor=HtabPartLabel(t[1],line),acceptor=HtabPartLabel(t[2],line);
    AtomReference dRef=Reference(donor,line,Equivalents);
    if(dRef.Explicit)throw Error(line,"HTAB donor "+t[1]+" must be in the base asymmetric unit; apply EQIV to the acceptor atom");
    // Never silently turn a malformed symmetry suffix into a valid atom
    // reference. Omit just this output row when the base and EQIV exist.
    var malformed=System.Text.RegularExpressions.Regex.Match(t[2],@"^(.+)_\$(\d+)[A-Za-z]+$");
    int number;
    var suffix=System.Text.RegularExpressions.Regex.Match(acceptor,@"^(.+)_\$(\d+)$");
    if(suffix.Success&&int.TryParse(suffix.Groups[2].Value,NumberStyles.None,CI,out number)&&invalidPlaneOperators.Contains(number)){
     Label(suffix.Groups[1].Value,line);
     Notices.Add("WARNING: INS line "+line+" HTAB report omitted due to invalid output-only EQIV $"+number+". Original instruction retained.");
     continue;
    }
    if(malformed.Success&&int.TryParse(malformed.Groups[2].Value,NumberStyles.None,CI,out number)&&Equivalents.ContainsKey(number)){
     Label(malformed.Groups[1].Value,line);
     Notices.Add("WARNING: INS line "+line+" HTAB report omitted. Invalid acceptor suffix in "+t[2]+". Original instruction retained.");
     continue;
    }
    AtomReference aRef=Reference(acceptor,line,Equivalents);
    HtabInstructions.Add(new HtabInstruction{Line=line,AutoSearch=false,Donor=dRef,Acceptor=aRef,DonorToken=t[1],AcceptorToken=t[2]});
   }else{
    throw Error(line,"HTAB expects [dh] or donor acceptor");
   }
  }

  for(int i=0;i<mplaLines.Count;i++){
   int line=mplaLines[i].Item1;string[] t=mplaLines[i].Item2;
   if(invalidPlaneOperators.Count>0&&t.Any(s=>{
    var match=System.Text.RegularExpressions.Regex.Match(s,@"_\$(\d+)$");
    int id;return match.Success&&int.TryParse(match.Groups[1].Value,NumberStyles.None,CI,out id)&&invalidPlaneOperators.Contains(id);
   })){
    Notices.Add("WARNING: INS line "+line+" MPLA report omitted due to invalid output-only EQIV. Original instruction retained.");
    continue;
   }
   if(t.Length<2)throw Error(line,"MPLA requires at least 3 fitted atoms");
   int na=-1,pos=1,parsedNa;
   if(int.TryParse(t[1],NumberStyles.Integer,CI,out parsedNa)){
    na=parsedNa;pos=2;
   }
   if(pos>=t.Length)throw Error(line,"MPLA requires atom names after na");
   // Commas used as separators are not part of a SHELX atom name.
   if(t.Skip(pos).Any(s=>s.Contains(","))){
    var fields=string.Join(" ",t.Skip(pos)).Split(',');
    if(fields.Any(s=>string.IsNullOrWhiteSpace(s)))throw Error(line,"Empty MPLA field");
    t=t.Take(pos).Concat(fields.SelectMany(s=>Tokens(s.Trim()))).ToArray();
   }
   // Keep individual display tokens when no range/$ expansion is used; otherwise synthesize display labels from resolved references
   bool hasRangeOrSel=false;
   for(int j=pos;j<t.Length;j++)if(t[j]==">"||t[j]=="<"||t[j].StartsWith("$",StringComparison.Ordinal)){hasRangeOrSel=true;break;}
   List<AtomReference> refs;
   string[] dispTokens;
   if(!hasRangeOrSel){
    int rem=t.Length-pos;
    refs=new List<AtomReference>(rem);
    dispTokens=new string[rem];
    var seen=new HashSet<string>(StringComparer.Ordinal);
    for(int j=0;j<rem;j++){
     AtomReference ar=Reference(t[pos+j],line,Equivalents);
     seen.Add(ar.Key);
     refs.Add(ar);
     dispTokens[j]=t[pos+j];
    }
    if(seen.Count!=rem){
     if(seen.Count<3)throw Error(line,"Duplicate atom reference in MPLA");
     Notices.Add("WARNING: INS line "+line+" MPLA report omitted because the atom list contains repeated references. Original instruction retained.");
     continue;
    }
   }else{
    refs=SelectAtomReferencesFlexible(t,pos,line);
    dispTokens=new string[refs.Count];
    for(int j=0;j<refs.Count;j++)dispTokens[j]=Atoms[refs[j].Atom].Name;
   }
   if(pos==1&&refs.Count<3){
    Notices.Add("WARNING: INS line "+line+" MPLA report omitted because fewer than three atoms were supplied. Original instruction retained.");
    continue;
   }
   if(na<0)na=refs.Count;
   if(na<3)throw Error(line,"MPLA requires at least 3 fitted atoms (got na="+na+")");
   if(refs.Count<na){
    string message="MPLA specifies na="+na+" fitted atoms, but only "+refs.Count+" atom(s) were given";
    if(refs.Count<3)throw Error(line,message);
    Notices.Add("WARNING: INS line "+line+" "+message+". Plane report omitted. Original instruction retained.");
    continue;
   }
   MplaInstructions.Add(new MplaInstruction{Line=line,FittedCount=na,Atoms=refs.ToArray(),AtomTokens=dispTokens});
  }
 }
}

internal static class GeometryTables {
 internal static void BondImageBounds(Model m,out double rx,out double ry,out double rz){
  // For any bond vector v, |v_i| <= length(v) * reciprocal_i.
  // Even the nearest integer shift failing this bound excludes the
  // entire image set. Leave a relative margin for metric roundoff.
  // Disable this pruning for ill-conditioned cells.
  rx=ry=rz=double.PositiveInfinity;
  if(m.Reciprocal!=null&&m.InverseMetric!=null&&m.Metric[0]*m.InverseMetric[0]+m.Metric[1]*m.InverseMetric[1]+m.Metric[2]*m.InverseMetric[2]<1e4){
   rx=1.000001*m.Reciprocal[0];ry=1.000001*m.Reciprocal[1];rz=1.000001*m.Reciprocal[2];
  }
 }

 static readonly HashSet<string> AutoHbondHeavyElements=new HashSet<string>(StringComparer.OrdinalIgnoreCase){
  "N","O","F","P","S","Cl","As","Se","Br","Te","I"
 };

 struct ResolvedSite {
  public int Atom,Op,S0,S1,S2;
  public int[] Rot;
  public double[] Trans;
  public bool HasSymOp;
  public string Code {
   get{
    if(!HasSymOp)return "?";
    if(Op==0&&S0==0&&S1==0&&S2==0)return ".";
    if(S0>=-5&&S0<=4&&S1>=-5&&S1<=4&&S2>=-5&&S2<=4)
     return (Op+1).ToString(Model.CI)+"_"+(S0+5).ToString(Model.CI)+(S1+5).ToString(Model.CI)+(S2+5).ToString(Model.CI);
    return (Op+1).ToString(Model.CI)+"_"+(S0+5).ToString(Model.CI)+"_"+(S1+5).ToString(Model.CI)+"_"+(S2+5).ToString(Model.CI);
   }
  }
 }

 struct NeighbourEdge {
  public int Atom,Op,S0,S1,S2;
  public double V0,V1,V2,Length;
 }

 struct CanonBondKey : IEquatable<CanonBondKey>, IComparable<CanonBondKey> {
  public readonly int A,B,Op,S0,S1,S2;
  public CanonBondKey(int a,int b,int op,int s0,int s1,int s2){A=a;B=b;Op=op;S0=s0;S1=s1;S2=s2;}
  public bool Equals(CanonBondKey q){return A==q.A&&B==q.B&&Op==q.Op&&S0==q.S0&&S1==q.S1&&S2==q.S2;}
  public override bool Equals(object o){return o is CanonBondKey&&Equals((CanonBondKey)o);}
  public override int GetHashCode(){unchecked{int h=A;h=h*397^B;h=h*397^Op;h=h*397^S0;h=h*397^S1;return h*397^S2;}}
  public int CompareTo(CanonBondKey q){
   if(A!=q.A)return A.CompareTo(q.A);if(B!=q.B)return B.CompareTo(q.B);if(Op!=q.Op)return Op.CompareTo(q.Op);
   if(S0!=q.S0)return S0.CompareTo(q.S0);if(S1!=q.S1)return S1.CompareTo(q.S1);return S2.CompareTo(q.S2);
  }
 }

 static string ElementSymbol(Model m,int atomIdx){
  string name=m.Elements[m.Atoms[atomIdx].Element].Name;
  if(name=="Hiso")return "H";
  return Absorption.Symbol(name);
 }

 static bool IsHydrogenAtom(Model m,int atomIdx){
  string sym=ElementSymbol(m,atomIdx);
  return sym.Equals("H",StringComparison.OrdinalIgnoreCase)||sym.Equals("D",StringComparison.OrdinalIgnoreCase);
 }

 static double CovalentRadius(Model m,int atomIdx){
  double supplied=m.Elements[m.Atoms[atomIdx].Element].ExplicitRadius;if(supplied>0)return supplied;
  string sym=ElementSymbol(m,atomIdx);
  if(sym.Equals("H",StringComparison.OrdinalIgnoreCase)||sym.Equals("D",StringComparison.OrdinalIgnoreCase))return 0.31;
  double r;
  if(Model.Radii.TryGetValue(sym,out r))return r;
  return 1.50;
 }

 static double[] MetricForCell(double[] cell){
  double a=cell[1],b=cell[2],c=cell[3];
  return new[]{
   a*a,b*b,c*c,
   a*b*Math.Cos(cell[6]*Math.PI/180.0),
   a*c*Math.Cos(cell[5]*Math.PI/180.0),
   b*c*Math.Cos(cell[4]*Math.PI/180.0)
  };
 }

 static double[] OrthogonalForCell(double[] cell){
  double a=cell[1],b=cell[2],c=cell[3];
  double ca=Math.Cos(cell[4]*Math.PI/180.0),cb=Math.Cos(cell[5]*Math.PI/180.0),cg=Math.Cos(cell[6]*Math.PI/180.0);
  double sg=Math.Sqrt(Math.Max(1e-16,1.0-cg*cg));
  double cy=(ca-cb*cg)/sg;
  return new[]{a,b*cg,c*cb,b*sg,c*cy,c*Math.Sqrt(Math.Max(0.0,1.0-cb*cb-cy*cy))};
 }

 static double[] MetricProduct(double[] g,double v0,double v1,double v2){
  return new[]{
   g[0]*v0+g[3]*v1+g[4]*v2,
   g[3]*v0+g[1]*v1+g[5]*v2,
   g[4]*v0+g[5]*v1+g[2]*v2
  };
 }

 static void SiteFractional(ResolvedSite s,double[] p,out double fx,out double fy,out double fz){
  int off=s.Atom*10;int[] r=s.Rot;double[] tr=s.Trans;
  fx=r[0]*p[off]+r[1]*p[off+1]+r[2]*p[off+2]+tr[0];
  fy=r[3]*p[off]+r[4]*p[off+1]+r[5]*p[off+2]+tr[1];
  fz=r[6]*p[off]+r[7]*p[off+1]+r[8]*p[off+2]+tr[2];
 }

 static void SiteCartesian(ResolvedSite s,double[] p,double[] o,out double cx,out double cy,out double cz){
  double fx,fy,fz;
  SiteFractional(s,p,out fx,out fy,out fz);
  cx=o[0]*fx+o[1]*fy+o[2]*fz;
  cy=o[3]*fy+o[4]*fz;
  cz=o[5]*fz;
 }

 static void AddSiteCartesianGrad(ResolvedSite s,double gx,double gy,double gz,double[] o,DependencyMap deps,SparseAccumulator acc){
  double f0=o[0]*gx;
  double f1=o[1]*gx+o[3]*gy;
  double f2=o[2]*gx+o[4]*gy+o[5]*gz;
  int off=s.Atom*10;int[] r=s.Rot;
  acc.AddSlot(deps,off,  r[0]*f0+r[3]*f1+r[6]*f2);
  acc.AddSlot(deps,off+1,r[1]*f0+r[4]*f1+r[7]*f2);
  acc.AddSlot(deps,off+2,r[2]*f0+r[5]*f1+r[8]*f2);
 }

 static void AddSiteFractionalGrad(ResolvedSite s,double f0,double f1,double f2,DependencyMap deps,SparseAccumulator acc){
  int off=s.Atom*10;int[] r=s.Rot;
  acc.AddSlot(deps,off,  r[0]*f0+r[3]*f1+r[6]*f2);
  acc.AddSlot(deps,off+1,r[1]*f0+r[4]*f1+r[7]*f2);
  acc.AddSlot(deps,off+2,r[2]*f0+r[5]*f1+r[8]*f2);
 }

 static ResolvedSite IdentitySite(int atom){
  return new ResolvedSite{
   Atom=atom,Op=0,S0=0,S1=0,S2=0,
   Rot=new[]{1,0,0,0,1,0,0,0,1},
   Trans=new double[3],
   HasSymOp=true
  };
 }

 static ResolvedSite SiteFromSymOp(Model m,int atom,int opIdx,int s0,int s1,int s2){
  SymOp op=m.Symmetry[opIdx];
  return new ResolvedSite{
   Atom=atom,Op=opIdx,S0=s0,S1=s1,S2=s2,
   Rot=(int[])op.R.Clone(),
   Trans=new[]{op.T[0]/24.0+s0,op.T[1]/24.0+s1,op.T[2]/24.0+s2},
   HasSymOp=true
  };
 }

 static ResolvedSite ResolveAtomRefSite(Model m,AtomReference ar){
  if(!ar.Explicit)return IdentitySite(ar.Atom);
  for(int oi=0;oi<m.Symmetry.Count;oi++){
   SymOp op=m.Symmetry[oi];
   bool rotMatch=true;
   for(int k=0;k<9;k++)if(op.R[k]!=ar.Rotation[k]){rotMatch=false;break;}
   if(!rotMatch)continue;
   double d0=ar.Translation[0]-op.T[0]/24.0;
   double d1=ar.Translation[1]-op.T[1]/24.0;
   double d2=ar.Translation[2]-op.T[2]/24.0;
   int s0=(int)Math.Round(d0),s1=(int)Math.Round(d1),s2=(int)Math.Round(d2);
   if(Math.Abs(d0-s0)<1e-5&&Math.Abs(d1-s1)<1e-5&&Math.Abs(d2-s2)<1e-5){
    return new ResolvedSite{
     Atom=ar.Atom,Op=oi,S0=s0,S1=s1,S2=s2,
     Rot=(int[])ar.Rotation.Clone(),
     Trans=(double[])ar.Translation.Clone(),
     HasSymOp=true
    };
   }
  }
  return new ResolvedSite{
   Atom=ar.Atom,Op=-1,S0=0,S1=0,S2=0,
   Rot=(int[])ar.Rotation.Clone(),
   Trans=(double[])ar.Translation.Clone(),
   HasSymOp=false
  };
 }

 static string FormatSymOpWithShiftXyz(Model m,ResolvedSite s){
  if(!s.HasSymOp||s.Op<0||s.Op>=m.Symmetry.Count)return "?";
  SymOp op=m.Symmetry[s.Op];
  return FormatUnwrappedXyz(op.R,op.T[0]+24*s.S0,op.T[1]+24*s.S1,op.T[2]+24*s.S2);
 }

 static string FormatUnwrappedXyz(int[] r,int t24x,int t24y,int t24z){
  int[] tr={t24x,t24y,t24z};
  string[] axes={"x","y","z"};
  var parts=new string[3];
  for(int row=0;row<3;row++){
   var sb=new StringBuilder();
   for(int col=0;col<3;col++){
    int c=r[row*3+col];
    if(c==0)continue;
    if(c>0&&sb.Length>0)sb.Append('+');
    else if(c<0)sb.Append('-');
    int ac=Math.Abs(c);
    if(ac!=1)sb.Append(ac.ToString(Model.CI));
    sb.Append(axes[col]);
   }
   int t=tr[row];
   if(t!=0){
    if(t>0&&sb.Length>0)sb.Append('+');
    else if(t<0)sb.Append('-');
    int at=Math.Abs(t),g=Gcd(at,24);
    int num=at/g,den=24/g;
    if(den==1)sb.Append(num.ToString(Model.CI));
    else sb.Append(num.ToString(Model.CI)).Append('/').Append(den.ToString(Model.CI));
   }
   parts[row]=sb.Length==0?"0":sb.ToString();
  }
  return string.Join(", ",parts);
 }

 static int Gcd(int a,int b){while(b!=0){int t=a%b;a=b;b=t;}return a==0?1:a;}


 static double ExtractCovarianceSu(SparseAccumulator acc,double[] cov,int np){
  int[] idx;double[] val;
  acc.Extract(out idx,out val);
  if(cov==null)return double.NaN;
  double variance=0.0;int k=idx.Length;
  for(int i=0;i<k;i++){
   int row=idx[i]*np;double vi=val[i];
   for(int j=0;j<k;j++)variance+=vi*cov[row+idx[j]]*val[j];
  }
  return Math.Sqrt(Math.Max(0.0,variance));
 }

 static bool HasFreeXyz(Model m,DependencyMap deps,int atomIdx){
  Atom a=m.Atoms[atomIdx];
  if(a.RidingParent>=0||a.AfixFixedXyz)return false;
  for(int j=0;j<3;j++){
   int slot=atomIdx*10+j;
   if(deps.Starts[slot+1]>deps.Starts[slot])return true;
  }
  return false;
 }

 static List<NeighbourEdge>[] BuildGeometryNeighbours(Model m,double[] p,double extraMaxD){
  int na=m.Atoms.Count,ns=m.Symmetry.Count;
  if(m.HasCustomConnectivity){
   List<ResolvedBond>[] custom=m.BuildBondGraph(p,true,false);
   var cRes=new List<NeighbourEdge>[na];
   for(int a=0;a<na;a++){
    List<ResolvedBond> src=custom[a];
    var list=new List<NeighbourEdge>(src.Count);
    for(int i=0;i<src.Count;i++){
     ResolvedBond rb=src[i];
     list.Add(new NeighbourEdge{Atom=rb.Atom,Op=rb.Op,S0=rb.S0,S1=rb.S1,S2=rb.S2,V0=rb.F0,V1=rb.F1,V2=rb.F2,Length=rb.Length});
    }
    cRes[a]=list;
   }
   return cRes;
  }
  var result=new List<NeighbourEdge>[na];
  var radii=new double[na];var validR=new bool[na];var hydrogen=new bool[na];
  double rx,ry,rz;GeometryTables.BondImageBounds(m,out rx,out ry,out rz);
  for(int a=0;a<na;a++){
   result[a]=new List<NeighbourEdge>(6);
   string sym=ElementSymbol(m,a);
   hydrogen[a]=sym.Equals("H",StringComparison.OrdinalIgnoreCase)||sym.Equals("D",StringComparison.OrdinalIgnoreCase);
   if(sym=="H"||sym=="D"){radii[a]=0.31;validR[a]=true;}
   else if(Model.Radii.TryGetValue(sym,out radii[a]))validR[a]=true;
  }
  for(int a=0;a<na;a++){
   if(!validR[a])continue;
   double ar=radii[a],ax=p[a*10],ay=p[a*10+1],az=p[a*10+2];
   int rpa=m.Atoms[a].RidingParent;
   List<NeighbourEdge> list=result[a];
   for(int c=0;c<na;c++){
    if(!validR[c]||!m.PartsCompatible(a,c))continue;
    int rpc=m.Atoms[c].RidingParent;
    if((rpa>=0&&rpa!=c)||(rpc>=0&&rpc!=a))continue;
    double covLim=ar+radii[c]+0.35;
    double maxD=covLim;
    // If user explicitly raised CONF max_d above default covalent sum (e.g. CONF 2.5), honor maxD for non-H pairs up to extraMaxD
    if(!hydrogen[a]&&!hydrogen[c]&&extraMaxD>1.9001)maxD=Math.Max(covLim,extraMaxD);
    double maxD2=maxD*maxD;
    double cx=p[c*10],cy=p[c*10+1],cz=p[c*10+2];
    if(m.Atoms[a].Part<0||m.Atoms[c].Part<0){
     if(a!=c){
      double v0=cx-ax,v1=cy-ay,v2=cz-az,dist2=Model.Quadratic(m.Metric,v0,v1,v2);
      if(dist2>0.04&&dist2<maxD2)list.Add(new NeighbourEdge{Atom=c,Op=0,S0=0,S1=0,S2=0,V0=v0,V1=v1,V2=v2,Length=Math.Sqrt(dist2)});
     }
     continue;
    }
    for(int oi=0;oi<ns;oi++){
     SymOp op=m.Symmetry[oi];int[] rot=op.R,tr=op.T;
     double d0=(rot[0]*cx+rot[1]*cy+rot[2]*cz+tr[0]/24.0)-ax;
     double d1=(rot[3]*cx+rot[4]*cy+rot[5]*cz+tr[1]/24.0)-ay;
     double d2=(rot[6]*cx+rot[7]*cy+rot[8]*cz+tr[2]/24.0)-az;
     int i0=-(int)Math.Round(d0);if(Math.Abs(d0+i0)>maxD*rx)continue;
     int i1=-(int)Math.Round(d1);if(Math.Abs(d1+i1)>maxD*ry)continue;
     int i2=-(int)Math.Round(d2);if(Math.Abs(d2+i2)>maxD*rz)continue;
     for(int x=-1;x<=1;x++){
      int s0=i0+x;if(s0<-5||s0>4)continue;
      for(int y=-1;y<=1;y++){
       int s1=i1+y;if(s1<-5||s1>4)continue;
       for(int z=-1;z<=1;z++){
        int s2=i2+z;if(s2<-5||s2>4)continue;
        double v0=d0+s0,v1=d1+s1,v2=d2+s2;
        double dist2=Model.Quadratic(m.Metric,v0,v1,v2);
        if(dist2<=0.04||dist2>=maxD2)continue;
        bool dup=false;
        for(int q=0;q<list.Count;q++){
         NeighbourEdge st=list[q];
         if(st.Atom==c&&Math.Abs(st.V0-v0)<1e-6&&Math.Abs(st.V1-v1)<1e-6&&Math.Abs(st.V2-v2)<1e-6){dup=true;break;}
        }
        if(!dup)list.Add(new NeighbourEdge{Atom=c,Op=oi,S0=s0,S1=s1,S2=s2,V0=v0,V1=v1,V2=v2,Length=Math.Sqrt(dist2)});
       }
      }
     }
    }
   }
  }
  return result;
 }

 static double ComputeTorsionDeg(ResolvedSite s1,ResolvedSite s2,ResolvedSite s3,ResolvedSite s4,double[] p,double[] o,DependencyMap deps,SparseAccumulator acc){
  double x1,y1,z1,x2,y2,z2,x3,y3,z3,x4,y4,z4;
  SiteCartesian(s1,p,o,out x1,out y1,out z1);
  SiteCartesian(s2,p,o,out x2,out y2,out z2);
  SiteCartesian(s3,p,o,out x3,out y3,out z3);
  SiteCartesian(s4,p,o,out x4,out y4,out z4);
  double b1x=x2-x1,b1y=y2-y1,b1z=z2-z1;
  double b2x=x3-x2,b2y=y3-y2,b2z=z3-z2;
  double b3x=x4-x3,b3y=y4-y3,b3z=z4-z3;
  double n1x=b1y*b2z-b1z*b2y,n1y=b1z*b2x-b1x*b2z,n1z=b1x*b2y-b1y*b2x;
  double n2x=b2y*b3z-b2z*b3y,n2y=b2z*b3x-b2x*b3z,n2z=b2x*b3y-b2y*b3x;
  double b2Len=Math.Sqrt(b2x*b2x+b2y*b2y+b2z*b2z);
  double n1Sq=n1x*n1x+n1y*n1y+n1z*n1z;
  double n2Sq=n2x*n2x+n2y*n2y+n2z*n2z;
  if(b2Len<1e-10||n1Sq<1e-16||n2Sq<1e-16)return double.NaN;
  double cosTerm=n1x*n2x+n1y*n2y+n1z*n2z;
  double sinTerm=b2Len*(b1x*n2x+b1y*n2y+b1z*n2z);
  double tauDeg=Math.Atan2(sinTerm,cosTerm)*(180.0/Math.PI);
  if(deps!=null&&acc!=null){
   // Blondel & Karplus (1996) exact analytical Cartesian gradient:
   // F = r1 - r2 = -b1, G = r2 - r3 = -b2, H = r4 - r3 = +b3
   // A = F x G = b1 x b2 = n1, B = H x G = -b3 x b2 = b2 x b3 = n2
   double radToDeg=180.0/Math.PI;
   double uScale=-b2Len/n1Sq*radToDeg;
   double wScale= b2Len/n2Sq*radToDeg;
   double ux=uScale*n1x,uy=uScale*n1y,uz=uScale*n1z;
   double wx=wScale*n2x,wy=wScale*n2y,wz=wScale*n2z;
   double gSq=b2Len*b2Len;
   double fg=(b1x*b2x+b1y*b2y+b1z*b2z)/gSq;   // ((-F).(-G))/|G|^2 = (F.G)/|G|^2
   double hg=-(b3x*b2x+b3y*b2y+b3z*b2z)/gSq;  // (H.(-b2))/|G|^2 = (H.G)/|G|^2
   double g2x=-(1.0+fg)*ux-hg*wx, g2y=-(1.0+fg)*uy-hg*wy, g2z=-(1.0+fg)*uz-hg*wz;
   double g3x=fg*ux+(hg-1.0)*wx,  g3y=fg*uy+(hg-1.0)*wy,  g3z=fg*uz+(hg-1.0)*wz;
   AddSiteCartesianGrad(s1,ux,uy,uz,o,deps,acc);
   AddSiteCartesianGrad(s2,g2x,g2y,g2z,o,deps,acc);
   AddSiteCartesianGrad(s3,g3x,g3y,g3z,o,deps,acc);
   AddSiteCartesianGrad(s4,wx,wy,wz,o,deps,acc);
  }
  return tauDeg;
 }

 static double ComputeDistanceAndSu(Model m,double[] p,DependencyMap deps,SparseAccumulator acc,double[] cov,CellUncertainty cellSu,ResolvedSite sA,ResolvedSite sB,bool needSu,out double su){
  double ax,ay,az,bx,by,bz;
  SiteFractional(sA,p,out ax,out ay,out az);
  SiteFractional(sB,p,out bx,out by,out bz);
  double v0=bx-ax,v1=by-ay,v2=bz-az;
  double dist=Math.Sqrt(Math.Max(0.0,Model.Quadratic(m.Metric,v0,v1,v2)));
  su=0.0;
  if(needSu&&dist>1e-10){
   double[] gv=MetricProduct(m.Metric,v0,v1,v2);
   AddSiteFractionalGrad(sA,-gv[0]/dist,-gv[1]/dist,-gv[2]/dist,deps,acc);
   AddSiteFractionalGrad(sB, gv[0]/dist, gv[1]/dist, gv[2]/dist,deps,acc);
   su=ExtractCovarianceSu(acc,cov,m.Parameters.Count);
   if(!double.IsNaN(su)&&cellSu!=null){
    double cv=cellSu.Variance(c=>Math.Sqrt(Math.Max(0.0,Model.Quadratic(MetricForCell(c),v0,v1,v2))));
    su=Math.Sqrt(su*su+cv);
   }
  }
  return dist;
 }

 static double ComputeAngleAndSu(Model m,double[] p,DependencyMap deps,SparseAccumulator acc,double[] cov,CellUncertainty cellSu,ResolvedSite s1,ResolvedSite sCenter,ResolvedSite s3,bool needSu,out double su){
  double x1,y1,z1,xc,yc,zc,x3,y3,z3;
  SiteFractional(s1,p,out x1,out y1,out z1);
  SiteFractional(sCenter,p,out xc,out yc,out zc);
  SiteFractional(s3,p,out x3,out y3,out z3);
  double u0=x1-xc,u1=y1-yc,u2=z1-zc;
  double v0=x3-xc,v1=y3-yc,v2=z3-zc;
  double lu=Math.Sqrt(Math.Max(0.0,Model.Quadratic(m.Metric,u0,u1,u2)));
  double lv=Math.Sqrt(Math.Max(0.0,Model.Quadratic(m.Metric,v0,v1,v2)));
  su=0.0;
  if(lu<1e-10||lv<1e-10)return double.NaN;
  double[] gu=MetricProduct(m.Metric,u0,u1,u2);
  double cos=Math.Max(-1.0,Math.Min(1.0,(gu[0]*v0+gu[1]*v1+gu[2]*v2)/(lu*lv)));
  double ang=Math.Acos(cos)*(180.0/Math.PI);
  double sin=Math.Sin(ang*(Math.PI/180.0));
  if(needSu&&Math.Abs(sin)>1e-8){
   double[] gv=MetricProduct(m.Metric,v0,v1,v2);
   double scale=180.0/(Math.PI*sin);
   double du0=-(gv[0]/(lu*lv)-cos*gu[0]/(lu*lu))*scale;
   double du1=-(gv[1]/(lu*lv)-cos*gu[1]/(lu*lu))*scale;
   double du2=-(gv[2]/(lu*lv)-cos*gu[2]/(lu*lu))*scale;
   double dv0=-(gu[0]/(lu*lv)-cos*gv[0]/(lv*lv))*scale;
   double dv1=-(gu[1]/(lu*lv)-cos*gv[1]/(lv*lv))*scale;
   double dv2=-(gu[2]/(lu*lv)-cos*gv[2]/(lv*lv))*scale;
   AddSiteFractionalGrad(s1,du0,du1,du2,deps,acc);
   AddSiteFractionalGrad(sCenter,-du0-dv0,-du1-dv1,-du2-dv2,deps,acc);
   AddSiteFractionalGrad(s3,dv0,dv1,dv2,deps,acc);
   su=ExtractCovarianceSu(acc,cov,m.Parameters.Count);
   if(!double.IsNaN(su)&&cellSu!=null){
    double cv=cellSu.Variance(c=>{
     double[] gc=MetricForCell(c);
     double luc=Math.Sqrt(Math.Max(1e-20,Model.Quadratic(gc,u0,u1,u2)));
     double lvc=Math.Sqrt(Math.Max(1e-20,Model.Quadratic(gc,v0,v1,v2)));
     double[] guc=MetricProduct(gc,u0,u1,u2);
     double cc=Math.Max(-1.0,Math.Min(1.0,(guc[0]*v0+guc[1]*v1+guc[2]*v2)/(luc*lvc)));
     return Math.Acos(cc)*(180.0/Math.PI);
    });
    su=Math.Sqrt(su*su+cv);
   }
  }
  return ang;
 }

 static void Jacobi3x3(double s00,double s01,double s02,double s11,double s12,double s22,out double[] evals,out double[,] evecs){
  double[,] a={{s00,s01,s02},{s01,s11,s12},{s02,s12,s22}};
  double[,] v={{1,0,0},{0,1,0},{0,0,1}};
  for(int sweep=0;sweep<25;sweep++){
   double off=Math.Abs(a[0,1])+Math.Abs(a[0,2])+Math.Abs(a[1,2]);
   if(off<1e-15)break;
   for(int p=0;p<2;p++){
    for(int q=p+1;q<3;q++){
     double apq=a[p,q];
     if(Math.Abs(apq)<1e-16)continue;
     double app=a[p,p],aqq=a[q,q];
     double tau=(aqq-app)/(2.0*apq);
     double t=tau>=0.0?1.0/(tau+Math.Sqrt(1.0+tau*tau)):-1.0/(-tau+Math.Sqrt(1.0+tau*tau));
     double c=1.0/Math.Sqrt(1.0+t*t),s=t*c;
     a[p,p]=app-t*apq;
     a[q,q]=aqq+t*apq;
     a[p,q]=0.0;a[q,p]=0.0;
     int r=3-p-q;
     double arp=a[r,p],arq=a[r,q];
     a[r,p]=c*arp-s*arq;a[p,r]=a[r,p];
     a[r,q]=s*arp+c*arq;a[q,r]=a[r,q];
     for(int k=0;k<3;k++){
      double vkp=v[k,p],vkq=v[k,q];
      v[k,p]=c*vkp-s*vkq;
      v[k,q]=s*vkp+c*vkq;
     }
    }
   }
  }
  int[] order={0,1,2};
  double[] d={a[0,0],a[1,1],a[2,2]};
  Array.Sort(d,order);
  evals=d;
  evecs=new double[3,3];
  for(int col=0;col<3;col++)for(int row=0;row<3;row++)evecs[row,col]=v[row,order[col]];
 }

 struct RawPlaneFit {
  public double Nx,Ny,Nz,M1,M2,M3,D,Rms;
  public double[] Deviations;
 }

 static RawPlaneFit FitPlaneAt(double[] cell,double[] fracCoords,int totalAtoms,int fittedCount,double[] lockNormal){
  double[] o=OrthogonalForCell(cell);
  var cx=new double[totalAtoms];var cy=new double[totalAtoms];var cz=new double[totalAtoms];
  double mx=0,my=0,mz=0;
  for(int k=0;k<totalAtoms;k++){
   double fx=fracCoords[k*3],fy=fracCoords[k*3+1],fz=fracCoords[k*3+2];
   cx[k]=o[0]*fx+o[1]*fy+o[2]*fz;
   cy[k]=o[3]*fy+o[4]*fz;
   cz[k]=o[5]*fz;
   if(k<fittedCount){mx+=cx[k];my+=cy[k];mz+=cz[k];}
  }
  mx/=fittedCount;my/=fittedCount;mz/=fittedCount;
  double s00=0,s01=0,s02=0,s11=0,s12=0,s22=0;
  for(int k=0;k<fittedCount;k++){
   double dx=cx[k]-mx,dy=cy[k]-my,dz=cz[k]-mz;
   s00+=dx*dx;s01+=dx*dy;s02+=dx*dz;
   s11+=dy*dy;s12+=dy*dz;s22+=dz*dz;
  }
  double[] evals;double[,] evecs;
  Jacobi3x3(s00,s01,s02,s11,s12,s22,out evals,out evecs);
  double nx=evecs[0,0],ny=evecs[1,0],nz=evecs[2,0];
  double m1=o[0]*nx,m2=o[1]*nx+o[3]*ny,m3=o[2]*nx+o[4]*ny+o[5]*nz;
  double d=nx*mx+ny*my+nz*mz;
  bool flip=false;
  if(lockNormal!=null){
   if(nx*lockNormal[0]+ny*lockNormal[1]+nz*lockNormal[2]<0.0)flip=true;
  }else{
   if(d<-1e-9)flip=true;
   else if(Math.Abs(d)<=1e-9){
    double lead=Math.Abs(m1)>1e-9?m1:(Math.Abs(m2)>1e-9?m2:m3);
    if(lead<0.0)flip=true;
   }
  }
  if(flip){nx=-nx;ny=-ny;nz=-nz;m1=-m1;m2=-m2;m3=-m3;d=-d;}
  var dev=new double[totalAtoms];
  double sumSq=0.0;
  for(int k=0;k<totalAtoms;k++){
   double dk=nx*cx[k]+ny*cy[k]+nz*cz[k]-d;
   dev[k]=dk;
   if(k<fittedCount)sumSq+=dk*dk;
  }
  return new RawPlaneFit{
   Nx=nx,Ny=ny,Nz=nz,M1=m1,M2=m2,M3=m3,D=d,
   Rms=Math.Sqrt(sumSq/fittedCount),
   Deviations=dev
  };
 }

 public static GeometryAnalysisResult Analyze(Model m,Refiner r){
  var res=new GeometryAnalysisResult();
  if(!m.HasGeometryTables)return res;
  double[] p=m.Packed();
  double[] o=ModelOrthogonal(m);
  DependencyMap deps=m.Dependencies();
  var acc=new SparseAccumulator(m.Parameters.Count);
  double[] cov=r.Covariance;
  var cellSu=CellUncertainty.FromModel(m);

  int ns=m.Symmetry.Count;
  var invSymOp=new int[ns];
  var keyToOp=new Dictionary<string,int>(ns*2,StringComparer.Ordinal);
  string idKey=SymOp.Identity.Key;
  for(int i=0;i<ns;i++)keyToOp[m.Symmetry[i].Key]=i;
  for(int i=0;i<ns;i++){
   int inv=-1;SymOp op=m.Symmetry[i];
   for(int j=0;j<ns;j++)if(op.Compose(m.Symmetry[j]).Key==idKey){inv=j;break;}
   invSymOp[i]=inv;
  }

  List<NeighbourEdge>[] baseNeighbours=null;
  // 1. CONF torsion angles
  if(m.ConfInstructions.Count>0){
   double maxConfD=1.9;
   for(int i=0;i<m.ConfInstructions.Count;i++)if(m.ConfInstructions[i].MaxDistance>maxConfD)maxConfD=m.ConfInstructions[i].MaxDistance;
   List<NeighbourEdge>[] nb=BuildGeometryNeighbours(m,p,maxConfD);
   if(maxConfD==1.9)baseNeighbours=nb;
   var seenTorsionKeys=new HashSet<string>(StringComparer.Ordinal);

   for(int ciIdx=0;ciIdx<m.ConfInstructions.Count;ciIdx++){
    ConfInstruction ci=m.ConfInstructions[ciIdx];
    if(ci.ExplicitTuples){
     for(int k=0;k<ci.Tuples.Length;k+=4){
      ResolvedSite s1=ResolveAtomRefSite(m,ci.Tuples[k]);
      ResolvedSite s2=ResolveAtomRefSite(m,ci.Tuples[k+1]);
      ResolvedSite s3=ResolveAtomRefSite(m,ci.Tuples[k+2]);
      ResolvedSite s4=ResolveAtomRefSite(m,ci.Tuples[k+3]);
      // If consecutive non-explicit atoms are directly bonded across a symmetry/lattice boundary, unwrap to the bonded image
      if(!ci.Tuples[k+1].Explicit&&s1.Op==0&&s1.S0==0&&s1.S1==0&&s1.S2==0)s2=UnwrapBondedIfNeeded(m,nb,s1,ci.Tuples[k+1].Atom,s2);
      if(!ci.Tuples[k+2].Explicit&&s2.Op==0&&s2.S0==0&&s2.S1==0&&s2.S2==0)s3=UnwrapBondedIfNeeded(m,nb,s2,ci.Tuples[k+2].Atom,s3);
      if(!ci.Tuples[k+3].Explicit&&s3.Op==0&&s3.S0==0&&s3.S1==0&&s3.S2==0)s4=UnwrapBondedIfNeeded(m,nb,s3,ci.Tuples[k+3].Atom,s4);
      AddTorsionEntry(m,p,o,deps,acc,cov,cellSu,s1,s2,s3,s4,ci.TupleTokens[k],ci.TupleTokens[k+1],ci.TupleTokens[k+2],ci.TupleTokens[k+3],seenTorsionKeys,res.Torsions);
     }
    }else{
     var seenCentral=new HashSet<CanonBondKey>();
     for(int bAtom=0;bAtom<m.Atoms.Count;bAtom++){
      if(IsHydrogenAtom(m,bAtom))continue;
      if(ci.AllowedAtoms!=null&&!ci.AllowedAtoms.Contains(bAtom))continue;
      List<NeighbourEdge> listB=nb[bAtom];
      for(int bi=0;bi<listB.Count;bi++){
       NeighbourEdge bc=listB[bi];
       if(bc.Length>ci.MaxDistance+1e-9)continue;
       int cAtom=bc.Atom;
       if(IsHydrogenAtom(m,cAtom))continue;
       if(ci.AllowedAtoms!=null&&!ci.AllowedAtoms.Contains(cAtom))continue;
       CanonBondKey keyBC=new CanonBondKey(bAtom,cAtom,bc.Op,bc.S0,bc.S1,bc.S2);
       CanonBondKey invBC=InverseEdgeKey(m,invSymOp,bAtom,bc);
       CanonBondKey canonBC=keyBC.CompareTo(invBC)<=0?keyBC:invBC;
       if(!seenCentral.Add(canonBC))continue;
       bool selfInverseCentral=keyBC.Equals(invBC);

       // Ensure canonical orientation starts from canonBC.A at 1_555 -> canonBC.B at (canonBC.Op, canonBC.S0..S2)
       int b0=canonBC.A,c0=canonBC.B;
       NeighbourEdge bcEdge=bc;
       if(!keyBC.Equals(canonBC)){
        List<NeighbourEdge> listB0=nb[b0];
        bool found=false;
        for(int q=0;q<listB0.Count;q++){
         NeighbourEdge cand=listB0[q];
         if(cand.Atom==c0&&cand.Op==canonBC.Op&&cand.S0==canonBC.S0&&cand.S1==canonBC.S1&&cand.S2==canonBC.S2){bcEdge=cand;found=true;break;}
        }
        if(!found)continue;
       }
       ResolvedSite siteB=IdentitySite(b0);
       ResolvedSite siteC=SiteFromSymOp(m,c0,bcEdge.Op,bcEdge.S0,bcEdge.S1,bcEdge.S2);
       List<NeighbourEdge> nbB=nb[b0],nbC=nb[c0];

       for(int ai=0;ai<nbB.Count;ai++){
        NeighbourEdge ba=nbB[ai];
        if(ba.Length>ci.MaxDistance+1e-9)continue;
        if(IsHydrogenAtom(m,ba.Atom))continue;
        if(ci.AllowedAtoms!=null&&!ci.AllowedAtoms.Contains(ba.Atom))continue;
        if(ba.Atom==c0&&ba.Op==bcEdge.Op&&ba.S0==bcEdge.S0&&ba.S1==bcEdge.S1&&ba.S2==bcEdge.S2)continue;
        if(!m.PartsCompatible(ba.Atom,c0))continue;
        double dummySu;
        ResolvedSite siteA=SiteFromSymOp(m,ba.Atom,ba.Op,ba.S0,ba.S1,ba.S2);
        double angABC=ComputeAngleAndSu(m,p,null,null,null,null,siteA,siteB,siteC,false,out dummySu);
        if(double.IsNaN(angABC)||angABC>ci.MaxAngle||angABC<1e-3)continue;

        for(int di=0;di<nbC.Count;di++){
         if(selfInverseCentral&&di<ai)continue;
         NeighbourEdge cd=nbC[di];
         if(cd.Length>ci.MaxDistance+1e-9)continue;
         if(IsHydrogenAtom(m,cd.Atom))continue;
         if(ci.AllowedAtoms!=null&&!ci.AllowedAtoms.Contains(cd.Atom))continue;
         if(!m.PartsCompatible(cd.Atom,b0)||!m.PartsCompatible(cd.Atom,ba.Atom))continue;
         ResolvedSite siteD=ComposeEdgeSite(m,keyToOp,bcEdge.Op,bcEdge.S0,bcEdge.S1,bcEdge.S2,cd);
         if(siteD.Atom==b0&&siteD.Op==0&&siteD.S0==0&&siteD.S1==0&&siteD.S2==0)continue;
         if(siteD.Atom==siteA.Atom&&siteD.Op==siteA.Op&&siteD.S0==siteA.S0&&siteD.S1==siteA.S1&&siteD.S2==siteA.S2)continue;
         double angBCD=ComputeAngleAndSu(m,p,null,null,null,null,siteB,siteC,siteD,false,out dummySu);
         if(double.IsNaN(angBCD)||angBCD>ci.MaxAngle||angBCD<1e-3)continue;
         AddTorsionEntry(m,p,o,deps,acc,cov,cellSu,siteA,siteB,siteC,siteD,
          FormatAutoSiteDisplay(m,siteA),m.Atoms[b0].Name,FormatAutoSiteDisplay(m,siteC),FormatAutoSiteDisplay(m,siteD),
          seenTorsionKeys,res.Torsions);
        }
       }
      }
     }
    }
   }
  }

  // 2. HTAB hydrogen bonds
  if(m.HtabInstructions.Count>0){
   List<NeighbourEdge>[] nb=baseNeighbours??BuildGeometryNeighbours(m,p,1.9);
   var donorHydrogens=FindAttachedHydrogens(m,p,nb);
   var seenHbonds=new HashSet<string>(StringComparer.Ordinal);

   // Process explicit HTAB D A instructions first so user-specified display labels ($n) take priority
   for(int hi=0;hi<m.HtabInstructions.Count;hi++){
    HtabInstruction ht=m.HtabInstructions[hi];
    if(ht.AutoSearch)continue;
    int dAtom=ht.Donor.Atom;
    ResolvedSite sD=IdentitySite(dAtom);
    ResolvedSite sA=ResolveAtomRefSite(m,ht.Acceptor);
    List<int> hList=donorHydrogens[dAtom];
    if(hList==null||hList.Count==0){
     m.Notices.Add("HTAB warning (line "+ht.Line+"): donor atom "+m.Atoms[dAtom].Name+" has no attached H atom");
     continue;
    }
    int bestH=-1;double bestAng=-1.0;
    var qualified=new List<int>();
    double rAcc=CovalentRadius(m,sA.Atom);
    for(int j=0;j<hList.Count;j++){
     int hAtom=hList[j];
     if(!m.PartsCompatible(hAtom,sA.Atom))continue;
     ResolvedSite sH=UnwrapHydrogenNearDonor(m,p,dAtom,hAtom);
     double dummy;
     double dHA=ComputeDistanceAndSu(m,p,null,null,null,null,sH,sA,false,out dummy);
     double ang=ComputeAngleAndSu(m,p,null,null,null,null,sD,sH,sA,false,out dummy);
     if(double.IsNaN(ang))continue;
     if(dHA>0.50&&dHA<rAcc+2.20&&ang>=110.0)qualified.Add(hAtom);
     if(ang>bestAng&&dHA>0.50){bestAng=ang;bestH=hAtom;}
    }
    if(qualified.Count==0&&bestH>=0)qualified.Add(bestH);
    for(int j=0;j<qualified.Count;j++){
     AddHbondEntry(m,p,deps,acc,cov,cellSu,dAtom,qualified[j],sA,ht.AcceptorToken,seenHbonds,res.HydrogenBonds);
    }
   }

   // Process auto-search HTAB [dh] instructions
   for(int hi=0;hi<m.HtabInstructions.Count;hi++){
    HtabInstruction ht=m.HtabInstructions[hi];
    if(!ht.AutoSearch)continue;
    for(int dAtom=0;dAtom<m.Atoms.Count;dAtom++){
     if(!AutoHbondHeavyElements.Contains(ElementSymbol(m,dAtom)))continue;
     List<int> hList=donorHydrogens[dAtom];
     if(hList==null||hList.Count==0)continue;
     ResolvedSite sD=IdentitySite(dAtom);
     for(int hj=0;hj<hList.Count;hj++){
      int hAtom=hList[hj];
      ResolvedSite sH=UnwrapHydrogenNearDonor(m,p,dAtom,hAtom);
      double hx,hy,hz;SiteFractional(sH,p,out hx,out hy,out hz);
      for(int aAtom=0;aAtom<m.Atoms.Count;aAtom++){
       if(!AutoHbondHeavyElements.Contains(ElementSymbol(m,aAtom)))continue;
       if(!m.PartsCompatible(dAtom,aAtom)||!m.PartsCompatible(hAtom,aAtom))continue;
       double maxHA=CovalentRadius(m,aAtom)+ht.ExtraRadius,maxHA2=maxHA*maxHA;
       double ax0=p[aAtom*10],ay0=p[aAtom*10+1],az0=p[aAtom*10+2];
       bool negPart=m.Atoms[dAtom].Part<0||m.Atoms[hAtom].Part<0||m.Atoms[aAtom].Part<0;
       int maxOp=negPart?1:ns;
       for(int oi=0;oi<maxOp;oi++){
        SymOp op=m.Symmetry[oi];int[] rot=op.R,tr=op.T;
        double d0=(rot[0]*ax0+rot[1]*ay0+rot[2]*az0+tr[0]/24.0)-hx;
        double d1=(rot[3]*ax0+rot[4]*ay0+rot[5]*az0+tr[1]/24.0)-hy;
        double d2=(rot[6]*ax0+rot[7]*ay0+rot[8]*az0+tr[2]/24.0)-hz;
        int minX=negPart?0:-(int)Math.Round(d0)-1,maxX=negPart?0:-(int)Math.Round(d0)+1;
        int minY=negPart?0:-(int)Math.Round(d1)-1,maxY=negPart?0:-(int)Math.Round(d1)+1;
        int minZ=negPart?0:-(int)Math.Round(d2)-1,maxZ=negPart?0:-(int)Math.Round(d2)+1;
        for(int s0=minX;s0<=maxX;s0++){
         if(!negPart&&(s0<-5||s0>4))continue;
         for(int s1=minY;s1<=maxY;s1++){
          if(!negPart&&(s1<-5||s1>4))continue;
          for(int s2=minZ;s2<=maxZ;s2++){
           if(!negPart&&(s2<-5||s2>4))continue;
           if(aAtom==dAtom&&oi==0&&s0==0&&s1==0&&s2==0)continue;
           double v0=d0+s0,v1=d1+s1,v2=d2+s2;
           double dist2=Model.Quadratic(m.Metric,v0,v1,v2);
           if(dist2<=0.30||dist2>=maxHA2)continue;
           ResolvedSite sA=SiteFromSymOp(m,aAtom,oi,s0,s1,s2);
           double dummy;
           double ang=ComputeAngleAndSu(m,p,null,null,null,null,sD,sH,sA,false,out dummy);
           if(double.IsNaN(ang)||ang<=110.0)continue;
           string disp=FormatAutoSiteDisplay(m,sA);
           AddHbondEntry(m,p,deps,acc,cov,cellSu,dAtom,hAtom,sA,disp,seenHbonds,res.HydrogenBonds);
          }
         }
        }
       }
      }
     }
    }
   }
  }

  // 3. MPLA least-squares planes
  if(m.MplaInstructions.Count>0){
   ResolvedSite[][] allSites=new ResolvedSite[m.MplaInstructions.Count][];
   double[][] allFrac=new double[m.MplaInstructions.Count][];
   for(int pi=0;pi<m.MplaInstructions.Count;pi++){
    MplaInstruction mp=m.MplaInstructions[pi];
    int tot=mp.Atoms.Length;
    var sites=new ResolvedSite[tot];
    var frac=new double[tot*3];
    for(int k=0;k<tot;k++){
     sites[k]=ResolveAtomRefSite(m,mp.Atoms[k]);
     SiteFractional(sites[k],p,out frac[k*3],out frac[k*3+1],out frac[k*3+2]);
    }
    allSites[pi]=sites;
    allFrac[pi]=frac;

    RawPlaneFit baseFit=FitPlaneAt(m.Cell,frac,tot,mp.FittedCount,null);
    double[] lockN=new[]{baseFit.Nx,baseFit.Ny,baseFit.Nz};
    var plRes=new MplaPlaneResult{
     Index=pi+1,FittedCount=mp.FittedCount,
     M1=baseFit.M1,M2=baseFit.M2,M3=baseFit.M3,D=baseFit.D,
     RmsFitted=baseFit.Rms,BaseNormal=lockN
    };

    // Numerical sensitivity w.r.t. the 3*tot fractional coordinates -> exact analytical slot derivatives -> full covariance + ZERR cell s.u.
    const double hStep=1e-7;
    int nOutputs=4+tot;
    var dOut=new double[nOutputs,tot*3];
    var workFrac=(double[])frac.Clone();
    for(int j=0;j<tot*3;j++){
     double orig=workFrac[j];
     workFrac[j]=orig+hStep;
     RawPlaneFit fp=FitPlaneAt(m.Cell,workFrac,tot,mp.FittedCount,lockN);
     workFrac[j]=orig-hStep;
     RawPlaneFit fm=FitPlaneAt(m.Cell,workFrac,tot,mp.FittedCount,lockN);
     workFrac[j]=orig;
     double inv2h=1.0/(2.0*hStep);
     dOut[0,j]=(fp.M1-fm.M1)*inv2h;
     dOut[1,j]=(fp.M2-fm.M2)*inv2h;
     dOut[2,j]=(fp.M3-fm.M3)*inv2h;
     dOut[3,j]=(fp.D-fm.D)*inv2h;
     for(int k=0;k<tot;k++)dOut[4+k,j]=(fp.Deviations[k]-fm.Deviations[k])*inv2h;
    }

    double[] outSu=new double[nOutputs];
    for(int q=0;q<nOutputs;q++){
     for(int k=0;k<tot;k++){
      AddSiteFractionalGrad(sites[k],dOut[q,k*3],dOut[q,k*3+1],dOut[q,k*3+2],deps,acc);
     }
     double su=ExtractCovarianceSu(acc,cov,m.Parameters.Count);
     if(!double.IsNaN(su)&&cellSu!=null){
      int qCapture=q;
      double cv=cellSu.Variance(c=>{
       RawPlaneFit fc=FitPlaneAt(c,frac,tot,mp.FittedCount,lockN);
       return qCapture==0?fc.M1:qCapture==1?fc.M2:qCapture==2?fc.M3:qCapture==3?fc.D:fc.Deviations[qCapture-4];
      });
      su=Math.Sqrt(su*su+cv);
     }
     outSu[q]=su;
    }
    plRes.M1Su=outSu[0];plRes.M2Su=outSu[1];plRes.M3Su=outSu[2];plRes.DSu=outSu[3];
    for(int k=0;k<tot;k++){
     plRes.Deviations.Add(new MplaAtomDeviation{
      Atom=sites[k].Atom,
      Label=m.Atoms[sites[k].Atom].Name,
      Display=mp.AtomTokens[k],
      SymCode=sites[k].Code,
      IsFitted=k<mp.FittedCount,
      Deviation=baseFit.Deviations[k],
      DeviationSu=outSu[4+k]
     });
    }

    if(pi>0){
     MplaPlaneResult prevPl=res.Planes[pi-1];
     double[] prevLock=prevPl.BaseNormal;
     double rawDot=prevLock[0]*lockN[0]+prevLock[1]*lockN[1]+prevLock[2]*lockN[2];
     double signDot=rawDot>=0.0?1.0:-1.0;
     double absDot=Math.Min(1.0,Math.Abs(rawDot));
     double angDeg=Math.Acos(absDot)*(180.0/Math.PI);
     plRes.HasAngleToPrevious=true;
     plRes.AngleToPrevious=angDeg;
     if(absDot<1.0-1e-11){
      int prevTot=allSites[pi-1].Length;
      double[] prevWork=(double[])allFrac[pi-1].Clone();
      for(int j=0;j<prevTot*3;j++){
       double orig=prevWork[j];
       prevWork[j]=orig+hStep;RawPlaneFit fp=FitPlaneAt(m.Cell,prevWork,prevTot,prevPl.FittedCount,prevLock);
       prevWork[j]=orig-hStep;RawPlaneFit fm=FitPlaneAt(m.Cell,prevWork,prevTot,prevPl.FittedCount,prevLock);
       prevWork[j]=orig;
       double ap=Math.Acos(Math.Max(-1.0,Math.Min(1.0,signDot*(fp.Nx*lockN[0]+fp.Ny*lockN[1]+fp.Nz*lockN[2]))))*(180.0/Math.PI);
       double am=Math.Acos(Math.Max(-1.0,Math.Min(1.0,signDot*(fm.Nx*lockN[0]+fm.Ny*lockN[1]+fm.Nz*lockN[2]))))*(180.0/Math.PI);
       int kAtom=j/3,axis=j%3;
       double g0=axis==0?(ap-am)/(2.0*hStep):0.0,g1=axis==1?(ap-am)/(2.0*hStep):0.0,g2=axis==2?(ap-am)/(2.0*hStep):0.0;
       AddSiteFractionalGrad(allSites[pi-1][kAtom],g0,g1,g2,deps,acc);
      }
      for(int j=0;j<tot*3;j++){
       double orig=workFrac[j];
       workFrac[j]=orig+hStep;RawPlaneFit fp=FitPlaneAt(m.Cell,workFrac,tot,mp.FittedCount,lockN);
       workFrac[j]=orig-hStep;RawPlaneFit fm=FitPlaneAt(m.Cell,workFrac,tot,mp.FittedCount,lockN);
       workFrac[j]=orig;
       double ap=Math.Acos(Math.Max(-1.0,Math.Min(1.0,signDot*(prevLock[0]*fp.Nx+prevLock[1]*fp.Ny+prevLock[2]*fp.Nz))))*(180.0/Math.PI);
       double am=Math.Acos(Math.Max(-1.0,Math.Min(1.0,signDot*(prevLock[0]*fm.Nx+prevLock[1]*fm.Ny+prevLock[2]*fm.Nz))))*(180.0/Math.PI);
       int kAtom=j/3,axis=j%3;
       double g0=axis==0?(ap-am)/(2.0*hStep):0.0,g1=axis==1?(ap-am)/(2.0*hStep):0.0,g2=axis==2?(ap-am)/(2.0*hStep):0.0;
       AddSiteFractionalGrad(sites[kAtom],g0,g1,g2,deps,acc);
      }
      double angSu=ExtractCovarianceSu(acc,cov,m.Parameters.Count);
      if(!double.IsNaN(angSu)&&cellSu!=null){
       double[] pFrac=allFrac[pi-1];int pTot=allSites[pi-1].Length,pFit=prevPl.FittedCount;
       double cv=cellSu.Variance(c=>{
        RawPlaneFit fPrev=FitPlaneAt(c,pFrac,pTot,pFit,prevLock);
        RawPlaneFit fCurr=FitPlaneAt(c,frac,tot,mp.FittedCount,lockN);
        double cc=Math.Max(-1.0,Math.Min(1.0,signDot*(fPrev.Nx*fCurr.Nx+fPrev.Ny*fCurr.Ny+fPrev.Nz*fCurr.Nz)));
        return Math.Acos(cc)*(180.0/Math.PI);
       });
       angSu=Math.Sqrt(angSu*angSu+cv);
      }
      plRes.AngleToPreviousSu=angSu;
     }else{
      plRes.AngleToPreviousSu=0.0;
     }
    }
    res.Planes.Add(plRes);
   }
  }

  BuildSummaries(res);
  return res;
 }

 static double[] ModelOrthogonal(Model m){
  return OrthogonalForCell(m.Cell);
 }

 static CanonBondKey InverseEdgeKey(Model m,int[] invSymOp,int center,NeighbourEdge site){
  int inverse=invSymOp[site.Op];
  if(inverse<0)throw new Exception("Missing inverse symmetry operation");
  SymOp op=m.Symmetry[site.Op],inv=m.Symmetry[inverse];
  int[] ir=inv.R,it=inv.T,ot=op.T;
  int t0=-(ir[0]*site.S0+ir[1]*site.S1+ir[2]*site.S2)+(-(ir[0]*ot[0]+ir[1]*ot[1]+ir[2]*ot[2])-it[0])/24;
  int t1=-(ir[3]*site.S0+ir[4]*site.S1+ir[5]*site.S2)+(-(ir[3]*ot[0]+ir[4]*ot[1]+ir[5]*ot[2])-it[1])/24;
  int t2=-(ir[6]*site.S0+ir[7]*site.S1+ir[8]*site.S2)+(-(ir[6]*ot[0]+ir[7]*ot[1]+ir[8]*ot[2])-it[2])/24;
  return new CanonBondKey(site.Atom,center,inverse,t0,t1,t2);
 }

 static ResolvedSite ComposeEdgeSite(Model m,Dictionary<string,int> keyToOp,int op1Idx,int s1x,int s1y,int s1z,NeighbourEdge e2){
  SymOp op1=m.Symmetry[op1Idx],op2=m.Symmetry[e2.Op];
  SymOp comp=op1.Compose(op2);
  int compIdx=keyToOp[comp.Key];
  int[] r1=op1.R,t1=op1.T,t2=op2.T;
  int rs0=r1[0]*e2.S0+r1[1]*e2.S1+r1[2]*e2.S2;
  int rs1=r1[3]*e2.S0+r1[4]*e2.S1+r1[5]*e2.S2;
  int rs2=r1[6]*e2.S0+r1[7]*e2.S1+r1[8]*e2.S2;
  int rt0=r1[0]*t2[0]+r1[1]*t2[1]+r1[2]*t2[2];
  int rt1=r1[3]*t2[0]+r1[4]*t2[1]+r1[5]*t2[2];
  int rt2=r1[6]*t2[0]+r1[7]*t2[1]+r1[8]*t2[2];
  int cs0=s1x+rs0+(t1[0]+rt0-comp.T[0])/24;
  int cs1=s1y+rs1+(t1[1]+rt1-comp.T[1])/24;
  int cs2=s1z+rs2+(t1[2]+rt2-comp.T[2])/24;
  return SiteFromSymOp(m,e2.Atom,compIdx,cs0,cs1,cs2);
 }

 static ResolvedSite UnwrapBondedIfNeeded(Model m,List<NeighbourEdge>[] nb,ResolvedSite prevSite,int nextAtom,ResolvedSite fallback){
  if(prevSite.Op==0&&prevSite.S0==0&&prevSite.S1==0&&prevSite.S2==0){
   List<NeighbourEdge> list=nb[prevSite.Atom];
   for(int i=0;i<list.Count;i++){
    NeighbourEdge e=list[i];
    if(e.Atom==nextAtom&&e.Op==0&&e.S0==0&&e.S1==0&&e.S2==0)return fallback;
   }
   NeighbourEdge best=default(NeighbourEdge);bool found=false;
   for(int i=0;i<list.Count;i++){
    NeighbourEdge e=list[i];
    if(e.Atom==nextAtom&&(!found||e.Length<best.Length)){best=e;found=true;}
   }
   if(found)return SiteFromSymOp(m,nextAtom,best.Op,best.S0,best.S1,best.S2);
  }
  return fallback;
 }

 static string FormatAutoSiteDisplay(Model m,ResolvedSite s){
  string name=m.Atoms[s.Atom].Name;
  string code=s.Code;
  return code=="."?name:(name+"_"+code);
 }

 static void AddTorsionEntry(Model m,double[] p,double[] o,DependencyMap deps,SparseAccumulator acc,double[] cov,CellUncertainty cellSu,
  ResolvedSite s1,ResolvedSite s2,ResolvedSite s3,ResolvedSite s4,
  string d1,string d2,string d3,string d4,HashSet<string> seenKeys,List<TorsionTableEntry> outList)
 {
  string kFwd=s1.Atom+"@"+s1.Code+"|"+s2.Atom+"@"+s2.Code+"|"+s3.Atom+"@"+s3.Code+"|"+s4.Atom+"@"+s4.Code;
  string kRev=s4.Atom+"@"+s4.Code+"|"+s3.Atom+"@"+s3.Code+"|"+s2.Atom+"@"+s2.Code+"|"+s1.Atom+"@"+s1.Code;
  if(seenKeys.Contains(kFwd)||seenKeys.Contains(kRev))return;
  bool hasRide=m.Atoms[s1.Atom].RidingParent>=0||m.Atoms[s2.Atom].RidingParent>=0||m.Atoms[s3.Atom].RidingParent>=0||m.Atoms[s4.Atom].RidingParent>=0;
  double ang=ComputeTorsionDeg(s1,s2,s3,s4,p,o,hasRide?null:deps,hasRide?null:acc);
  if(double.IsNaN(ang))return;
  double su=0.0;
  if(!hasRide){
   su=ExtractCovarianceSu(acc,cov,m.Parameters.Count);
   if(!double.IsNaN(su)&&cellSu!=null){
    double baseAng=ang;
    double cv=cellSu.Variance(c=>{
     double val=ComputeTorsionDeg(s1,s2,s3,s4,p,OrthogonalForCell(c),null,null);
     if(double.IsNaN(val))return baseAng;
     // Prevent +-180 branch jump during central difference
     double diff=val-baseAng;
     if(diff>180.0)val-=360.0;else if(diff<-180.0)val+=360.0;
     return val;
    });
    su=Math.Sqrt(su*su+cv);
   }
  }
  seenKeys.Add(kFwd);
  outList.Add(new TorsionTableEntry{
   Atom1=s1.Atom,Atom2=s2.Atom,Atom3=s3.Atom,Atom4=s4.Atom,
   Label1=m.Atoms[s1.Atom].Name,Label2=m.Atoms[s2.Atom].Name,Label3=m.Atoms[s3.Atom].Name,Label4=m.Atoms[s4.Atom].Name,
   Display1=d1,Display2=d2,Display3=d3,Display4=d4,
   Sym1=s1.Code,Sym2=s2.Code,Sym3=s3.Code,Sym4=s4.Code,
   Angle=ang,AngleSu=su,PublFlag="?"
  });
 }

 static List<int>[] FindAttachedHydrogens(Model m,double[] p,List<NeighbourEdge>[] nb){
  int na=m.Atoms.Count;
  var res=new List<int>[na];
  for(int a=0;a<na;a++)res[a]=new List<int>();
  for(int h=0;h<na;h++){
   if(!IsHydrogenAtom(m,h))continue;
   int rp=m.Atoms[h].RidingParent;
   if(rp>=0&&rp<na){
    if(!res[rp].Contains(h))res[rp].Add(h);
    continue;
   }
   // Otherwise find nearest bonded non-H donor within 1.30 A
   int bestD=-1;double bestLen=1.30;
   List<NeighbourEdge> list=nb[h];
   for(int i=0;i<list.Count;i++){
    NeighbourEdge e=list[i];
    if(!IsHydrogenAtom(m,e.Atom)&&e.Length<bestLen){bestLen=e.Length;bestD=e.Atom;}
   }
   if(bestD<0){
    double hx=p[h*10],hy=p[h*10+1],hz=p[h*10+2];
    for(int d=0;d<na;d++){
     if(IsHydrogenAtom(m,d)||!m.PartsCompatible(d,h))continue;
     double dx=hx-p[d*10],dy=hy-p[d*10+1],dz=hz-p[d*10+2];
     if(m.Atoms[d].Part>=0&&m.Atoms[h].Part>=0){
      dx-=Math.Round(dx);dy-=Math.Round(dy);dz-=Math.Round(dz);
     }
     double len=Math.Sqrt(Model.Quadratic(m.Metric,dx,dy,dz));
     if(len>0.40&&len<bestLen){bestLen=len;bestD=d;}
    }
   }
   if(bestD>=0&&!res[bestD].Contains(h))res[bestD].Add(h);
  }
  return res;
 }

 static ResolvedSite UnwrapHydrogenNearDonor(Model m,double[] p,int dAtom,int hAtom){
  if(m.Atoms[dAtom].Part<0||m.Atoms[hAtom].Part<0)return IdentitySite(hAtom);
  double dx=p[hAtom*10]-p[dAtom*10],dy=p[hAtom*10+1]-p[dAtom*10+1],dz=p[hAtom*10+2]-p[dAtom*10+2];
  int s0=-(int)Math.Round(dx),s1=-(int)Math.Round(dy),s2=-(int)Math.Round(dz);
  if(s0==0&&s1==0&&s2==0)return IdentitySite(hAtom);
  return SiteFromSymOp(m,hAtom,0,s0,s1,s2);
 }

 static void AddHbondEntry(Model m,double[] p,DependencyMap deps,SparseAccumulator acc,double[] cov,CellUncertainty cellSu,
  int dAtom,int hAtom,ResolvedSite sA,string accDisplay,HashSet<string> seen,List<HbondTableEntry> outList)
 {
  string key=dAtom+"|"+hAtom+"|"+sA.Atom+"|"+sA.Code+"|"+string.Join(",",sA.Rot)+":"+sA.Trans[0].ToString("F5",Model.CI)+","+sA.Trans[1].ToString("F5",Model.CI)+","+sA.Trans[2].ToString("F5",Model.CI);
  if(!seen.Add(key))return;
  ResolvedSite sD=IdentitySite(dAtom);
  ResolvedSite sH=UnwrapHydrogenNearDonor(m,p,dAtom,hAtom);
  bool hFixed=!HasFreeXyz(m,deps,hAtom);
  double dhSu,haSu,daSu,angSu;
  double dDH=ComputeDistanceAndSu(m,p,deps,acc,cov,cellSu,sD,sH,!hFixed,out dhSu);
  double dHA=ComputeDistanceAndSu(m,p,deps,acc,cov,cellSu,sH,sA,!hFixed,out haSu);
  double dDA=ComputeDistanceAndSu(m,p,deps,acc,cov,cellSu,sD,sA,true,out daSu);
  double ang=ComputeAngleAndSu(m,p,deps,acc,cov,cellSu,sD,sH,sA,!hFixed,out angSu);
  if(double.IsNaN(ang))return;
  outList.Add(new HbondTableEntry{
   DonorAtom=dAtom,HydrogenAtom=hAtom,AcceptorAtom=sA.Atom,
   DonorLabel=m.Atoms[dAtom].Name,HydrogenLabel=m.Atoms[hAtom].Name,AcceptorLabel=m.Atoms[sA.Atom].Name,
   AcceptorDisplay=accDisplay,AcceptorSymCode=sA.Code,AcceptorSymXyz=FormatSymOpWithShiftXyz(m,sA),
   HydrogenRidingOrFixed=hFixed,
   DistanceDH=dDH,DistanceDHSu=dhSu,
   DistanceHA=dHA,DistanceHASu=haSu,
   DistanceDA=dDA,DistanceDASu=daSu,
   AngleDHA=ang,AngleDHASu=angSu,
   PublFlag="yes"
  });
 }

 static string FmtParenSu(double val,double su,string valFmt){
  string vs=val.ToString(valFmt,Model.CI);
  if(double.IsNaN(su)||double.IsInfinity(su)||su<=0.0)return vs;
  return vs+" ("+su.ToString(valFmt,Model.CI)+")";
 }

 static void BuildSummaries(GeometryAnalysisResult res){
  var lst=new StringBuilder();
  if(res.Torsions.Count>0){
   lst.AppendLine();
   lst.AppendLine("Selected torsion angles");
   for(int i=0;i<res.Torsions.Count;i++){
    TorsionTableEntry t=res.Torsions[i];
    lst.Append("  ").Append(FmtParenSu(t.Angle,t.AngleSu,"F2").PadLeft(16)).Append("  ")
       .Append(t.Display1).Append(" - ").Append(t.Display2).Append(" - ").Append(t.Display3).Append(" - ").Append(t.Display4).AppendLine();
   }
  }
  if(res.HydrogenBonds.Count>0){
   lst.AppendLine();
   lst.AppendLine("Hydrogen bonds (with s.u.s except fixed and riding H)");
   lst.AppendLine("  D-H          H...A        D...A        <(DHA)       Donor-H...Acceptor");
   for(int i=0;i<res.HydrogenBonds.Count;i++){
    HbondTableEntry hb=res.HydrogenBonds[i];
    string dh=hb.HydrogenRidingOrFixed?hb.DistanceDH.ToString("F2",Model.CI):CifOutput.WithSu(hb.DistanceDH,hb.DistanceDHSu);
    string ha=hb.HydrogenRidingOrFixed?hb.DistanceHA.ToString("F2",Model.CI):CifOutput.WithSu(hb.DistanceHA,hb.DistanceHASu);
    string da=CifOutput.WithSu(hb.DistanceDA,hb.DistanceDASu);
    string ang=hb.HydrogenRidingOrFixed?hb.AngleDHA.ToString("F1",Model.CI):CifOutput.WithSu(hb.AngleDHA,hb.AngleDHASu);
    string symInfo=hb.AcceptorSymCode=="."?"":(" ["+hb.AcceptorSymXyz+"; "+hb.AcceptorSymCode+"]");
    lst.Append("  ").Append(dh.PadRight(13)).Append(ha.PadRight(13)).Append(da.PadRight(13)).Append(ang.PadRight(13))
       .Append(hb.DonorLabel).Append('-').Append(hb.HydrogenLabel).Append("...").Append(hb.AcceptorLabel).Append(symInfo).AppendLine();
   }
  }
  if(res.Planes.Count>0){
   var mp=new StringBuilder();
   mp.AppendLine("Least-squares planes (x,y,z in crystal coordinates) and deviations from them (* indicates atom used to define plane):");
   for(int i=0;i<res.Planes.Count;i++){
    MplaPlaneResult pl=res.Planes[i];
    mp.AppendLine(string.Format(Model.CI,"Plane {0}: {1} x {2} {3} y {4} {5} z = {6}",
     pl.Index,
     FmtParenSu(pl.M1,pl.M1Su,"F4"),
     pl.M2<0.0?"-":"+",FmtParenSu(Math.Abs(pl.M2),pl.M2Su,"F4"),
     pl.M3<0.0?"-":"+",FmtParenSu(Math.Abs(pl.M3),pl.M3Su,"F4"),
     FmtParenSu(pl.D,pl.DSu,"F4")));
    if(pl.HasAngleToPrevious){
     mp.AppendLine("  Angle to previous plane = "+FmtParenSu(pl.AngleToPrevious,pl.AngleToPreviousSu,"F3")+" deg");
    }
    for(int k=0;k<pl.Deviations.Count;k++){
     MplaAtomDeviation dv=pl.Deviations[k];
     string symSuffix=dv.SymCode=="."?"":(" ["+dv.SymCode+"]");
     mp.Append("  ").Append(dv.IsFitted?"* ":"  ").Append(FmtParenSu(dv.Deviation,dv.DeviationSu,"F4").PadLeft(16)).Append("  ").Append(dv.Display).Append(symSuffix).AppendLine();
    }
    mp.AppendLine("  Rms deviation of fitted atoms = "+pl.RmsFitted.ToString("F4",Model.CI)+" A");
   }
   res.MplaTextSummary=mp.ToString().TrimEnd('\r','\n');
   lst.AppendLine();
   lst.AppendLine(res.MplaTextSummary);
  }
  res.LstSummary=lst.ToString();
 }
}
}
