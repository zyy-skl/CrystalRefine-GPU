using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;

namespace XtalRefine {
public struct SymBondKey : IEquatable<SymBondKey>, IComparable<SymBondKey> {
 public readonly int A,B,Op,S0,S1,S2;
 public SymBondKey(int a,int b,int op,int s0,int s1,int s2){A=a;B=b;Op=op;S0=s0;S1=s1;S2=s2;}
 public bool Equals(SymBondKey q){return A==q.A&&B==q.B&&Op==q.Op&&S0==q.S0&&S1==q.S1&&S2==q.S2;}
 public override bool Equals(object o){return o is SymBondKey&&Equals((SymBondKey)o);}
 public override int GetHashCode(){unchecked{int h=A;h=h*397^B;h=h*397^Op;h=h*397^S0;h=h*397^S1;return h*397^S2;}}
 public int CompareTo(SymBondKey q){
  if(A!=q.A)return A.CompareTo(q.A);if(B!=q.B)return B.CompareTo(q.B);if(Op!=q.Op)return Op.CompareTo(q.Op);
  if(S0!=q.S0)return S0.CompareTo(q.S0);if(S1!=q.S1)return S1.CompareTo(q.S1);return S2.CompareTo(q.S2);
 }
}

internal sealed class ResolvedBond {
 public int Atom,Op,S0,S1,S2;
 public bool Direct,Forced;
 public double F0,F1,F2;
 public double Cx,Cy,Cz;
 public double Length;
}

internal struct CustomBondEntry {
 public int A,B,Op,S0,S1,S2;
 public bool ExplicitSymmetry;
 public int Line;
}

public sealed partial class Model {
 internal readonly Dictionary<int,AtomReference> Equivalents=new Dictionary<int,AtomReference>();
 readonly HashSet<int> invalidPlaneOperators=new HashSet<int>();
 // A malformed output-only EQIV must never become a usable operation.
 // Only defer one explicitly referenced by MPLA/HTAB and by no other command.
 bool UsedOnlyByTables(int id){
  bool found=false;
  var token=new System.Text.RegularExpressions.Regex(@"_\$0*"+id.ToString(CI)+@"(?!\d)");
  foreach(var record in Records){
   if(record.Atom!=null||string.IsNullOrWhiteSpace(record.Text)||!token.IsMatch(record.Text))continue;
   string key=Key(Tokens(record.Text));
   if(key=="REM"||key=="TITL")continue;
   if(key!="MPLA"&&key!="HTAB")return false;
   found=true;
  }
  return found;
 }
 // A stale EQIV with a known rotation but an inconsistent translation can
 // remain as text if no record consumes its identifier. Never register it
 // as an operation. Reject unknown rotations and all model references.
 bool UnusedTranslatedOperation(int id,SymOp op){
  if(!Symmetry.Any(s=>s.R.SequenceEqual(op.R)))return false;
  var token=new System.Text.RegularExpressions.Regex(@"\$0*"+id.ToString(CI)+@"(?!\d)");
  foreach(var r in Records){
   if(r.Atom!=null||string.IsNullOrWhiteSpace(r.Text)||!token.IsMatch(r.Text))continue;
   var fields=Tokens(r.Text);
   string key=Key(fields);
   if(key=="REM"||key=="TITL")continue;
   if(key=="EQIV"&&fields.Length>1&&fields[1]=="$"+id.ToString(CI))continue;
   return false;
  }
  return true;
 }
 internal int[] InvSymOp;
 internal int[] ConnMaxBonds;
 internal double[] ConnRadius;
 internal bool HasCustomConnectivity;
 readonly List<CustomBondEntry> bindEntries=new List<CustomBondEntry>();
 readonly List<CustomBondEntry> freeEntries=new List<CustomBondEntry>();
 // BIND i j authorizes normal distance-based bonding between two PARTs.
 // It does not force every cross-part pair to bond and is not transitive.
 readonly HashSet<long> boundParts=new HashSet<long>();
 static long PartPairKey(int a,int b){return ((long)Math.Min(a,b)<<32)|(uint)Math.Max(a,b);}
 bool CanConnectParts(int a,int b){
  return PartNumbersCompatible(a,b)||(boundParts.Count!=0&&boundParts.Contains(PartPairKey(a,b)));
 }

 void BuildInverseSymmetryTable(){
  int ns=Symmetry.Count;
  InvSymOp=new int[ns];
  string idKey=SymOp.Identity.Key;
  for(int i=0;i<ns;i++){
   int inv=-1;SymOp op=Symmetry[i];
   for(int j=0;j<ns;j++)if(op.Compose(Symmetry[j]).Key==idKey){inv=j;break;}
   if(inv<0)throw new Exception("Missing inverse symmetry operation for "+op.Xyz);
   InvSymOp[i]=inv;
  }
 }

 internal SymBondKey InverseSymBondKey(int a,int b,int opIdx,int s0,int s1,int s2){
  int inverse=InvSymOp[opIdx];
  SymOp op=Symmetry[opIdx],inv=Symmetry[inverse];
  int[] ir=inv.R,it=inv.T,ot=op.T;
  int t0=-(ir[0]*s0+ir[1]*s1+ir[2]*s2)+(-(ir[0]*ot[0]+ir[1]*ot[1]+ir[2]*ot[2])-it[0])/24;
  int t1=-(ir[3]*s0+ir[4]*s1+ir[5]*s2)+(-(ir[3]*ot[0]+ir[4]*ot[1]+ir[5]*ot[2])-it[1])/24;
  int t2=-(ir[6]*s0+ir[7]*s1+ir[8]*s2)+(-(ir[6]*ot[0]+ir[7]*ot[1]+ir[8]*ot[2])-it[2])/24;
  return new SymBondKey(b,a,inverse,t0,t1,t2);
 }

 internal SymBondKey CanonicalSymBondKey(int a,int b,int opIdx,int s0,int s1,int s2){
  var k1=new SymBondKey(a,b,opIdx,s0,s1,s2);
  SymBondKey k2=InverseSymBondKey(a,b,opIdx,s0,s1,s2);
  return k1.CompareTo(k2)<=0?k1:k2;
 }

 void ParseEquivalents(List<Tuple<int,string[]>> eqiv){
  BuildInverseSymmetryTable();
  Equivalents.Clear();
  invalidPlaneOperators.Clear();
  foreach(var row in eqiv){
   string[] t=row.Item2;
   if(t.Length<3||!System.Text.RegularExpressions.Regex.IsMatch(t[1],@"^\$[1-9]\d*$"))
    throw Error(row.Item1,"EQIV needs $n and x,y,z operation");
   int n=int.Parse(t[1].Substring(1),CI);
   if(Equivalents.ContainsKey(n)||invalidPlaneOperators.Contains(n))throw Error(row.Item1,"Duplicate EQIV identifier");
   string expression=string.Join("",t.Skip(2));
   SymOp op;
   try{op=SymOp.Parse(expression);}
   catch(Exception e){
    if(e.Message!="SYMM translations must be multiples of 1/24"||!UsedOnlyByTables(n))throw;
    invalidPlaneOperators.Add(n);
    Notices.Add("WARNING: INS line "+row.Item1+" EQIV $"+n+" is only used for output. Translation is not a multiple of 1/24. No rounding applied, dependent reports omitted.");
    continue;
   }
   if(!Symmetry.Any(s=>s.Key==op.Key)){
    if(UnusedTranslatedOperation(n,op)){
     invalidPlaneOperators.Add(n);
     Notices.Add("WARNING: INS line "+row.Item1+" unused EQIV $"+n+" has an invalid translation for this space group. Preserved only in RES.");
     continue;
    }
    if(!UsedOnlyByTables(n))throw Error(row.Item1,"EQIV is not a symmetry operation of this space group");
    invalidPlaneOperators.Add(n);
    Notices.Add("WARNING: INS line "+row.Item1+" EQIV $"+n+" is not a space-group operation. Dependent output reports omitted, instruction retained.");
    continue;
   }
   var reference=new AtomReference{Rotation=op.R,Explicit=true};
   string[] axes=expression.Split(',');
   for(int j=0;j<3;j++){
    foreach(System.Text.RegularExpressions.Match term in System.Text.RegularExpressions.Regex.Matches(axes[j].ToLowerInvariant(),@"[+-]?[^+-]+")){
     string value=term.Value;
     if(System.Text.RegularExpressions.Regex.IsMatch(value,"[xyz]"))continue;
     string[] f=value.Split('/');
     double rawVal=f.Length==1?Number(f[0]):Number(f[0])/Number(f[1]);
     double n24=Math.Round(rawVal*24.0);
     if(Math.Abs(rawVal*24.0-n24)<=0.01)rawVal=n24/24.0;
     reference.Translation[j]+=rawVal;
    }
   }
   Equivalents[n]=reference;
  }
 }

 static int[] InvertIntRotation(int[] r){
  int det=r[0]*(r[4]*r[8]-r[5]*r[7])-r[1]*(r[3]*r[8]-r[5]*r[6])+r[2]*(r[3]*r[7]-r[4]*r[6]);
  if(Math.Abs(det)!=1)throw new Exception("Non-unimodular symmetry rotation");
  int s=det;
  return new[]{
   s*(r[4]*r[8]-r[5]*r[7]), s*(r[2]*r[7]-r[1]*r[8]), s*(r[1]*r[5]-r[2]*r[4]),
   s*(r[5]*r[6]-r[3]*r[8]), s*(r[0]*r[8]-r[2]*r[6]), s*(r[2]*r[3]-r[0]*r[5]),
   s*(r[3]*r[7]-r[4]*r[6]), s*(r[1]*r[6]-r[0]*r[7]), s*(r[0]*r[4]-r[1]*r[3])
  };
 }

 void ResolveRelativeSymmetry(AtomReference rA,AtomReference rB,int line,out int opIndex,out int s0,out int s1,out int s2){
  int[] invRa=InvertIntRotation(rA.Rotation);
  var relR=new int[9];
  for(int i=0;i<3;i++)for(int j=0;j<3;j++){
   int sum=0;for(int k=0;k<3;k++)sum+=invRa[i*3+k]*rB.Rotation[k*3+j];
   relR[i*3+j]=sum;
  }
  double dt0=rB.Translation[0]-rA.Translation[0],dt1=rB.Translation[1]-rA.Translation[1],dt2=rB.Translation[2]-rA.Translation[2];
  double relT0=invRa[0]*dt0+invRa[1]*dt1+invRa[2]*dt2;
  double relT1=invRa[3]*dt0+invRa[4]*dt1+invRa[5]*dt2;
  double relT2=invRa[6]*dt0+invRa[7]*dt1+invRa[8]*dt2;
  for(int oi=0;oi<Symmetry.Count;oi++){
   SymOp op=Symmetry[oi];
   bool sameR=true;
   for(int k=0;k<9;k++)if(op.R[k]!=relR[k]){sameR=false;break;}
   if(!sameR)continue;
   double d0=relT0-op.T[0]/24.0,d1=relT1-op.T[1]/24.0,d2=relT2-op.T[2]/24.0;
   int i0=(int)Math.Round(d0),i1=(int)Math.Round(d1),i2=(int)Math.Round(d2);
   if(Math.Abs(d0-i0)<1e-6&&Math.Abs(d1-i1)<1e-6&&Math.Abs(d2-i2)<1e-6){
    opIndex=oi;s0=i0;s1=i1;s2=i2;return;
   }
  }
  throw Error(line,"Relative EQIV transform is not a valid space-group symmetry operation");
 }

 List<int> SelectAtomsFlexible(string[] t,int pos,int line,bool defaultExcludeH,bool rangeExcludesH){
  var selected=new List<int>();
  if(pos>=t.Length){
   for(int a=0;a<Atoms.Count;a++)if(!defaultExcludeH||!IsHydrogen(a))selected.Add(a);
   return selected;
  }
  for(int i=pos;i<t.Length;i++){
   string token=t[i];
   if(token==">"||token=="<"){
    if(selected.Count==0||++i>=t.Length)throw Error(line,"Malformed atom range");
    int first=selected[selected.Count-1];
    int last=t[i].Equals("LAST",StringComparison.OrdinalIgnoreCase)?Atoms.Count-1:Label(t[i],line);
    int step=token==">"?1:-1;
    if((last-first)*step<0)throw Error(line,"Atom range direction conflicts with input order");
    for(int a=first+step;(a-last)*step<=0;a+=step){
     if(a==last&&!t[i].Equals("LAST",StringComparison.OrdinalIgnoreCase))selected.Add(a);
     else if(!rangeExcludesH||!IsHydrogen(a))selected.Add(a);
    }
    continue;
   }
   if(token.StartsWith("$",StringComparison.Ordinal)){
    string sel=token.Substring(1);
    if(sel=="*"){
     for(int a=0;a<Atoms.Count;a++)if(!IsHydrogen(a))selected.Add(a);
     continue;
    }
    var matches=new List<int>();
    for(int a=0;a<Atoms.Count;a++){
     string elName=Elements[Atoms[a].Element].Name;
     if(elName.Equals(sel,StringComparison.OrdinalIgnoreCase)||Absorption.Symbol(elName).Equals(sel,StringComparison.OrdinalIgnoreCase))
      matches.Add(a);
    }
    if(matches.Count==0)throw Error(line,"Unknown or empty SFAC selector "+token);
    selected.AddRange(matches);
   }else{
    selected.Add(Label(token,line));
   }
  }
  return selected.Distinct().ToList();
 }

 void ConvertAtomToAnisotropic(int ai,int line){
  Atom a=Atoms[ai];
  if(!a.Isotropic)return;
  if(a.UParent>=0||a.AfixFixedSofU)
   throw Error(line,"ANIS cannot convert constrained or riding-parent Uiso on "+a.Name);
  double u=a.Raw[4];
  if(u<=-.5||Math.Abs(u)>=5)
   throw new Exception("ANIS conversion of encoded/fixed Uiso is not supported; supply Uij explicitly");
  a.Isotropic=false;
  a.Raw[4]=a.Raw[5]=a.Raw[6]=u;
  a.Raw[7]=u*InverseMetric[5]/(Reciprocal[1]*Reciprocal[2]);
  a.Raw[8]=u*InverseMetric[4]/(Reciprocal[0]*Reciprocal[2]);
  a.Raw[9]=u*InverseMetric[3]/(Reciprocal[0]*Reciprocal[1]);
 }

 void ApplyAnisInstructions(List<Tuple<int,string[]>> anisLines){
  if(anisLines.Count==0)return;
  foreach(var row in anisLines){
   int line=row.Item1;string[] t=row.Item2;
   if(t.Length==1){
    for(int ai=0;ai<Atoms.Count;ai++){
     Atom a=Atoms[ai];
     if(a.Isotropic&&!IsHydrogen(ai)&&a.UParent<0&&!a.AfixFixedSofU)ConvertAtomToAnisotropic(ai,line);
    }
   }else{
    List<int> targets=SelectAtomsFlexible(t,1,line,true,true);
    for(int i=0;i<targets.Count;i++)ConvertAtomToAnisotropic(targets[i],line);
   }
  }
 }

 static bool CustomBondMatches(CustomBondEntry e,CustomBondEntry q){
  if(e.ExplicitSymmetry&&q.ExplicitSymmetry)
   return e.A==q.A&&e.B==q.B&&e.Op==q.Op&&e.S0==q.S0&&e.S1==q.S1&&e.S2==q.S2;
  if(!e.ExplicitSymmetry&&!q.ExplicitSymmetry)
   return (e.A==q.A&&e.B==q.B)||(e.A==q.B&&e.B==q.A);
  if(!e.ExplicitSymmetry&&q.ExplicitSymmetry)
   return q.Op==0&&((e.A==q.A&&e.B==q.B)||(e.A==q.B&&e.B==q.A));
  return e.Op==0&&((e.A==q.A&&e.B==q.B)||(e.A==q.B&&e.B==q.A));
 }

 void InitializeConnectivity(List<Tuple<int,string[]>> connLines){
  int na=Atoms.Count;
  ConnMaxBonds=new int[na];
  ConnRadius=new double[na];
  for(int i=0;i<na;i++){ConnMaxBonds[i]=12;ConnRadius[i]=-1.0;}
  bindEntries.Clear();
  freeEntries.Clear();
  boundParts.Clear();
  HasCustomConnectivity=connLines.Count>0;
  if(!HasCustomConnectivity)return;
  // Gather these before processing named BIND pairs, independent of order.
  var partRows=new HashSet<int>();
  foreach(var row in connLines){
   string[] t=row.Item2;
   int a,b;
   if(t.Length!=3||!t[0].Equals("BIND",StringComparison.OrdinalIgnoreCase)||
      !int.TryParse(t[1],NumberStyles.Integer,CI,out a)||!int.TryParse(t[2],NumberStyles.Integer,CI,out b))continue;
   if(a!=0&&a!=int.MinValue&&a==-b&&!Atoms.Any(x=>x.Part==a||x.Part==b)){
    partRows.Add(row.Item1);
    Notices.Add("WARNING: BIND "+a+" "+b+" has no atoms in either PART. No possible connections. Original instruction retained.");
    continue;
   }
   if(a==0||b==0||a==b||!Atoms.Any(x=>x.Part==a)||!Atoms.Any(x=>x.Part==b))
    throw Error(row.Item1,"Numeric BIND requires two distinct existing nonzero PART numbers");
   boundParts.Add(PartPairKey(a,b));
   partRows.Add(row.Item1);
   Notices.Add("BIND "+a+" "+b+": normal connectivity enabled between the two PARTs.");
  }
  foreach(var row in connLines){
   int line=row.Item1;string[] t=row.Item2;string key=t[0].ToUpperInvariant();
   if(partRows.Contains(line))continue;
   if(key=="CONN"){
    if(t.Length<2)throw Error(line,"CONN needs max_bonds [radius] [atoms]");
    int bmax;
    if(!int.TryParse(t[1],NumberStyles.Integer,CI,out bmax)||bmax<0||bmax>100)
     throw Error(line,"CONN max_bonds must be an integer in 0..100");
    int pos=2;double customR=-1.0,numVal;
    if(pos<t.Length&&double.TryParse(t[pos],NumberStyles.Float,CI,out numVal)){
     customR=Number(t[pos++]);
     if(customR<0||customR>10.0)throw Error(line,"CONN radius must be between 0 and 10 A");
    }
    List<int> selected=SelectAtomsFlexible(t,pos,line,true,true);
    for(int i=0;i<selected.Count;i++){
     int a=selected[i];
     ConnMaxBonds[a]=bmax;
     if(customR>0)ConnRadius[a]=customR;
     else if(customR==0)ConnRadius[a]=-1.0;
    }
   }else if(key=="BIND"||key=="FREE"){
    if(t.Length<3||(t.Length-1)%2!=0)throw Error(line,key+" needs one or more atom pairs");
    bool isBind=(key=="BIND");
    for(int pos=1;pos<t.Length;pos+=2){
     AtomReference rA=Reference(t[pos],line,Equivalents);
     AtomReference rB=Reference(t[pos+1],line,Equivalents);
     bool expSym=rA.Explicit||rB.Explicit;
     if(isBind&&rA.Key==rB.Key)throw Error(line,"BIND cannot connect an atom image to itself");
     if(isBind&&!PartsCompatible(rA.Atom,rB.Atom)){
      Notices.Add("WARNING: BIND "+t[pos]+" "+t[pos+1]+" retained but inactive between incompatible PARTs. Use numeric BIND to allow cross-component connectivity.");
      continue;
     }
     int op=0,s0=0,s1=0,s2=0;
     if(expSym){
      if(Atoms[rA.Atom].Part<0||Atoms[rB.Atom].Part<0){
       ResolveRelativeSymmetry(rA,rB,line,out op,out s0,out s1,out s2);
       if(isBind&&!(op==0&&s0==0&&s1==0&&s2==0))
        Notices.Add("Explicit BIND "+t[pos]+" "+t[pos+1]+": only this specified image and its inverse are enabled for negative PART.");
      }else{
       ResolveRelativeSymmetry(rA,rB,line,out op,out s0,out s1,out s2);
      }
      if(rA.Atom==rB.Atom&&op==0&&s0==0&&s1==0&&s2==0)
       throw Error(line,key+" cannot connect or free an atom image with itself");
     }
     var entry=new CustomBondEntry{A=rA.Atom,B=rB.Atom,Op=op,S0=s0,S1=s1,S2=s2,ExplicitSymmetry=expSym,Line=line};
     CustomBondEntry invEntry=entry;
     if(expSym){
      SymBondKey inv=InverseSymBondKey(rA.Atom,rB.Atom,op,s0,s1,s2);
      invEntry=new CustomBondEntry{A=inv.A,B=inv.B,Op=inv.Op,S0=inv.S0,S1=inv.S1,S2=inv.S2,ExplicitSymmetry=true,Line=line};
     }
     if(isBind){
      freeEntries.RemoveAll(e=>CustomBondMatches(e,entry)||(expSym&&CustomBondMatches(e,invEntry)));
      if(!bindEntries.Any(e=>CustomBondMatches(e,entry)))bindEntries.Add(entry);
      if(expSym&&!bindEntries.Any(e=>CustomBondMatches(e,invEntry)))bindEntries.Add(invEntry);
     }else{
      bindEntries.RemoveAll(e=>CustomBondMatches(e,entry)||(expSym&&CustomBondMatches(e,invEntry)));
      if(!freeEntries.Any(e=>CustomBondMatches(e,entry)))freeEntries.Add(entry);
      if(expSym&&!freeEntries.Any(e=>CustomBondMatches(e,invEntry)))freeEntries.Add(invEntry);
     }
    }
   }
  }
 }

 internal bool IsBondFreed(int a,int b,int op,int s0,int s1,int s2){
  if(!HasCustomConnectivity||freeEntries.Count==0)return false;
  for(int i=0;i<freeEntries.Count;i++){
   CustomBondEntry e=freeEntries[i];
   if(e.ExplicitSymmetry){
    if(e.A==a&&e.B==b&&e.Op==op&&e.S0==s0&&e.S1==s1&&e.S2==s2)return true;
   }else{
    if(e.A==e.B){
     if(a==e.A&&b==e.A)return true;
    }else if(op==0&&((e.A==a&&e.B==b)||(e.A==b&&e.B==a))){
     return true;
    }
   }
  }
  return false;
 }

 internal void ResolveImplicitBindShift(int a,int b,double[] p,out int s0,out int s1,out int s2,out double f0,out double f1,out double f2){
  double dx=p[b*10]-p[a*10],dy=p[b*10+1]-p[a*10+1],dz=p[b*10+2]-p[a*10+2];
  if(Atoms[a].Part<0||Atoms[b].Part<0){
   s0=0;s1=0;s2=0;f0=dx;f1=dy;f2=dz;return;
  }
  int i0=-(int)Math.Round(dx),i1=-(int)Math.Round(dy),i2=-(int)Math.Round(dz);
  double best=double.PositiveInfinity;
  int bs0=i0,bs1=i1,bs2=i2;
  for(int x=-1;x<=1;x++)for(int y=-1;y<=1;y++)for(int z=-1;z<=1;z++){
   int t0=i0+x,t1=i1+y,t2=i2+z;
   double d2=Quadratic(Metric,dx+t0,dy+t1,dz+t2);
   if(d2<best){best=d2;bs0=t0;bs1=t1;bs2=t2;}
  }
  s0=bs0;s1=bs1;s2=bs2;
  f0=dx+bs0;f1=dy+bs1;f2=dz+bs2;
 }

 internal IList<CustomBondEntry> BindEntries {get{return bindEntries;}}

 internal List<ResolvedBond>[] BuildBondGraph(double[] p,bool includeHydrogens,bool useAdpRadii){
  if(p==null)p=Packed();
  int na=Atoms.Count,ns=Symmetry.Count;
  var result=new List<ResolvedBond>[na];
  var isH=new bool[na];
  var radii=new double[na];
  var validR=new bool[na];
  double[] o=Orthogonal();
  double o0=o[0],o1=o[1],o2=o[2],o3=o[3],o4=o[4],o5=o[5];
  for(int i=0;i<na;i++){
   result[i]=new List<ResolvedBond>(6);
   isH[i]=Absorption.Symbol(Elements[Atoms[i].Element].Name).Equals("H",StringComparison.OrdinalIgnoreCase);
   if(isH[i]&&!includeHydrogens)continue;
   if(HasCustomConnectivity&&ConnRadius[i]>0){
    radii[i]=ConnRadius[i];validR[i]=true;continue;
   }
   double sfacRadius=Elements[Atoms[i].Element].ExplicitRadius;
   if(sfacRadius>0){radii[i]=sfacRadius;validR[i]=true;continue;}
   string elName=Elements[Atoms[i].Element].Name;
   string sym=Absorption.Symbol(elName);
   if(useAdpRadii){
    if(AdpRadii.TryGetValue(elName,out radii[i])||AdpRadii.TryGetValue(sym,out radii[i]))validR[i]=true;
    else if(!isH[i])throw new Exception("No validated ADP connectivity radius for "+Atoms[i].Name);
   }else{
    if(isH[i]){radii[i]=0.31;validR[i]=true;}
    else if(Radii.TryGetValue(sym,out radii[i]))validR[i]=true;
   }
  }
  double margin=useAdpRadii?0.50:0.35;
  double minD2=useAdpRadii?0.01:0.04;
  var activeList=new List<int>(na);
  for(int i=0;i<na;i++){
   if(validR[i]&&(HasCustomConnectivity?ConnMaxBonds[i]:12)>0)activeList.Add(i);
  }
  int[] activeAtoms=activeList.ToArray();
  int nAct=activeAtoms.Length;
  double rec0=Reciprocal[0],rec1=Reciprocal[1],rec2=Reciprocal[2];
  for(int ai=0;ai<nAct;ai++){
   int i=activeAtoms[ai];
   int bmax=HasCustomConnectivity?ConnMaxBonds[i]:12;
   double pi0=p[i*10],pi1=p[i*10+1],pi2=p[i*10+2],ri=radii[i];
   int rpi=Atoms[i].RidingParent;
   int iPart=Atoms[i].Part;
   bool iIsH=isH[i];
   List<ResolvedBond> list=result[i];
   for(int aj=0;aj<nAct;aj++){
    int j=activeAtoms[aj];
    if(!PartsCompatible(i,j))continue;
    int rpj=Atoms[j].RidingParent;
    if((rpi>=0&&rpi!=j)||(rpj>=0&&rpj!=i))continue;
    if(iIsH&&isH[j])continue;
    double cutoff=ri+radii[j]+margin,cut2=cutoff*cutoff;
    double pj0=p[j*10],pj1=p[j*10+1],pj2=p[j*10+2];
    if(iPart<0||Atoms[j].Part<0){
     if(i!=j&&!IsBondFreed(i,j,0,0,0,0)){
      double v0=pj0-pi0,v1=pj1-pi1,v2=pj2-pi2,d2v=Quadratic(Metric,v0,v1,v2);
      if(d2v>=minD2&&d2v<cut2){
       double cx=o0*v0+o1*v1+o2*v2,cy=o3*v1+o4*v2,cz=o5*v2;
       list.Add(new ResolvedBond{Atom=j,Op=0,S0=0,S1=0,S2=0,Direct=true,F0=v0,F1=v1,F2=v2,Cx=cx,Cy=cy,Cz=cz,Length=Math.Sqrt(d2v)});
      }
     }
     continue;
    }
    int startCount=list.Count;
    double span0=cutoff*rec0+1e-8,span1=cutoff*rec1+1e-8,span2=cutoff*rec2+1e-8;
    for(int oi=0;oi<ns;oi++){
     SymOp op=Symmetry[oi];int[] r=op.R,tr=op.T;
     double d0=(r[0]*pj0+r[1]*pj1+r[2]*pj2+tr[0]/24.0)-pi0;
     int lx=(int)Math.Ceiling(-d0-span0),ux=(int)Math.Floor(-d0+span0);
     if(lx>ux)continue;
     double d1=(r[3]*pj0+r[4]*pj1+r[5]*pj2+tr[1]/24.0)-pi1;
     int ly=(int)Math.Ceiling(-d1-span1),uy=(int)Math.Floor(-d1+span1);
     if(ly>uy)continue;
     double d2=(r[6]*pj0+r[7]*pj1+r[8]*pj2+tr[2]/24.0)-pi2;
     int lz=(int)Math.Ceiling(-d2-span2),uz=(int)Math.Floor(-d2+span2);
     if(lz>uz)continue;
     bool idOp=op.IsIdentityRotation&&tr[0]==0&&tr[1]==0&&tr[2]==0;
     for(int x=lx;x<=ux;x++)for(int y=ly;y<=uy;y++)for(int z=lz;z<=uz;z++){
      if(IsBondFreed(i,j,oi,x,y,z))continue;
      double v0=d0+x,v1=d1+y,v2=d2+z;
      double d2v=Quadratic(Metric,v0,v1,v2);
      if(d2v<minD2||d2v>=cut2)continue;
      bool dup=false;
      for(int k=startCount;k<list.Count;k++){
       ResolvedBond bl=list[k];
       if(Math.Abs(bl.F0-v0)<1e-7&&Math.Abs(bl.F1-v1)<1e-7&&Math.Abs(bl.F2-v2)<1e-7){dup=true;break;}
      }
      if(dup)continue;
      double cx=o0*v0+o1*v1+o2*v2,cy=o3*v1+o4*v2,cz=o5*v2;
      list.Add(new ResolvedBond{Atom=j,Op=oi,S0=x,S1=y,S2=z,Direct=idOp&&x==0&&y==0&&z==0,F0=v0,F1=v1,F2=v2,Cx=cx,Cy=cy,Cz=cz,Length=Math.Sqrt(d2v)});
     }
    }
   }
   if(list.Count>bmax){
    list.Sort((a,b)=>a.Length.CompareTo(b.Length));
    list.RemoveRange(bmax,list.Count-bmax);
   }
  }
  if(HasCustomConnectivity){
   // Enforce symmetric survival under per-atom CONN bmax truncation
   var kept=new HashSet<SymBondKey>();
   for(int i=0;i<na;i++){
    List<ResolvedBond> li=result[i];
    for(int k=0;k<li.Count;k++)kept.Add(new SymBondKey(i,li[k].Atom,li[k].Op,li[k].S0,li[k].S1,li[k].S2));
   }
   for(int i=0;i<na;i++){
    result[i].RemoveAll(b=>{
     SymBondKey inverse=InverseSymBondKey(i,b.Atom,b.Op,b.S0,b.S1,b.S2);
     if(kept.Contains(inverse))return false;
     // At a special site different operations can describe one endpoint.
     // The reverse list has already deduplicated these by displacement.
     // Match its actual displacement, not just the surviving operator ID.
     int[] r=Symmetry[inverse.Op].R;
     double u=-(r[0]*b.F0+r[1]*b.F1+r[2]*b.F2);
     double v=-(r[3]*b.F0+r[4]*b.F1+r[5]*b.F2);
     double w=-(r[6]*b.F0+r[7]*b.F1+r[8]*b.F2);
     return !result[b.Atom].Any(q=>q.Atom==i&&Math.Abs(q.F0-u)<1e-7&&Math.Abs(q.F1-v)<1e-7&&Math.Abs(q.F2-w)<1e-7);
    });
   }
   // Add explicit BIND entries
   for(int bi=0;bi<bindEntries.Count;bi++){
    CustomBondEntry be=bindEntries[bi];
    if(!includeHydrogens&&(isH[be.A]||isH[be.B]))continue;
    if(be.ExplicitSymmetry){
     AddForcedBond(result,be.A,be.B,be.Op,be.S0,be.S1,be.S2,p,o);
    }else{
     int s0,s1,s2;double f0,f1,f2;
     ResolveImplicitBindShift(be.A,be.B,p,out s0,out s1,out s2,out f0,out f1,out f2);
     AddForcedBond(result,be.A,be.B,0,s0,s1,s2,p,o);
     AddForcedBond(result,be.B,be.A,0,-s0,-s1,-s2,p,o);
    }
   }
  }
  return result;
 }

 void AddForcedBond(List<ResolvedBond>[] graph,int a,int b,int opIdx,int s0,int s1,int s2,double[] p,double[] o){
  List<ResolvedBond> list=graph[a];
  SymOp op=Symmetry[opIdx];int[] r=op.R,tr=op.T;
  double bx=p[b*10],by=p[b*10+1],bz=p[b*10+2];
  double f0=(r[0]*bx+r[1]*by+r[2]*bz+tr[0]/24.0+s0)-p[a*10];
  double f1=(r[3]*bx+r[4]*by+r[5]*bz+tr[1]/24.0+s1)-p[a*10+1];
  double f2=(r[6]*bx+r[7]*by+r[8]*bz+tr[2]/24.0+s2)-p[a*10+2];
  for(int i=0;i<list.Count;i++){
   ResolvedBond ex=list[i];
   if(ex.Atom==b&&Math.Abs(ex.F0-f0)<1e-6&&Math.Abs(ex.F1-f1)<1e-6&&Math.Abs(ex.F2-f2)<1e-6){
    ex.Forced=true;return;
   }
  }
  double cx=o[0]*f0+o[1]*f1+o[2]*f2,cy=o[3]*f1+o[4]*f2,cz=o[5]*f2;
  double len=Math.Sqrt(cx*cx+cy*cy+cz*cz);
  if(len<1e-8)throw new Exception("Zero-length BIND bond between "+Atoms[a].Name+" and "+Atoms[b].Name);
  bool idOp=op.IsIdentityRotation&&tr[0]==0&&tr[1]==0&&tr[2]==0;
  list.Add(new ResolvedBond{Atom=b,Op=opIdx,S0=s0,S1=s1,S2=s2,Direct=idOp&&s0==0&&s1==0&&s2==0,Forced=true,F0=f0,F1=f1,F2=f2,Cx=cx,Cy=cy,Cz=cz,Length=len});
 }
}
}
