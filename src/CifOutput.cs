using System;
using System.IO;
using System.Linq;
using System.Text;
using System.Text.RegularExpressions;
using System.Collections.Generic;

namespace XtalRefine {
// CIF 1.1 / coreCIF output. Unknown experimental quantities remain '?'.
public sealed class CifOutput {
 readonly Model m;readonly Refiner r;readonly StringBuilder b=new StringBuilder(65536);
 readonly double[] p;readonly DependencyMap dependencies;readonly int n;
 readonly SparseAccumulator gradAcc;readonly int[] invSymOp;
 readonly CellUncertainty cellErrors;
 List<Site>[] cachedNeighbours;
 static readonly string[] Symbols=("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og").Split(' ');
 static readonly Dictionary<string,double> Weights=new Dictionary<string,double>(StringComparer.OrdinalIgnoreCase){{"D",2.014101778},{"H",1.008},{"He",4.002602},{"Li",6.94},{"Be",9.0121831},{"B",10.81},{"C",12.011},{"N",14.007},{"O",15.999},{"F",18.998403163},{"Ne",20.1797},{"Na",22.98976928},{"Mg",24.305},{"Al",26.9815385},{"Si",28.085},{"P",30.973761998},{"S",32.06},{"Cl",35.45},{"Ar",39.948},{"K",39.0983},{"Ca",40.078},{"Sc",44.955908},{"Ti",47.867},{"V",50.9415},{"Cr",51.9961},{"Mn",54.938044},{"Fe",55.845},{"Co",58.933194},{"Ni",58.6934},{"Cu",63.546},{"Zn",65.38},{"Ga",69.723},{"Ge",72.630},{"As",74.921595},{"Se",78.971},{"Br",79.904},{"Kr",83.798},{"Rb",85.4678},{"Sr",87.62},{"Y",88.90584},{"Zr",91.224},{"Nb",92.90637},{"Mo",95.95},{"Tc",98.0},{"Ru",101.07},{"Rh",102.90550},{"Pd",106.42},{"Ag",107.8682},{"Cd",112.414},{"In",114.818},{"Sn",118.710},{"Sb",121.760},{"Te",127.60},{"I",126.90447},{"Xe",131.293},{"Cs",132.90545196},{"Ba",137.327},{"La",138.90547},{"Ce",140.116},{"Pr",140.90766},{"Nd",144.242},{"Pm",145.0},{"Sm",150.36},{"Eu",151.964},{"Gd",157.25},{"Tb",158.92535},{"Dy",162.500},{"Ho",164.93033},{"Er",167.259},{"Tm",168.93422},{"Yb",173.045},{"Lu",174.9668},{"Hf",178.49},{"Ta",180.94788},{"W",183.84},{"Re",186.207},{"Os",190.23},{"Ir",192.217},{"Pt",195.084},{"Au",196.966569},{"Hg",200.592},{"Tl",204.38},{"Pb",207.2},{"Bi",208.98040},{"Po",209.0},{"At",210.0},{"Rn",222.0},{"Fr",223.0},{"Ra",226.0},{"Ac",227.0},{"Th",232.0377},{"Pa",231.03588},{"U",238.02891},{"Np",237.0},{"Pu",244.0},{"Am",243.0},{"Cm",247.0},{"Bk",247.0},{"Cf",251.0}};
 CifOutput(Model model,Refiner refiner){
  m=model;r=refiner;p=m.Packed();dependencies=m.Dependencies();n=m.Parameters.Count;
  cellErrors=CellUncertainty.FromModel(m);
  gradAcc=new SparseAccumulator(n);
  invSymOp=new int[m.Symmetry.Count];
  string idKey=SymOp.Identity.Key;
  for(int i=0;i<m.Symmetry.Count;i++){
   int inv=-1;SymOp op=m.Symmetry[i];
   for(int j=0;j<m.Symmetry.Count;j++)if(op.Compose(m.Symmetry[j]).Key==idKey){inv=j;break;}
   invSymOp[i]=inv;
  }
 }
 static string Ascii(string s){
  if(string.IsNullOrEmpty(s))return "";
  bool clean=true;
  for(int i=0;i<s.Length;i++){char c=s[i];if(!((c>=32&&c<=126)||c=='\n'||c=='\t'||c=='\r')){clean=false;break;}}
  if(clean)return s;
  var a=new StringBuilder(s.Length+16);
  foreach(char c in s){if(c>=32&&c<=126||c=='\n'||c=='\t'||c=='\r')a.Append(c);else a.Append("\\u"+((int)c).ToString("X4"));}
  return a.ToString();
 }
 public static string Quote(string text){
  text=Ascii(text).Replace("\r","");
  if(!text.Contains("\n")&&!text.Contains("'")&&text.Length<120)return "'"+text+"'";
  if(!text.Contains("\n")&&!text.Contains("\"")&&text.Length<120)return "\""+text+"\"";
  int pos=0,len=text.Length;
  while(pos<=len){
   int nl=text.IndexOf('\n',pos);int end=nl<0?len:nl;
   if(end>pos&&text[pos]==';')throw new Exception("Cannot encode a leading semicolon in a CIF 1.1 text field");
   if(end-pos>2048)throw new Exception("CIF text field has a line longer than the CIF 1.1 limit of 2048 characters");
   if(nl<0)break;pos=nl+1;
  }
  return "\n;\n"+text.TrimEnd('\n')+"\n;";
 }
 void Tag(string key,string value){b.AppendLine(key+" "+value);}
 static string WrappedText(string value){var lines=new List<string>();foreach(string line in Ascii(value).Replace("\r","").Split('\n')){string rest=line;while(rest.Length>76){int space=rest.LastIndexOf(' ',76);if(space<1)break;lines.Add(rest.Substring(0,space));rest=rest.Substring(space+1);}lines.Add(rest);}return string.Join("\n",lines);}
 void Text(string key,string value){value=Ascii(value).Replace("\r","");if(key.Length+value.Length+3>120||value.Contains("\n"))value=WrappedText(value);Tag(key,Quote(value));}
 void FileText(string key,string value){Tag(key,Quote(value));}
 void Row(IEnumerable<string> values){var line=new StringBuilder();foreach(string value in values){if(value.StartsWith("\n;\n",StringComparison.Ordinal)){if(line.Length>0){b.AppendLine(line.ToString());line.Clear();}b.AppendLine(value.Substring(1));}else {if(line.Length>0&&line.Length+value.Length+1>78){b.AppendLine(line.ToString());line.Clear();}if(line.Length>0)line.Append(' ');line.Append(value);}}if(line.Length>0)b.AppendLine(line.ToString());}
 static string Num(double v){return double.IsNaN(v)||double.IsInfinity(v)?"?":v.ToString("G12",Model.CI);}
 public static string WithSu(double value,double su){if(double.IsNaN(value)||double.IsInfinity(value))return "?";if(!(su>1e-12)||double.IsInfinity(su))return Num(value);int decimals=Math.Max(0,Math.Min(12,1-(int)Math.Floor(Math.Log10(su))));double factor=Math.Pow(10,decimals),unc=Math.Round(su*factor,MidpointRounding.AwayFromZero);if(unc==0)return Num(value);return value.ToString("F"+decimals,Model.CI)+"("+unc.ToString("F0",Model.CI)+")";}
 static readonly HashSet<string> SymbolSet=new HashSet<string>(Symbols,StringComparer.Ordinal);
 static string Symbol(string name){
  if(name=="Hiso")return "H";
  if(string.IsNullOrEmpty(name))return name;
  if(name.Length>=2&&name[0]>='A'&&name[0]<='Z'&&name[1]>='a'&&name[1]<='z'){string two=name.Substring(0,2);if(SymbolSet.Contains(two))return two;}
  if(name[0]>='A'&&name[0]<='Z'){string one=name.Substring(0,1);if(SymbolSet.Contains(one))return one;}
  return name;
 }
 string[] Record(string key){
  int klen=key.Length;
  for(int i=0;i<m.Records.Count;i++){
   Record rec=m.Records[i];if(rec.Atom!=null)continue;
   string txt=rec.Text;
   if(txt.Length>klen&&txt.StartsWith(key,StringComparison.OrdinalIgnoreCase)&&txt[klen]<=' '){
    return txt.Trim().Split((char[])null,StringSplitOptions.RemoveEmptyEntries);
   }
  }
  return null;
 }
 static double Parse(string[] a,int index,double fallback=double.NaN){double value;return a!=null&&index<a.Length&&double.TryParse(a[index],System.Globalization.NumberStyles.Float,Model.CI,out value)&&!double.IsNaN(value)&&!double.IsInfinity(value)?value:fallback;}
 static double Volume(double[] cell){double ca=Math.Cos(cell[4]*Math.PI/180),cb=Math.Cos(cell[5]*Math.PI/180),cg=Math.Cos(cell[6]*Math.PI/180);return cell[1]*cell[2]*cell[3]*Math.Sqrt(1+2*ca*cb*cg-ca*ca-cb*cb-cg*cg);}
 double SparseUncertainty(){
  int[] idx;double[] val;gradAcc.Extract(out idx,out val);
  if(r.Covariance==null)return double.NaN;
  double variance=0;int k=idx.Length;
  for(int i=0;i<k;i++){
   int row=idx[i]*n;double vi=val[i];
   for(int j=0;j<k;j++)variance+=vi*r.Covariance[row+idx[j]]*val[j];
  }
  return Math.Sqrt(Math.Max(0,variance));
 }
 double SlotSu(int slot){gradAcc.AddSlot(dependencies,slot,1);return SparseUncertainty();}
 double UeqSu(int atom){
  if(m.Atoms[atom].Isotropic)gradAcc.AddSlot(dependencies,atom*10+4,1);
  else{double[] eq=m.UeqCoefficients();for(int j=0;j<6;j++)gradAcc.AddSlot(dependencies,atom*10+4+j,eq[j]);}
  return SparseUncertainty();
 }
 public static string WeightingDetails(double a,double b){return string.Format(Model.CI,@"w=1/[\s^2^(Fo^2^)+({0:G6}P)^2^+{1:G6}P] where P=(Fo^2^+2Fc^2^)/3",a,b);}
 bool FormulaDetails(Dictionary<string,double> counts,bool unitValid,double cellZ,out Dictionary<string,double> maskedExcess){
  maskedExcess=null;
  var actual=new Dictionary<string,double>();for(int i=0;i<m.Atoms.Count;i++){string element=Symbol(m.Elements[m.Atoms[i].Element].Name);double old;actual.TryGetValue(element,out old);actual[element]=old+p[i*10+3]*m.Symmetry.Count;}
  var differences=new List<string>();
  bool canBeMaskedSolventExcess=m.HasAbIn&&unitValid;
  var excess=new Dictionary<string,double>(StringComparer.Ordinal);
  foreach(string key in counts.Keys.Union(actual.Keys).OrderBy(x=>x,StringComparer.Ordinal)){
   double stated,modeled;counts.TryGetValue(key,out stated);actual.TryGetValue(key,out modeled);
   double tol=Math.Max(.02,Math.Abs(stated)*1e-4);
   if(Math.Abs(stated-modeled)>tol){
    differences.Add(key+": input="+Num(stated)+", model="+Num(modeled));
    if(stated+tol<modeled)canBeMaskedSolventExcess=false;
    else if(stated-modeled>tol)excess[key]=stated-modeled;
   }
  }
  string maskNote="";
  if(m.HasAbIn){
   if(differences.Count==0){
    maskNote=" ABIN solvent mask active ("+(m.FabOrigin??"FAB")+"): input UNIT matches explicit host atom sites; masked disordered solvent scattering is excluded from _chemical_formula_sum and denoted '[+ solvent]' in _chemical_formula_moiety.";
   }else if(canBeMaskedSolventExcess&&excess.Count>0){
    maskedExcess=excess;
    string exStr=string.Join(", ",excess.Select(kv=>kv.Key+"+"+Num(kv.Value)));
    maskNote=" ABIN solvent mask active ("+(m.FabOrigin??"FAB")+"): input UNIT exceeds explicit host atom sites by ("+exStr+") per unit cell, representing masked solvent included in UNIT.";
   }
  }
  string details=(unitValid?"Formula, mass, F(000) and calculated density use the input UNIT unit-cell composition":"UNIT is absent or invalid; formula, mass, F(000) and calculated density use refined occupancies times full space-group multiplicity")+". Z is retained from ZERR ("+Num(cellZ)+"); formula_sum is the unit-cell composition divided by Z. Fractional formula atom counts are retained, without inventing a different chemical formula unit or Z. "+(differences.Count==0?"The input composition agrees with the refined atom-site composition within rounding tolerance.":(maskedExcess!=null?"Input UNIT includes additional masked-solvent stoichiometry above explicit host sites ("+string.Join("; ",differences)+").":"Composition discrepancy requiring review: "+string.Join("; ",differences)+". The input composition has not been silently rewritten."))+maskNote;
  Text("_xtalrefine_formula_details",details);
  return differences.Count==0||maskedExcess!=null;
 }
 struct PeriodicEdge { public int To,Dx,Dy,Dz; }
 struct Shift3 : IEquatable<Shift3> {
  public readonly int X,Y,Z;
  public Shift3(int x,int y,int z){X=x;Y=y;Z=z;}
  public bool Equals(Shift3 q){return X==q.X&&Y==q.Y&&Z==q.Z;}
  public override bool Equals(object o){return o is Shift3&&Equals((Shift3)o);}
  public override int GetHashCode(){unchecked{return ((X*397)^Y)*397^Z;}}
 }
 static string FormatMoietyCount(double v){
  double rInt=Math.Round(v);
  if(Math.Abs(v-rInt)<0.005){
   long k=(long)rInt;
   return k==1?"":k.ToString(Model.CI);
  }
  return Math.Round(v,2,MidpointRounding.AwayFromZero).ToString("0.##",Model.CI);
 }
 static string FormatSpeciesFormula(Dictionary<string,double> sp,out double nonHAtoms,out double spMass){
  nonHAtoms=0;spMass=0;
  bool hasC=false;double cVal;
  if(sp.TryGetValue("C",out cVal)&&cVal>1e-4)hasC=true;
  string[] keys=sp.Keys.Where(k=>sp[k]>1e-4).OrderBy(k=>hasC?(k=="C"?"0":k=="H"?"1":"2"+k):k,StringComparer.Ordinal).ToArray();
  var parts=new List<string>(keys.Length);
  for(int i=0;i<keys.Length;i++){
   string el=keys[i];double cnt=sp[el];
   if(el!="H")nonHAtoms+=cnt;
   double w;if(Weights.TryGetValue(el,out w))spMass+=cnt*w;
   parts.Add(el+FormatMoietyCount(cnt));
  }
  return string.Join(" ",parts);
 }
 sealed class MoietyBucket {
  public string Formula;public double CellUnits,NonHAtoms,Mass;
 }
 static string FormatMaskedExcessMoiety(Dictionary<string,double> maskedExcess,double cellZ){
  if(maskedExcess==null||maskedExcess.Count==0||!(cellZ>0))return "[+ solvent]";
  var perZ=new Dictionary<string,double>(maskedExcess.Count,StringComparer.Ordinal);
  foreach(var kv in maskedExcess)if(kv.Value>1e-4)perZ[kv.Key]=kv.Value/cellZ;
  if(perZ.Count==0)return "[+ solvent]";
  bool allInt=true;
  foreach(var kv in perZ)if(Math.Abs(kv.Value-Math.Round(kv.Value))>0.015){allInt=false;break;}
  double dummyNonH,dummyMass;
  if(allInt){
   var rounded=new Dictionary<string,double>(perZ.Count,StringComparer.Ordinal);
   foreach(var kv in perZ)rounded[kv.Key]=Math.Round(kv.Value);
   return FormatSpeciesFormula(rounded,out dummyNonH,out dummyMass);
  }
  int[] denoms={2,3,4,6,8};
  for(int di=0;di<denoms.Length;di++){
   int d=denoms[di];
   bool multInt=true;
   foreach(var kv in perZ){
    double v=kv.Value*d,rv=Math.Round(v);
    if(rv<1.0||Math.Abs(v-rv)>0.025){multInt=false;break;}
   }
   if(multInt){
    var scaled=new Dictionary<string,double>(perZ.Count,StringComparer.Ordinal);
    foreach(var kv in perZ)scaled[kv.Key]=Math.Round(kv.Value*d);
    string sp=FormatSpeciesFormula(scaled,out dummyNonH,out dummyMass);
    string cStr=Math.Round(1.0/d,3,MidpointRounding.AwayFromZero).ToString("0.###",Model.CI);
    return cStr+"("+sp+")";
   }
  }
  return FormatSpeciesFormula(perZ,out dummyNonH,out dummyMass);
 }
 string ComputeMoietyFormula(bool compositionConsistent,double cellZ,Dictionary<string,double> maskedExcess=null){
  if(!compositionConsistent||!(cellZ>0)||m.Atoms.Count==0)return "?";
  List<Site>[] neighbours=GetNeighbours();
  int na=m.Atoms.Count,ns=m.Symmetry.Count;
  var keyToOp=new Dictionary<string,int>(ns*2,StringComparer.Ordinal);
  for(int i=0;i<ns;i++)keyToOp[m.Symmetry[i].Key]=i;
  var opCompose=new int[ns,ns];
  for(int i=0;i<ns;i++)for(int j=0;j<ns;j++)opCompose[i,j]=keyToOp[m.Symmetry[i].Compose(m.Symmetry[j]).Key];
  var siteEl=new List<string>(na*ns);
  var siteUx=new List<double>(na*ns);
  var siteUy=new List<double>(na*ns);
  var siteUz=new List<double>(na*ns);
  var siteOcc=new List<double>(na*ns);
  var mapSite=new int[na,ns];
  var atomSites=new List<int>(ns);
  for(int a=0;a<na;a++){
   double occPart=p[a*10+3];
   if(occPart<=1e-6){for(int op=0;op<ns;op++)mapSite[a,op]=-1;continue;}
   string elSym=Symbol(m.Elements[m.Atoms[a].Element].Name);
   bool mergeSpecial=m.Atoms[a].Part>=0;
   double ax=p[a*10],ay=p[a*10+1],az=p[a*10+2];
   atomSites.Clear();
   for(int op=0;op<ns;op++){
    SymOp sOp=m.Symmetry[op];int[] rot=sOp.R,tr=sOp.T;
    double fx=rot[0]*ax+rot[1]*ay+rot[2]*az+tr[0]/24.0;
    double fy=rot[3]*ax+rot[4]*ay+rot[5]*az+tr[1]/24.0;
    double fz=rot[6]*ax+rot[7]*ay+rot[8]*az+tr[2]/24.0;
    double ux=fx-Math.Floor(fx);if(ux>=1.0-1e-7)ux=0.0;
    double uy=fy-Math.Floor(fy);if(uy>=1.0-1e-7)uy=0.0;
    double uz=fz-Math.Floor(fz);if(uz>=1.0-1e-7)uz=0.0;
    int found=-1;
    if(mergeSpecial){
     for(int k=0;k<atomSites.Count;k++){
      int uid=atomSites[k];
      double dx=ux-siteUx[uid];dx-=Math.Round(dx);
      double dy=uy-siteUy[uid];dy-=Math.Round(dy);
      double dz=uz-siteUz[uid];dz-=Math.Round(dz);
      if(Model.Quadratic(m.Metric,dx,dy,dz)<0.0025){found=uid;break;}
     }
    }
    if(found>=0){
     siteOcc[found]+=occPart;
     mapSite[a,op]=found;
    }else{
     int uid=siteOcc.Count;
     siteEl.Add(elSym);siteUx.Add(ux);siteUy.Add(uy);siteUz.Add(uz);siteOcc.Add(occPart);
     atomSites.Add(uid);
     mapSite[a,op]=uid;
    }
   }
  }
  int numSites=siteOcc.Count;
  if(numSites==0)return "?";
  var adj=new List<PeriodicEdge>[numSites];
  for(int u=0;u<numSites;u++)adj[u]=new List<PeriodicEdge>(4);
  for(int a=0;a<na;a++){
   List<Site> nb=neighbours[a];
   bool negA=m.Atoms[a].Part<0;
   for(int bi=0;bi<nb.Count;bi++){
    Site bond=nb[bi];int bAtom=bond.Atom;
    bool neg=negA||m.Atoms[bAtom].Part<0;
    double v0=bond.Vector[0],v1=bond.Vector[1],v2=bond.Vector[2];
    for(int gIdx=0;gIdx<ns;gIdx++){
     int u1=mapSite[a,gIdx];
     int u2=neg?mapSite[bAtom,gIdx]:mapSite[bAtom,opCompose[gIdx,bond.Op]];
     if(u1<0||u2<0)continue;
     int[] gr=m.Symmetry[gIdx].R;
     double gv0=gr[0]*v0+gr[1]*v1+gr[2]*v2;
     double gv1=gr[3]*v0+gr[4]*v1+gr[5]*v2;
     double gv2=gr[6]*v0+gr[7]*v1+gr[8]*v2;
     int dx=(int)Math.Round(siteUx[u1]+gv0-siteUx[u2]);
     int dy=(int)Math.Round(siteUy[u1]+gv1-siteUy[u2]);
     int dz=(int)Math.Round(siteUz[u1]+gv2-siteUz[u2]);
     if(u1==u2&&dx==0&&dy==0&&dz==0)continue;
     List<PeriodicEdge> lu1=adj[u1];bool dup1=false;
     for(int e=0;e<lu1.Count;e++){PeriodicEdge pe=lu1[e];if(pe.To==u2&&pe.Dx==dx&&pe.Dy==dy&&pe.Dz==dz){dup1=true;break;}}
     if(!dup1)lu1.Add(new PeriodicEdge{To=u2,Dx=dx,Dy=dy,Dz=dz});
     List<PeriodicEdge> lu2=adj[u2];bool dup2=false;
     for(int e=0;e<lu2.Count;e++){PeriodicEdge pe=lu2[e];if(pe.To==u1&&pe.Dx==-dx&&pe.Dy==-dy&&pe.Dz==-dz){dup2=true;break;}}
     if(!dup2)lu2.Add(new PeriodicEdge{To=u1,Dx=-dx,Dy=-dy,Dz=-dz});
    }
   }
  }
  var visited=new bool[numSites];
  var seenShift=new Shift3[numSites];
  var shiftAssigned=new bool[numSites];
  var queue=new Queue<int>(64);
  var buckets=new Dictionary<string,MoietyBucket>(StringComparer.Ordinal);
  var polyGroups=new Dictionary<string,Dictionary<string,double>>(StringComparer.Ordinal);
  for(int start=0;start<numSites;start++){
   if(visited[start])continue;
   var comp=new List<int>(32);
   bool isPolymeric=false;
   visited[start]=true;shiftAssigned[start]=true;seenShift[start]=new Shift3(0,0,0);
   queue.Enqueue(start);
   while(queue.Count>0){
    int u=queue.Dequeue();
    comp.Add(u);
    Shift3 su=seenShift[u];
    List<PeriodicEdge> edges=adj[u];
    for(int e=0;e<edges.Count;e++){
     PeriodicEdge pe=edges[e];
     int v=pe.To;
     var nextShift=new Shift3(su.X+pe.Dx,su.Y+pe.Dy,su.Z+pe.Dz);
     if(!visited[v]){
      visited[v]=true;shiftAssigned[v]=true;seenShift[v]=nextShift;
      queue.Enqueue(v);
     }else if(shiftAssigned[v]&&!seenShift[v].Equals(nextShift)){
      isPolymeric=true;
     }
    }
   }
   var rawCounts=new Dictionary<string,double>(StringComparer.Ordinal);
   double maxOcc=0;
   for(int i=0;i<comp.Count;i++){
    int u=comp[i];double occ=siteOcc[u];
    if(occ>maxOcc)maxOcc=occ;
    double old;rawCounts.TryGetValue(siteEl[u],out old);
    rawCounts[siteEl[u]]=old+occ;
   }
   if(isPolymeric){
    double totAtoms=0;
    foreach(var kv in rawCounts)if(kv.Value>1e-4)totAtoms+=kv.Value;
    if(totAtoms<=1e-6)continue;
    string polySig=string.Join("|",rawCounts.Where(kv=>kv.Value>1e-4).OrderBy(kv=>kv.Key,StringComparer.Ordinal).Select(kv=>kv.Key+":"+Math.Round(kv.Value/totAtoms,4).ToString("0.####",Model.CI)));
    Dictionary<string,double> acc;
    if(!polyGroups.TryGetValue(polySig,out acc)){
     acc=new Dictionary<string,double>(rawCounts.Count,StringComparer.Ordinal);
     polyGroups.Add(polySig,acc);
    }
    foreach(var kv in rawCounts){
     double prev;acc.TryGetValue(kv.Key,out prev);
     acc[kv.Key]=prev+kv.Value;
    }
    continue;
   }
   double alpha=1.0;
   var speciesCounts=rawCounts;
   if(maxOcc>1e-4&&maxOcc<0.98){
    bool uniform=true;
    for(int i=0;i<comp.Count;i++)if(Math.Abs(siteOcc[comp[i]]-maxOcc)>0.025){uniform=false;break;}
    if(uniform){
     bool allInt=true;
     foreach(var kv in rawCounts){
      double scaled=kv.Value/maxOcc,rInt=Math.Round(scaled);
      if(rInt<1.0||Math.Abs(scaled-rInt)>0.03){allInt=false;break;}
     }
     if(allInt){
      alpha=maxOcc;
      speciesCounts=new Dictionary<string,double>(rawCounts.Count,StringComparer.Ordinal);
      foreach(var kv in rawCounts)speciesCounts[kv.Key]=Math.Round(kv.Value/maxOcc);
     }
    }
   }
   double nonH,spMass;
   string spFormula=FormatSpeciesFormula(speciesCounts,out nonH,out spMass);
   if(spFormula.Length==0)continue;
   MoietyBucket bucket;
   if(!buckets.TryGetValue(spFormula,out bucket)){
    bucket=new MoietyBucket{Formula=spFormula,NonHAtoms=nonH,Mass=spMass};
    buckets.Add(spFormula,bucket);
   }
   bucket.CellUnits+=alpha;
  }
  foreach(var polyKv in polyGroups){
   Dictionary<string,double> totalPoly=polyKv.Value;
   var perZPoly=new Dictionary<string,double>(totalPoly.Count,StringComparer.Ordinal);
   foreach(var kv in totalPoly)perZPoly[kv.Key]=kv.Value/cellZ;
   double pNonH,pMass;
   string pFormula=FormatSpeciesFormula(perZPoly,out pNonH,out pMass);
   if(pFormula.Length==0)continue;
   MoietyBucket pBucket;
   if(!buckets.TryGetValue(pFormula,out pBucket)){
    pBucket=new MoietyBucket{Formula=pFormula,NonHAtoms=pNonH,Mass=pMass};
    buckets.Add(pFormula,pBucket);
   }
   pBucket.CellUnits+=cellZ;
  }
  if(buckets.Count==0)return "?";
  MoietyBucket[] sorted=buckets.Values
   .OrderByDescending(x=>Math.Round(x.NonHAtoms,2))
   .ThenByDescending(x=>Math.Round(x.Mass,2))
   .ThenBy(x=>x.Formula,StringComparer.Ordinal)
   .ToArray();
  var outParts=new List<string>(sorted.Length);
  for(int i=0;i<sorted.Length;i++){
   double coeff=sorted[i].CellUnits/cellZ;
   if(coeff<=1e-4)continue;
   if(Math.Abs(coeff-1.0)<0.005){
    outParts.Add(sorted[i].Formula);
   }else{
    double rInt=Math.Round(coeff);
    string cStr=Math.Abs(coeff-rInt)<0.005?((long)rInt).ToString(Model.CI):Math.Round(coeff,3,MidpointRounding.AwayFromZero).ToString("0.###",Model.CI);
    outParts.Add(cStr+"("+sorted[i].Formula+")");
   }
  }
  if(outParts.Count==0)return "?";
  string baseMoiety=string.Join(", ",outParts);
  if(m.HasAbIn){
   if(maskedExcess!=null&&maskedExcess.Count>0){
    string maskPart=FormatMaskedExcessMoiety(maskedExcess,cellZ);
    if(!string.IsNullOrEmpty(maskPart))return baseMoiety+", "+maskPart;
   }
   return baseMoiety+" [+ solvent]";
  }
  return baseMoiety;
 }
 void CollectionStatistics(){
  CifReflectionStatistics s=r.cifStatsPrewarmTask==null?CifReflectionStatistics.Calculate(m):r.cifStatsPrewarmTask.GetAwaiter().GetResult();Tag("_diffrn_reflns_number",s.Number.ToString(Model.CI));
  Func<double,string> theta=s2=>s2>0&&m.Cell[0]*Math.Sqrt(s2)<=1+1e-12?Num(Math.Asin(Math.Min(1,m.Cell[0]*Math.Sqrt(s2)))*180/Math.PI):"?";
  Tag("_diffrn_reflns_theta_min",theta(s.MinS2));Tag("_diffrn_reflns_theta_max",theta(s.MaxS2));Tag("_diffrn_reflns_theta_full",theta(s.FullS2));
  if(s.Limits!=null)for(int j=0;j<3;j++){Tag("_diffrn_reflns_limit_"+"hkl"[j]+"_min",s.Limits[j*2].ToString(Model.CI));Tag("_diffrn_reflns_limit_"+"hkl"[j]+"_max",s.Limits[j*2+1].ToString(Model.CI));}
  Tag("_diffrn_reflns_av_unetI/netI",Num(s.RSigma));Tag("_diffrn_reflns_av_R_equivalents",Num(s.REquivalents));Tag("_diffrn_measured_fraction_theta_max",Num(s.LaueMax));Tag("_diffrn_measured_fraction_theta_full",Num(s.LaueFull));
  Tag("_diffrn_reflns_Laue_measured_fraction_max",Num(s.LaueMax));Tag("_diffrn_reflns_Laue_measured_fraction_full",Num(s.LaueFull));Tag("_diffrn_reflns_point_group_measured_fraction_max",Num(s.PointGroupMax));Tag("_diffrn_reflns_point_group_measured_fraction_full",Num(s.PointGroupFull));
  Text("_xtalrefine_diffraction_details",s.Details);
 }
 public static string SanitizeBlockName(string basename){
  string stem=Path.GetFileName(basename??"");
  if(stem.EndsWith(".phases",StringComparison.OrdinalIgnoreCase))stem=stem.Substring(0,stem.Length-7);
  else if(stem.EndsWith(".intensities",StringComparison.OrdinalIgnoreCase))stem=stem.Substring(0,stem.Length-12);
  string name=Regex.Replace(stem,@"[^A-Za-z0-9_-]","_");
  return name.Length==0?"xtalrefine":name;
 }
 public static double ComputeCellF000(Model m,double[] packed){
  if(m==null||m.Elements.Count==0)return 0.0;
  string[] unit=null;
  for(int i=0;i<m.Records.Count;i++){
   Record rec=m.Records[i];if(rec.Atom!=null)continue;
   string txt=rec.Text;
   if(txt.Length>4&&txt.StartsWith("UNIT",StringComparison.OrdinalIgnoreCase)&&txt[4]<=' '){
    unit=txt.Trim().Split((char[])null,StringSplitOptions.RemoveEmptyEntries);break;
   }
  }
  bool unitValid=unit!=null&&unit.Length==m.Elements.Count+1&&Enumerable.Range(0,m.Elements.Count).All(i=>Parse(unit,i+1,-1)>=0);
  double[] pArr=packed??(m.Atoms.Count>0?m.Packed():null);
  double electrons=0.0;
  for(int e=0;e<m.Elements.Count;e++){
   string symbol=Symbol(m.Elements[e].Name);
   int atomic=Array.IndexOf(Symbols,symbol=="D"?"H":symbol)+1;
   if(atomic<=0)continue;
   double count=unitValid?Parse(unit,e+1):0.0;
   if(!unitValid&&pArr!=null){
    for(int a=0;a<m.Atoms.Count;a++)if(m.Atoms[a].Element==e)count+=pArr[a*10+3]*m.Symmetry.Count;
   }
   Match ion=Regex.Match(m.Elements[e].Name,@"(\d*)([+-])$");
   double charge=ion.Success?(ion.Groups[1].Value.Length==0?1:double.Parse(ion.Groups[1].Value,Model.CI))*(ion.Groups[2].Value=="+"?1:-1):0;
   electrons+=count*(m.Elements[e].ExplicitFactor?m.Elements[e].C+m.Elements[e].A.Sum():atomic-charge);
  }
  if(m.NeutronProbe){
   double re=0,im=0;
   for(int i=0;i<m.Elements.Count;i++){
    Element t=m.Elements[i];
    double n=unitValid?Parse(unit,i+1):m.Atoms.Select((a,j)=>a.Element==i?pArr[j*10+3]*m.Symmetry.Count:0.0).Sum();
    re+=n*(t.C+t.Fp);im+=n*t.Fpp;
   }
   return Math.Sqrt(re*re+im*im);
  }
  return Math.Max(0.0,electrons);
 }
 void Header(string basename){b.AppendLine(@"#\#CIF_1.1");string name=SanitizeBlockName(basename);b.AppendLine("data_"+name);Text("_audit_creation_method","XtalRefine 0.14.0-beta.1");Text("_audit_creation_date",DateTime.UtcNow.ToString("yyyy-MM-dd",Model.CI));Text("_computing_structure_refinement","XtalRefine 0.14.0-beta.1");Text("_computing_publication_material","XtalRefine 0.14.0-beta.1");Tag("_chemical_name_common","?");
  b.AppendLine("loop_\n_audit_conform_dict_name\n_audit_conform_dict_version\n_audit_conform_dict_location\ncif_core.dic 2.4.5\n'https://www.iucr.org/__data/iucr/ftp/pub/cif_core_2.4.5.dic'");
  Tag("_diffrn_radiation_probe",m.NeutronProbe?"neutron":m.Elements.Any(e=>e.ExplicitFactor)?"?":"x-ray");
  foreach(string key in new[]{"_chemical_name_systematic","_chemical_absolute_configuration","_cell_measurement_reflns_used","_cell_measurement_theta_min","_cell_measurement_theta_max","_cell_measurement_temperature","_diffrn_radiation_monochromator","_diffrn_measurement_device_type","_diffrn_measurement_method","_diffrn_detector_area_resol_mean","_computing_data_collection","_computing_cell_refinement","_computing_data_reduction","_exptl_absorpt_correction_T_min","_exptl_absorpt_correction_T_max","_exptl_absorpt_process_details","_exptl_crystal_density_meas","_exptl_crystal_density_method","_publ_contact_author_name","_publ_contact_author_email","_publ_contact_author_address"})Tag(key,"?");
  if(!string.IsNullOrEmpty(m.HklComputingSolution))Text("_computing_structure_solution",m.HklComputingSolution);else Tag("_computing_structure_solution","?");
  b.AppendLine("# Input title: "+Ascii(m.Title??Path.GetFileName(basename)).Replace("\n"," "));
  string[] z=Record("ZERR");for(int i=1;i<=6;i++)Tag(i<=3?"_cell_length_"+"abc"[i-1]:"_cell_angle_"+new[]{"alpha","beta","gamma"}[i-4],WithSu(m.Cell[i],cellErrors.Su(i)));
  Tag("_cell_volume",WithSu(Volume(m.Cell),Math.Sqrt(cellErrors.Variance(Volume))));
  double cellZ=Parse(z,1);Tag("_cell_formula_units_Z",cellZ>0?Num(cellZ):"?");Tag("_diffrn_ambient_temperature",Num(Parse(Record("TEMP"),1)+273.15));Tag("_diffrn_radiation_wavelength",Num(m.Cell[0]));Tag("_diffrn_radiation_type",m.NeutronProbe?"neutron":AnomalousDispersion.CharacteristicRadiationType(m.Cell[0]));Text("_space_group_crystal_system",m.CrystalSystem);Text("_space_group_name_H-M_alt",m.SpaceGroupName);Text("_space_group_name_Hall",m.HallSymbol);Tag("_space_group_IT_number",m.SpaceGroupNumber.ToString(Model.CI));b.AppendLine("loop_\n_space_group_symop_id\n_space_group_symop_operation_xyz");for(int oi=0;oi<m.Symmetry.Count;oi++)b.AppendLine((oi+1)+" "+Quote(m.Symmetry[oi].Xyz));

  var counts=new Dictionary<string,double>();string[] unit=Record("UNIT");bool unitValid=unit!=null&&unit.Length==m.Elements.Count+1&&Enumerable.Range(0,m.Elements.Count).All(i=>Parse(unit,i+1, -1)>=0);for(int e=0;e<m.Elements.Count;e++){string element=Symbol(m.Elements[e].Name);double count=unitValid?Parse(unit,e+1):m.Atoms.Select((a,i)=>a.Element==e?p[i*10+3]*m.Symmetry.Count:0).Sum();double old;counts.TryGetValue(element,out old);counts[element]=old+count;}double mass=0,electrons=0;bool massKnown=true,zKnown=true;foreach(var kv in counts){double weight;if(!Weights.TryGetValue(kv.Key,out weight))massKnown=false;else mass+=kv.Value*weight;int atomic=Array.IndexOf(Symbols,kv.Key=="D"?"H":kv.Key)+1;if(atomic==0)zKnown=false;electrons+=kv.Value*atomic;}
  for(int e=0;e<m.Elements.Count;e++)if(m.Elements[e].ExplicitFactor){double standard;if(Weights.TryGetValue(Symbol(m.Elements[e].Name),out standard))mass+=(m.Elements[e].ExplicitMass-standard)*(unitValid?Parse(unit,e+1):m.Atoms.Select((a,i)=>a.Element==e?p[i*10+3]*m.Symmetry.Count:0).Sum());}
  electrons=0;for(int e=0;e<m.Elements.Count;e++){string symbol=Symbol(m.Elements[e].Name);int atomic=Array.IndexOf(Symbols,symbol=="D"?"H":symbol)+1;double count=unitValid?Parse(unit,e+1):m.Atoms.Select((a,i)=>a.Element==e?p[i*10+3]*m.Symmetry.Count:0).Sum();Match ion=Regex.Match(m.Elements[e].Name,@"(\d*)([+-])$");double charge=ion.Success?(ion.Groups[1].Value.Length==0?1:double.Parse(ion.Groups[1].Value,Model.CI))*(ion.Groups[2].Value=="+"?1:-1):0;electrons+=count*(atomic-charge);}string[] ordered=counts.Keys.OrderBy(x=>counts.ContainsKey("C")?(x=="C"?"0":x=="H"?"1":"2"+x):x,StringComparer.Ordinal).ToArray();string formula=string.Join(" ",ordered.Where(x=>counts[x]>1e-9).Select(x=>x+(Math.Abs(counts[x]/cellZ-1)<1e-8?"":(counts[x]/cellZ).ToString("G8",Model.CI))));if(cellZ>0)Text("_chemical_formula_sum",formula);else Tag("_chemical_formula_sum","?");Dictionary<string,double> maskedExcess;bool compConsistent=FormulaDetails(counts,unitValid,cellZ,out maskedExcess);string moiety=ComputeMoietyFormula(compConsistent,cellZ,maskedExcess);if(moiety!="?")Text("_chemical_formula_moiety",moiety);else Tag("_chemical_formula_moiety","?");Tag("_chemical_formula_weight",cellZ>0&&massKnown?Num(mass/cellZ):"?");Tag("_exptl_crystal_density_diffrn",massKnown?Num(mass*1.66053906660/Volume(m.Cell)):"?");Tag("_exptl_crystal_F_000",zKnown?Num(ComputeCellF000(m,p)):"?");AbsorptionResult absorption=Absorption.Calculate(m);Tag("_exptl_absorpt_coefficient_mu",Num(absorption.Mu));Text("_xtalrefine_absorption_details",absorption.Details);Tag("_exptl_absorpt_correction_type","?");Tag("_exptl_crystal_description","?");Tag("_exptl_crystal_colour","?");string[] size=Record("SIZE");double[] dimensions=new[]{Parse(size,1),Parse(size,2),Parse(size,3)};if(dimensions.All(x=>x>0)){Array.Sort(dimensions);Tag("_exptl_crystal_size_min",Num(dimensions[0]));Tag("_exptl_crystal_size_mid",Num(dimensions[1]));Tag("_exptl_crystal_size_max",Num(dimensions[2]));}else {Tag("_exptl_crystal_size_min","?");Tag("_exptl_crystal_size_mid","?");Tag("_exptl_crystal_size_max","?");}
 }
 string TwinRefinementSummary(){
  if(m.EqualInversionDomains)return "Inversion twin, both domain fractions fixed at 0.5 (TWIN without BASF).";
  if(m.UseMultiTwinPath){
   double[] w=m.GetTwinDomainWeights();
   var domStr=new string[w.Length];
   double dom0Su=double.NaN;
   if(r.Covariance!=null&&m.BasfParameterIndices!=null&&m.BasfParameterIndices.Length>0){
    double v0=0.0;
    for(int i=0;i<m.BasfParameterIndices.Length;i++){
     int pi=m.BasfParameterIndices[i];
     for(int j=0;j<m.BasfParameterIndices.Length;j++)v0+=r.Covariance[pi*n+m.BasfParameterIndices[j]];
    }
    dom0Su=Math.Sqrt(Math.Max(0.0,v0));
   }
   domStr[0]=WithSu(w[0],dom0Su);
   for(int i=1;i<w.Length;i++){
    int pIdx=m.BasfParameterIndices!=null&&i-1<m.BasfParameterIndices.Length?m.BasfParameterIndices[i-1]:-1;
    double bSu=(pIdx>=0&&r.StandardUncertainties!=null)?r.StandardUncertainties[pIdx]:double.NaN;
    domStr[i]=WithSu(w[i],bSu);
   }
   if(m.IsHklf5){
    if(m.FixedSeparateDomains)return "HKLF 5, non-overlapping observations with fixed equal domain fractions 1/"+m.TwinComponentCount+". No BASF was specified.";
    return "Refined as a "+m.TwinComponentCount.ToString(Model.CI)+"-component twin against HKLF 5 multi-domain reflection data; domain fractions: "+string.Join(", ",domStr)+".";
   }
   string matStr=m.TwinMatrix!=null?string.Join(" ",m.TwinMatrix.Select(v=>v.ToString("G6",Model.CI))):"";
   return "Refined as a "+m.TwinComponentCount.ToString(Model.CI)+"-component twin (TWIN matrix ["+matStr+"], N="+m.TwinN.ToString(Model.CI)+"); domain fractions: "+string.Join(", ",domStr)+".";
  }
  if(m.TwinExplicit&&m.FlackIndex>=0){
   double fv=m.Parameters[m.FlackIndex].Value;
   double fSu=r.StandardUncertainties!=null?r.StandardUncertainties[m.FlackIndex]:double.NaN;
   return "Refined as a 2-component inversion twin (TWIN -I); BASF = "+WithSu(fv,fSu)+".";
  }
  return null;
 }
 void Statistics(){
  Stats s=r.FinalStats;
  int restRank=r.Uncertainty!=null?r.Uncertainty.RestraintRank:m.RestraintCount;
  if(r.Uncertainty!=null){LaueUncertaintyInfo u=r.Uncertainty;
   Tag("_xtalrefine_requested_cycles",u.RequestedCycles.ToString(Model.CI));
   Tag("_xtalrefine_accepted_cycles",u.AcceptedCycles.ToString(Model.CI));
   if(u.RequestedCycles==0){
    if(u.PreviousRefinementStatus!=null)Text("_xtalrefine_previous_refinement_status",u.PreviousRefinementStatus);
    else Tag("_xtalrefine_previous_refinement_status","?");
   }
   Text("_xtalrefine_termination_reason",u.Termination);Text("_xtalrefine_covariance_valid",r.Covariance==null?"no":"yes");
   Tag("_xtalrefine_penalty_excluded_from_variance",Num(u.ExcludedPenalty));Tag("_xtalrefine_su_active_observations",u.ObservationCount.ToString(Model.CI));Tag("_xtalrefine_su_Laue_unique",u.LaueUniqueCount.ToString(Model.CI));Tag("_xtalrefine_su_independent_parameters",u.ParameterCount.ToString(Model.CI));Tag("_xtalrefine_su_restraint_rank",u.RestraintRank.ToString(Model.CI));Tag("_xtalrefine_su_Laue_degrees_of_freedom",u.LaueDegreesOfFreedom.ToString(Model.CI));Tag("_xtalrefine_su_standard_uncertainty_multiplier",Num(u.StandardUncertaintyMultiplier));Text("_xtalrefine_su_details",u.Details);}
  if(r.Absolute!=null){AbsoluteResult abs=r.Absolute;Tag("_refine_ls_abs_structure_Flack",abs.HasFlack?WithSu(abs.Flack,abs.FlackSu):(m.Centric?".":"?"));Tag("_refine_ls_abs_structure_Hooft",abs.HasHooft?WithSu(abs.Hooft,abs.HooftSu):(m.Centric?".":"?"));Text("_refine_ls_abs_structure_details",abs.Details);if(abs.HasParsons)Tag("_xtalrefine_parsons_quotients",abs.ParsonsQuotientCount.ToString(Model.CI));Tag("_xtalrefine_hooft_pairs",abs.Pairs.Count.ToString(Model.CI));Tag("_xtalrefine_hooft_P2_true",Num(abs.P2True));Tag("_xtalrefine_hooft_P2_false",Num(abs.P2False));Tag("_xtalrefine_hooft_P3_true",Num(abs.P3True));Tag("_xtalrefine_hooft_P3_false",Num(abs.P3False));Tag("_xtalrefine_hooft_P3_racemic_twin",Num(abs.P3Twin));}
  Tag("_refine_ls_structure_factor_coef","Fsqd");Tag("_refine_ls_matrix_type","full");Tag("_refine_ls_number_reflns",m.RefinementReflectionCount.ToString(Model.CI));Tag("_refine_ls_number_parameters",n.ToString(Model.CI));Tag("_refine_ls_number_restraints",restRank.ToString(Model.CI));Tag("_refine_ls_R_factor_all",Num(s.R1));Tag("_refine_ls_R_factor_gt",Num(s.R1Observed));Tag("_refine_ls_wR_factor_ref",Num(s.WR2));Tag("_refine_ls_goodness_of_fit_ref",Num(s.GooF));Tag("_refine_ls_restrained_S_all",Num(s.RestrainedGooF));Tag("_refine_ls_shift/su_max",Num(r.MaxShiftOverSu));Tag("_refine_ls_shift/su_mean",Num(r.MeanShiftOverSu));Tag("_refine_ls_weighting_scheme","calc");b.AppendLine("_refine_ls_weighting_details\n"+Quote(m.CustomWeightP?string.Format(Model.CI,@"w=1/[\s^2^(Fo^2^)+({0:G6}P)^2^+{1:G6}P] where P={2:G9}max(Fo^2^,0)+{3:G9}Fc^2^",m.WeightA,m.WeightB,m.WeightF,1-m.WeightF):WeightingDetails(m.WeightA,m.WeightB)));
  if(m.ExtinctionIndex<0){
   Text("_xtalrefine_weighting_details",(m.CustomWeightP?"The weighting expression uses P=f max(Fo^2,0)+(1-f)Fc^2 with f="+m.WeightF.ToString("G15",Model.CI)+". ":"The weighting expression uses P=[max(Fo^2,0)+2Fc^2]/3. ")+"The numerical WGHT values shown are those used in the final refinement. WGHT b is defined on the absolute structure-factor scale. For stored raw intensities with Fc(raw)^2=k^2*|F(model)|^2, the equivalent raw denominator contains b*k^2*P(raw).");
   Tag("_refine_ls_extinction_method","none");
  }else{
   Text("_xtalrefine_weighting_details",(m.CustomWeightP?"The weighting expression uses P=f max(Fo^2,0)+(1-f)Fc^2 with f="+m.WeightF.ToString("G15",Model.CI)+". ":"The weighting expression uses P=[max(Fo^2,0)+2Fc^2]/3. ")+"The numerical WGHT values shown are those used in the final refinement. WGHT b is defined on the scale- and extinction-normalized structure-factor scale. For stored raw intensities with I_calc=k^2*|F(model)|^2*E, the equivalent raw denominator contains b*k^2*E*P(raw).");
   double extVal=m.Parameters[m.ExtinctionIndex].Value,extSu=r.StandardUncertainties!=null?r.StandardUncertainties[m.ExtinctionIndex]:double.NaN;
   Text("_refine_ls_extinction_method","SHELXL-style empirical isotropic extinction");
   Tag("_refine_ls_extinction_coef",WithSu(extVal,extSu));
   Tag("_refine_ls_extinction_expression",Quote(@"Fc^*^=kFc[1+0.001xFc^2^\l^3^/sin(2\q)]^-1/4^"));
  }
  var choices=m.Notices.Where(t=>t.StartsWith("WARNING: EXYZ ")||t.StartsWith("WARNING: EADP ")||
    t.StartsWith("WARNING: HKLF 4 with ")||t.StartsWith("WARNING: NEUT plus ")).ToArray();
  if(choices.Length!=0)Text("_xtalrefine_input_cautions",string.Join(" ",choices));
  if(m.NeutronProbe)Text("_xtalrefine_nuclear_density_details","NEUT nuclear F(000) in fm. Difference map and peaks in fm/A^3. Inspect isotope abundances and any supplied DISP corrections.");
  Tag("_refine_diff_density_max",r.Map==null?"?":Num(r.Map.Maximum));Tag("_refine_diff_density_min",r.Map==null?"?":Num(r.Map.Minimum));Tag("_refine_diff_density_rms",r.Map==null?"?":Num(r.Map.Rms));Tag("_reflns_number_total",m.Reflections.Count.ToString(Model.CI));Tag("_reflns_number_gt",m.Reflections.Count(q=>q.Observed>2*q.Sigma).ToString(Model.CI));Text("_reflns_threshold_expression","I > 2u(I)");double min=m.Reflections.Min(q=>q.S2),max=m.Reflections.Max(q=>q.S2);Tag("_reflns_d_resolution_high",Num(1/(2*Math.Sqrt(max))));Tag("_reflns_d_resolution_low",Num(1/(2*Math.Sqrt(min))));CollectionStatistics();
  Atom[] hs=m.Atoms.Where(a=>Model.HydrogenSymbol(Symbol(m.Elements[a.Element].Name))).ToArray();Tag("_refine_ls_hydrogen_treatment",hs.Length==0?"noref":hs.All(a=>a.RidingParent>=0)?"constr":hs.All(a=>a.RidingParent<0&&a.UParent>=0)?"refxyz":hs.Any(a=>a.RidingParent>=0||a.UParent>=0)?"mixed":"refall");Tag("_atom_sites_solution_hydrogens",hs.Length>0&&hs.All(a=>a.RidingParent>=0)?"geom":"?");Text("_reflns_special_details",m.ReflectionSelectionDetails());
  string twinSummary=TwinRefinementSummary();
  if(!string.IsNullOrEmpty(twinSummary))Text("_xtalrefine_twin_details",twinSummary);
  Text("_refine_special_details","[XTR_REFINEMENT_DETAILS_BEGIN]\n"+(m.SwatIndex>=0?m.SwatLine()+" diffuse solvent model.\n":"")+(r.Uncertainty==null?"":r.Uncertainty.Termination+". "+r.Uncertainty.EvaluationNote)+(r.Covariance==null?"WARNING: parameter covariance unavailable. ":"")+(!string.IsNullOrEmpty(twinSummary)?twinSummary+" ":"")+"Difference Fourier coefficients use q*(Fo-Fc), q=Fc^4/(Fc^4+4*sigma(Fo^2)^2), after anomalous correction and variance merging. This noise attenuation is independent of least-squares WGHT. Peak/hole heights are evaluated from these coefficients; RMS uses the full-cell grid. Independent refinement on F-squared using "+r.Backend+". "+(m.HasAbIn?"ABIN solvent masking active ("+(m.FabOrigin??"FAB")+"): fixed partial structure factors F_fab from the companion .fab file are added coherently to F_model across all symmetry equivalents, Friedel mates, extinction corrections and difference-Fourier maps, keeping measured intensities unmodified. ":"")+"When EXTI is active, empirical isotropic extinction (1+0.001*x*|F|^2*lambda^3/sin(2*theta))^-1/2 enters least-squares intensities, analytical derivatives, non-negative active-set refinement and full-matrix covariance. SADI uses explicit unwrapped atom images and independent contrasts equivalent to all pairwise distance-difference equations; restraint counts use n-1 independent equations per distance group. Distinct overlapping SADI groups retain separate means and weights; shared-pair contributions add and the effective Jacobian rank is computed globally. EXYZ/EADP share independent parameters exactly. SIMU applies the stated sigma once to each of six independent Cartesian Uij components; ISOR uses the rotationally invariant trace-free tensor norm; DELU uses bond-projected tensors; RIGU applies separate longitudinal and transverse terms. The DELU and RIGU frame and linked riding Uiso are held within each trial and refreshed between cycles. For unrestrained inversion twins initially outside the physical fraction range, the full parent-Ueq derivative is retained. ADP connectivity is generated from the input model and remains fixed within each refinement invocation. With empirical WGHT, the mean weighted squared reflection residual from the initial or last accepted step sets the restraint variance multiplier for the next cycle. An initial weighted RMS above 10 retains the input scale for the first step. Sigma-only weights keep the absolute scale. When available, standard uncertainties use the independent-parameter covariance with Laue-unique effective degrees of freedom, including Friedel merging for the uncertainty count; ordinary reflection GooF remains based on active observation count. See _xtalrefine_su_details for counts, variance scaling and limitations. Cell uncertainty propagation follows the metric symmetry of this setting (see _geom_special_details). Riding, stretching, rotating and 3D rigid-body AFIX constraints enter analytical derivatives and covariance propagation. Positive and negative PART numbers control connectivity; negative PART suppresses special-position constraints and non-direct symmetry/lattice bonds; SIMU may restrain close alternative positions across PARTs. Disorder group numbers reproduce PART; assembly correlations are unassigned (?). Unknown experimental collection and absorption metadata are not inferred. Collection completeness is calculated from the supplied HKL indices. Complete experimental metadata in Olex2 before publication.\n[XTR_REFINEMENT_DETAILS_END]");
 }
 void SolventMaskMetadata(){
  if(!m.HasAbIn||m.MaskCifMetadata==null)return;
  ParsedMaskCifMetadata meta=m.MaskCifMetadata;
  if(meta.Kind=="platon_squeeze"){
   if(meta.Voids.Count>0){
    b.AppendLine("loop_\n_platon_squeeze_void_nr\n_platon_squeeze_void_average_x\n_platon_squeeze_void_average_y\n_platon_squeeze_void_average_z\n_platon_squeeze_void_volume\n_platon_squeeze_void_count_electrons\n_platon_squeeze_void_content");
    for(int i=0;i<meta.Voids.Count;i++){
     MaskVoidEntry v=meta.Voids[i];
     string cnt=v.Content==null?"' '":(v.Content=="?"?"?":Quote(v.Content));
     Row(new[]{v.Nr,v.X,v.Y,v.Z,v.Volume,v.Electrons,cnt});
    }
   }
   Tag("_platon_squeeze_void_probe_radius",string.IsNullOrEmpty(meta.ProbeRadius)?"1.20":meta.ProbeRadius);
   if(!string.IsNullOrEmpty(meta.Details))FileText("_platon_squeeze_details",meta.Details);
   else Tag("_platon_squeeze_details","?");
   if(!string.IsNullOrEmpty(meta.SpecialDetails))Text("_platon_squeeze_special_details",meta.SpecialDetails);
   else Tag("_platon_squeeze_special_details","?");
  }else if(meta.Kind=="smtbx_masks"){
   Tag("_smtbx_masks_void_probe_radius",string.IsNullOrEmpty(meta.ProbeRadius)?"1.2":meta.ProbeRadius);
   Tag("_smtbx_masks_void_truncation_radius",string.IsNullOrEmpty(meta.TruncationRadius)?"1.2":meta.TruncationRadius);
   if(meta.Voids.Count>0){
    b.AppendLine("loop_\n_smtbx_masks_void_nr\n_smtbx_masks_void_average_x\n_smtbx_masks_void_average_y\n_smtbx_masks_void_average_z\n_smtbx_masks_void_volume\n_smtbx_masks_void_count_electrons\n_smtbx_masks_void_content");
    for(int i=0;i<meta.Voids.Count;i++){
     MaskVoidEntry v=meta.Voids[i];
     string cnt=string.IsNullOrEmpty(v.Content)||v.Content=="?"?"?":Quote(v.Content);
     Row(new[]{v.Nr,v.X,v.Y,v.Z,v.Volume,v.Electrons,cnt});
    }
   }
   if(!string.IsNullOrEmpty(meta.SpecialDetails))Text("_smtbx_masks_special_details",meta.SpecialDetails);
   else Tag("_smtbx_masks_special_details","?");
  }
 }
 void Atoms(){b.AppendLine("loop_\n_atom_type_symbol\n_atom_type_scat_dispersion_real\n_atom_type_scat_dispersion_imag\n_atom_type_scat_source");foreach(Element e in m.Elements){b.AppendLine(Quote(e.SfacLabel)+" "+Num(e.Fp)+" "+Num(e.Fpp));b.AppendLine(Quote(string.IsNullOrEmpty(e.DispersionSource)?"International Tables Vol C Tables 4.2.6.8 and 6.1.1.4":e.DispersionSource));}b.AppendLine("loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_U_iso_or_equiv\n_atom_site_adp_type\n_atom_site_occupancy\n_atom_site_site_symmetry_order\n_atom_site_calc_flag\n_atom_site_refinement_flags_posn\n_atom_site_refinement_flags_adp\n_atom_site_constraints\n_atom_site_calc_attached_atom\n_atom_site_disorder_assembly\n_atom_site_disorder_group");double[] eq=m.UeqCoefficients();for(int i=0;i<m.Atoms.Count;i++){Atom a=m.Atoms[i];var row=new List<string>{Quote(a.Name),Quote(m.Elements[a.Element].SfacLabel)};for(int j=0;j<3;j++)row.Add(WithSu(p[i*10+j],(a.RidingParent>=0||a.AfixFixedXyz)?0:SlotSu(i*10+j)));double u=p[i*10+4];if(!a.Isotropic){u=0;for(int j=0;j<6;j++)u+=eq[j]*p[i*10+4+j];}row.Add(WithSu(u,(a.UParent>=0||a.AfixFixedSofU)?0:UeqSu(i)));row.Add(a.Isotropic?"Uiso":"Uani");row.Add(WithSu(p[i*10+3]*m.SiteOrders[i],SlotSu(i*10+3)*m.SiteOrders[i]));row.Add(m.SiteOrders[i].ToString(Model.CI));row.Add(a.RidingParent>=0?"calc":"d");string flags=(m.HasPositionalRestraint(i,p)?"D":"")+(a.RidingParent>=0?"R":"")+(a.RigidGroup>=0?"G":"")+(m.SiteOrders[i]>1?"S":"");row.Add(flags.Length==0?".":flags);row.Add(m.HasAdpRestraint(i)?(m.SiteOrders[i]>1&&!a.Isotropic?"TU":"U"):(m.SiteOrders[i]>1&&!a.Isotropic?"T":"."));var constraints=new List<string>();string exact=m.ExactConstraintDescription(i);if(exact.Length>0)constraints.Add(exact);if(m.SiteOrders[i]>1)constraints.Add("site symmetry order "+m.SiteOrders[i]);if(a.RigidGroup>=0)constraints.Add(a.IsRigidPivot?("rigid-group pivot (AFIX "+m.RigidGroups[a.RigidGroup].Code+")"):("rigid group on "+m.Atoms[m.RigidGroups[a.RigidGroup].Pivot].Name));if(a.RidingParent>=0)constraints.Add("riding on "+m.Atoms[m.CoordinateRidingParent(i)].Name);if(a.UParent>=0)constraints.Add("Uiso="+Num(a.UMultiplier)+"*Ueq("+m.Atoms[a.UParent].Name+")");if(a.Anchor.Any(x=>x)||a.AfixFixedXyz)constraints.Add("coordinates fixed");row.Add(constraints.Count==0?".":Quote(string.Join("; ",constraints)));row.Add(a.RidingParent>=0?Quote(m.Atoms[m.CoordinateRidingParent(i)].Name):".");row.Add(a.Part==0?".":"?");row.Add(a.Part==0?".":a.Part.ToString(Model.CI));Row(row);}
  if(m.Atoms.Any(a=>!a.Isotropic)){b.AppendLine("loop_\n_atom_site_aniso_label\n_atom_site_aniso_U_11\n_atom_site_aniso_U_22\n_atom_site_aniso_U_33\n_atom_site_aniso_U_23\n_atom_site_aniso_U_13\n_atom_site_aniso_U_12");for(int i=0;i<m.Atoms.Count;i++)if(!m.Atoms[i].Isotropic){var uRow=new List<string>(7){Quote(m.Atoms[i].Name)};for(int j=4;j<10;j++)uRow.Add(WithSu(p[i*10+j],SlotSu(i*10+j)));Row(uRow);}}
 }
 public static int ShelxChecksum(string text){
  long sum=0;
  if(!string.IsNullOrEmpty(text)){
   for(int i=0;i<text.Length;i++){
    char c=text[i];
    if(c>32&&c<=126)sum+=c;
   }
  }
  return (int)((((sum%714025L)*1366L+150889L)%714025L)%100000L);
 }
 public static string FormatEmbeddedRes(string rawRes,Model m){
  if(string.IsNullOrEmpty(rawRes))return "";
  string norm=rawRes.Replace("\r\n","\n").Replace('\r','\n').TrimEnd('\n');
  if(norm.IndexOf("DISP",StringComparison.OrdinalIgnoreCase)<0)return norm;
  string[] lines=norm.Split('\n');
  bool changed=false;
  for(int i=0;i<lines.Length;i++){
   string ln=lines[i];
   int bang=ln.IndexOf('!');
   string body=(bang>=0?ln.Substring(0,bang):ln).Trim();
   if(!body.StartsWith("DISP",StringComparison.OrdinalIgnoreCase))continue;
   if(body.Length<=4||body[4]>' ')continue;
   if(body.EndsWith("="))continue;
   string[] t=body.Split((char[])null,StringSplitOptions.RemoveEmptyEntries);
   if(t.Length==4){
    double sigma=Absorption.CrossSection(Absorption.Symbol(t[1]),m!=null&&m.Cell!=null&&m.Cell.Length>0?m.Cell[0]:0.71073);
    if(double.IsNaN(sigma)||double.IsInfinity(sigma)||sigma<0)throw new Exception("No tabulated mu for "+t[1]+"; supply a complete DISP.");
    string comment=bang>=0?" "+ln.Substring(bang).Trim():"";
    lines[i]=t[0]+" "+t[1]+" "+t[2]+" "+t[3]+" "+sigma.ToString("G8",Model.CI)+comment;
    changed=true;
   }
  }
  return changed?string.Join("\n",lines):norm;
 }
 public static string CleanHklForArchive(string rawHkl,out int checksum){
  if(string.IsNullOrEmpty(rawHkl)){checksum=ShelxChecksum("");return "";}
  var sb=new StringBuilder(rawHkl.Length);
  long sum=0;
  int pos=0,len=rawHkl.Length;
  int[] ts=new int[6],te=new int[6];
  while(pos<len){
   int ls=pos;
   while(pos<len&&rawHkl[pos]!='\n'&&rawHkl[pos]!='\r')pos++;
   int le=pos;
   if(pos<len&&rawHkl[pos]=='\r')pos++;
   if(pos<len&&rawHkl[pos]=='\n')pos++;
   int tc=0,p=ls;
   while(p<le){
    while(p<le&&rawHkl[p]<=' ')p++;
    if(p>=le)break;
    int s0=p;while(p<le&&rawHkl[p]>' ')p++;
    if(tc<6){ts[tc]=s0;te[tc]=p;}
    tc++;
   }
   if(tc==0)continue;
   if(rawHkl[ts[0]]=='_')break;
   if(sb.Length>0)sb.Append('\n');
   sb.Append(rawHkl,ls,le-ls);
   for(int i=ls;i<le;i++){char c=rawHkl[i];if(c>32&&c<=126)sum+=c;}
   int h,k,l;
   if((tc==5||tc==6)&&int.TryParse(rawHkl.Substring(ts[0],te[0]-ts[0]),System.Globalization.NumberStyles.Integer,Model.CI,out h)&&
      int.TryParse(rawHkl.Substring(ts[1],te[1]-ts[1]),System.Globalization.NumberStyles.Integer,Model.CI,out k)&&
      int.TryParse(rawHkl.Substring(ts[2],te[2]-ts[2]),System.Globalization.NumberStyles.Integer,Model.CI,out l)&&h==0&&k==0&&l==0){
    break;
   }
   if(le-ls>=12&&int.TryParse(rawHkl.Substring(ls,4).Trim(),System.Globalization.NumberStyles.Integer,Model.CI,out h)&&
      int.TryParse(rawHkl.Substring(ls+4,4).Trim(),System.Globalization.NumberStyles.Integer,Model.CI,out k)&&
      int.TryParse(rawHkl.Substring(ls+8,4).Trim(),System.Globalization.NumberStyles.Integer,Model.CI,out l)&&h==0&&k==0&&l==0){
    break;
   }
  }
  checksum=(int)((((sum%714025L)*1366L+150889L)%714025L)%100000L);
  return sb.ToString();
 }
 static void WriteShelxArchiveBlock(StreamWriter sw,string fileKey,string checksumKey,string raw,int precomputedChecksum=-1,bool validatedLf=false){
  if(raw==null)raw="";
  bool canSemi=true;int pos=0,len=raw.Length;
  if(!validatedLf)for(int i=0;i<len;i++){char c=raw[i];if(!((c>=32&&c<=126)||c=='\n'||c=='\r'||c=='\t')){canSemi=false;break;}}
  if(!validatedLf&&canSemi){
   while(pos<len){
    if(raw[pos]==';'){canSemi=false;break;}
    int ls=pos;while(pos<len&&raw[pos]!='\n'&&raw[pos]!='\r')pos++;
    if(pos-ls>2048){canSemi=false;break;}
    if(pos<len&&raw[pos]=='\r')pos++;
    if(pos<len&&raw[pos]=='\n')pos++;
   }
  }
  int csum=precomputedChecksum>=0?precomputedChecksum:ShelxChecksum(raw);
  if(!canSemi){
   sw.Write(fileKey);sw.Write(' ');sw.WriteLine(Quote(raw));
   sw.Write(checksumKey);sw.Write(' ');sw.WriteLine(csum.ToString(Model.CI));
   return;
  }
  int trimEnd=len;
  while(trimEnd>0&&(raw[trimEnd-1]=='\n'||raw[trimEnd-1]=='\r'))trimEnd--;
  sw.WriteLine(fileKey);sw.WriteLine(";");
  if(validatedLf&&trimEnd==len){
   sw.Write(raw);sw.WriteLine();
  }else if(validatedLf||raw.IndexOf('\r',0,trimEnd)<0){
   var cbuf=new char[8192];
   pos=0;
   while(pos<trimEnd){
    int cnt=Math.Min(8192,trimEnd-pos);
    raw.CopyTo(pos,cbuf,0,cnt);
    sw.Write(cbuf,0,cnt);
    pos+=cnt;
   }
   sw.WriteLine();
  }else{
   var cbuf=new char[8192];int bw=0;
   for(pos=0;pos<trimEnd;pos++){
    char ch=raw[pos];
    if(ch=='\r'){
     if(pos+1<trimEnd&&raw[pos+1]=='\n')continue;
     ch='\n';
    }
    cbuf[bw++]=ch;
    if(bw==8192){sw.Write(cbuf,0,bw);bw=0;}
   }
   if(bw>0)sw.Write(cbuf,0,bw);
   sw.WriteLine();
  }
  sw.WriteLine(";");
  sw.Write(checksumKey);sw.Write(' ');sw.WriteLine(csum.ToString(Model.CI));
 }
 public static void Write(string basename,Model model,Refiner refiner,string prebuiltResText=null){
  Write(basename,model,refiner,prebuiltResText,null);
 }
 // Header, geometry and atom loops read the final model and do not depend
 // on the RES writer. Synchronize just before embedding its exact text.
 internal static void Write(string basename,Model model,Refiner refiner,string prebuiltResText,System.Threading.Tasks.Task<string[]> pendingRes){
  var writer=new CifOutput(model,refiner);writer.Header(basename);writer.Statistics();writer.SolventMaskMetadata();writer.Atoms();writer.Geometry();
  string[] acta=writer.Record("ACTA");
  bool includeArchive=acta==null||!acta.Skip(1).Any(x=>x.Equals("NOHKL",StringComparison.OrdinalIgnoreCase));
  using(var sw=new StreamWriter(basename+".cif",false,new UTF8Encoding(false),65536)){
   sw.Write(writer.b.ToString());
   if(includeArchive){
    if(pendingRes!=null)prebuiltResText=pendingRes.GetAwaiter().GetResult()[0];
    string embeddedRes=FormatEmbeddedRes(prebuiltResText??File.ReadAllText(basename+".res"),model);
    WriteShelxArchiveBlock(sw,"_shelx_res_file","_shelx_res_checksum",embeddedRes);
    string embeddedHkl=model.HklArchiveText;
    int hklCsum=model.HklArchiveChecksum;
    if(embeddedHkl==null){
     embeddedHkl=CleanHklForArchive(model.GetCurrentHklText(),out hklCsum);
    }
    WriteShelxArchiveBlock(sw,"_shelx_hkl_file","_shelx_hkl_checksum",embeddedHkl,hklCsum,embeddedHkl!=null&&object.ReferenceEquals(embeddedHkl,model.CheckedHklArchive));
    if(model.HasAbIn&&!string.IsNullOrEmpty(model.FabPath)){
     string embeddedFab=model.FabEscapedArchiveText;
     int fabCsum=model.FabArchiveChecksum;
     if(embeddedFab==null){
      embeddedFab=Model.EscapeFabForShelxArchive(model.FabRawText);
      fabCsum=ShelxChecksum(embeddedFab);
     }
     WriteShelxArchiveBlock(sw,"_shelx_fab_file","_shelx_fab_checksum",embeddedFab,fabCsum);
    }
   }
  }
 }

 sealed class Site {
  public int Atom,Op,S0,S1,S2;public double[] Vector;public double Length;
  public string Code {get{return Op==0&&S0==0&&S1==0&&S2==0?".":(Op+1)+"_"+(S0+5).ToString(Model.CI)+(S1+5).ToString(Model.CI)+(S2+5).ToString(Model.CI);}}
 }
 static double[] MetricFor(double[] cell){double a=cell[1],b=cell[2],c=cell[3];return new[]{a*a,b*b,c*c,a*b*Math.Cos(cell[6]*Math.PI/180),a*c*Math.Cos(cell[5]*Math.PI/180),b*c*Math.Cos(cell[4]*Math.PI/180)};}
 static double[] Product(double[] g,double[] v){return new[]{g[0]*v[0]+g[3]*v[1]+g[4]*v[2],g[3]*v[0]+g[1]*v[1]+g[5]*v[2],g[4]*v[0]+g[5]*v[1]+g[2]*v[2]};}
 static double Dot(double[] x,double[] y){return x[0]*y[0]+x[1]*y[1]+x[2]*y[2];}
 static double Distance(double[] g,double[] v){return Math.Sqrt(Model.Quadratic(g,v[0],v[1],v[2]));}
 static double Angle(double[] g,double[] u,double[] v){return Math.Acos(Math.Max(-1,Math.Min(1,Dot(u,Product(g,v))/(Distance(g,u)*Distance(g,v)))))*180/Math.PI;}
 List<Site>[] GetNeighbours(){return cachedNeighbours??(cachedNeighbours=Neighbours());}
 List<Site>[] Neighbours(){
  int na=m.Atoms.Count,ns=m.Symmetry.Count;
  if(m.HasCustomConnectivity){
   List<ResolvedBond>[] custom=m.BuildBondGraph(p,true,false);
   var cRes=new List<Site>[na];
   for(int a=0;a<na;a++){
    List<ResolvedBond> src=custom[a];
    var list=new List<Site>(src.Count);
    for(int i=0;i<src.Count;i++){
     ResolvedBond rb=src[i];
     if(rb.S0<-5||rb.S0>4||rb.S1<-5||rb.S1>4||rb.S2<-5||rb.S2>4)continue;
     list.Add(new Site{Atom=rb.Atom,Op=rb.Op,S0=rb.S0,S1=rb.S1,S2=rb.S2,Vector=new[]{rb.F0,rb.F1,rb.F2},Length=rb.Length});
    }
    cRes[a]=list;
   }
   return cRes;
  }
  double rx,ry,rz;GeometryTables.BondImageBounds(m,out rx,out ry,out rz);
  var result=new List<Site>[na];
  var radii=new double[na];var validR=new bool[na];
  for(int a=0;a<na;a++){
   result[a]=new List<Site>(6);
   string sym=Symbol(m.Elements[m.Atoms[a].Element].Name);
   if(sym=="H"){radii[a]=.31;validR[a]=true;}
   else if(Model.Radii.TryGetValue(sym,out radii[a]))validR[a]=true;
  }
  for(int a=0;a<na;a++){
   if(!validR[a])continue;
   double ar=radii[a],ax=p[a*10],ay=p[a*10+1],az=p[a*10+2];
   int rpa=m.Atoms[a].RidingParent;
   List<Site> list=result[a];
   for(int c=0;c<na;c++){
    if(!validR[c]||!m.PartsCompatible(a,c))continue;
    int rpc=m.Atoms[c].RidingParent;
    if((rpa>=0&&rpa!=c)||(rpc>=0&&rpc!=a))continue;
    double maxD=ar+radii[c]+.35,maxD2=maxD*maxD;
    double cx=p[c*10],cy=p[c*10+1],cz=p[c*10+2];
    if(m.Atoms[a].Part<0||m.Atoms[c].Part<0){
     if(a!=c){
      double v0=cx-ax,v1=cy-ay,v2=cz-az,dist2=Model.Quadratic(m.Metric,v0,v1,v2);
      if(dist2>.04&&dist2<maxD2)list.Add(new Site{Atom=c,Op=0,S0=0,S1=0,S2=0,Vector=new[]{v0,v1,v2},Length=Math.Sqrt(dist2)});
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
        if(dist2<=.04||dist2>=maxD2)continue;
        bool dup=false;
        for(int q=0;q<list.Count;q++){
         Site st=list[q];
         if(st.Atom==c&&Math.Abs(st.Vector[0]-v0)<1e-6&&Math.Abs(st.Vector[1]-v1)<1e-6&&Math.Abs(st.Vector[2]-v2)<1e-6){dup=true;break;}
        }
        if(!dup)list.Add(new Site{Atom=c,Op=oi,S0=s0,S1=s1,S2=s2,Vector=new[]{v0,v1,v2},Length=Math.Sqrt(dist2)});
       }
      }
     }
    }
   }
  }
  return result;
 }
 struct BondKey : IEquatable<BondKey> {
  public readonly int A,B,Op,S0,S1,S2;
  public BondKey(int a,int b,int op,int s0,int s1,int s2){A=a;B=b;Op=op;S0=s0;S1=s1;S2=s2;}
  public bool Equals(BondKey q){return A==q.A&&B==q.B&&Op==q.Op&&S0==q.S0&&S1==q.S1&&S2==q.S2;}
  public override bool Equals(object o){return o is BondKey&&Equals((BondKey)o);}
  public override int GetHashCode(){unchecked{int h=A;h=h*397^B;h=h*397^Op;h=h*397^S0;h=h*397^S1;return h*397^S2;}}
  public int CompareTo(BondKey q){
   if(A!=q.A)return A.CompareTo(q.A);if(B!=q.B)return B.CompareTo(q.B);if(Op!=q.Op)return Op.CompareTo(q.Op);
   if(S0!=q.S0)return S0.CompareTo(q.S0);if(S1!=q.S1)return S1.CompareTo(q.S1);return S2.CompareTo(q.S2);
  }
 }
 BondKey InverseBondKey(int center,Site site){
  int inverse=invSymOp[site.Op];if(inverse<0)throw new Exception("Missing inverse symmetry operation");
  SymOp op=m.Symmetry[site.Op],inv=m.Symmetry[inverse];
  int[] ir=inv.R,it=inv.T,ot=op.T;
  int t0=-(ir[0]*site.S0+ir[1]*site.S1+ir[2]*site.S2)+(-(ir[0]*ot[0]+ir[1]*ot[1]+ir[2]*ot[2])-it[0])/24;
  int t1=-(ir[3]*site.S0+ir[4]*site.S1+ir[5]*site.S2)+(-(ir[3]*ot[0]+ir[4]*ot[1]+ir[5]*ot[2])-it[1])/24;
  int t2=-(ir[6]*site.S0+ir[7]*site.S1+ir[8]*site.S2)+(-(ir[6]*ot[0]+ir[7]*ot[1]+ir[8]*ot[2])-it[2])/24;
  return new BondKey(site.Atom,center,inverse,t0,t1,t2);
 }

 void Geometry(){
  List<Site>[] neighbours=GetNeighbours();
  bool hasCellSu=cellErrors.HasSu;
  var bonds=new List<string>();var angles=new List<string>();var seen=new HashSet<BondKey>();
  for(int a=0;a<m.Atoms.Count;a++){
   bool rideA=m.Atoms[a].RidingParent>=0;
   List<Site> list=neighbours[a];
   foreach(Site site in list){
    var key=new BondKey(a,site.Atom,site.Op,site.S0,site.S1,site.S2);
    BondKey inverse=InverseBondKey(a,site);
    BondKey canonical=key.CompareTo(inverse)<=0?key:inverse;
    if(!seen.Add(canonical))continue;
    double length=site.Length;
    bool hasRide=rideA||m.Atoms[site.Atom].RidingParent>=0;
    double su=0;
    if(!hasRide){
     double[] g=Product(m.Metric,site.Vector);
     int[] sr=m.Symmetry[site.Op].R;
     for(int j=0;j<3;j++){
      gradAcc.AddSlot(dependencies,a*10+j,-g[j]/length);
      gradAcc.AddSlot(dependencies,site.Atom*10+j,(sr[j]*g[0]+sr[3+j]*g[1]+sr[6+j]*g[2])/length);
     }
     su=SparseUncertainty();
     if(!double.IsNaN(su)&&hasCellSu)su=Math.Sqrt(su*su+cellErrors.Variance(c=>Distance(MetricFor(c),site.Vector)));
    }
    bonds.Add(Quote(m.Atoms[a].Name)+" "+Quote(m.Atoms[site.Atom].Name)+" "+WithSu(length,su)+" . "+site.Code+" yes");
   }
   for(int j=0;j<list.Count;j++)for(int k=j+1;k<list.Count;k++){
    Site first=list[j],last=list[k];
    if(!m.PartsCompatible(first.Atom,last.Atom))continue;
    double u=first.Length,v=last.Length;
    double[] gu=Product(m.Metric,first.Vector);
    double cos=Math.Max(-1,Math.Min(1,Dot(gu,last.Vector)/(u*v)));
    double angle=Math.Acos(cos)*180/Math.PI;
    if(double.IsNaN(angle))continue;
    double sin=Math.Sin(angle*Math.PI/180),su=0;
    bool hasRide=rideA||m.Atoms[first.Atom].RidingParent>=0||m.Atoms[last.Atom].RidingParent>=0;
    if(Math.Abs(sin)>1e-8&&!hasRide){
     double[] gv=Product(m.Metric,last.Vector);
     double du0=-(gv[0]/(u*v)-cos*gu[0]/(u*u))/sin*180/Math.PI,dv0=-(gu[0]/(u*v)-cos*gv[0]/(v*v))/sin*180/Math.PI;
     double du1=-(gv[1]/(u*v)-cos*gu[1]/(u*u))/sin*180/Math.PI,dv1=-(gu[1]/(u*v)-cos*gv[1]/(v*v))/sin*180/Math.PI;
     double du2=-(gv[2]/(u*v)-cos*gu[2]/(u*u))/sin*180/Math.PI,dv2=-(gu[2]/(u*v)-cos*gv[2]/(v*v))/sin*180/Math.PI;
     gradAcc.AddSlot(dependencies,a*10,-du0-dv0);
     gradAcc.AddSlot(dependencies,a*10+1,-du1-dv1);
     gradAcc.AddSlot(dependencies,a*10+2,-du2-dv2);
     int[] r1=m.Symmetry[first.Op].R,r2=m.Symmetry[last.Op].R;
     for(int axis=0;axis<3;axis++){
      gradAcc.AddSlot(dependencies,first.Atom*10+axis,r1[axis]*du0+r1[3+axis]*du1+r1[6+axis]*du2);
      gradAcc.AddSlot(dependencies,last.Atom*10+axis,r2[axis]*dv0+r2[3+axis]*dv1+r2[6+axis]*dv2);
     }
     su=SparseUncertainty();
     if(!double.IsNaN(su)&&hasCellSu)su=Math.Sqrt(su*su+cellErrors.Variance(c=>Angle(MetricFor(c),first.Vector,last.Vector)));
    }
    angles.Add(Quote(m.Atoms[first.Atom].Name)+" "+Quote(m.Atoms[a].Name)+" "+Quote(m.Atoms[last.Atom].Name)+" "+WithSu(angle,su)+" "+first.Code+" . "+last.Code+" yes");
   }
  }
  GeometryAnalysisResult ga=r.GeometryAnalysis??(m.HasGeometryTables?GeometryTables.Analyze(m,r):null);
  string geomDetails=(r.Covariance==null?"Parameter covariance unavailable. No full-covariance standard uncertainties can be reported. ":"Parameter s.u.s use the full covariance matrix with Laue-unique degrees-of-freedom scaling. ")+cellErrors.Details;
  if(ga!=null&&ga.Planes.Count>0&&!string.IsNullOrEmpty(ga.MplaTextSummary)){
   geomDetails=geomDetails+"\n\n"+ga.MplaTextSummary;
   Text("_xtalrefine_mpla_details",ga.MplaTextSummary);
  }
  Text("_geom_special_details",geomDetails);
  if(bonds.Count>0){b.AppendLine("loop_\n_geom_bond_atom_site_label_1\n_geom_bond_atom_site_label_2\n_geom_bond_distance\n_geom_bond_site_symmetry_1\n_geom_bond_site_symmetry_2\n_geom_bond_publ_flag");foreach(string line in bonds)b.AppendLine(line);}
  if(angles.Count>0){b.AppendLine("loop_\n_geom_angle_atom_site_label_1\n_geom_angle_atom_site_label_2\n_geom_angle_atom_site_label_3\n_geom_angle\n_geom_angle_site_symmetry_1\n_geom_angle_site_symmetry_2\n_geom_angle_site_symmetry_3\n_geom_angle_publ_flag");foreach(string line in angles)b.AppendLine(line);}
  if(ga!=null&&ga.Torsions.Count>0){
   b.AppendLine("loop_\n_geom_torsion_atom_site_label_1\n_geom_torsion_atom_site_label_2\n_geom_torsion_atom_site_label_3\n_geom_torsion_atom_site_label_4\n_geom_torsion\n_geom_torsion_site_symmetry_1\n_geom_torsion_site_symmetry_2\n_geom_torsion_site_symmetry_3\n_geom_torsion_site_symmetry_4\n_geom_torsion_publ_flag");
   for(int i=0;i<ga.Torsions.Count;i++){
    TorsionTableEntry t=ga.Torsions[i];
    Row(new[]{Quote(t.Label1),Quote(t.Label2),Quote(t.Label3),Quote(t.Label4),WithSu(t.Angle,t.AngleSu),t.Sym1,t.Sym2,t.Sym3,t.Sym4,t.PublFlag});
   }
  }
  if(ga!=null&&ga.HydrogenBonds.Count>0){
   b.AppendLine("loop_\n_geom_hbond_atom_site_label_D\n_geom_hbond_atom_site_label_H\n_geom_hbond_atom_site_label_A\n_geom_hbond_distance_DH\n_geom_hbond_distance_HA\n_geom_hbond_distance_DA\n_geom_hbond_angle_DHA\n_geom_hbond_site_symmetry_A\n_geom_hbond_publ_flag");
   for(int i=0;i<ga.HydrogenBonds.Count;i++){
    HbondTableEntry hb=ga.HydrogenBonds[i];
    string dh=hb.HydrogenRidingOrFixed?hb.DistanceDH.ToString("F2",Model.CI):WithSu(hb.DistanceDH,hb.DistanceDHSu);
    string ha=hb.HydrogenRidingOrFixed?hb.DistanceHA.ToString("F2",Model.CI):WithSu(hb.DistanceHA,hb.DistanceHASu);
    string da=WithSu(hb.DistanceDA,hb.DistanceDASu);
    string ang=hb.HydrogenRidingOrFixed?hb.AngleDHA.ToString("F1",Model.CI):WithSu(hb.AngleDHA,hb.AngleDHASu);
    Row(new[]{Quote(hb.DonorLabel),Quote(hb.HydrogenLabel),Quote(hb.AcceptorLabel),dh,ha,da,ang,hb.AcceptorSymCode,hb.PublFlag});
   }
  }
 }
}
}
