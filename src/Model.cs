using System;
using System.IO;
using System.Text;
using System.Text.RegularExpressions;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;
using System.Security.Cryptography;

namespace XtalRefine {
public sealed class Parameter { public string Name; public double Value; public Parameter(string n,double v){Name=n;Value=v;} }
public sealed class Atom {
 public string Name; public int Element,Line,Part; public bool Isotropic=true;
 public int RidingParent=-1,UParent=-1,RigidGroup=-1;
 public bool IsRigidPivot,AfixFixedXyz,AfixFixedSofU;
 public double UMultiplier;
 public double[] Raw=new double[10],Base=new double[10];
 internal double[] CoordinateHalfUnits;
 public bool[] Anchor=new bool[10];
 public bool HasConstrainedXyz {get{return RidingParent>=0||(RigidGroup>=0&&!IsRigidPivot)||AfixFixedXyz;}}
}
public sealed class Reflection { internal MergeGroupStatistics GroupStatistics; internal int[] ReportHkl; public int H,K,L,PrimaryDomain; public double Observed,OriginalObserved,Sigma,S2,ExtinctionG; public bool UseForRefinement=true;public int Line;public List<int> InputLines; }
public sealed class Restraint { public int SourceLine;public string SourceKind; public int A,B; public double Target,Sigma; public AtomReference First,Second; public bool DirectImage; public int TargetParameter=-1; public double TargetCoefficient,TargetOffset; public double TargetAt(Model m){return TargetParameter<0?Target:TargetOffset+TargetCoefficient*m.Parameters[TargetParameter].Value;} }
public sealed class Element { public string Name; internal string SfacAlias; public string SfacLabel {get{return SfacAlias??Name;}} public double[] A=new double[4],B=new double[4]; public double C,Fp,Fpp,ExplicitRadius=-1,ExplicitMu=-1,ExplicitMass=-1; public bool ExplicitFactor; public bool HasDisp,ExplicitDisp; public string DispersionSource; }
public sealed class Record {
 public string Text; public Atom Atom;
 public bool IsAfix,OmitInRes;
 public int AfixOutCode=-1;
 public HydrogenGroup AfixHGroup;
 public RigidGroup AfixRGroup;
 public Record(string s){Text=s;}
}
public sealed partial class Model {
 internal double RequestedDamping=0;
 public List<Atom> Atoms=new List<Atom>(); public List<Reflection> Reflections=new List<Reflection>();
 public List<Element> Elements=new List<Element>(); public List<Parameter> Parameters=new List<Parameter>();
 public List<Record> Records=new List<Record>();public List<Restraint> Restraints=new List<Restraint>();public List<string> Notices=new List<string>();
 public double[] Cell,Metric,InverseMetric,Reciprocal,Scattering,Coefficient;public int[] Map;
 double[] cachedOrthogonal,cachedUeq;
 static readonly Regex ActaLineRegex=new Regex(@"^ACTA(?:\s|$)",RegexOptions.IgnoreCase);
 static readonly Regex AfixLineRegex=new Regex(@"^AFIX(?:\s|$)",RegexOptions.IgnoreCase);
 static readonly Regex SymmLineRegex=new Regex(@"^SYMM(?:\s|$)",RegexOptions.IgnoreCase);
 static readonly Regex LattLineRegex=new Regex(@"^LATT(?:\s|$)",RegexOptions.IgnoreCase);
 static readonly Regex TwinBasfLineRegex=new Regex(@"^(TWIN|BASF)(\s|$)",RegexOptions.IgnoreCase);
 static readonly Regex ExtiLineRegex=new Regex(@"^EXTI(?:\s|$)",RegexOptions.IgnoreCase);
 static readonly Regex OldRemLineRegex=new Regex(@"^REM\s+(R1\s*=|wR2\s*=|\d+\s+parameters refined|Refined with (?:XtalRefine|CrystalRefine-GPU)|(?:XTR|CRG)\s+(?:status|previous_status|requested_cycles|WARNING)\s+)",RegexOptions.IgnoreCase);
 static readonly Regex ContinuationJoinRegex=new Regex(@"=\s*\n\s*");
 static readonly Regex SciNotationRegex=new Regex(@"^([+-]?)(\d+)(?:\.(\d*))?[eE]([+-]?\d+)$");
 static bool IsValidAtomLabel(string s){
  if(string.IsNullOrEmpty(s)||s.Length>16)return false;
  char c0=s[0];if(!((c0>='A'&&c0<='Z')||(c0>='a'&&c0<='z')))return false;
  for(int i=1;i<s.Length;i++){char c=s[i];if(!((c>='A'&&c<='Z')||(c>='a'&&c<='z')||(c>='0'&&c<='9')||c=='_'||c=='*'||(c=='('&&i+1<s.Length&&char.IsLetter(s[i+1]))||c=='\''||c=='"'))return false;}
  if((c0=='Q'||c0=='q')&&s.Length>1){bool allDigits=true;for(int i=1;i<s.Length;i++)if(s[i]<'0'||s[i]>'9'){allDigits=false;break;}if(allDigits)return false;}
  return true;
 }
 internal bool KeepTabulatedDispSyntax;
 public bool GenerateCif {get{for(int i=0;i<Records.Count;i++)if(Records[i].Atom==null&&ActaLineRegex.IsMatch(Records[i].Text))return true;return false;}}
 public double WeightF=1.0/3.0;
 public bool CustomWeightP {get{return WeightF!=1.0/3.0;}}
 public double WeightP(double fo2,double fc2){
  double o=Math.Max(0.0,fo2);
  return CustomWeightP?WeightF*o+(1.0-WeightF)*fc2:(o+2*fc2)/3;
 }
 public string WeightSuffix(){return CustomWeightP?" 0 0 0 "+WeightF.ToString("G15",CI):"";}
 public bool Centric,HasExplicitList,HasExplicitListMultiplier;public int Cycles=10,Merge=2,MoreLevel=1,ListCode=4,RawListCode=4,LsExtraParameters=0;public double WeightA=.1,WeightB=0,ListMultiplier=1.0,CalculatedMu=double.NaN;public string Input,Hkl,Title;
 public int ExtinctionIndex=-1;public bool ExtinctionRequested;public double InitialExtinction=0.0;
 public string HklSha256,HklRawText,HklArchiveText,HklComputingSolution;public int HklArchiveChecksum;public long HklFileLength;public DateTime HklLastWriteUtc;
 public int RawReflectionCount;public int[] RawReflectionLimits; public List<double> FreeVariables=new List<double>();
 readonly Dictionary<int,int> fvMap=new Dictionary<int,int>();
 public static readonly CultureInfo CI=CultureInfo.InvariantCulture;
 static Dictionary<string,Element> cachedScatteringTable;
 static readonly object scatteringTableLock=new object();
 static double Number(string s){
  if(s.IndexOf('D')>=0||s.IndexOf('d')>=0)s=s.Replace('D','E').Replace('d','e');
  double v=double.Parse(s,CI);if(double.IsNaN(v)||double.IsInfinity(v))throw new Exception("Non-finite number");return v;
 }
 static int Integer(string s){return int.Parse(s,CI);}
 static string[] Tokens(string s){
  var list=new List<string>(12);int p=0,n=s.Length;
  while(p<n){
   while(p<n&&s[p]<=' ')p++;
   if(p>=n)break;
   int st=p;while(p<n&&s[p]>' ')p++;
   list.Add(s.Substring(st,p-st));
  }
  return list.Count==0?new[]{""}:list.ToArray();
 }
 static string Key(string[] t){return t[0].ToUpperInvariant();}
 static Exception Error(int line,string text){return new Exception("INS line "+line+": "+text);}
 static Dictionary<string,Element> Table(){
  lock(scatteringTableLock){
   if(cachedScatteringTable!=null)return cachedScatteringTable;
   var d=new Dictionary<string,Element>(StringComparer.OrdinalIgnoreCase);
   foreach(string line in File.ReadAllLines(Path.Combine(AppDomain.CurrentDomain.BaseDirectory,"scattering.csv"))){
    if(line.StartsWith("#")||string.IsNullOrWhiteSpace(line))continue;
    string[] v=line.Split(',');var e=new Element{Name=v[0]};
    for(int i=0;i<4;i++){e.A[i]=Number(v[i+1]);e.B[i]=Number(v[i+5]);}
    e.C=Number(v[9]);d[e.Name]=e;
   }
   cachedScatteringTable=d;return d;
  }
 }
 public static Model Read(string input,string hkl,int cycles,bool normalScattering){return Read(input,hkl,cycles,normalScattering,null);}
 public static Model Read(string input,string hkl,int cycles,bool normalScattering,string explicitFabPath,bool literalRigu=false){
   var m=new Model{LiteralRigu=literalRigu,Input=Path.GetFullPath(input),Hkl=Path.GetFullPath(hkl),ExplicitFabPath=explicitFabPath};var table=Table();var restraintLines=new List<Tuple<int,string[]>>();var exactLines=new List<Tuple<int,string[]>>();var eqivLines=new List<Tuple<int,string[]>>();var adpLines=new List<Tuple<int,string[]>>();var anisLines=new List<Tuple<int,string[]>>();var connLines=new List<Tuple<int,string[]>>();var flatLines=new List<Tuple<int,string[]>>();var chivLines=new List<Tuple<int,string[]>>();var sumpLines=new List<Tuple<int,string[]>>();var sameLines=new List<PendingSameInstruction>();var bumpLines=new List<Tuple<int,string[]>>();var confLines=new List<Tuple<int,string[]>>();var htabLines=new List<Tuple<int,string[]>>();var mplaLines=new List<Tuple<int,string[]>>();var disp=new List<string[]>();bool hasHkl=false,hasLatt=false;int lattice=1;var symmetries=new List<string>();
   var seenLabels=new HashSet<string>(StringComparer.OrdinalIgnoreCase);
   HydrogenGroup activeHydrogens=null;RigidGroup activeRigid=null,lastOpenRigid=null;OneShotAfixGroup activeOneShot=null;FragTemplate activeFrag=null;
   bool hasAfixSof=false,hasAfixU=false;double afixSof=0,afixU=0;
   int lastNormal=-1,activePart=0;double? partOccupancy=null;
   ArchiveDefaults defaults=null;
   bool shelxt=false,peakNoted=false;string[] lines=m.ReadInput();for(int i=0;i<lines.Length;i++){
     int lineNumber=i+1;string rawLine=lines[i];bool leadingBlank=rawLine.Length>0&&(rawLine[0]==' '||rawLine[0]=='\t');
     int bang=rawLine.IndexOf('!');string line=(bang>=0?rawLine.Substring(0,bang):rawLine).Trim();
     if(leadingBlank){if(line.Length>0)m.Records.Add(new Record("REM "+line));continue;}
     while(line.EndsWith("=")&&!(line.EndsWith("==")&&line.StartsWith("REM ",StringComparison.OrdinalIgnoreCase))){if(++i>=lines.Length)throw Error(lineNumber,"Unterminated continuation");int nb=lines[i].IndexOf('!');line=line.Substring(0,line.Length-1)+" "+(nb>=0?lines[i].Substring(0,nb):lines[i]).Trim();}
     if(line.Length==0)continue;string[] t=Tokens(line);
     if(t[0].Length>4&&t[0].StartsWith("L.S.",StringComparison.OrdinalIgnoreCase)){var nt=new string[t.Length+1];nt[0]="L.S.";nt[1]=t[0].Substring(4);Array.Copy(t,1,nt,2,t.Length-1);t=nt;}
     if(t.Length==1&&System.Text.RegularExpressions.Regex.IsMatch(t[0],@"(?i)^EXTI[+-]?[0-9]+[.][0-9]+$")){
      line="EXTI "+t[0].Substring(4);t=Tokens(line);
     }
     string key=Key(t);
     if(key=="HKLF"&&t.Length==11&&i+1<lines.Length&&Regex.IsMatch(lines[i+1].Trim(),@"^[+-]?(?:[0-9]+\.[0-9]+|\.[0-9]+)$")){
      line+=" "+lines[++i].Trim();t=Tokens(line);
      m.Notices.Add("HKLF matrix: read isolated final decimal from next line. Verify transformation.");
     }
     m.ArchivePunctuation(ref key,ref t,ref line,lineNumber);m.NormalizeArchiveToken(ref key,ref t,ref line,lineNumber);m.NormalizeTableToken(ref key,ref t,ref line,lineNumber);
     if(key=="REM")m.ReadInputStatus(t);
     if(key=="REM"&&line.IndexOf("SHELXT solution",StringComparison.OrdinalIgnoreCase)>=0)shelxt=true;if(key=="REM"||key=="TITL"){m.Records.Add(new Record(line));if(key=="TITL")m.Title=line.Substring(4).Trim();continue;}
     if(key=="MOLE"){if(t.Length>2)throw Error(lineNumber,"MOLE takes at most one integer");if(t.Length==2)Integer(t[1]);m.Records.Add(new Record(line));continue;}
     if(activeFrag!=null){
       if(key=="FEND"){if(t.Length!=1)throw Error(lineNumber,"FEND does not take extra arguments");if(activeFrag.Points.Count<3)throw Error(lineNumber,"FRAG "+activeFrag.Code+" needs at least 3 atoms before FEND");activeFrag=null;m.Records.Add(new Record(line));continue;}
       if(key=="HKLF"||key=="END"||key=="AFIX"||key=="FRAG")throw Error(lineNumber,"Unterminated FRAG "+activeFrag.Code+"; insert FEND");
       m.AddFragAtom(activeFrag,t,lineNumber);m.Records.Add(new Record(line));continue;
     }
     if(key=="FRAG"){activeFrag=m.ParseFragHeader(t,lineNumber);m.Records.Add(new Record(line));continue;}
     if(key=="FEND")throw Error(lineNumber,"FEND without a preceding FRAG");
     if(key=="HKLF"){
       if(activeHydrogens!=null||activeRigid!=null||(activeOneShot!=null&&activeOneShot.N!=0))m.Records.Add(new Record("AFIX 0"){IsAfix=true,AfixOutCode=0});
       activeHydrogens=null;activeRigid=null;activeOneShot=null;hasAfixSof=false;hasAfixU=false;
       m.ParseHklfInstruction(t,lineNumber);hasHkl=true;break;
     }
     if(key=="CELL"){if(t.Length!=8)throw Error(lineNumber,"CELL needs wavelength and six cell parameters");m.Cell=t.Skip(1).Select(Number).ToArray();m.Records.Add(new Record(line));continue;}
     if(key=="LATT"){if(t.Length!=2)throw Error(lineNumber,"LATT needs one integer");lattice=Integer(t[1]);hasLatt=true;m.Records.Add(new Record(line));continue;}
     if(key=="SYMM"){symmetries.Add(line.Substring(4).Trim());m.Records.Add(new Record(line));continue;}
     if(key=="SFAC"){m.ReadSfac(t,lineNumber,table);if(t.Length>1)m.Records.Add(new Record(line));continue;}
     if(key=="TWST"){
       if(t.Length>2||m.TwstSpecified)throw Error(lineNumber,"Use TWST [domain] only once");
       m.TwstSpecified=true;m.TwinStatisticsDomain=t.Length==2?Integer(t[1]):0;
       if(m.TwinStatisticsDomain<0)throw Error(lineNumber,"Negative TWST domain");
       m.Records.Add(new Record(line));continue;
     }
     if(key=="DISP"){if(t.Length<4||t.Length>5)throw Error(lineNumber,"DISP needs element f-prime f-double-prime [mu]");disp.Add(t);m.Records.Add(new Record(line));continue;}
     if(key=="FVAR"){if(t.Length<2)throw Error(lineNumber,"FVAR needs at least one value");m.FreeVariables.AddRange(t.Skip(1).Select(Number));m.Records.Add(new Record(line));continue;}
     if(key=="L.S."){if(t.Length<2||t.Length>4)throw Error(lineNumber,"L.S. needs 1 to 3 integer arguments: L.S. cycles [rfac [nextra]]");if(t.Length>=3&&Number(t[2])!=0)throw Error(lineNumber,"L.S. second argument (Rfree flag) must be 0");m.Cycles=Integer(t[1]);m.LsExtraParameters=t.Length==4?Integer(t[3]):0;m.Records.Add(new Record(line));continue;}
     if(key=="WGHT"){if(t.Length<2||t.Length>7||t.Skip(3).Take(3).Any(v=>Number(v)!=0))
       throw Error(lineNumber,"Expected WGHT a [b [0 0 0 f]]; c,d,e must be zero");
      m.WeightA=Number(t[1]);m.WeightB=t.Length>=3?Number(t[2]):0;
      m.WeightF=t.Length==7?Number(t[6]):1.0/3.0;
      if(!(m.WeightF>=0&&m.WeightF<=1))throw Error(lineNumber,"WGHT f outside [0,1]");
      if(m.CustomWeightP)m.Notices.Add("WGHT: using specified observed-intensity fraction f="+m.WeightF.ToString("G12",CI)+" with host weighting.");
      if(m.WeightA<0||m.WeightB<0)throw Error(lineNumber,"WGHT parameters must be nonnegative");m.Records.Add(new Record(line));continue;}
     if(key=="XNPD"){
       if(t.Length!=2||m.XnpdSpecified)throw Error(lineNumber,"Expected one XNPD with an ADP lower bound");
       m.XnpdSpecified=true;m.UisoFloor=Number(t[1]);if(m.UisoFloor<=-.5||m.UisoFloor>=5)throw Error(lineNumber,"Unsupported XNPD lower bound");
       m.Notices.Add(m.UisoFloor>0?"XNPD: positive Uiso/principal ADP lower bound enforced by constrained steps. Boundary solutions require review.":"XNPD: non-positive lower bound. NPD results require model repair and must not be reported as converged.");
       m.Records.Add(new Record(line));continue;
     }
     if(key=="DAMP"){m.ReadDamping(t,lineNumber);m.Records.Add(new Record(line));continue;}
     if(key=="SWAT"){m.ReadSwat(t,lineNumber);m.Records.Add(new Record(line));continue;}
     if(key=="EXTI"){if(m.ExtinctionRequested)throw Error(lineNumber,"Use at most one EXTI instruction");if(t.Length>2)throw Error(lineNumber,"EXTI takes at most one optional initial value: EXTI [x]");double extVal=t.Length==2?Number(t[1]):0.0;if(extVal<0.0){m.Notices.Add("EXTI initial value "+extVal.ToString("G8",CI)+" < 0 was reset to 0");extVal=0.0;}m.ExtinctionRequested=true;m.InitialExtinction=extVal;m.Records.Add(new Record(line));continue;}
     if(key=="ABIN"){if(!(t.Length==1||(t.Length==3&&Number(t[1])==1.0&&Number(t[2])==0.0)))throw Error(lineNumber,"Only unparameterized ABIN (reading <model>.fab) is supported");if(!m.HasAbIn){m.HasAbIn=true;m.Records.Add(new Record("ABIN"));}continue;}
     if(key=="OMIT"||key=="SHEL"){m.ReadSelectionInstruction(key,t,lineNumber);m.Records.Add(new Record(line));continue;}
     if(key=="MERG"){if(t.Length!=2||(t[1]!="0"&&t[1]!="1"&&t[1]!="2"&&t[1]!="3"))throw Error(lineNumber,"Only MERG 0, 1, 2 and centric 3 are supported");m.Merge=Integer(t[1]);m.Records.Add(new Record(line));continue;}
     if(key=="NEUT"){
      if(t.Length!=1||m.NeutronProbe||m.Elements.Count!=0)throw Error(lineNumber,"NEUT must appear once, without arguments, before SFAC");
      m.NeutronProbe=true;m.Records.Add(new Record(line));continue;
     }
     if(key=="DEFS"){
       defaults=new ArchiveDefaults(t,lineNumber);
       m.Records.Add(new Record(line));continue;
     }
     if(defaults!=null)t=defaults.Expand(key,t);
     if(key=="ANIS"){anisLines.Add(Tuple.Create(lineNumber,t));continue;}
     if(key=="CONN"||key=="BIND"||key=="FREE"){connLines.Add(Tuple.Create(lineNumber,t));m.Records.Add(new Record(line));continue;}
     if(m.QueueResidueInstruction(key,t,lineNumber)){m.Records.Add(new Record(line));continue;}
     if(key=="SIMU"||key=="DELU"||key=="RIGU"||key=="ISOR"){adpLines.Add(Tuple.Create(lineNumber,t));m.Records.Add(new Record(line));continue;}
     if(key=="PRIG"){if(t.Length!=2||Number(t[1])<=0)throw Error(lineNumber,"PRIG needs one positive p");m.RiguP=Number(t[1]);m.Records.Add(new Record(line));continue;}
     if(key=="EXYZ"||key=="EADP"){exactLines.Add(Tuple.Create(lineNumber,t));m.Records.Add(new Record(line));continue;}
     if(key=="EQIV"){t=ReadEqivTokens(line,t,lineNumber);eqivLines.Add(Tuple.Create(lineNumber,t));m.Records.Add(new Record(string.Join(" ",t)));continue;}
     if(key=="DFIX"||key=="DANG"||key=="SADI"){restraintLines.Add(Tuple.Create(lineNumber,t));m.Records.Add(new Record(line));continue;}
     if(key=="FLAT"){flatLines.Add(Tuple.Create(lineNumber,t));m.Records.Add(new Record(line));continue;}
     if(key=="CHIV"){chivLines.Add(Tuple.Create(lineNumber,t));m.Records.Add(new Record(line));continue;}
     if(key=="SUMP"){sumpLines.Add(Tuple.Create(lineNumber,t));m.Records.Add(new Record(line));continue;}
     if(key=="SAME"){sameLines.Add(new PendingSameInstruction{Line=lineNumber,RefStartAtom=m.Atoms.Count,Tokens=t});m.Records.Add(new Record(line));continue;}
     if(key=="BUMP"){bumpLines.Add(Tuple.Create(lineNumber,t));m.Records.Add(new Record(line));continue;}
     if(key=="AFIX"){
       if(t.Length<2||t.Length>5)throw Error(lineNumber,"AFIX needs code [distance [sof [Uiso]]]");
       int code=Integer(t[1]);
       if(code<0)throw Error(lineNumber,"AFIX code must be nonnegative");
       bool prevOmittedOneShot=(activeOneShot!=null&&activeOneShot.N==0&&activeRigid==null);
       activeHydrogens=null;activeRigid=null;activeOneShot=null;hasAfixSof=false;hasAfixU=false;
       if(code==0){
         if(t.Length!=2)throw Error(lineNumber,"AFIX 0 does not take extra arguments");
         m.Records.Add(new Record(line){IsAfix=true,AfixOutCode=0,OmitInRes=prevOmittedOneShot});continue;
       }
       double dist=t.Length>2?Number(t[2]):0;
       if(dist<0)throw Error(lineNumber,"AFIX distance cannot be negative");
       if(t.Length>3){hasAfixSof=true;afixSof=Number(t[3]);}
       if(t.Length>4){hasAfixU=true;afixU=Number(t[4]);}
       int am=code/10,an=code%10;
       if(!(am==0||IsLocalAfixM(am)||IsFragmentM(am)))throw Error(lineNumber,"Unsupported AFIX "+code);
       if(am>=17&&!m.FragTemplates.ContainsKey(am))throw Error(lineNumber,"Unsupported AFIX "+code+": FRAG "+am+" is not defined");
       if((am==1||am==15||am==16)&&(an==7||an==8))throw Error(lineNumber,"Unsupported AFIX "+code+": m="+am+" has no free torsion axis for n="+an);
       if(an==5){
         if(lastOpenRigid==null)throw Error(lineNumber,"AFIX "+code+" (n=5) requires a preceding rigid group (n=6 or n=9)");
         if(am!=0&&am!=lastOpenRigid.M)throw Error(lineNumber,"AFIX "+code+" m-code conflicts with rigid group AFIX "+lastOpenRigid.Code);
         activeRigid=lastOpenRigid;
         int outM=(lastOpenRigid.N==6&&(lastOpenRigid.M==0||lastOpenRigid.M==5||lastOpenRigid.M==6||lastOpenRigid.M==10||lastOpenRigid.M==11))?am:0;
         m.Records.Add(new Record(line){IsAfix=true,AfixOutCode=outM*10+5,AfixRGroup=lastOpenRigid});continue;
       }
       if(an==6||an==9){
         int idealParent=-1;
         if(IsLocalAfixM(am)){if(lastNormal<0)throw Error(lineNumber,"AFIX "+code+" needs a preceding non-riding parent atom");idealParent=lastNormal;}
         var rg=new RigidGroup{Code=code,M=am,N=an,IdealizeParent=idealParent,Line=lineNumber,Distance=dist,Occupancy=hasAfixSof?afixSof:11,UOverride=hasAfixU?afixU:10.08};
         m.RigidGroups.Add(rg);activeRigid=rg;lastOpenRigid=rg;
         int outCode=(an==6&&(am==0||am==5||am==6||am==10||am==11))?code:an;
         m.Records.Add(new Record(line){IsAfix=true,AfixOutCode=outCode,AfixRGroup=rg});continue;
       }
       if(an==3||an==4||an==7||an==8){
         if(lastNormal<0)throw Error(lineNumber,"AFIX "+code+" needs a preceding non-riding parent atom");
         var hg=new HydrogenGroup{Code=code,Line=lineNumber,Parent=lastNormal,Distance=dist,ExplicitDistance=t.Length>2,Occupancy=hasAfixSof?afixSof:11,UOverride=hasAfixU?afixU:10.08};
         m.Hydrogens.Add(hg);activeHydrogens=hg;
         bool stripM=IsFragmentM(am)||((an==7||an==8)&&(am==2||am==4||am==9));
         m.Records.Add(new Record(line){IsAfix=true,AfixOutCode=stripM?an:code,AfixHGroup=hg});continue;
       }
       if(IsLocalAfixM(am)&&lastNormal<0)throw Error(lineNumber,"AFIX "+code+" needs a preceding non-riding parent atom");
       var og=new OneShotAfixGroup{Code=code,M=am,N=an,Parent=IsLocalAfixM(am)?lastNormal:-1,Line=lineNumber,Distance=dist};
       m.OneShotAfixGroups.Add(og);activeOneShot=og;
       m.Records.Add(new Record(line){IsAfix=true,AfixOutCode=an,OmitInRes=(an==0)});continue;
     }
     if(key=="TWIN"){m.ParseTwinInstruction(t,lineNumber);m.Records.Add(new Record(line));continue;}
     if(key=="BASF"){m.ParseBasfInstruction(t,lineNumber);m.Records.Add(new Record(line));continue;}
     if(key=="PART"){m.ReadPart(t,lineNumber,out activePart,out partOccupancy);m.Records.Add(new Record("PART "+activePart.ToString(CI)));continue;}
     if(key=="RESI"){m.SetResidue(t,lineNumber);m.Records.Add(new Record(line));continue;}
     if(key=="UNIT"||key=="ZERR"||key=="TEMP"||key=="SIZE"){m.Records.Add(new Record(line));continue;}
     if(key=="CONF"){confLines.Add(Tuple.Create(lineNumber,t));m.Records.Add(new Record(line));continue;}
     if(key=="HTAB"){htabLines.Add(Tuple.Create(lineNumber,t));m.Records.Add(new Record(line));continue;}
     if(key=="MPLA"&&t.Length==1){m.Notices.Add("Empty MPLA at line "+lineNumber+" has no plane definitions.");m.Records.Add(new Record(line));continue;}
     if(key=="MPLA"){mplaLines.Add(Tuple.Create(lineNumber,t));m.Records.Add(new Record(line));continue;}
     if(key=="LIST"){
      if(t.Length>3)throw Error(lineNumber,"LIST takes at most 2 arguments: LIST [code [multiplier]]");
      int lc=t.Length>=2?Integer(t[1]):0;
      if(lc<-11||lc>11)throw Error(lineNumber,"LIST code "+lc+" out of SHELXL range (-11..11)");
      if(t.Length==3){
       double lmult=Number(t[2]);
       if(!(lmult>0.0))throw Error(lineNumber,"LIST multiplier must be positive (zero would erase all intensities)");
       m.HasExplicitListMultiplier=true;m.ListMultiplier=lmult;
      }else{
       m.HasExplicitListMultiplier=false;m.ListMultiplier=1.0;
      }
      m.HasExplicitList=true;m.RawListCode=lc;m.ListCode=Math.Abs(lc);
      m.Records.Add(new Record(line));continue;
     }
     if(key.StartsWith("RTAB_",StringComparison.Ordinal)&&Regex.IsMatch(key,@"^RTAB_([A-Z0-9]+|\*)$")){
       m.Records.Add(new Record(line));m.Notices.Add("Residue RTAB retained as a report request only, no RTAB output is generated: "+line);continue;
     }
     if(key=="ACTA"||key=="FMAP"||key=="PLAN"||key=="BOND"||key=="BOND$H"||key=="MORE"||key=="WPDB"||key=="RTAB"||key=="GRID"){if(key=="FMAP")m.ReadFmap(t,lineNumber);if(key=="MORE"&&t.Length>=2){int ml;if(int.TryParse(t[1],NumberStyles.Integer,CI,out ml))m.MoreLevel=ml;}if(key=="ACTA"){if(!m.HasExplicitList){m.ListCode=4;m.RawListCode=4;}}m.Records.Add(new Record(line));continue;}
     if(key=="END")break;
     int sfac;if(t.Length>=7&&int.TryParse(t[1],out sfac)&&sfac>=1&&sfac<=m.Elements.Count){
       if(t.Length==8&&shelxt){
         Number(t[7]);Array.Resize(ref t,7);
         if(!peakNoted)m.Notices.Add("SHELXT solution: terminal peak heights after Uiso are diagnostic only and omitted from refined atoms.");
         peakNoted=true;
       }
       if(t.Length!=7&&t.Length!=12)throw Error(lineNumber,"Atom needs x y z SOF Uiso or x y z SOF U11 U22 U33 U23 U13 U12");
       if(!IsValidAtomLabel(t[0]))throw Error(lineNumber,"Invalid atom label or Q peak in atom list");
       t[0]=m.QualifyAtomLabel(t[0],activePart,sfac-1,lineNumber,seenLabels);
       var atom=new Atom{Name=t[0],Element=sfac-1,Line=lineNumber,Part=activePart,Isotropic=t.Length==7};for(int j=2;j<t.Length;j++)atom.Raw[j-2]=Number(t[j]);
       atom.CoordinateHalfUnits=new[]{CoordinateHalfUnit(t[2]),CoordinateHalfUnit(t[3]),CoordinateHalfUnit(t[4])};
       if(hasAfixSof&&afixSof!=11)atom.Raw[3]=afixSof;
       if(hasAfixU&&afixU!=10.08&&atom.Isotropic)atom.Raw[4]=afixU;
       if(activeHydrogens!=null){
         atom.RidingParent=activeHydrogens.Parent;activeHydrogens.Atoms.Add(m.Atoms.Count);
       }else if(activeRigid!=null){
         atom.RigidGroup=m.RigidGroups.IndexOf(activeRigid);
         if(activeRigid.Atoms.Count==0){activeRigid.Pivot=m.Atoms.Count;atom.IsRigidPivot=true;}
         activeRigid.Atoms.Add(m.Atoms.Count);
       }else if(activeOneShot!=null){
         activeOneShot.Atoms.Add(m.Atoms.Count);
         if(activeOneShot.N==1){atom.AfixFixedXyz=true;atom.AfixFixedSofU=true;}
         else if(activeOneShot.N==2){atom.AfixFixedSofU=true;}
       }
       if(partOccupancy.HasValue)atom.Raw[3]=partOccupancy.Value;
       // Preserve legacy hydrogen multipliers and the complementary split-site convention.
       // A small negative non-H Uiso is an independent parameter from a prior cycle.
       if(atom.Isotropic&&atom.Raw[4]<0&&(atom.Raw[4]<=-.5||HydrogenSymbol(m.Elements[atom.Element].Name))){if(lastNormal<0||HydrogenSymbol(m.Elements[m.Atoms[lastNormal].Element].Name))throw Error(lineNumber,"Negative Uiso requires a preceding non-H parent");
        if(!HydrogenSymbol(m.Elements[atom.Element].Name)){
         Atom parent=m.Atoms[lastNormal];
         if(lastNormal!=m.Atoms.Count-1||parent.Element!=atom.Element||atom.Part==0||parent.Part==0||parent.Part==atom.Part||parent.Isotropic||parent.Raw[3]!=-atom.Raw[3]||Math.Abs(atom.Raw[3])<20)throw Error(lineNumber,"Negative non-H Uiso needs adjacent complementary split sites of one element with Uani parent");
         m.Notices.Add(atom.Name+" negative Uiso linked to split-site Ueq of "+parent.Name);
        }atom.UParent=lastNormal;atom.UMultiplier=-atom.Raw[4];if(atom.UMultiplier>5)throw Error(lineNumber,"Hydrogen Uiso multiplier must be between 0 and 5");}
       if(atom.Part<0&&activeHydrogens!=null&&m.SplitTranslation(atom,activeHydrogens,exactLines)){
         // The next AFIX applies to this local split site. Limit this
         // convention to a sequence of pure translation groups.
         int next=i+1;
         while(next<lines.Length&&(string.IsNullOrWhiteSpace(lines[next])||lines[next].StartsWith("REM ",StringComparison.OrdinalIgnoreCase)))next++;
         if(next>=lines.Length||!Regex.IsMatch(lines[next],@"(?i)^AFIX\s+3\s*(?:!.*)?$"))
           throw Error(lineNumber,"Cross-PART AFIX 3 requires a separate translation group for the split site");
         lastNormal=m.Atoms.Count;
       }else m.ValidatePartParents(atom);
       if(activeHydrogens==null&&!HydrogenSymbol(m.Elements[atom.Element].Name))lastNormal=m.Atoms.Count;
       m.Atoms.Add(atom);m.Records.Add(new Record(line){Atom=atom});continue;
     }
     throw Error(lineNumber,"Unsupported instruction or malformed atom: "+key);
   }
   if(activeFrag!=null)throw Error(activeFrag.Line,"Unterminated FRAG "+activeFrag.Code+"; insert FEND");
   FcfWriter.DescribeScaling(m);
   if(!hasHkl||m.Cell==null||m.Atoms.Count==0||m.Elements.Count==0||!hasLatt)throw new Exception("Required: CELL, LATT, SFAC, atoms and HKLF 4/5");
   if(cycles>=0)m.Cycles=cycles;if(m.Cycles<0||m.Cycles>100)throw new Exception("Cycle count must be 0..100");
   if(disp.Any(v=>v.Length==4))m.Notices.Add("DISP without atomic mu: using tabulated attenuation. Standard RES completes mu for SHELXL.");
   foreach(var alias in m.Elements.Where(e=>e.SfacAlias!=null)){
    if(m.Elements.Count(e=>e.Name==alias.Name)!=1||disp.Any(d=>string.Equals(d[1],alias.Name,StringComparison.OrdinalIgnoreCase)||string.Equals(d[1],alias.SfacAlias,StringComparison.OrdinalIgnoreCase)))
     throw new Exception("SFAC numeric type labels require an unambiguous element with no corresponding DISP: "+alias.SfacAlias);
   }
   m.BuildMetric();m.InitializeSymmetry(lattice,symmetries);foreach(string[] d in disp){Element e=m.Elements.Find(x=>x.Name.Equals(d[1],StringComparison.OrdinalIgnoreCase));if(e==null)throw new Exception("DISP element absent from SFAC: "+d[1]);e.Fp=Number(d[2]);e.Fpp=Number(d[3]);e.HasDisp=true;e.ExplicitDisp=true;e.DispersionSource="Neutral factors: International Tables C (1992), cctbx it1992; anomalous corrections: supplied DISP";}
   if(m.NeutronProbe){
    if(anisLines.Count!=0||adpLines.Any(r=>!r.Item2[0].Equals("RIGU",StringComparison.OrdinalIgnoreCase))||
       restraintLines.Count+flatLines.Count+chivLines.Count+sameLines.Count+bumpLines.Count+sumpLines.Count+exactLines.Count!=0)
     throw new Exception("NEUT currently requires explicit atom ADPs; only RIGU restraints are supported");
    m.ConfigureNeutrons(disp,normalScattering);
   }
   if(m.Elements.Any(x=>!x.HasDisp)){
    if(normalScattering){
     foreach(Element e in m.Elements)if(!e.HasDisp){e.Fp=0;e.Fpp=0;e.HasDisp=true;e.ExplicitDisp=false;e.DispersionSource="International Tables Vol C Table 6.1.1.4 (normal scattering: fp=fpp=0)";}
     m.Notices.Add("Explicit normal-scattering approximation: unspecified DISP values are zero. Not an absolute-structure analysis.");
    }else{
     foreach(Element e in m.Elements)if(!e.HasDisp){
      double fp,fpp;string src;
      if(!AnomalousDispersion.TryLookup(e.Name=="D"?"H":e.Name,m.Cell[0],out fp,out fpp,out src))
       throw new Exception("Built-in anomalous dispersion unavailable for SFAC '"+e.Name+"' at wavelength "+m.Cell[0].ToString("G12",CI)+" A; supply explicit DISP "+e.Name+" fp fpp mu or select --normal-scattering");
      e.Fp=fp;e.Fpp=fpp;e.HasDisp=true;e.ExplicitDisp=false;e.DispersionSource=src;
     }
    }
   }
    if(m.Elements.Any(e=>!e.ExplicitDisp&&e.DispersionSource!=null&&e.DispersionSource.Contains("Cromer-Liberman")))
     m.Notices.Add("Wavelength-specific anomalous dispersion (Cromer-Liberman). For external comparisons at this wavelength check f' and f'' in both CIFs, or provide matching DISP instructions.");
    if(m.ExtinctionRequested&&m.InitialExtinction>100.0)
     m.Notices.Add("Large EXTI starting value. Verify scattering factors and the wavelength, inspect OSF/EXTI correlations and undamped shifts. Finite-cycle differences may be large.");
   m.ExpandResidueInstructions(adpLines,sameLines,restraintLines,flatLines,htabLines,exactLines,mplaLines);
   m.ParseEquivalents(eqivLines);
   if(m.Merge==1&&(m.IsHklf5||m.TwinExplicit||m.BasfInitialValues.Count!=0))
    throw new Exception("MERG 1 is limited to untwinned HKLF 4 observations.");
   m.PrepareTwinConfiguration();
   if(m.Merge==3&&!m.Centric)throw new Exception("MERG 3 currently supported only for centrosymmetric data (identical to MERG 2).");
   if(m.TwstSpecified){
    if(m.TwinStatisticsDomain>m.TwinComponentCount)throw new Exception("TWST requests a component outside the twin model");
    if(!m.IsHklf5&&m.TwinStatisticsDomain>1)throw new Exception("Specific TWST domain > 1 requires HKLF 5 in this release");
    m.Notices.Add("TWST "+m.TwinStatisticsDomain+" affects collection statistics only. All eligible twin components remain in least squares.");
   }
StageWatch.Next("connect");
   m.ApplyAnisInstructions(anisLines);
   ModelLimits.Atoms(m.Atoms.Count);m.InitializeConnectivity(connLines);m.ValidateHydrogens();m.PreparePreParameterAfix();m.InitializeExactConstraints(exactLines);m.ConstrainSites();m.ValidateExactSites();m.BuildParameters();m.InitializeSiteParameters();ModelLimits.Parameters(m.Parameters.Count,"Model after exact site constraints");m.InitializeHydrogens();
   var singlePairSadi=m.PendingSingletons(restraintLines,sameLines.Count);
   m.ReadGeometryInstructions(restraintLines);m.ReadExtendedInstructions(flatLines,chivLines,sumpLines,sameLines,bumpLines);m.CheckSingletons(singlePairSadi);m.ReadAdpInstructions(adpLines);m.ReadGeometryTableInstructions(confLines,htabLines,mplaLines);
   m.NormalScatteringInput=normalScattering;
StageWatch.Next("hkl");
   m.ReadReflections();
StageWatch.Next("fab");
   if(m.BeyondBraggCount>0)m.Notices.Add(m.BraggNotice().Trim());
   if(!m.HasAbIn&&!string.IsNullOrEmpty(explicitFabPath))throw new Exception("--fab requires an ABIN instruction in the input model (or use --compute-mask olex2|platon)");
   if(m.HasAbIn)m.LoadSolventMask();
StageWatch.Next("scatter");
   int nr=m.Reflections.Count,ne=m.Elements.Count;
   m.Scattering=new double[nr*ne*2];
   System.Threading.Tasks.Parallel.For(0,nr,r=>{
    double s2=m.Reflections[r].S2;int ro=r*ne;
    for(int e=0;e<ne;e++){
     Element el=m.Elements[e];double f=el.C+el.Fp;
     f+=el.A[0]*Math.Exp(-el.B[0]*s2)+el.A[1]*Math.Exp(-el.B[1]*s2)+el.A[2]*Math.Exp(-el.B[2]*s2)+el.A[3]*Math.Exp(-el.B[3]*s2);
     int o=(ro+e)*2;m.Scattering[o]=f;m.Scattering[o+1]=el.Fpp;
    }
   });
   if(m.InversionTwinRequested)m.EnableInversionTwin();
   
   if(!m.PrepareNpdInput())throw new Exception("Initial model has invalid scale, occupancy or displacement parameters"+m.InitialModelDetails());return m;
 }
 void BuildMetric(){if(Cell[0]<=0||Cell.Skip(1).Take(3).Any(x=>x<=0)||Cell.Skip(4).Any(x=>x<=0||x>=180))throw new Exception("Invalid CELL");double a=Cell[1],b=Cell[2],c=Cell[3],ca=Math.Cos(Cell[4]*Math.PI/180),cb=Math.Cos(Cell[5]*Math.PI/180),cg=Math.Cos(Cell[6]*Math.PI/180);Metric=new[]{a*a,b*b,c*c,a*b*cg,a*c*cb,b*c*ca};double aa=Metric[0],bb=Metric[1],cc=Metric[2],ab=Metric[3],ac=Metric[4],bc=Metric[5];double det=aa*bb*cc+2*ab*ac*bc-aa*bc*bc-bb*ac*ac-cc*ab*ab;if(det<=0)throw new Exception("Degenerate cell");InverseMetric=new[]{(bb*cc-bc*bc)/det,(aa*cc-ac*ac)/det,(aa*bb-ab*ab)/det,(ac*bc-ab*cc)/det,(ab*bc-ac*bb)/det,(ab*ac-aa*bc)/det};Reciprocal=new[]{Math.Sqrt(InverseMetric[0]),Math.Sqrt(InverseMetric[1]),Math.Sqrt(InverseMetric[2])};cachedOrthogonal=null;cachedUeq=null;}
 public static double Quadratic(double[] g,double x,double y,double z){return g[0]*x*x+g[1]*y*y+g[2]*z*z+2*g[3]*x*y+2*g[4]*x*z+2*g[5]*y*z;}
 void BuildParameters(){if(FreeVariables.Count==0)FreeVariables.Add(1);Parameters.Add(new Parameter("scale(F)",FreeVariables[0]));Map=Enumerable.Repeat(-1,Atoms.Count*10).ToArray();Coefficient=new double[Map.Length];
   SetOriginGauge();
   for(int ai=0;ai<Atoms.Count;ai++){Atom a=Atoms[ai];int count=a.Isotropic?5:10;for(int j=0;j<count;j++){if(SharedSlot(ai,j)!=ai*10+j)continue;
       if((j<3&&(a.RidingParent>=0||(a.RigidGroup>=0&&!a.IsRigidPivot)))||(j==4&&a.UParent>=0)){a.Base[j]=a.Raw[j];continue;}
       if(j<3&&a.AfixFixedXyz){a.Base[j]=Initial(a,j);continue;}
       double raw=a.Raw[j],p;int code=(int)Math.Round(raw/10,MidpointRounding.AwayFromZero),index=-1;double coeff=1,offset=0;
       if(j>=3&&a.AfixFixedSofU&&(a.AfixFixedXyz||Math.Abs(code)<2)){a.Base[j]=Initial(a,j);continue;}
       if(code==0){p=raw;if(!a.Anchor[j]){index=Parameters.Count;Parameters.Add(new Parameter(a.Name+"."+j,p));}else offset=p;}
       else if(code==1){p=raw-10;offset=p;}
       else {int fv=Math.Abs(code);p=raw-10*code;if(fv<2||fv>FreeVariables.Count)throw Error(a.Line,"Undefined/reserved free variable "+fv);if(!fvMap.TryGetValue(fv,out index)){index=Parameters.Count;Parameters.Add(new Parameter("FVAR"+fv,FreeVariables[fv-1]));fvMap[fv]=index;}coeff=p;offset=code<0?-p:0;}
       a.Base[j]=offset;Map[ai*10+j]=index;Coefficient[ai*10+j]=coeff;
     }}
   ApplySharedMappings();
   AddRigidGroupParameters();
   foreach(HydrogenGroup group in Hydrogens){
    int n=group.Code%10;
    if(n==7||n==8){group.TorsionParameter=Parameters.Count;Parameters.Add(new Parameter(Atoms[group.Parent].Name+".H_torsion(rad)",0));}
    if(n==4||n==8){group.ScaleParameter=Parameters.Count;Parameters.Add(new Parameter(Atoms[group.Parent].Name+".H_stretch",1.0));}
   }
   if(ExtinctionRequested){ExtinctionIndex=Parameters.Count;Parameters.Add(new Parameter("EXTI",InitialExtinction));}
   AddSwat();
   AddMultiTwinBasfParameters();
 }
 public double[] Packed(){var p=new double[Atoms.Count*10];for(int i=0;i<p.Length;i++){int a=i/10,j=i%10;p[i]=Atoms[a].Base[j]+(Map[i]>=0?Coefficient[i]*Parameters[Map[i]].Value:0);}ApplySiteParameters(p);ApplyRigidGroups(p);if(rigidFollowers!=null)ApplyRigidFollowers(p);ApplyHydrogens(p);return p;}
 public bool Valid(){double[] p;return Valid(out p);}
 internal bool Valid(out double[] p){
  p=null;
  for(int i=0;i<Restraints.Count;i++)if(Restraints[i].TargetAt(this)<=0)return false;
  if(Parameters[0].Value<=1e-12)return false;
  if(SwatIndex>=0&&(Parameters[SwatIndex].Value<0||Parameters[SwatIndex].Value>=1||Parameters[SwatIndex+1].Value<0))return false;
  if(ExtinctionIndex>=0&&Parameters[ExtinctionIndex].Value<0.0)return false;
  for(int i=0;i<Parameters.Count;i++){double v=Parameters[i].Value;if(double.IsNaN(v)||double.IsInfinity(v))return false;}
  if(BasfParameterIndices!=null){
   double sumBasf=0;
   for(int i=0;i<BasfParameterIndices.Length;i++){double bv=Parameters[BasfParameterIndices[i]].Value;if(bv<-0.75||bv>1.75)return false;sumBasf+=bv;}
   if(1.0-sumBasf<-0.75||1.0-sumBasf>1.75)return false;
  }
  for(int i=0;i<RigidGroups.Count;i++){int sp=RigidGroups[i].ScaleParameter;if(sp>=0){double sv=Parameters[sp].Value;if(sv<=0.1||sv>=10.0)return false;}}
  for(int i=0;i<Hydrogens.Count;i++){int sp=Hydrogens[i].ScaleParameter;if(sp>=0){double sv=Parameters[sp].Value;if(sv<=0.1||sv>=10.0)return false;}}
  p=Packed();
  for(int a=0;a<Atoms.Count;a++){
   int i=a*10;if(p[i+3]<0||p[i+3]>1.0/(SiteOrders==null?1:SiteOrders[a])+1e-5)return false;
   if(!AdpFeasible(p,a))return false;
  }
  return !RecoveryActive||NextRidingUFeasible(p);
 }
 static bool IsPureSpanInt(string s,int start,int end){
  while(start<end&&s[start]<=' ')start++;
  while(end>start&&s[end-1]<=' ')end--;
  if(start>=end)return false;
  if(s[start]=='-'||s[start]=='+')start++;
  if(start>=end)return false;
  for(int i=start;i<end;i++){char c=s[i];if(c<'0'||c>'9')return false;}
  return true;
 }
 static int ParseSpanInt(string s,int start,int end){
  while(start<end&&s[start]<=' ')start++;
  while(end>start&&s[end-1]<=' ')end--;
  if(start>=end)throw new FormatException("Empty integer field");
  int sign=1;
  if(s[start]=='-'){sign=-1;start++;}else if(s[start]=='+')start++;
  if(start>=end)throw new FormatException("Invalid integer field");
  long v=0;
  for(int i=start;i<end;i++){
   char c=s[i];if(c<'0'||c>'9')return Integer(s.Substring(start-(sign<0?1:0),end-start+(sign<0?1:0)));
   v=v*10+(c-'0');if(v>int.MaxValue)return Integer(s.Substring(start-(sign<0?1:0),end-start+(sign<0?1:0)));
  }
  return (int)(sign*v);
 }
 static double ParseSpanDouble(string s,int start,int end){
  while(start<end&&s[start]<=' ')start++;
  while(end>start&&s[end-1]<=' ')end--;
  if(start>=end)throw new FormatException("Empty numeric field");
  int p=start,sign=1;
  if(s[p]=='-'){sign=-1;p++;}else if(s[p]=='+')p++;
  long mant=0;int digits=0,fracDigits=0;bool seenDot=false;
  for(;p<end;p++){
   char c=s[p];
   if(c>='0'&&c<='9'){
    if(digits<18){mant=mant*10+(c-'0');digits++;if(seenDot)fracDigits++;}
    else return Number(s.Substring(start,end-start));
   }else if(c=='.'&&!seenDot){
    seenDot=true;
   }else{
    return Number(s.Substring(start,end-start));
   }
  }
  if(digits==0)throw new FormatException("Invalid numeric field");
  double val=sign*(double)mant;
  if(fracDigits>0){
   switch(fracDigits){
    case 1:val/=10.0;break;case 2:val/=100.0;break;case 3:val/=1000.0;break;case 4:val/=10000.0;break;
    case 5:val/=100000.0;break;case 6:val/=1000000.0;break;case 7:val/=10000000.0;break;case 8:val/=100000000.0;break;
    default:val/=Math.Pow(10,fracDigits);break;
   }
  }
  return val;
 }
 struct RawHklRow { public int H,K,L,Line,BatchM; public bool HasBatchM; public double Intensity,Sigma; }
 sealed class CachedHklFile {
  public bool Hklf5,CheckedArchive;
  public int ExtraLayout,SignedCount; public string ColumnWarning;
  public string Path,Sha256,RawText,ArchiveText,ComputingSolution;public int ArchiveChecksum;public long Length;public DateTime LastWriteUtc;
  public RawHklRow[] Rows;public int[] Limits;
 }
 sealed class CachedMergedHkl4 {
  public string Key;
  public int RawReflectionCount,ExcludedInputCount,ClippedReflectionCount,ClippedMergedReflectionCount,BraggCount;
  public double MergingRint,MergingRsigma;
  public Reflection[] Reflections;
  public MergeGroupStatistics[] MergeStats;
  public ReflectionAudit[] Audit;
  public RawPoint[] FastRows;
  public string[] AddedNotices;
 }
 // Worker-only LRU for immutable input rows. Every request reads and
 // hashes the source before lookup. Bound both raw bytes and row count.
 static readonly LinkedList<CachedHklFile> rawLru=new LinkedList<CachedHklFile>();
 static readonly LinkedList<CachedMergedHkl4> mergedLru=new LinkedList<CachedMergedHkl4>();
 static long cachedByteCount,cachedMergeCount;
 bool WorkerInput {get{return sourceLease!=null&&sourceLease.WorkerJob;}}
 static CachedHklFile lastHklCache;
 static CachedMergedHkl4 lastMergedHkl4Cache;
 static readonly object hklCacheLock=new object();
 void NoticeIntegrationColumns(int width){Notices.Add("HKLF 4: validated additional numeric integration columns ("+width+" characters/record), preserved in the archive, not used in least squares.");}
 void ReadReflections(){
   var fi=new FileInfo(Hkl);
   if(!fi.Exists)throw new FileNotFoundException("HKL file not found",Hkl);
   HklFileLength=fi.Length;HklLastWriteUtc=fi.LastWriteTimeUtc;
   byte[] rawBytes=Snapshot(Hkl,out HklSha256);
   CachedHklFile cached=null;
   lock(hklCacheLock){
     if(WorkerInput){
      for(var it=rawLru.First;it!=null;it=it.Next)if(it.Value.Sha256==HklSha256&&it.Value.Hklf5==IsHklf5){
       cached=it.Value;rawLru.Remove(it);rawLru.AddFirst(it);break;
      }
     }else if(lastHklCache!=null&&lastHklCache.Sha256==HklSha256&&lastHklCache.Hklf5==IsHklf5){
       cached=lastHklCache;
     }
   }
   if(cached!=null&&cached.ColumnWarning!=null)Notices.Add(cached.ColumnWarning);
   if(cached!=null&&cached.SignedCount!=0)ValidateSignedBatches(cached.Rows);
   RawHklRow[] parsedRows;
   if(cached!=null){
     if(cached.ExtraLayout>0)NoticeIntegrationColumns(cached.ExtraLayout);
     HklSha256=cached.Sha256;HklRawText=cached.RawText;HklArchiveText=cached.ArchiveText;CheckedHklArchive=cached.CheckedArchive?cached.ArchiveText:null;HklArchiveChecksum=cached.ArchiveChecksum;HklComputingSolution=cached.ComputingSolution;parsedRows=cached.Rows;RawReflectionLimits=cached.Limits!=null?(int[])cached.Limits.Clone():null;
   }else{
     HklRawText=Encoding.UTF8.GetString(rawBytes);
     if(HklRawText.Length>0&&HklRawText[0]=='\uFEFF')HklRawText=HklRawText.Substring(1);
     int pos,len=HklRawText.Length,extraLayout,signedBatches,misaligned;
     parsedRows=ReadHklParts(out pos,out extraLayout,out signedBatches,out misaligned);
     string hklSol=null;
     while(pos<len){
       int ls=pos;
       while(pos<len&&HklRawText[pos]!='\n'&&HklRawText[pos]!='\r')pos++;
       int le=pos;
       if(pos<len&&HklRawText[pos]=='\r')pos++;
       if(pos<len&&HklRawText[pos]=='\n')pos++;
       if(le>ls){
         string tailLine=HklRawText.Substring(ls,le-ls).Trim();
         if(tailLine.StartsWith("_computing_structure_solution",StringComparison.OrdinalIgnoreCase)){
           string rest=tailLine.Substring("_computing_structure_solution".Length).Trim();
           if(rest.Length>=2&&((rest[0]=='\''&&rest[rest.Length-1]=='\'')||(rest[0]=='"'&&rest[rest.Length-1]=='"')))rest=rest.Substring(1,rest.Length-2).Trim();
           if(rest.Length>0&&rest!="?")hklSol=rest;
         }
       }
     }
     HklComputingSolution=hklSol;
     lock(hklCacheLock){
       var entry=new CachedHklFile{CheckedArchive=CheckedHklArchive!=null,Hklf5=IsHklf5,ExtraLayout=extraLayout,SignedCount=signedBatches,ColumnWarning=misaligned==0?null:Notices.Find(t=>t.Contains("has an index crossing column 12")),Path=Hkl,Length=HklFileLength,LastWriteUtc=HklLastWriteUtc,Sha256=HklSha256,RawText=HklRawText,ArchiveText=HklArchiveText,ArchiveChecksum=HklArchiveChecksum,ComputingSolution=HklComputingSolution,Rows=parsedRows,Limits=RawReflectionLimits!=null?(int[])RawReflectionLimits.Clone():null};
       if(WorkerInput){
        rawLru.AddFirst(entry);cachedByteCount+=entry.Length;
        while(rawLru.Count>12||cachedByteCount>24L*1024*1024){
         cachedByteCount-=rawLru.Last.Value.Length;rawLru.RemoveLast();
        }
       }else if(sourceLease==null)lastHklCache=entry;
     }
   }
   int hklfPreRejected=0;
   if(IsHklf5){LoadClusterSelection(parsedRows);return;}
   if(HasHklfTransform){
     var txRows=new List<RawHklRow>(parsedRows.Length);
     int tMinH=int.MaxValue,tMaxH=int.MinValue,tMinK=int.MaxValue,tMaxK=int.MinValue,tMinL=int.MaxValue,tMaxL=int.MinValue;
     for(int i=0;i<parsedRows.Length;i++){
       RawHklRow r=parsedRows[i];
       int th=r.H,tk=r.K,tl=r.L;
       if(HklfMatrix!=null){
         double fh=HklfMatrix[0]*r.H+HklfMatrix[1]*r.K+HklfMatrix[2]*r.L;
         double fk=HklfMatrix[3]*r.H+HklfMatrix[4]*r.K+HklfMatrix[5]*r.L;
         double fl=HklfMatrix[6]*r.H+HklfMatrix[7]*r.K+HklfMatrix[8]*r.L;
         th=(int)Math.Round(fh);tk=(int)Math.Round(fk);tl=(int)Math.Round(fl);
         if(Math.Abs(fh-th)>0.01||Math.Abs(fk-tk)>0.01||Math.Abs(fl-tl)>0.01||(th==0&&tk==0&&tl==0)){hklfPreRejected++;continue;}
       }
       if(th<tMinH)tMinH=th;if(th>tMaxH)tMaxH=th;
       if(tk<tMinK)tMinK=tk;if(tk>tMaxK)tMaxK=tk;
       if(tl<tMinL)tMinL=tl;if(tl>tMaxL)tMaxL=tl;
       txRows.Add(new RawHklRow{H=th,K=tk,L=tl,Intensity=r.Intensity*HklfScale,Sigma=(r.Sigma*HklfScale)*HklfWeightScale,Line=r.Line,BatchM=r.BatchM,HasBatchM=r.HasBatchM});
     }
     if(hklfPreRejected>0)Notices.Add("WARNING: "+hklfPreRejected+" input rows rejected before HKLF 4 selection (nonintegral or zero transformed index). Counted in totals, not in post-transform row audit.");
     parsedRows=txRows.ToArray();
     RawReflectionLimits=parsedRows.Length>0?new[]{tMinH,tMaxH,tMinK,tMaxK,tMinL,tMaxL}:null;
   }
   // Fast CLI output never requests the full per-input audit CSV.
   // Preserve original, pre-selection observations in a contiguous snapshot
   // for CIF collection statistics. Ordinary API and full output keep
   // their reference-based audit, including rejection strings and links.
   bool compact=sourceLease!=null&&sourceLease.CompactHkl&&Merge>=2&&!IsMultiDomainTwin
                &&!HasHklfTransform&&parsedRows.Length>=1024;
   string mergedKey=null;
   if((sourceLease==null||WorkerInput)&&!IsMultiDomainTwin&&!string.IsNullOrEmpty(HklSha256)){
     var kb=new StringBuilder(256);
     kb.Append(HklSha256).Append('|').Append(Merge).Append('|').Append(SpaceGroupNumber).Append('|').Append(Setting).Append('|');
     for(int i=0;i<Symmetry.Count;i++)kb.Append(Symmetry[i].Xyz).Append(';');
     kb.Append('|');
     for(int i=0;i<Cell.Length;i++)kb.Append(Cell[i].ToString("G17",CI)).Append(',');
     kb.Append('|').Append(OmitThreshold.ToString("G17",CI)).Append('|').Append(OmitTwoTheta.ToString("G17",CI))
       .Append('|').Append(LowResolution.ToString("G17",CI)).Append('|').Append(HighResolution.ToString("G17",CI)).Append('|');
     for(int i=0;i<OmitIndices.Count;i++)kb.Append(OmitIndices[i][0]).Append(',').Append(OmitIndices[i][1]).Append(',').Append(OmitIndices[i][2]).Append(';');
     kb.Append('|').Append(GenerateCif?'1':'0').Append('|').Append(ExtinctionRequested?'1':'0').Append('|').Append(HklfCacheKey());
     if(compact)kb.Append("|compact25");
     mergedKey=kb.ToString();
     CachedMergedHkl4 mc=null;
     lock(hklCacheLock){
      if(WorkerInput){
       for(var it=mergedLru.First;it!=null;it=it.Next)if(it.Value.Key==mergedKey){
        mc=it.Value;mergedLru.Remove(it);mergedLru.AddFirst(it);break;
       }
      }else if(lastMergedHkl4Cache!=null&&lastMergedHkl4Cache.Key==mergedKey)mc=lastMergedHkl4Cache;
     }
     if(mc!=null){
       RawReflectionCount=mc.RawReflectionCount;BeyondBraggCount=mc.BraggCount;
       ExcludedInputCount=mc.ExcludedInputCount;
       ClippedReflectionCount=mc.ClippedReflectionCount;
       ClippedMergedReflectionCount=mc.ClippedMergedReflectionCount;
       MergingRint=mc.MergingRint;
       MergingRsigma=mc.MergingRsigma;
       Reflections=new List<Reflection>(mc.Reflections.Length);
       for(int i=0;i<mc.Reflections.Length;i++){
         Reflection s=mc.Reflections[i];
         var c=WorkerInput?s:new Reflection{H=s.H,K=s.K,L=s.L,PrimaryDomain=s.PrimaryDomain,Observed=s.Observed,OriginalObserved=s.OriginalObserved,Sigma=s.Sigma,S2=s.S2,ExtinctionG=s.ExtinctionG,UseForRefinement=s.UseForRefinement,Line=s.Line,InputLines=s.InputLines};
         Reflections.Add(c);
         if(!WorkerInput)c.GroupStatistics=mc.MergeStats[i];
       }
       if(WorkerInput){ReflectionAudit.AddRange(mc.Audit);FastRows=mc.FastRows;}
       else {
       ReflectionAudit.Capacity=mc.Audit.Length;
       for(int i=0;i<mc.Audit.Length;i++){
         ReflectionAudit sa=mc.Audit[i];Reflection sq=sa.Input;
         var cq=new Reflection{H=sq.H,K=sq.K,L=sq.L,PrimaryDomain=sq.PrimaryDomain,Observed=sq.Observed,OriginalObserved=sq.OriginalObserved,Sigma=sq.Sigma,S2=sq.S2,ExtinctionG=sq.ExtinctionG,UseForRefinement=sq.UseForRefinement,Line=sq.Line,InputLines=sq.InputLines};
         ReflectionAudit.Add(new ReflectionAudit{Input=cq,Reason=sa.Reason,OutputIndex=sa.OutputIndex});
       }
       }
       for(int i=0;i<mc.AddedNotices.Length;i++)Notices.Add(mc.AddedNotices[i]);
       ModelLimits.Reflections(Reflections.Count,Parameters.Count,RefinementReflectionCount);
       return;
     }
   }
   int noticeBefore=Notices.Count;
   var raw4=compact?null:new List<Reflection>(parsedRows.Length);
   if(compact)FastRows=new RawPoint[parsedRows.Length];
   for(int i=0;i<parsedRows.Length;i++){
     RawHklRow r=parsedRows[i];
     // Signed batch-only records have been validated before the HKLF 4 cache insert.
     double s2=Quadratic(InverseMetric,r.H,r.K,r.L)*0.25;
     if(s2<=0)throw new Exception("HKL line "+r.Line+": Invalid reciprocal vector");
     if(compact)FastRows[i]=new RawPoint{H=r.H,K=r.K,L=r.L,Line=r.Line,OriginalObserved=r.Intensity,Sigma=r.Sigma,S2=s2};
     else raw4.Add(new Reflection{H=r.H,K=r.K,L=r.L,Observed=r.Intensity,OriginalObserved=r.Intensity,Sigma=r.Sigma,S2=s2,Line=r.Line});
   }
   RawReflectionCount=parsedRows.Length+hklfPreRejected;
   SelectRawReflections(raw4);ExcludedInputCount+=hklfPreRejected;
   if(Merge==1){
    // Standard indices, strongest tie-breaker L then K then H. No averaging.
    // Preserve the measurement, its sigma and its line in the input file.
    foreach(Reflection q in raw4){
     HklKey k=EquivalentKey(q.H,q.K,q.L);
     q.H=k.H;q.K=k.K;q.L=k.L;q.InputLines=new List<int>(1){q.Line};
    }
    Reflections=raw4.OrderBy(q=>q.L).ThenBy(q=>q.K).ThenBy(q=>q.H).ToList();
    ApplyMergedNegativeFloor();
    Notices.Add("MERG 1: symmetry-standardized indices, individual measurements retained.");
   }else if(Merge==0){for(int i=0;i<raw4.Count;i++)raw4[i].InputLines=new List<int>(1){raw4[i].Line};Reflections=raw4;}else {MergeReflections(raw4);ApplyMergedNegativeFloor();}
   FinishReflectionSelection();
   double lambda4=Cell[0],lambda34=0.001*lambda4*lambda4*lambda4;
   for(int i=0;i<Reflections.Count;i++){
    Reflection q=Reflections[i];
    double st=lambda4*Math.Sqrt(q.S2);
    if(st<=0.0||st>=1.0){
     if(ExtinctionRequested)throw new Exception("HKL line "+q.Line+": Reflection sin(theta)="+st.ToString("G8",CI)+" is outside (0,1) for EXTI at wavelength "+lambda4.ToString("G8",CI));
     q.ExtinctionG=0.0;
    }else{
     q.ExtinctionG=lambda34/(2.0*st*Math.Sqrt(1.0-st*st));
    }
   }
   if(IsMultiDomainTwin)BuildTwinSubReflections(null);
   else if(mergedKey!=null){
     // Worker rows are immutable and already carry GroupStatistics.
     // Copy the reference arrays once and avoid a second statistics array.
     Reflection[] snapR;MergeGroupStatistics[] snapM=null;ReflectionAudit[] snapA;
     if(WorkerInput){
      snapR=Reflections.ToArray();
      snapA=ReflectionAudit.ToArray();
     }else{
      snapR=new Reflection[Reflections.Count];
      snapM=new MergeGroupStatistics[Reflections.Count];
      for(int i=0;i<Reflections.Count;i++){
        Reflection s=Reflections[i];
        snapR[i]=new Reflection{H=s.H,K=s.K,L=s.L,PrimaryDomain=s.PrimaryDomain,Observed=s.Observed,OriginalObserved=s.OriginalObserved,Sigma=s.Sigma,S2=s.S2,ExtinctionG=s.ExtinctionG,UseForRefinement=s.UseForRefinement,Line=s.Line,InputLines=s.InputLines};
        snapM[i]=MergeStatistics(s);
      }
      snapA=new ReflectionAudit[ReflectionAudit.Count];
      for(int i=0;i<ReflectionAudit.Count;i++){
        ReflectionAudit sa=ReflectionAudit[i];Reflection sq=sa.Input;
        snapA[i]=new ReflectionAudit{Input=new Reflection{H=sq.H,K=sq.K,L=sq.L,PrimaryDomain=sq.PrimaryDomain,Observed=sq.Observed,OriginalObserved=sq.OriginalObserved,Sigma=sq.Sigma,S2=sq.S2,ExtinctionG=sq.ExtinctionG,UseForRefinement=sq.UseForRefinement,Line=sq.Line,InputLines=sq.InputLines},Reason=sa.Reason,OutputIndex=sa.OutputIndex};
      }
     }
     var snapN=new string[Notices.Count-noticeBefore];
     for(int i=0;i<snapN.Length;i++)snapN[i]=Notices[noticeBefore+i];
     lock(hklCacheLock){
       var entry=new CachedMergedHkl4{
         Key=mergedKey,BraggCount=BeyondBraggCount,RawReflectionCount=RawReflectionCount,ExcludedInputCount=ExcludedInputCount,
         ClippedReflectionCount=ClippedReflectionCount,ClippedMergedReflectionCount=ClippedMergedReflectionCount,
         MergingRint=MergingRint,MergingRsigma=MergingRsigma,Reflections=snapR,MergeStats=snapM,Audit=snapA,FastRows=FastRows,AddedNotices=snapN
       };
       if(WorkerInput){
        mergedLru.AddFirst(entry);cachedMergeCount+=(entry.FastRows==null?entry.Audit.Length:entry.FastRows.Length)+2L*entry.Reflections.Length;
        while(mergedLru.Count>12||cachedMergeCount>600000L){
         var last=mergedLru.Last.Value;
         cachedMergeCount-=(last.FastRows==null?last.Audit.Length:last.FastRows.Length)+2L*last.Reflections.Length;mergedLru.RemoveLast();
        }
       }else lastMergedHkl4Cache=entry;
     }
   }
   ModelLimits.Reflections(Reflections.Count,Parameters.Count,RefinementReflectionCount);
 }
 public string GetCurrentHklSha256(){return HklSha256;}
 public string GetCurrentHklText(){return HklRawText;}
 string FormatAfixRecord(Record r){
  if(r.OmitInRes)return null;
  string[] tokens=Tokens(r.Text);
  if(r.AfixOutCode>=0&&tokens.Length>=2)tokens[1]=r.AfixOutCode.ToString(CI);
  if(r.AfixRGroup!=null&&r.AfixOutCode!=r.AfixRGroup.Code&&tokens.Length>2){
   if(tokens.Length==3)tokens=new[]{tokens[0],tokens[1]};
   else tokens[2]="0";
  }
  if(r.AfixHGroup!=null&&r.AfixHGroup.ScaleParameter>=0){
   int hm=r.AfixHGroup.Code/10;
   if(IsLocalAfixM(hm)){
    double effDist=r.AfixHGroup.Distance*Parameters[r.AfixHGroup.ScaleParameter].Value;
    if(tokens.Length>2)tokens[2]=effDist.ToString("G17",CI);
    else tokens=new[]{tokens[0],tokens[1],effDist.ToString("G17",CI)};
   }
  }
  if(HasPartOccupancyOverride&&tokens.Length>3)tokens[3]="11";
  return string.Join(" ",tokens);
 }
 static string FormatResAtomValue(double v,int slot){
  if(v==0.0||Math.Abs(v)<1e-16)return "0";
  return DecimalToken(v.ToString("G15",CI));
 }
 static string FormatResStat(double v,string fmt){
  return (double.IsNaN(v)||double.IsInfinity(v))?"n/a":v.ToString(fmt,CI);
 }
 public void WriteRes(string output,Stats stats,Refiner diagnostics=null){
   string unusedText,unusedHash;
   WriteResWithInfo(output,stats,diagnostics,out unusedText,out unusedHash);
 }
 public void WriteResWithInfo(string output,Stats stats,Refiner diagnostics,out string wrappedText,out string sha256Hex){
   double[] packed=Packed();var b=new StringBuilder(Atoms.Count*140+4096);
   int titlIdx=-1;
   for(int i=0;i<Records.Count;i++){
    Record tr=Records[i];
    if(tr.Atom==null&&tr.Text.StartsWith("TITL",StringComparison.OrdinalIgnoreCase)&&(tr.Text.Length==4||tr.Text[4]<=' ')){titlIdx=i;break;}
   }
   b.AppendLine(titlIdx>=0?Records[titlIdx].Text:("TITL "+(string.IsNullOrEmpty(Title)?"XtalRefine":Title)));
   b.AppendLine("REM Refined with XtalRefine 0.14.0-beta.1");
   if(diagnostics!=null&&diagnostics.Uncertainty!=null){
    b.AppendLine("REM XTR status "+diagnostics.Uncertainty.Termination);
    if(diagnostics.Uncertainty.RequestedCycles==0){
     b.AppendLine("REM XTR requested_cycles 0");
     if(diagnostics.Uncertainty.PreviousRefinementStatus!=null)
      b.AppendLine("REM XTR previous_status "+diagnostics.Uncertainty.PreviousRefinementStatus);
     b.AppendLine("REM XTR WARNING zero-cycle evaluation. Convergence was not tested.");
    }
    if(diagnostics.Covariance==null)b.AppendLine("REM XTR WARNING covariance unavailable");
    if(diagnostics.Uncertainty.MinimumU<=0)b.AppendLine("REM XTR WARNING NPD - for model repair only. Check ADP and SOF.");
   }bool wroteFvar=false,wroteWeight=false,wroteExti=false,wroteTwinBasf=false;
   Action emitTwinBasf=delegate{
    if(wroteTwinBasf)return;
    wroteTwinBasf=true;
    if(IsMultiDomainTwin){
     string twLine=FormatTwinInstructionLine();if(twLine!=null)b.AppendLine(twLine);
     string bfLine=FormatBasfInstructionLine();if(bfLine!=null)b.AppendLine(bfLine);
    }else if(IsHklf5){
     string bfLine=FormatBasfInstructionLine();if(bfLine!=null)b.AppendLine(bfLine);
    }else if(FlackIndex>=0){
     b.AppendLine("TWIN -1 0 0 0 -1 0 0 0 -1 2");
     b.AppendLine("BASF "+Parameters[FlackIndex].Value.ToString("G14",CI));
    }
   };
   var atomIndex=new Dictionary<Atom,int>(Atoms.Count);
   for(int i=0;i<Atoms.Count;i++)atomIndex[Atoms[i]]=i;
   for(int ri=0;ri<Records.Count;ri++){
    if(ri==titlIdx)continue;
    Record r=Records[ri];
    if(r.Atom!=null){
     emitTwinBasf();
     Atom a=r.Atom;int ai=atomIndex[a];
     b.Append(OriginalAtomLabel(a).PadRight(6)).Append(' ').Append((a.Element+1).ToString(CI));
     int count=a.Isotropic?5:10;
     bool depXyz=a.RidingParent>=0||(a.RigidGroup>=0&&!a.IsRigidPivot);
     for(int j=0;j<count;j++){
      double value=packed[ai*10+j];int code=(int)Math.Round(a.Raw[j]/10,MidpointRounding.AwayFromZero);
      double saved=(j<3&&depXyz)?value:(j==4&&a.UParent>=0?-a.UMultiplier:((code==0&&!a.Anchor[j])?value:(a.Anchor[j]?10+value:a.Raw[j])));
      b.Append(' ').Append(FormatResAtomValue(saved,j));
     }
     b.AppendLine();
    }
    else if(r.IsAfix||AfixLineRegex.IsMatch(r.Text)){emitTwinBasf();string af=FormatAfixRecord(r);if(af!=null)b.AppendLine(af);}
    else if(SymmLineRegex.IsMatch(r.Text)){}
    else if(LattLineRegex.IsMatch(r.Text)){b.AppendLine(r.Text);foreach(var op in InstructionOperators())b.AppendLine("SYMM "+op.Xyz);}
    else if(r.Text.StartsWith("FVAR",StringComparison.OrdinalIgnoreCase)&&(r.Text.Length==4||r.Text[4]<=' ')){if(!wroteFvar){emitTwinBasf();b.AppendLine(FvarLine());wroteFvar=true;}}
    else if(r.Text.StartsWith("WGHT",StringComparison.OrdinalIgnoreCase)){b.AppendLine(string.Format(CI,"WGHT {0:G12} {1:G12}",WeightA,WeightB)+WeightSuffix());wroteWeight=true;}
    else if(SwatIndex>=0&&System.Text.RegularExpressions.Regex.IsMatch(r.Text,@"(?i)^SWAT\s"))b.AppendLine(SwatLine());
    else if(ExtiLineRegex.IsMatch(r.Text)){if(ExtinctionIndex>=0&&!wroteExti){b.AppendLine(ExtiLine());wroteExti=true;}}
    else if(TwinBasfLineRegex.IsMatch(r.Text)){emitTwinBasf();}
    else if(!KeepTabulatedDispSyntax&&r.Text.StartsWith("DISP",StringComparison.OrdinalIgnoreCase)&&Tokens(r.Text).Length==4){
     string[] dt=Tokens(r.Text);
     double sigma=Absorption.CrossSection(dt[1],Cell[0]);
     if(double.IsNaN(sigma)||double.IsInfinity(sigma)||sigma<0)throw new Exception("Cannot complete DISP for "+dt[1]+"; provide atomic mu explicitly.");
     b.AppendLine(r.Text+" "+sigma.ToString("G15",CI));
    }
    else if(!OldRemLineRegex.IsMatch(r.Text))b.AppendLine(r.Text);
   }
   if(ExtinctionIndex>=0&&!wroteExti)b.AppendLine(ExtiLine());
   if(!wroteWeight)b.AppendLine(string.Format(CI,"WGHT {0:G12} {1:G12}",WeightA,WeightB)+WeightSuffix());
   if(!wroteFvar)b.AppendLine(FvarLine());
   emitTwinBasf();
   b.AppendLine(FormatHklfInstructionLine());b.AppendLine();
   int obsGt=0;for(int i=0;i<Reflections.Count;i++)if(Reflections[i].Observed>2*Reflections[i].Sigma)obsGt++;
   int restRank=diagnostics!=null&&diagnostics.Uncertainty!=null?diagnostics.Uncertainty.RestraintRank:RestraintCount;
   b.AppendLine(string.Format(CI,"REM wR2 = {0:F6}, GooF = S = {1:F3}, Restrained GooF = {2:F3} for all data",stats.WR2,stats.GooF,stats.RestrainedGooF));
   b.AppendLine(string.Format(CI,"REM R1 = {0:F6} for {1} Fo > 4sig(Fo) and {2:F6} for all {3} data",stats.R1Observed,obsGt,stats.R1,Reflections.Count));
   b.AppendLine(string.Format(CI,"REM {0} parameters refined using {1} restraints",Parameters.Count,restRank));
   b.AppendLine("END");
   if(diagnostics!=null){
    if(diagnostics.Map!=null){
     int q=0;
     foreach(var pk in diagnostics.Map.Peaks){
      string px=pk.X.ToString("F7",CI),py=pk.Y.ToString("F7",CI),pz=pk.Z.ToString("F7",CI);
      int order=PeakSiteOrder(double.Parse(px,CI),double.Parse(py,CI),double.Parse(pz,CI));
      string sof=order==1?"11.0":(10.0+1.0/order).ToString("G12",CI);
      b.AppendLine(string.Format(CI,"Q{0} 1 {1} {2} {3} {4} 0.05 {5:F5}",++q,px,py,pz,sof,pk.Height));
     }
    }
    if(diagnostics.Suggested!=null)b.AppendLine(string.Format(CI,"WGHT {0:G12} {1:G12}",diagnostics.Suggested.A,diagnostics.Suggested.B)+WeightSuffix());
   }
   b.AppendLine("REM +++ Tabular Listing of Refinement Information +++");
   b.AppendLine("REM R1_all = "+FormatResStat(stats.R1,"G14"));b.AppendLine("REM R1_gt = "+FormatResStat(stats.R1Observed,"G14"));
   b.AppendLine("REM wR_ref = "+FormatResStat(stats.WR2,"G14"));b.AppendLine("REM GOOF = "+FormatResStat(stats.GooF,"G14"));
   b.AppendLine("REM Reflections_refined = "+RefinementReflectionCount);b.AppendLine("REM Reflections_all = "+Reflections.Count);b.AppendLine("REM Reflections_gt = "+obsGt);b.AppendLine("REM Parameters = "+Parameters.Count);
   if(diagnostics!=null){
    if(!double.IsNaN(diagnostics.MaxShiftOverSu)){
     b.AppendLine("REM Shift_max = "+FormatResStat(diagnostics.MaxShiftOverSu,"G12"));
     b.AppendLine("REM Shift_mean = "+FormatResStat(diagnostics.MeanShiftOverSu,"G12"));
     if(!double.IsNaN(diagnostics.SignedMaxShiftOverSu))b.AppendLine("REM Shift_max_signed = "+FormatResStat(diagnostics.SignedMaxShiftOverSu,"G12"));
    }
    if(!string.IsNullOrEmpty(diagnostics.MaxShiftOverSuLabel))b.AppendLine("REM Shift_max_param = "+diagnostics.MaxShiftOverSuLabel);
    if(!string.IsNullOrEmpty(diagnostics.MaxShiftOverSuAtom))b.AppendLine("REM Shift_max_atom = "+diagnostics.MaxShiftOverSuAtom);
    if(!string.IsNullOrEmpty(diagnostics.MaxShiftOverSuCause))b.AppendLine("REM Shift_max_cause = "+diagnostics.MaxShiftOverSuCause);
    if(!double.IsNaN(diagnostics.MaxSiteShiftAngstrom)){
     b.AppendLine("REM Shift_site_max = "+FormatResStat(diagnostics.MaxSiteShiftAngstrom,"G12"));
     if(!string.IsNullOrEmpty(diagnostics.MaxSiteShiftAtom))b.AppendLine("REM Shift_site_atom = "+diagnostics.MaxSiteShiftAtom);
    }
    if(!double.IsNaN(diagnostics.MaxAdpShift)){
     b.AppendLine("REM Shift_u_max = "+FormatResStat(Math.Abs(diagnostics.MaxAdpShift),"G12"));
     b.AppendLine("REM Shift_u_signed = "+FormatResStat(diagnostics.MaxAdpShift,"G12"));
     if(!string.IsNullOrEmpty(diagnostics.MaxAdpShiftAtom))b.AppendLine("REM Shift_u_atom = "+diagnostics.MaxAdpShiftAtom);
    }
    if(diagnostics.Map!=null){b.AppendLine("REM Peak = "+FormatResStat(diagnostics.Map.Maximum,"G12"));b.AppendLine("REM Hole = "+FormatResStat(diagnostics.Map.Minimum,"G12"));}
   }
   if(ExtinctionIndex>=0){b.AppendLine("REM Extinction = "+FormatResStat(Parameters[ExtinctionIndex].Value,"G14"));double extSu=(diagnostics!=null&&diagnostics.StandardUncertainties!=null)?diagnostics.StandardUncertainties[ExtinctionIndex]:double.NaN;b.AppendLine("REM Extinction_su = "+FormatResStat(extSu,"G14"));}
   if(TwinComponentCount>1){
    b.AppendLine("REM Twin_components = "+TwinComponentCount.ToString(CI));
    if(BasfParameterIndices!=null&&BasfParameterIndices.Length>0){
     b.AppendLine("REM BASF = "+string.Join(" ",BasfParameterIndices.Select(idx=>FormatResStat(Parameters[idx].Value,"G14"))));
    }else if(FlackIndex>=0){
     b.AppendLine("REM BASF = "+FormatResStat(Parameters[FlackIndex].Value,"G14"));
    }
   }
   if(diagnostics!=null&&diagnostics.Absolute!=null){AbsoluteResult abs=diagnostics.Absolute;b.AppendLine("REM Flack_x = "+FormatResStat(abs.Flack,"G14"));b.AppendLine("REM Flack_su = "+FormatResStat(abs.FlackSu,"G14"));b.AppendLine("REM Flack_joint = "+(FlackIndex>=0?"1":"0"));b.AppendLine("REM Flack_quotients = "+abs.ParsonsQuotientCount.ToString(CI));if(abs.HasClassical){b.AppendLine("REM Flack_classical_x = "+FormatResStat(abs.ClassicalFlack,"G14"));b.AppendLine("REM Flack_classical_su = "+FormatResStat(abs.ClassicalFlackSu,"G14"));}b.AppendLine("REM Hooft_y = "+FormatResStat(abs.Hooft,"G14"));b.AppendLine("REM Hooft_su = "+FormatResStat(abs.HooftSu,"G14"));b.AppendLine("REM Hooft_pairs = "+abs.Pairs.Count);b.AppendLine("REM Hooft_P2_true = "+FormatResStat(abs.P2True,"G14"));b.AppendLine("REM Hooft_P2_false = "+FormatResStat(abs.P2False,"G14"));b.AppendLine("REM Hooft_P3_true = "+FormatResStat(abs.P3True,"G14"));b.AppendLine("REM Hooft_P3_false = "+FormatResStat(abs.P3False,"G14"));b.AppendLine("REM Hooft_P3_twin = "+FormatResStat(abs.P3Twin,"G14"));}
   wrappedText=WrapInstructions(b.ToString());
   byte[] bytes=new UTF8Encoding(false).GetBytes(wrappedText);
   File.WriteAllBytes(output,bytes);
   sha256Hex=Digest(bytes);
 }
 public static string DecimalToken(string token){
  if(token.IndexOf('e')<0&&token.IndexOf('E')<0)return token;
  Match match=SciNotationRegex.Match(token);if(!match.Success)return token;
  string digits=match.Groups[2].Value+match.Groups[3].Value;int point=match.Groups[2].Value.Length+int.Parse(match.Groups[4].Value,CI);
  return match.Groups[1].Value+(point<=0?"0."+new string('0',-point)+digits:point>=digits.Length?digits+new string('0',point-digits.Length):digits.Substring(0,point)+"."+digits.Substring(point));
 }
 public static string WrapInstructions(string text){
  if(text.IndexOf('\r')>=0)text=text.Replace("\r","");
  if(text.IndexOf("=\n",StringComparison.Ordinal)>=0)text=ContinuationJoinRegex.Replace(text," ");
  var output=new StringBuilder(text.Length+256);
  var lineBuf=new StringBuilder(96);
  int pos=0,len=text.Length;
  while(pos<len){
   int nl=text.IndexOf('\n',pos);
   int end=nl<0?len:nl;
   int lineLen=end-pos;
   if(lineLen>0){
    bool isRemOrTitl=lineLen>=3&&(
     ((text[pos]=='R'||text[pos]=='r')&&(text[pos+1]=='E'||text[pos+1]=='e')&&(text[pos+2]=='M'||text[pos+2]=='m'))||
     (lineLen>=4&&(text[pos]=='T'||text[pos]=='t')&&(text[pos+1]=='I'||text[pos+1]=='i')&&(text[pos+2]=='T'||text[pos+2]=='t')&&(text[pos+3]=='L'||text[pos+3]=='l')));
    if(isRemOrTitl){
     output.Append(text,pos,lineLen<=79?lineLen:79).AppendLine();
    }else{
     bool hasExp=false;
     for(int k=pos;k<end;k++){char ch=text[k];if((ch=='e'||ch=='E')&&k>pos&&text[k-1]>='0'&&text[k-1]<='9'){hasExp=true;break;}}
     if(!hasExp&&lineLen<=78){
      output.Append(text,pos,lineLen).AppendLine();
     }else{
      lineBuf.Length=0;
      int p=pos;
      while(p<end){
       while(p<end&&text[p]<=' ')p++;
       if(p>=end)break;
       int s=p;while(p<end&&text[p]>' ')p++;
       string token=hasExp?DecimalToken(text.Substring(s,p-s)):text.Substring(s,p-s);
       int q=p;while(q<end&&text[q]<=' ')q++;
       int maxLen=(q>=end)?78:76;
       if(lineBuf.Length>0&&lineBuf.Length+token.Length+1>maxLen){
        output.Append(lineBuf.ToString()).AppendLine(" =");
        lineBuf.Length=0;lineBuf.Append(' ').Append(token);
       }else{
        if(lineBuf.Length>0)lineBuf.Append(' ');
        lineBuf.Append(token);
       }
      }
      if(lineBuf.Length>0)output.Append(lineBuf.ToString()).AppendLine();
     }
    }
   }
   if(nl<0)break;
   pos=nl+1;
  }
  return output.ToString();
 }
 string ExtiLine(){double v=Math.Max(0.0,Parameters[ExtinctionIndex].Value);return v==0.0?"EXTI 0.000000":("EXTI "+DecimalToken(v.ToString("G12",CI)));}
 string FvarLine(){var fv=FreeVariables.ToArray();fv[0]=Parameters[0].Value;foreach(var kv in fvMap)fv[kv.Key-1]=Parameters[kv.Value].Value;WriteSumpComponents(fv);return "FVAR "+string.Join(" ",fv.Select(x=>DecimalToken(x.ToString("G15",CI))));}
}
}
