using System;
using System.Collections.Generic;
using System.Linq;
using System.Text.RegularExpressions;
using System.Globalization;

namespace XtalRefine {
public sealed partial class Model {
 // Internal atom names are globally unique, while RES keeps the original
 // atom spelling under each RESI and the original unexpanded instructions.
 int currentResidue;
 readonly Dictionary<int,string> residueClasses=new Dictionary<int,string>();
 readonly Dictionary<int,string> originalLabels=new Dictionary<int,string>();
 readonly Dictionary<int,int> atomResidues=new Dictionary<int,int>();
 readonly HashSet<string> repeatedHydrogens=new HashSet<string>(StringComparer.OrdinalIgnoreCase);
 sealed class ResidueInstruction {
  public int Line,Start,Owner;
  public string Op,Selector;
  public string[] Tokens;
 }
 readonly List<ResidueInstruction> residuePending=new List<ResidueInstruction>();
 string OriginalAtomLabel(Atom a){string s;return originalLabels.TryGetValue(a.Line,out s)?s:a.Name;}
 void SetResidue(string[] t,int line){
  int n;
  if(t.Length<2||t.Length>3)throw Error(line,"RESI supports number [class] or class number");
  string cls="";
  if(int.TryParse(t[1],NumberStyles.None,CI,out n)){
   if(t.Length==3)cls=t[2];
  }else if(t.Length==3&&int.TryParse(t[2],NumberStyles.None,CI,out n))cls=t[1];
  else throw Error(line,"RESI requires an explicit nonnegative number");
  if(cls.Length>0&&(n==0||!Regex.IsMatch(cls,@"^[A-Za-z][A-Za-z0-9]*$")))
    throw Error(line,"Invalid or unsupported RESI class");
  if(n!=0){
   if(residueClasses.ContainsKey(n))throw Error(line,"A residue number must have a single contiguous block: "+n);
   residueClasses.Add(n,cls);
  }
  currentResidue=n;
 }
 string QualifyAtomLabel(string name,int part,int element,int line,HashSet<string> seen){
  string label=name;
  if(currentResidue!=0){
   if(name.Contains("_"))throw Error(line,"Ambiguous atom name within RESI: "+name);
   atomResidues.Add(line,currentResidue);
   originalLabels.Add(line,name);
   label=name+"_"+currentResidue.ToString(CI);
  }
  if(seen.Add(label))return label;
  Atom first=Atoms.Find(a=>a.Name.Equals(label,StringComparison.OrdinalIgnoreCase));
  bool byParent=first!=null&&first.Part==0&&part==0&&currentResidue==0;
  if(first==null||(!byParent&&(first.Part==0||part==0||part==first.Part))||first.Element!=element||
     !HydrogenSymbol(Elements[element].Name)||first.RidingParent<0||OriginalAtomLabel(first)!=name)
   throw Error(line,"Duplicate or ambiguous atom label "+label);
  string firstKey=label+"^"+first.Part.ToString(CI),secondKey=label+"^"+part.ToString(CI);
  if(byParent){firstKey=label+"^r1";secondKey=label+"^r2";}
  if(!seen.Add(firstKey)||!seen.Add(secondKey))throw Error(line,"Duplicate atom and PART: "+label);
  originalLabels[first.Line]=name;originalLabels[line]=name;
  first.Name=firstKey;
  repeatedHydrogens.Add(label);
  Notices.Add("Duplicate riding H "+label+" has distinct identifiers "+firstKey+" and "+secondKey+".");
  return secondKey;
 }
 bool QueueResidueInstruction(string key,string[] t,int line){
  int pos=key.IndexOf('_');
  if(pos<=0)return false;
  string op=key.Substring(0,pos),sel=key.Substring(pos+1);
  switch(op){
   case "DELU":case "SIMU":case "RIGU":case "ISOR":case "SAME":
   case "SADI":case "DFIX":case "DANG":case "FLAT":case "CHIV":case "HTAB":case "MPLA":case "EADP":case "EXYZ":break;
   default:return false;
  }
  if(!Regex.IsMatch(sel,@"^(\*|[1-9]\d*|[A-Z][A-Z0-9]*)$"))throw Error(line,"Unsupported residue selector "+sel);
  residuePending.Add(new ResidueInstruction{Line=line,Start=Atoms.Count,Owner=currentResidue,Tokens=t,Op=op,Selector=sel});
  return true;
 }
 string[] ScopedTokens(ResidueInstruction ins,int residue){
  string[] t=(string[])ins.Tokens.Clone();t[0]=ins.Op;
  int count=0,prior=-1;
  for(int i=1;i<t.Length;i++){
   double v;
   if(t[i]=="<"||t[i]==">"||double.TryParse(t[i],NumberStyles.Float,CI,out v))continue;
   var m=Regex.Match(t[i],@"^([A-Za-z][A-Za-z0-9'""*]*)(_\d+)?(_\$\d+)?$");
   if(!m.Success)throw Error(ins.Line,"Unsupported residue-scoped atom selector "+t[i]);
   string suffix=m.Groups[2].Success?m.Groups[2].Value:"_"+residue.ToString(CI);
   bool zero=suffix=="_0";
   string name=m.Groups[1].Value+(zero?"":suffix);
   int a=Label(name,ins.Line);
   if(atomResidues.ContainsKey(Atoms[a].Line)==zero)throw Error(ins.Line,"Wrong residue for atom: "+name);
   if(t[i-1]=="<"||t[i-1]==">"){
    if(prior<0||zero||!atomResidues.ContainsKey(Atoms[prior].Line)||atomResidues[Atoms[prior].Line]!=atomResidues[Atoms[a].Line])
     throw Error(ins.Line,"A residue-scoped atom range must be contained in one residue");
   }
   prior=a;
   t[i]=name+m.Groups[3].Value;
   count++;
  }
  if(count==0)throw Error(ins.Line,"Residue-scoped instructions require explicit atom names");
  return t;
 }
 void ExpandResidueInstructions(List<Tuple<int,string[]>> adp,List<PendingSameInstruction> same,
     List<Tuple<int,string[]>> geom,List<Tuple<int,string[]>> flat,List<Tuple<int,string[]>> htab,List<Tuple<int,string[]>> exact,List<Tuple<int,string[]>> mpla){
  if(repeatedHydrogens.Count!=0){
   foreach(Atom a in Atoms)if(a.Name.Contains("^")&&(a.RidingParent<0||Atoms[a.RidingParent].Part!=a.Part))
    throw Error(a.Line,"Duplicate hydrogen labels require separate same-PART riding parents");
   foreach(string label in repeatedHydrogens){
    Atom first=Atoms.Find(a=>a.Name==label+"^r1"),second=Atoms.Find(a=>a.Name==label+"^r2");
    if(first!=null&&(second==null||first.RidingParent==second.RidingParent))
     throw Error(first.Line,"Repeated H labels in PART 0 require distinct riding parents");
   }
  }
  // $E_* addresses element E across residues (including residue zero).
  foreach(var row in adp){
   var v=row.Item2;
   for(int k=1;k<v.Length;k++)if(v[k].EndsWith("_*",StringComparison.Ordinal)&&Regex.IsMatch(v[k],@"^\$[A-Za-z]{1,2}_\*$"))v[k]=v[k].Substring(0,v[k].Length-2);
  }
  bool hasTemplate=residueClasses.Count==0&&residuePending.Any(r=>r.Selector=="*"&&r.Tokens.Any(v=>v.EndsWith("_-",StringComparison.Ordinal)||v.EndsWith("_+",StringComparison.Ordinal)));
  foreach(var ins in residuePending){
   // A protein restraint library can be present for a small-molecule
   // model. There is no numbered residue or previous/next residue to
   // address in this case. Never discard a numbered selector.
   if(hasTemplate&&(ins.Op=="DFIX"||ins.Op=="DANG"||ins.Op=="FLAT"||ins.Op=="CHIV")&&((ins.Selector=="*"&&ins.Tokens.Any(v=>v.EndsWith("_-",StringComparison.Ordinal)||v.EndsWith("_+",StringComparison.Ordinal)))||
           char.IsLetter(ins.Selector[0]))){
    Notices.Add("WARNING: INS line "+ins.Line+" "+ins.Tokens[0]+" is a residue template with no matching residues. No equations generated. Check RESI and residue class.");
    continue;
   }
   if(ins.Selector=="*"||ins.Op=="CHIV")throw Error(ins.Line,"Unsupported residue-scoped instruction "+ins.Tokens[0]);
   int n;
   bool numeric=int.TryParse(ins.Selector,NumberStyles.None,CI,out n);
   var selected=residueClasses.Where(p=>numeric?p.Key==n:p.Value.Equals(ins.Selector,StringComparison.OrdinalIgnoreCase))
    .Select(p=>p.Key).OrderBy(k=>k).ToArray();
   if(selected.Length==0)throw Error(ins.Line,"No RESI matches "+ins.Selector);
   int sameStart=ins.Start;
   foreach(int residue in selected){
    string[] t=ScopedTokens(ins,residue);
    var row=Tuple.Create(ins.Line,t);
    switch(ins.Op){
     case "DELU":case "SIMU":case "RIGU":case "ISOR":adp.Add(row);break;
     case "DFIX":case "DANG":case "SADI":geom.Add(row);break;
     case "HTAB":htab.Add(row);break;
     case "MPLA":mpla.Add(row);break;
     case "EADP":case "EXYZ":exact.Add(row);break;
     case "FLAT":flat.Add(row);break;
     case "SAME":{
      int pos=1;double v;
      while(pos<t.Length&&double.TryParse(t[pos],NumberStyles.Float,CI,out v))pos++;
      var targets=SelectOrderedSequence(t,pos,ins.Line);
      if(targets.Count<2||targets.Any(a=>!atomResidues.ContainsKey(Atoms[a].Line)||atomResidues[Atoms[a].Line]!=residue))
       throw Error(ins.Line,"SAME target range must be contained in one residue");
      if(ins.Owner==0&&!numeric){
       if(selected.Length<2||ins.Start!=0)throw Error(ins.Line,"Global SAME_class requires at least two matching residues before the atom list");
       if(residue==selected[0])sameStart=targets[0];
      }
      int scan=sameStart;
      foreach(int target in targets){
       while(scan<Atoms.Count&&IsHydrogen(scan)!=IsHydrogen(target))scan++;
       if(ins.Owner==0&&!numeric&&residue==selected[0]&&scan!=target)
        throw Error(ins.Line,"Global SAME_class needs one ordered contiguous reference sequence");
       if(scan>=Atoms.Count||Atoms[scan].Element!=Atoms[target].Element||
          (ins.Owner!=0&&(!atomResidues.ContainsKey(Atoms[scan].Line)||atomResidues[Atoms[scan].Line]!=ins.Owner)))
         throw Error(ins.Line,"SAME residue reference count or element order differs from target");
       scan++;
      }
      same.Add(new PendingSameInstruction{Line=ins.Line,RefStartAtom=sameStart,Tokens=t});
      break;
     }
    }
   }
   Notices.Add("INS line "+ins.Line+": "+ins.Tokens[0]+" resolved in RESI "+string.Join(",",selected)+".");
  }
 }
}
}
