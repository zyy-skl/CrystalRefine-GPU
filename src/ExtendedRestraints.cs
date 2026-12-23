using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;
using System.Text.RegularExpressions;

namespace XtalRefine {
public sealed class FlatRestraint {
 public AtomReference[] Atoms;
 public double Sigma;
 public int Equations {get{return Atoms==null||Atoms.Length<4?0:Atoms.Length-3;}}
}

public sealed class ChivRestraint {
 public int Center;
 public AtomReference CenterRef,B1,B2,B3;
 public double Target,Sigma;
}

public sealed class SumpRestraint {
 public double Target,Sigma;
 public int[] Parameters;
 public int[] FvarNumbers;
 public double[] Coefficients;
}

internal sealed class PendingSameInstruction {
 public int Line,RefStartAtom;
 public string[] Tokens;
}

public sealed partial class Model {
 public readonly List<FlatRestraint> FlatRestraints=new List<FlatRestraint>();
 public readonly List<ChivRestraint> ChivRestraints=new List<ChivRestraint>();
 public readonly List<SumpRestraint> SumpRestraints=new List<SumpRestraint>();
 public bool BumpEnabled,BumpSuppressHeavySelfSym;
 public double BumpSigma=0.02;
 public readonly List<Restraint> BumpCandidates=new List<Restraint>();

 List<AtomReference> SelectAtomReferencesFlexible(string[] t,int pos,int line){
  var selected=new List<AtomReference>();
  var seenKeys=new HashSet<string>(StringComparer.Ordinal);
  for(int i=pos;i<t.Length;i++){
   string token=t[i];
   if(token==">"||token=="<"){
    if(selected.Count==0||++i>=t.Length)throw Error(line,"Malformed atom range");
    AtomReference prev=selected[selected.Count-1];
    string endTok=t[i];
    AtomReference lastRef;
    int lastIdx;
    if(endTok.Equals("LAST",StringComparison.OrdinalIgnoreCase)){
     if(prev.Explicit)throw Error(line,"Atom range to LAST cannot start from an EQIV-shifted atom");
     lastIdx=Atoms.Count-1;
     lastRef=new AtomReference{Atom=lastIdx};
    }else{
     lastRef=Reference(endTok,line,Equivalents);
     lastIdx=lastRef.Atom;
     if(prev.Explicit!=lastRef.Explicit)
      throw Error(line,"Atom range endpoints must use matching symmetry image");
     if(prev.Explicit){
      for(int k=0;k<9;k++)if(prev.Rotation[k]!=lastRef.Rotation[k])throw Error(line,"Atom range endpoints must use the same EQIV");
      for(int k=0;k<3;k++)if(Math.Abs(prev.Translation[k]-lastRef.Translation[k])>1e-8)throw Error(line,"Atom range endpoints must use the same EQIV");
     }
    }
    int firstIdx=prev.Atom,step=token==">"?1:-1;
    if((lastIdx-firstIdx)*step<0)throw Error(line,"Atom range direction conflicts with input order");
    for(int a=firstIdx+step;(a-lastIdx)*step<=0;a+=step){
     bool include=(a==lastIdx&&!endTok.Equals("LAST",StringComparison.OrdinalIgnoreCase))||!IsHydrogen(a);
     if(!include)continue;
     var ar=new AtomReference{
      Atom=a,
      Rotation=(int[])prev.Rotation.Clone(),
      Translation=(double[])prev.Translation.Clone(),
      Explicit=prev.Explicit
     };
     if(seenKeys.Add(ar.Key))selected.Add(ar);
    }
    continue;
   }
   if(token.StartsWith("$",StringComparison.Ordinal)){
    string sel=token.Substring(1);
    var matches=new List<int>();
    if(sel=="*"){
     for(int a=0;a<Atoms.Count;a++)if(!IsHydrogen(a))matches.Add(a);
    }else{
     for(int a=0;a<Atoms.Count;a++){
      string elName=Elements[Atoms[a].Element].Name;
      if(elName.Equals(sel,StringComparison.OrdinalIgnoreCase)||Absorption.Symbol(elName).Equals(sel,StringComparison.OrdinalIgnoreCase))
       matches.Add(a);
     }
     if(matches.Count==0)throw Error(line,"Unknown or empty SFAC selector "+token);
    }
    for(int m=0;m<matches.Count;m++){
     var ar=new AtomReference{Atom=matches[m]};
     if(seenKeys.Add(ar.Key))selected.Add(ar);
    }
   }else{
    AtomReference ar=Reference(token,line,Equivalents);
    if(!seenKeys.Add(ar.Key))throw Error(line,"Duplicate atom reference "+token+" in "+t[0]);
    selected.Add(ar);
   }
  }
  return selected;
 }

 List<int> SelectOrderedSequence(string[] t,int pos,int line){
  var selected=new List<int>();
  var seen=new HashSet<int>();
  for(int i=pos;i<t.Length;i++){
   string token=t[i];
   if(token==">"||token=="<"){
    if(selected.Count==0||++i>=t.Length)throw Error(line,"Malformed atom range");
    int first=selected[selected.Count-1];
    int last=t[i].Equals("LAST",StringComparison.OrdinalIgnoreCase)?Atoms.Count-1:Label(t[i],line);
    int step=token==">"?1:-1;
    if((last-first)*step<0)throw Error(line,"Atom range direction conflicts with input order");
    for(int a=first+step;(a-last)*step<=0;a+=step){
     bool include=(a==last&&!t[i].Equals("LAST",StringComparison.OrdinalIgnoreCase))||!IsHydrogen(a);
     if(!include)continue;
     if(!seen.Add(a))throw Error(line,"Duplicate atom "+Atoms[a].Name+" in "+t[0]);
     selected.Add(a);
    }
    continue;
   }
   if(token.StartsWith("$",StringComparison.Ordinal)){
    string sel=token.Substring(1);
    var matches=new List<int>();
    for(int a=0;a<Atoms.Count;a++){
     string elName=Elements[Atoms[a].Element].Name;
     if(sel=="*"?!IsHydrogen(a):(elName.Equals(sel,StringComparison.OrdinalIgnoreCase)||Absorption.Symbol(elName).Equals(sel,StringComparison.OrdinalIgnoreCase)))
      matches.Add(a);
    }
    if(matches.Count==0)throw Error(line,"Unknown or empty SFAC selector "+token);
    for(int m=0;m<matches.Count;m++){
     if(!seen.Add(matches[m]))throw Error(line,"Duplicate atom "+Atoms[matches[m]].Name+" in "+t[0]);
     selected.Add(matches[m]);
    }
   }else{
    int a=Label(token,line);
    if(!seen.Add(a))throw Error(line,"Duplicate atom "+Atoms[a].Name+" in "+t[0]);
    selected.Add(a);
   }
  }
  return selected;
 }

 AtomReference BondToReference(ResolvedBond b){
  SymOp op=Symmetry[b.Op];
  return new AtomReference{
   Atom=b.Atom,
   Rotation=(int[])op.R.Clone(),
   Translation=new[]{op.T[0]/24.0+b.S0,op.T[1]/24.0+b.S1,op.T[2]/24.0+b.S2},
   Explicit=!(b.Op==0&&b.S0==0&&b.S1==0&&b.S2==0)
  };
 }

 internal void ReadExtendedInstructions(
  List<Tuple<int,string[]>> flatLines,
  List<Tuple<int,string[]>> chivLines,
  List<Tuple<int,string[]>> sumpLines,
  List<PendingSameInstruction> sameLines,
  List<Tuple<int,string[]>> bumpLines)
 {
  double[] p=null;
  // 1. SUMP (may register previously unused FVARs into Parameters)
  int firstSumpVariable=Parameters.Count;
  foreach(var row in sumpLines){
   int line=row.Item1;string[] t=row.Item2;
   if(t.Length<5||(t.Length-3)%2!=0)
    throw Error(line,"SUMP needs target sigma and at least one (weight fvar_index) pair");
   double target=Number(t[1]),sigma=Number(t[2]);
   if(sigma<0)throw Error(line,"SUMP sigma must be positive");
   if(sigma==0.0)sigma=0.0001;
   var coeffByFv=new Dictionary<int,double>();
   var fvOrder=new List<int>();
   for(int pos=3;pos<t.Length;pos+=2){
    double c=Number(t[pos]);
    int fv=Integer(t[pos+1]);
    if(fv<2||fv>FreeVariables.Count)
     throw Error(line,"SUMP free variable "+fv+" must refer to a defined FVAR 2.."+FreeVariables.Count);
    double old;
    if(coeffByFv.TryGetValue(fv,out old))coeffByFv[fv]=old+c;
    else{coeffByFv[fv]=c;fvOrder.Add(fv);}
   }
   var pIdx=new List<int>(fvOrder.Count);
   var fvNums=new List<int>(fvOrder.Count);
   var coeffs=new List<double>(fvOrder.Count);
   for(int i=0;i<fvOrder.Count;i++){
    int fv=fvOrder[i];double c=coeffByFv[fv];
    if(Math.Abs(c)<1e-15)continue;
    int idx;
    if(!fvMap.TryGetValue(fv,out idx)){
     idx=Parameters.Count;
     Parameters.Add(new Parameter("FVAR"+fv,FreeVariables[fv-1]));
     fvMap[fv]=idx;
     ModelLimits.Parameters(Parameters.Count,"SUMP free variable at INS line "+line);
    }
    pIdx.Add(idx);fvNums.Add(fv);coeffs.Add(c);
   }
   if(pIdx.Count==0)throw Error(line,"SUMP requires at least one nonzero free-variable coefficient");
   SumpRestraints.Add(new SumpRestraint{Target=target,Sigma=sigma,Parameters=pIdx.ToArray(),FvarNumbers=fvNums.ToArray(),Coefficients=coeffs.ToArray()});
  }

  CollapseSumpGauge(firstSumpVariable);
  // 2. FLAT
  foreach(var row in flatLines){
   int line=row.Item1;string[] t=row.Item2;
   int pos=1;double sigma=0.1,val;
   if(pos<t.Length&&double.TryParse(t[pos],NumberStyles.Float,CI,out val)){
    sigma=Number(t[pos++]);
   }
   if(sigma<=0)throw Error(line,"FLAT sigma must be positive");
   List<AtomReference> refs=SelectAtomReferencesFlexible(t,pos,line);
   if(refs.Count<4)throw Error(line,"FLAT requires at least four distinct atoms");
   FlatRestraints.Add(new FlatRestraint{Atoms=refs.ToArray(),Sigma=sigma});
  }

  // 3. CHIV
  if(chivLines.Count>0){
   p=p??Packed();
   List<ResolvedBond>[] nonHGraph=BuildBondGraph(p,false,true);
   foreach(var row in chivLines){
    int line=row.Item1;string[] t=row.Item2;
    int pos=1;var nums=new List<double>(2);double val;
    while(pos<t.Length&&double.TryParse(t[pos],NumberStyles.Float,CI,out val))nums.Add(Number(t[pos++]));
    if(nums.Count>2)throw Error(line,"CHIV takes at most two numeric arguments: CHIV [V=0] [s=0.1] [atoms]");
    double targetV=nums.Count>0?nums[0]:0.0;
    double sigma=nums.Count>1?nums[1]:0.1;
    if(sigma<=0)throw Error(line,"CHIV sigma must be positive");
    bool bulk=(pos>=t.Length);
    var candidates=new List<Tuple<int,bool>>();
    if(bulk){
     for(int a=0;a<Atoms.Count;a++)if(!IsHydrogen(a))candidates.Add(Tuple.Create(a,false));
    }else{
     var seen=new HashSet<int>();
     for(int i=pos;i<t.Length;i++){
      string tok=t[i];
      if(tok==">"||tok=="<"){
       if(candidates.Count==0||++i>=t.Length)throw Error(line,"Malformed atom range in CHIV");
       int first=candidates[candidates.Count-1].Item1;
       // Upgrade first endpoint to range-expanded so non-3-neighbour endpoints inside ranges don't fail unless explicitly standalone
       candidates[candidates.Count-1]=Tuple.Create(first,false);
       int last=t[i].Equals("LAST",StringComparison.OrdinalIgnoreCase)?Atoms.Count-1:Label(t[i],line);
       int step=tok==">"?1:-1;
       if((last-first)*step<0)throw Error(line,"Atom range direction conflicts with input order");
       for(int a=first+step;(a-last)*step<=0;a+=step)if(!IsHydrogen(a)&&seen.Add(a))candidates.Add(Tuple.Create(a,false));
       continue;
      }
      if(tok.StartsWith("$",StringComparison.Ordinal)){
       string sel=tok.Substring(1);
       int found=0;
       for(int a=0;a<Atoms.Count;a++){
        string elName=Elements[Atoms[a].Element].Name;
        if(sel=="*"?!IsHydrogen(a):(elName.Equals(sel,StringComparison.OrdinalIgnoreCase)||Absorption.Symbol(elName).Equals(sel,StringComparison.OrdinalIgnoreCase))){
         found++;
         if(!IsHydrogen(a)&&seen.Add(a))candidates.Add(Tuple.Create(a,false));
        }
       }
       if(found==0)throw Error(line,"Unknown or empty SFAC selector "+tok);
      }else{
       int a=Label(tok,line);
       if(seen.Add(a))candidates.Add(Tuple.Create(a,true));
      }
     }
    }
    for(int ci=0;ci<candidates.Count;ci++){
     int center=candidates[ci].Item1;
     bool explicitAtom=candidates[ci].Item2;
     if(IsHydrogen(center)){
      if(explicitAtom)throw Error(line,"CHIV cannot be applied to hydrogen atom "+Atoms[center].Name);
      continue;
     }
     List<ResolvedBond> nb=nonHGraph[center];
     if(nb.Count!=3){
      if(explicitAtom)throw Error(line,"CHIV atom "+Atoms[center].Name+" requires exactly 3 non-H bonded neighbours, found "+nb.Count);
      continue;
     }
     var sorted=nb.ToList();
     sorted.Sort((x,y)=>{
      int cmp=StringComparer.OrdinalIgnoreCase.Compare(Atoms[x.Atom].Name,Atoms[y.Atom].Name);
      if(cmp!=0)return cmp;
      if(x.Op!=y.Op)return x.Op.CompareTo(y.Op);
      if(x.S0!=y.S0)return x.S0.CompareTo(y.S0);
      if(x.S1!=y.S1)return x.S1.CompareTo(y.S1);
      return x.S2.CompareTo(y.S2);
     });
     ChivRestraint existing=ChivRestraints.Find(r=>r.Center==center);
     if(existing!=null){
      if(Math.Abs(existing.Target-targetV)>1e-10)
       throw Error(line,"Conflicting CHIV target volumes for "+Atoms[center].Name);
      existing.Sigma=Math.Min(existing.Sigma,sigma);
     }else{
      ChivRestraints.Add(new ChivRestraint{
       Center=center,
       CenterRef=new AtomReference{Atom=center},
       B1=BondToReference(sorted[0]),
       B2=BondToReference(sorted[1]),
       B3=BondToReference(sorted[2]),
       Target=targetV,
       Sigma=sigma
      });
     }
    }
   }
  }

  // 4. SAME
  if(sameLines.Count>0){
   p=p??Packed();
   // Pre-parse all SAME lines
   var parsedSame=new List<Tuple<PendingSameInstruction,double,double,List<int>,List<int>>>(sameLines.Count);
   bool anySameHasH=false;
   for(int si=0;si<sameLines.Count;si++){
    PendingSameInstruction ps=sameLines[si];
    int line=ps.Line;string[] t=ps.Tokens;
    int pos=1;var nums=new List<double>(2);double val;
    while(pos<t.Length&&double.TryParse(t[pos],NumberStyles.Float,CI,out val))nums.Add(Number(t[pos++]));
    if(nums.Count>2)throw Error(line,"SAME takes at most two sigmas: SAME [s1=0.02] [s2=0.04] target_atoms");
    double s1=nums.Count>0?nums[0]:0.02;
    double s2=nums.Count>1?nums[1]:(nums.Count==1?2.0*s1:0.04);
    if(s1<=0||s2<=0)throw Error(line,"SAME sigmas must be positive");
    if(pos>=t.Length)throw Error(line,"SAME requires target atoms");
    List<int> targets=SelectOrderedSequence(t,pos,line);
    if(targets.Count<2)throw Error(line,"SAME requires at least two target atoms");
    for(int k=0;k<targets.Count;k++)if(IsHydrogen(targets[k]))anySameHasH=true;
    var refs=new List<int>(targets.Count);
    int scan=ps.RefStartAtom;
    for(int k=0;k<targets.Count;k++){
     bool wantH=IsHydrogen(targets[k]);
     while(scan<Atoms.Count&&IsHydrogen(scan)!=wantH)scan++;
     if(scan>=Atoms.Count){
      // SHELXL uses only the available prefix of a forward non-H range
      // when the reference fragment ends at the final atom record.
      bool simpleRange=t.Length==pos+3&&t[pos+1]==">"&&!targets.Any(IsHydrogen);
      if(!simpleRange||k<2||refs.Where((atom,j)=>Atoms[atom].Element!=Atoms[targets[j]].Element).Any())
       throw Error(line,"SAME before atom index "+(ps.RefStartAtom+1)+" needs "+targets.Count+" matching reference atoms");
      Notices.Add("WARNING: INS line "+line+": incomplete SAME range at end of atom list. Matched "+k+" of "+targets.Count+" non-H atoms, ending at "+Atoms[targets[k-1]].Name+" / "+Atoms[refs[k-1]].Name+". Unmatched targets were not restrained. Check the fragment and PART assignments.");
      targets.RemoveRange(k,targets.Count-k);
      break;
     }
     // A common pivot can be present on both sides of SAME. Keep it in
     // the correspondence; AddSameSimilarityGroup removes identical distances.
     refs.Add(scan++);
    }
    if(refs.SequenceEqual(targets)){
     Notices.Add("INS line "+line+": SAME repeats the complete reference fragment. All corresponding distances are identical by definition, no independent restraint generated.");
     continue;
    }
    parsedSame.Add(Tuple.Create(ps,s1,s2,refs,targets));
   }
   List<ResolvedBond>[] sameGraph=BuildBondGraph(p,anySameHasH,true);
   // Canonical pair signatures avoid rebuilding every previous set for every bond.
   var sameIndex=new Dictionary<string,SimilarDistances>(StringComparer.Ordinal);
   foreach(var g in SimilarityRestraints)sameIndex[SameSignature(g.Pairs.Select(PairKey))]=g;
   // Group stacked SAME blocks that share identical reference sequence and (s1, s2)
   var grouped=new Dictionary<string,List<Tuple<PendingSameInstruction,double,double,List<int>,List<int>>>>(StringComparer.Ordinal);
   var groupOrder=new List<string>();
   for(int si=0;si<parsedSame.Count;si++){
    var item=parsedSame[si];
    string gKey=string.Join(",",item.Item4)+":"+item.Item2.ToString("G17",CI)+":"+item.Item3.ToString("G17",CI);
    List<Tuple<PendingSameInstruction,double,double,List<int>,List<int>>> bucket;
    if(!grouped.TryGetValue(gKey,out bucket)){bucket=new List<Tuple<PendingSameInstruction,double,double,List<int>,List<int>>>();grouped[gKey]=bucket;groupOrder.Add(gKey);}
    bucket.Add(item);
   }
   for(int gi=0;gi<groupOrder.Count;gi++){
    var bucket=grouped[groupOrder[gi]];
    List<int> refs=bucket[0].Item4;
    double s1=bucket[0].Item2,s2=bucket[0].Item3;
    int K=refs.Count;
    var is12=new bool[K,K];
    for(int u=0;u<K;u++){
     int ru=refs[u];
     List<ResolvedBond> nb=sameGraph[ru];
     for(int v=u+1;v<K;v++){
      int rv=refs[v];
      bool directBond=false;
      for(int bi=0;bi<nb.Count;bi++)if(nb[bi].Direct&&nb[bi].Atom==rv){directBond=true;break;}
      // A saturated metal can lose the outward link at the default
      // neighbour limit. SAME distances are undirected. Explicit CONN
      // truncation is already symmetric in BuildBondGraph.
      if(!directBond)directBond=sameGraph[rv].Any(link=>link.Direct&&link.Atom==ru);
      if(directBond){
       is12[u,v]=is12[v,u]=true;
       AddSameSimilarityGroup(refs,bucket,u,v,s1,sameIndex);
      }
     }
    }
    // A 1,3 distance may close a ring through a bond to a common
    // pivot outside the explicitly listed SAME fragment.
    var added13=new bool[K,K];
    for(int mIdx=0;mIdx<K;mIdx++){
     for(int u=0;u<K;u++){
      if(u==mIdx||!is12[mIdx,u])continue;
      for(int v=u+1;v<K;v++){
       if(v==mIdx||!is12[mIdx,v]||is12[u,v]||added13[u,v])continue;
       added13[u,v]=true;
       AddSameSimilarityGroup(refs,bucket,u,v,s2,sameIndex);
      }
     }
    }
    for(int u=0;u<K;u++)for(int v=u+1;v<K;v++){
     if(is12[u,v]||added13[u,v]||!PartsCompatible(refs[u],refs[v]))continue;
     foreach(var edge in sameGraph[refs[u]]){
      if(IsHydrogen(edge.Atom))continue;
      int target=refs[v];
      if(edge.Direct){
       if(!sameGraph[edge.Atom].Any(b=>b.Direct&&b.Atom==target))continue;
      }else{
       // The two ASU endpoints form a 1,3 pair when bonded to one
       // common symmetry image. Matching the central atom alone
       // could join two different cells in a polymer.
       if(!sameGraph[target].Any(b=>b.Atom==edge.Atom&&b.Op==edge.Op&&
          b.S0==edge.S0&&b.S1==edge.S1&&b.S2==edge.S2))continue;
      }
      AddSameSimilarityGroup(refs,bucket,u,v,s2,sameIndex);break;
     }
    }
   }
  }

  MergeSameDistances();
  // 5. BUMP
  if(bumpLines.Count>0){
   double bestSigma=double.PositiveInfinity;
   bool suppressHeavySelfSym=false;
   foreach(var row in bumpLines){
    int line=row.Item1;string[] t=row.Item2;
    if(t.Length>2)throw Error(line,"BUMP takes at most one optional sigma: BUMP [s=0.02]");
    double s=t.Length==2?Number(t[1]):0.02;
    if(s==0.0)throw Error(line,"BUMP sigma must be nonzero");
    if(s<0.0)suppressHeavySelfSym=true;
    double absS=Math.Abs(s);
    if(absS<bestSigma)bestSigma=absS;
   }
   BumpEnabled=true;
   BumpSuppressHeavySelfSym=suppressHeavySelfSym;
   BumpSigma=bestSigma;
   p=p??Packed();
   BuildBumpCandidates(p);
  }
  if(explicitAntiBumps.Count>0){
   BumpEnabled=true;
   BumpCandidates.AddRange(explicitAntiBumps);
  }
 }

 // A repeated SAME pattern can use the same fragment in several PARTs.
 // Equivalent distances form one group per common sigma, including chains
 // A = B, B = C. Explicit SADI statements retain independent provenance.
 // Work on atom pairs only, because SAME only emits direct images.
 void MergeSameDistances() {
  int n=SimilarityRestraints.Count;
  if(n<2)return;
  var uf=new int[n];
  var owner=new Dictionary<Tuple<double,int,int>,int>();
  bool changed=false;
  for(int i=0;i<n;i++){
   uf[i]=i;
   var group=SimilarityRestraints[i];
   if(group.Pairs[0].SourceKind!="SAME")continue;
   foreach(var p in group.Pairs){
    var key=Tuple.Create(group.Sigma,Math.Min(p.A,p.B),Math.Max(p.A,p.B));
    int other;
    if(!owner.TryGetValue(key,out other)){owner.Add(key,i);continue;}
    int a=CompRoot(uf,i),b=CompRoot(uf,other);
    if(a!=b){uf[Math.Max(a,b)]=Math.Min(a,b);changed=true;}
   }
  }
  if(!changed)return;
  var output=new List<SimilarDistances>();
  var seen=new HashSet<Tuple<double,int,int>>();
  for(int i=0;i<n;i++){
   int root=CompRoot(uf,i);
   var group=SimilarityRestraints[i];
   if(root==i)output.Add(group);
   if(group.Pairs[0].SourceKind!="SAME")continue;
   foreach(var p in group.Pairs){
    var key=Tuple.Create(group.Sigma,Math.Min(p.A,p.B),Math.Max(p.A,p.B));
    if(seen.Add(key)&&root!=i)SimilarityRestraints[root].Pairs.Add(p);
   }
  }
  SimilarityRestraints=output;
 }
 static string SameSignature(IEnumerable<string> keys){return string.Join(";",keys.OrderBy(k=>k,StringComparer.Ordinal));}
 void AddSameSimilarityGroup(List<int> refs,List<Tuple<PendingSameInstruction,double,double,List<int>,List<int>>> bucket,int u,int v,double sigma,Dictionary<string,SimilarDistances> sameIndex){
  var group=new SimilarDistances{Sigma=sigma};
  var keys=new HashSet<string>(StringComparer.Ordinal);
  Action<int,int> addPair=(a,b)=>{
   if(a==b)return;
   var rA=new AtomReference{Atom=a};
   var rB=new AtomReference{Atom=b};
   var pair=new Restraint{A=a,B=b,First=rA,Second=rB,Sigma=sigma,DirectImage=true,SourceLine=bucket[0].Item1.Line,SourceKind="SAME"};
   string pk=PairKey(pair);
   if(keys.Add(pk))group.Pairs.Add(pair);
  };
  addPair(refs[u],refs[v]);
  for(int bi=0;bi<bucket.Count;bi++){
   List<int> targets=bucket[bi].Item5;
   addPair(targets[u],targets[v]);
  }
  if(group.Pairs.Count<2)return;
  string signature=SameSignature(keys);
  SimilarDistances identical;
  if(sameIndex.TryGetValue(signature,out identical))identical.Sigma=Math.Min(identical.Sigma,sigma);
  else{SimilarityRestraints.Add(group);sameIndex.Add(signature,group);}
 }

 static double HeavyBumpRadius(string symbol){
  if(symbol.Equals("C",StringComparison.OrdinalIgnoreCase)||symbol.Equals("S",StringComparison.OrdinalIgnoreCase))return 1.65;
  if(symbol.Equals("N",StringComparison.OrdinalIgnoreCase))return 1.35;
  if(symbol.Equals("O",StringComparison.OrdinalIgnoreCase))return 1.15;
  return -1.0;
 }

 void BuildBumpCandidates(double[] p){
  BumpCandidates.Clear();
  int na=Atoms.Count,ns=Symmetry.Count;
  List<ResolvedBond>[] fullGraph=BuildBondGraph(p,true,true);
  // Ensure riding H -> parent bond is also present in fullGraph for 1,2 / 1,3 exclusion
  double[] o=Orthogonal();
  for(int i=0;i<na;i++){
   int rp=Atoms[i].RidingParent;
   if(rp>=0){
    int s0,s1,s2;double f0,f1,f2;
    ResolveImplicitBindShift(i,rp,p,out s0,out s1,out s2,out f0,out f1,out f2);
    AddForcedBond(fullGraph,i,rp,0,s0,s1,s2,p,o);
    AddForcedBond(fullGraph,rp,i,0,-s0,-s1,-s2,p,o);
   }
  }
  // Build canonical 1,2 and 1,3 exclusion set
  var opByKey=new Dictionary<string,int>(ns,StringComparer.Ordinal);
  for(int oi=0;oi<ns;oi++)opByKey[Symmetry[oi].Key]=oi;
  var excluded=new HashSet<SymBondKey>();
  for(int a=0;a<na;a++){
   List<ResolvedBond> la=fullGraph[a];
   for(int i=0;i<la.Count;i++){
    ResolvedBond b1=la[i];
    excluded.Add(CanonicalSymBondKey(a,b1.Atom,b1.Op,b1.S0,b1.S1,b1.S2));
    SymOp op1=Symmetry[b1.Op];int[] r1=op1.R,t1=op1.T;
    List<ResolvedBond> lm=fullGraph[b1.Atom];
    for(int j=0;j<lm.Count;j++){
     ResolvedBond b2=lm[j];
     SymOp op2=Symmetry[b2.Op];int[] t2=op2.T;
     SymOp comp12=op1.Compose(op2);
     int compIdx12;
     if(!opByKey.TryGetValue(comp12.Key,out compIdx12))continue;
     int rs0=r1[0]*b2.S0+r1[1]*b2.S1+r1[2]*b2.S2;
     int rs1=r1[3]*b2.S0+r1[4]*b2.S1+r1[5]*b2.S2;
     int rs2=r1[6]*b2.S0+r1[7]*b2.S1+r1[8]*b2.S2;
     int rt0=r1[0]*t2[0]+r1[1]*t2[1]+r1[2]*t2[2];
     int rt1=r1[3]*t2[0]+r1[4]*t2[1]+r1[5]*t2[2];
     int rt2=r1[6]*t2[0]+r1[7]*t2[1]+r1[8]*t2[2];
     int cs0=b1.S0+rs0+(t1[0]+rt0-comp12.T[0])/24;
     int cs1=b1.S1+rs1+(t1[1]+rt1-comp12.T[1])/24;
     int cs2=b1.S2+rs2+(t1[2]+rt2-comp12.T[2])/24;
     if(a==b2.Atom&&compIdx12==0&&cs0==0&&cs1==0&&cs2==0)continue;
     excluded.Add(CanonicalSymBondKey(a,b2.Atom,compIdx12,cs0,cs1,cs2));
     int[] r12=comp12.R,t12=comp12.T;
     List<ResolvedBond> ln=fullGraph[b2.Atom];
     for(int k=0;k<ln.Count;k++){
      ResolvedBond b3=ln[k];
      SymOp op3=Symmetry[b3.Op];int[] t3=op3.T;
      SymOp comp13=comp12.Compose(op3);
      int compIdx13;
      if(!opByKey.TryGetValue(comp13.Key,out compIdx13))continue;
      int qs0=r12[0]*b3.S0+r12[1]*b3.S1+r12[2]*b3.S2;
      int qs1=r12[3]*b3.S0+r12[4]*b3.S1+r12[5]*b3.S2;
      int qs2=r12[6]*b3.S0+r12[7]*b3.S1+r12[8]*b3.S2;
      int qt0=r12[0]*t3[0]+r12[1]*t3[1]+r12[2]*t3[2];
      int qt1=r12[3]*t3[0]+r12[4]*t3[1]+r12[5]*t3[2];
      int qt2=r12[6]*t3[0]+r12[7]*t3[1]+r12[8]*t3[2];
      int ds0=cs0+qs0+(t12[0]+qt0-comp13.T[0])/24;
      int ds1=cs1+qs1+(t12[1]+qt1-comp13.T[1])/24;
      int ds2=cs2+qs2+(t12[2]+qt2-comp13.T[2])/24;
      if(a==b3.Atom&&compIdx13==0&&ds0==0&&ds1==0&&ds2==0)continue;
      excluded.Add(CanonicalSymBondKey(a,b3.Atom,compIdx13,ds0,ds1,ds2));
     }
    }
   }
  }

  var isH=new bool[na];
  var heavyR=new double[na];
  for(int i=0;i<na;i++){
   string sym=Absorption.Symbol(Elements[Atoms[i].Element].Name);
   isH[i]=sym.Equals("H",StringComparison.OrdinalIgnoreCase);
   heavyR[i]=isH[i]?-1.0:HeavyBumpRadius(sym);
  }
  var seen=new HashSet<SymBondKey>();
  const double searchMargin=0.80;
  for(int i=0;i<na;i++){
   if(!isH[i]&&heavyR[i]<=0)continue;
   double pi0=p[i*10],pi1=p[i*10+1],pi2=p[i*10+2];
   for(int j=i;j<na;j++){
    if(isH[i]!=isH[j])continue;
    if(!isH[j]&&heavyR[j]<=0)continue;
    if(!PartsCompatible(i,j))continue;
    double target=isH[i]?2.10:(heavyR[i]+heavyR[j]);
    double cutoff=target+searchMargin,cut2=cutoff*cutoff;
    double pj0=p[j*10],pj1=p[j*10+1],pj2=p[j*10+2];
    if(Atoms[i].Part<0||Atoms[j].Part<0){
     if(i==j)continue;
     SymBondKey ck=CanonicalSymBondKey(i,j,0,0,0,0);
     if(excluded.Contains(ck)||!seen.Add(ck))continue;
     double d2=Quadratic(Metric,pj0-pi0,pj1-pi1,pj2-pi2);
     if(d2>1e-4&&d2<cut2){
      BumpCandidates.Add(new Restraint{
       A=i,B=j,First=new AtomReference{Atom=i},Second=new AtomReference{Atom=j},
       Target=target,Sigma=BumpSigma,DirectImage=true
      });
     }
     continue;
    }
    if(BumpSuppressHeavySelfSym&&i==j&&!isH[i])continue;
    for(int oi=0;oi<ns;oi++){
     SymOp op=Symmetry[oi];int[] r=op.R,tr=op.T;
     double d0=(r[0]*pj0+r[1]*pj1+r[2]*pj2+tr[0]/24.0)-pi0;
     double d1=(r[3]*pj0+r[4]*pj1+r[5]*pj2+tr[1]/24.0)-pi1;
     double d2=(r[6]*pj0+r[7]*pj1+r[8]*pj2+tr[2]/24.0)-pi2;
     int lx=(int)Math.Ceiling(-d0-cutoff*Reciprocal[0]-1e-8),ux=(int)Math.Floor(-d0+cutoff*Reciprocal[0]+1e-8);
     int ly=(int)Math.Ceiling(-d1-cutoff*Reciprocal[1]-1e-8),uy=(int)Math.Floor(-d1+cutoff*Reciprocal[1]+1e-8);
     int lz=(int)Math.Ceiling(-d2-cutoff*Reciprocal[2]-1e-8),uz=(int)Math.Floor(-d2+cutoff*Reciprocal[2]+1e-8);
     bool idOp=op.IsIdentityRotation&&tr[0]==0&&tr[1]==0&&tr[2]==0;
     for(int x=lx;x<=ux;x++)for(int y=ly;y<=uy;y++)for(int z=lz;z<=uz;z++){
      if(i==j&&idOp&&x==0&&y==0&&z==0)continue;
      double v0=d0+x,v1=d1+y,v2=d2+z;
      double dist2=Quadratic(Metric,v0,v1,v2);
      if(dist2<=1e-4||dist2>=cut2)continue;
      SymBondKey ck=CanonicalSymBondKey(i,j,oi,x,y,z);
      if(excluded.Contains(ck)||!seen.Add(ck))continue;
      SymOp cop=Symmetry[ck.Op];
      BumpCandidates.Add(new Restraint{
       A=ck.A,B=ck.B,
       First=new AtomReference{Atom=ck.A},
       Second=new AtomReference{
        Atom=ck.B,
        Rotation=(int[])cop.R.Clone(),
        Translation=new[]{cop.T[0]/24.0+ck.S0,cop.T[1]/24.0+ck.S1,cop.T[2]/24.0+ck.S2},
        Explicit=!(ck.Op==0&&ck.S0==0&&ck.S1==0&&ck.S2==0)
       },
       Target=target,Sigma=BumpSigma,DirectImage=true
      });
     }
    }
   }
  }
 }

 static void WorldCartesian(AtomReference ar,double[] p,double[] o,out double cx,out double cy,out double cz){
  int off=ar.Atom*10;int[] r=ar.Rotation;double[] tr=ar.Translation;
  double fx=r[0]*p[off]+r[1]*p[off+1]+r[2]*p[off+2]+tr[0];
  double fy=r[3]*p[off]+r[4]*p[off+1]+r[5]*p[off+2]+tr[1];
  double fz=r[6]*p[off]+r[7]*p[off+1]+r[8]*p[off+2]+tr[2];
  cx=o[0]*fx+o[1]*fy+o[2]*fz;
  cy=o[3]*fy+o[4]*fz;
  cz=o[5]*fz;
 }

 static void AddCartesianGradient(AtomReference ar,double gx,double gy,double gz,double[] o,DependencyMap deps,SparseAccumulator acc){
  double f0=o[0]*gx;
  double f1=o[1]*gx+o[3]*gy;
  double f2=o[2]*gx+o[4]*gy+o[5]*gz;
  int off=ar.Atom*10;int[] r=ar.Rotation;
  acc.AddSlot(deps,off,  r[0]*f0+r[3]*f1+r[6]*f2);
  acc.AddSlot(deps,off+1,r[1]*f0+r[4]*f1+r[7]*f2);
  acc.AddSlot(deps,off+2,r[2]*f0+r[5]*f1+r[8]*f2);
 }

 double SignedVolumeResidual(AtomReference a0,AtomReference a1,AtomReference a2,AtomReference a3,double target,double sigma,double[] p,double[] o,DependencyMap deps,SparseAccumulator acc){
  double x0,y0,z0,x1,y1,z1,x2,y2,z2,x3,y3,z3;
  WorldCartesian(a0,p,o,out x0,out y0,out z0);
  WorldCartesian(a1,p,o,out x1,out y1,out z1);
  WorldCartesian(a2,p,o,out x2,out y2,out z2);
  WorldCartesian(a3,p,o,out x3,out y3,out z3);
  double u1x=x1-x0,u1y=y1-y0,u1z=z1-z0;
  double u2x=x2-x0,u2y=y2-y0,u2z=z2-z0;
  double u3x=x3-x0,u3y=y3-y0,u3z=z3-z0;
  double c23x=u2y*u3z-u2z*u3y,c23y=u2z*u3x-u2x*u3z,c23z=u2x*u3y-u2y*u3x;
  double vol=u1x*c23x+u1y*c23y+u1z*c23z;
  double inv=1.0/sigma;
  double res=(vol-target)*inv;
  if(deps==null||acc==null)return res;
  double g1x=c23x*inv,g1y=c23y*inv,g1z=c23z*inv;
  double g2x=(u3y*u1z-u3z*u1y)*inv,g2y=(u3z*u1x-u3x*u1z)*inv,g2z=(u3x*u1y-u3y*u1x)*inv;
  double g3x=(u1y*u2z-u1z*u2y)*inv,g3y=(u1z*u2x-u1x*u2z)*inv,g3z=(u1x*u2y-u1y*u2x)*inv;
  double g0x=-(g1x+g2x+g3x),g0y=-(g1y+g2y+g3y),g0z=-(g1z+g2z+g3z);
  AddCartesianGradient(a0,g0x,g0y,g0z,o,deps,acc);
  AddCartesianGradient(a1,g1x,g1y,g1z,o,deps,acc);
  AddCartesianGradient(a2,g2x,g2y,g2z,o,deps,acc);
  AddCartesianGradient(a3,g3x,g3y,g3z,o,deps,acc);
  return res;
 }

 internal bool HasExtendedRestraints {
  get{return FlatRestraints.Count>0||ChivRestraints.Count>0||SumpRestraints.Count>0||(BumpEnabled&&BumpCandidates.Count>0);}
 }

 // BUMP screens the actual site-scaled SOFs, including individual
 // riding hydrogens. Frozen within a line search to keep the same
 // contact set in the objective and its normal-equation derivatives.
 // A user-specified negative DFIX is a separate instruction.
 double[] heldBumpFrame;
 bool BumpOccupancyAllowed(Restraint rest,double[] p){
  if(rest.SourceKind=="DFIX-")return true;
  double[] frame=heldBumpFrame??p;
  return frame[10*rest.A+3]+frame[10*rest.B+3]>=1.10-1e-12;
 }
 double CandidateDistanceSquared(Restraint rest,double[] p,double[] metric){
  if(!BumpOccupancyAllowed(rest,p))return double.PositiveInfinity;
  AtomReference a=rest.First,b=rest.Second;
  int offA=a.Atom*10,offB=b.Atom*10;
  if(rest.SourceKind=="DFIX-"){
   double distance=DistanceAccumulate(rest,p,null,null);
   if(distance<=1e-4)throw Error(rest.SourceLine,"DFIX antibump has coincident sites");
   return distance*distance;
  }
  double d0=p[offA]-(b.Rotation[0]*p[offB]+b.Rotation[1]*p[offB+1]+b.Rotation[2]*p[offB+2]+b.Translation[0]);
  double d1=p[offA+1]-(b.Rotation[3]*p[offB]+b.Rotation[4]*p[offB+1]+b.Rotation[5]*p[offB+2]+b.Translation[1]);
  double d2=p[offA+2]-(b.Rotation[6]*p[offB]+b.Rotation[7]*p[offB+1]+b.Rotation[8]*p[offB+2]+b.Translation[2]);
  return Quadratic(metric,d0,d1,d2);
 }

 internal int ExtendedRestraintEquationCount(double[] p){
  int count=SumpRestraints.Count+ChivRestraints.Count;
  for(int i=0;i<FlatRestraints.Count;i++)count+=FlatRestraints[i].Equations;
  if(BumpEnabled&&BumpCandidates.Count>0){
   if(p==null)p=Packed();
   for(int i=0;i<BumpCandidates.Count;i++){
    Restraint c=BumpCandidates[i];
    double d2=CandidateDistanceSquared(c,p,Metric);
    if(d2>1e-8&&d2<c.Target*c.Target)count++;
   }
  }
  return count;
 }

 internal double AccumulateExtendedNormal(double[] p,DependencyMap deps,SparseAccumulator acc,double[] h,double[] rhs){
  if(!HasExtendedRestraints)return 0.0;
  double total=0.0;
  for(int si=0;si<SumpRestraints.Count;si++){
   SumpRestraint sr=SumpRestraints[si];
   double sum=0.0;
   for(int k=0;k<sr.Parameters.Length;k++)sum+=sr.Coefficients[k]*Parameters[sr.Parameters[k]].Value;
   double inv=1.0/sr.Sigma;
   double res=(sum-sr.Target)*inv;
   total+=res*res;
   if(h!=null){
    for(int k=0;k<sr.Parameters.Length;k++)acc.Add(sr.Parameters[k],sr.Coefficients[k]*inv);
    acc.FlushToNormal(res,h,rhs);
   }
  }
  if(FlatRestraints.Count>0||ChivRestraints.Count>0){
   double[] o=Orthogonal();
   for(int fi=0;fi<FlatRestraints.Count;fi++){
    FlatRestraint fr=FlatRestraints[fi];
    AtomReference[] fa=fr.Atoms;
    for(int k=3;k<fa.Length;k++){
     double res=SignedVolumeResidual(fa[0],fa[1],fa[2],fa[k],0.0,fr.Sigma,p,o,deps,acc);
     total+=res*res;
     if(h!=null)acc.FlushToNormal(res,h,rhs);
    }
   }
   for(int ci=0;ci<ChivRestraints.Count;ci++){
    ChivRestraint cr=ChivRestraints[ci];
    double res=SignedVolumeResidual(cr.CenterRef,cr.B1,cr.B2,cr.B3,cr.Target,cr.Sigma,p,o,deps,acc);
    total+=res*res;
    if(h!=null)acc.FlushToNormal(res,h,rhs);
   }
  }
  if(BumpEnabled&&BumpCandidates.Count>0){
   for(int bi=0;bi<BumpCandidates.Count;bi++){
    Restraint bc=BumpCandidates[bi];
    double d2=CandidateDistanceSquared(bc,p,Metric);
    if(d2<=1e-8||d2>=bc.Target*bc.Target)continue;
    double d=DistanceAccumulate(bc,p,deps,acc);
    double inv=1.0/bc.Sigma;
    double res=(d-bc.Target)*inv;
    total+=res*res;
    if(h!=null){
     acc.Scale(inv);
     acc.FlushToNormal(res,h,rhs);
    }
   }
  }
  return total;
 }

 internal void AddExtendedEquations(List<RestraintEquation> result,double[] p,DependencyMap deps,SparseAccumulator acc){
  if(!HasExtendedRestraints)return;
  bool derivatives=(deps!=null&&acc!=null);
  for(int si=0;si<SumpRestraints.Count;si++){
   SumpRestraint sr=SumpRestraints[si];
   double sum=0.0;
   for(int k=0;k<sr.Parameters.Length;k++)sum+=sr.Coefficients[k]*Parameters[sr.Parameters[k]].Value;
   double inv=1.0/sr.Sigma;
   double res=(sum-sr.Target)*inv;
   if(!derivatives){result.Add(new RestraintEquation{Value=res,ParameterCount=Parameters.Count});continue;}
   for(int k=0;k<sr.Parameters.Length;k++)acc.Add(sr.Parameters[k],sr.Coefficients[k]*inv);
   result.Add(acc.Build(res));
  }
  if(FlatRestraints.Count>0||ChivRestraints.Count>0){
   double[] o=Orthogonal();
   for(int fi=0;fi<FlatRestraints.Count;fi++){
    FlatRestraint fr=FlatRestraints[fi];
    AtomReference[] fa=fr.Atoms;
    for(int k=3;k<fa.Length;k++){
     double res=SignedVolumeResidual(fa[0],fa[1],fa[2],fa[k],0.0,fr.Sigma,p,o,deps,acc);
     if(derivatives)result.Add(acc.Build(res));
     else result.Add(new RestraintEquation{Value=res,ParameterCount=Parameters.Count});
    }
   }
   for(int ci=0;ci<ChivRestraints.Count;ci++){
    ChivRestraint cr=ChivRestraints[ci];
    double res=SignedVolumeResidual(cr.CenterRef,cr.B1,cr.B2,cr.B3,cr.Target,cr.Sigma,p,o,deps,acc);
    if(derivatives)result.Add(acc.Build(res));
    else result.Add(new RestraintEquation{Value=res,ParameterCount=Parameters.Count});
   }
  }
  if(BumpEnabled&&BumpCandidates.Count>0){
   for(int bi=0;bi<BumpCandidates.Count;bi++){
    Restraint bc=BumpCandidates[bi];
    double d2=CandidateDistanceSquared(bc,p,Metric);
    if(d2<=1e-8||d2>=bc.Target*bc.Target)continue;
    double d;int[] idx;double[] val;
    DistanceSparse(bc,p,deps,acc,out d,out idx,out val);
    double inv=1.0/bc.Sigma;
    double res=(d-bc.Target)*inv;
    if(!derivatives){result.Add(new RestraintEquation{Value=res,ParameterCount=Parameters.Count});continue;}
    for(int j=0;j<idx.Length;j++)acc.Add(idx[j],val[j]*inv);
    result.Add(acc.Build(res));
   }
  }
 }

 public bool HasPositionalRestraint(int atom,double[] p){
  for(int i=0;i<Restraints.Count;i++)if(Restraints[i].A==atom||Restraints[i].B==atom)return true;
  for(int g=0;g<SimilarityRestraints.Count;g++){
   List<Restraint> pairs=SimilarityRestraints[g].Pairs;
   for(int i=0;i<pairs.Count;i++)if(pairs[i].A==atom||pairs[i].B==atom)return true;
  }
  for(int f=0;f<FlatRestraints.Count;f++){
   AtomReference[] fa=FlatRestraints[f].Atoms;
   for(int i=0;i<fa.Length;i++)if(fa[i].Atom==atom)return true;
  }
  for(int c=0;c<ChivRestraints.Count;c++){
   ChivRestraint cr=ChivRestraints[c];
   if(cr.Center==atom||cr.B1.Atom==atom||cr.B2.Atom==atom||cr.B3.Atom==atom)return true;
  }
  if(BumpEnabled&&BumpCandidates.Count>0){
   if(p==null)p=Packed();
   for(int b=0;b<BumpCandidates.Count;b++){
    Restraint bc=BumpCandidates[b];
    if(bc.A!=atom&&bc.B!=atom)continue;
    double d2=CandidateDistanceSquared(bc,p,Metric);
    if(d2>1e-8&&d2<bc.Target*bc.Target)return true;
   }
  }
  return false;
 }
}
}
