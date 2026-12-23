using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;
using System.Text.RegularExpressions;

namespace XtalRefine {
public sealed partial class Model {
 // Diagnostics are evaluated only after the usual model validity test.
 string InitialModelDetails(){
  var notes=new List<string>();
  if(Parameters[0].Value<=1e-12)notes.Add("non-positive scale");
  var p=Packed();
  for(int i=0;i<Atoms.Count;i++){
   var a=Atoms[i];
   int j=10*i;
   double max=1.0/(SiteOrders==null?1:SiteOrders[i]);
   string label=a.Name+" (INS line "+a.Line+")";
   if(p[j+3]<0||p[j+3]>max+1e-5)
    notes.Add(label+" SOF "+p[j+3].ToString("G10",CI)+" outside [0,"+max.ToString("G10",CI)+"]");
   if(a.Isotropic){
    if(p[j+4]<=0||p[j+4]<UisoFloor||p[j+4]>5)notes.Add(label+" invalid Uiso "+p[j+4].ToString("G8",CI));
   }else{
    double low,mid,high;ComputePrincipalAdpValues(p,i,out low,out mid,out high);
    if(!(low>0&&low>=UisoFloor-1e-12))notes.Add(label+" smallest principal U "+low.ToString("G8",CI)+" A^2");
   }
   if(notes.Count>=5)break;
  }
  return notes.Count==0?"":". "+string.Join("; ",notes);
 }
 // A pure m=0, n=3 group defines translation, not a new covalent
 // bond. Two explicitly EADP-linked, split non-H sites can therefore
 // have the same shift across negative PARTs. Their attached H atoms
 // keep the local Ueq parent. Never infer this from H positions alone.
 bool SplitTranslation(Atom atom,HydrogenGroup group,List<Tuple<int,string[]>> exact){
  if(group==null||group.Code!=3||atom.Part>=0||atom.RidingParent<0||group.ExplicitDistance)return false;
  Atom pivot=Atoms[group.Parent];
  if(pivot.Part>=0||atom.Part==pivot.Part||pivot.Element!=atom.Element||
     HydrogenSymbol(Elements[atom.Element].Name)||atom.Isotropic||pivot.Isotropic||
     pivot.RidingParent>=0||pivot.RigidGroup>=0||atom.Raw[3]!=pivot.Raw[3]||
     atom.Raw[3]<=10||atom.Raw[3]>10.5||atom.UParent>=0||
     group.Atoms.Count<2||!group.Atoms.Take(group.Atoms.Count-1).All(k=>Atoms[k].Part==pivot.Part&&IsHydrogen(k)))return false;
  if(!exact.Any(row=>row.Item2.Length==3&&row.Item2[0].Equals("EADP",StringComparison.OrdinalIgnoreCase)&&
      row.Item2.Skip(1).Contains(atom.Name,StringComparer.OrdinalIgnoreCase)&&
      row.Item2.Skip(1).Contains(pivot.Name,StringComparer.OrdinalIgnoreCase)))return false;
  if(Enumerable.Range(0,3).Any(j=>Math.Abs(atom.Raw[j])>=5||Math.Abs(pivot.Raw[j])>=5))return false;
  Notices.Add("WARNING: "+atom.Name+" shares the AFIX 3 translation and explicit EADP of "+pivot.Name+" across negative PARTs. No bond inferred. Verify the AFIX group termination.");
  return true;
 }
 // Scope DEFS to the instructions between it and the next DEFS. Expand
 // only for computation. Preserve the unexpanded records for RES reuse.
 sealed class ArchiveDefaults {
  readonly double[] sigma={.02,.1,.01,.04};
  public ArchiveDefaults(string[] t,int line){
   if(t.Length>6)throw Error(line,"DEFS [sd [sf [su [ss [maxsof]]]]]");
   for(int i=1;i<t.Length&&i<5;i++){
    sigma[i-1]=Number(t[i]);
    if(sigma[i-1]<=0)throw Error(line,"DEFS requires positive finite standard deviations");
   }
   if(t.Length==6&&Number(t[5])!=1.0)throw Error(line,"Non-default DEFS maxsof is not supported");
  }
  public string[] Expand(string key,string[] t){
   int suffix=key.IndexOf('_');
   string op=suffix<0?key:key.Substring(0,suffix);
   double defaultSigma;int pos=1;
   switch(op){
    case "DFIX":case "DANG":pos=2;defaultSigma=(op=="DFIX"?1.0:2.0)*sigma[0];break;
    case "SADI":case "SAME":if(t.Length<2)return t;defaultSigma=sigma[0];break;
    case "FLAT":defaultSigma=sigma[1];break;
    case "CHIV":
     double target;
     if(t.Length<2||!double.TryParse(t[1],NumberStyles.Float,CI,out target))t=t.Take(1).Concat(new[]{"0"}).Concat(t.Skip(1)).ToArray();
     pos=2;defaultSigma=sigma[1];break;
    case "DELU":defaultSigma=sigma[2];break;
    case "SIMU":defaultSigma=sigma[3];break;
    default:return t;
   }
   double explicitValue;
   if(pos>t.Length||(pos<t.Length&&double.TryParse(t[pos],NumberStyles.Float,CI,out explicitValue)))return t;
   return t.Take(pos).Concat(new[]{defaultSigma.ToString("R",CI)}).Concat(t.Skip(pos)).ToArray();
  }
 }
 // Single-pair SADI supplies no contrast. If the pair is already a
 // member of a generated SAME/SADI comparison, verify that fact instead
 // of synthesizing a new distance. A dangling singleton remains an error.
 List<Tuple<int,string[]>> PendingSingletons(List<Tuple<int,string[]>> rows,int nSame){
  if(nSame==0)return null;
  List<Tuple<int,string[]>> result=null;
  for(int i=rows.Count-1;i>=0;i--){
   var r=rows[i];var t=r.Item2;
   if(t.Length!=3||!t[0].Equals("SADI",StringComparison.OrdinalIgnoreCase))continue;
   if(result==null)result=new List<Tuple<int,string[]>>();
   result.Add(r);rows.RemoveAt(i);
  }
  return result;
 }
 void CheckSingletons(List<Tuple<int,string[]>> pending){
  if(pending==null)return;
  foreach(var item in pending){
   var t=item.Item2;int line=item.Item1;
   var a=Reference(t[1],line,Equivalents);var b=Reference(t[2],line,Equivalents);
   var key=PairKey(new Restraint{First=a,Second=b,A=a.Atom,B=b.Atom,DirectImage=true});
   if(a.Key==b.Key||!SimilarityRestraints.Any(g=>g.Pairs.Count>=2&&g.Pairs.Any(p=>PairKey(p)==key)))
    throw Error(line,"Single SADI pair is not covered by a resolved SAME/SADI group; provide another distance to compare");
   Notices.Add("WARNING: INS line "+line+" single-pair SADI "+t[1]+" "+t[2]+" supplies no contrast; the distance already participates in a SAME/SADI group. Verify intended partners.");
  }
 }
}
}
