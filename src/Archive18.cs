using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;
using System.Text.RegularExpressions;
namespace XtalRefine {
public sealed partial class Model {
 // Keep all numerical checks in the normal parsers. Repairs of archival
 // punctuation only operate on complete, independently verifiable fields.
 void ArchivePunctuation(ref string op,ref string[] t,ref string line,int no){
  if(op=="SUMP"&&t.Length>=5){
   var v=new List<string>(t.Take(3));
   for(int j=3;j<t.Length;j++){
    if(t[j]=="+"&&v.Count%2==1&&j+1<t.Length&&t[j+1]!="+")continue;
    string token=t[j];
    if(v.Count%2==0&&Regex.IsMatch(token,@"^\+?[0-9]+\.0*$"))token=token.Substring(0,token.IndexOf('.'));
    v.Add(token);
   }
   if(v.SequenceEqual(t))return;
   t=v.ToArray();
  }else if(op=="HTAB"&&t.Length==2&&Regex.IsMatch(t[1],@"^[A-Za-z][^,]*,[A-Za-z][^,]*$")){
   t=new[]{op}.Concat(t[1].Split(',')).ToArray();
  }else if(op=="CONN"&&t.Length==4&&t[2].StartsWith("$")&&Regex.IsMatch(t[1],@"^\d+$")&&Regex.IsMatch(t[3],@"^\d+\.\d+$")){
   t=new[]{op,t[1],t[3],t[2]};
  }else if(op=="MPLA"&&t.Length>5&&!char.IsDigit(t[1][0])){
   int p=Array.FindIndex(t,1,x=>Regex.IsMatch(x,@"^\d+$"));
   if(p<4||t[p]!=(p-1).ToString(CI)||t.Skip(p+1).Any(x=>Regex.IsMatch(x,@"^\d+$")))return;
   t=new[]{op,t[p]}.Concat(t.Skip(1).Take(p-1)).Concat(t.Skip(p+1)).ToArray();
  }else if(op=="OMIT"&&t.Length>=5&&Regex.IsMatch(line,"(?i)^OMIT\\s+[-+]?\\d+\\s+[-+]?\\d+\\s+[-+]?\\d+\\s+\"[^\"]*\"\\s*$")){
   Array.Resize(ref t,4);
  }else if(op=="EQIV"&&t.Length>2){
   string q=string.Join("",t.Skip(2)),selector=t[1];
   if(q.EndsWith(",")&&q.Count(x=>x==',')==3)q=q.TrimEnd(',');
   else if(Regex.IsMatch(selector,@"^\$\d+_\[$")&&q.EndsWith("]")){
    selector=selector.Substring(0,selector.Length-2);q=q.Substring(0,q.Length-1);
   }else return;
   t=new[]{op,selector,q};
  }else if(op.StartsWith("EQIV$",StringComparison.Ordinal)&&Regex.IsMatch(op,@"^EQIV\$[1-9]\d*$")&&t.Length>1){
   string xyz=string.Join("",t.Skip(1));
   if(xyz.EndsWith(",")&&xyz.Count(c=>c==',')==3)xyz=xyz.Substring(0,xyz.Length-1);
   t=new[]{"EQIV",op.Substring(4),xyz};op=t[0];
  }else if(op.Length>4&&(op.StartsWith("MPLA",StringComparison.Ordinal)||op.StartsWith("LIST",StringComparison.Ordinal))&&
      ((t.Length==1&&Regex.IsMatch(op,@"^LIST-?\d+$"))||
       (t.Length>3&&Regex.IsMatch(op,@"^MPLA\d+$")&&!char.IsDigit(t[1][0])))){
   t=new[]{op.Substring(0,4),op.Substring(4)}.Concat(t.Skip(1)).ToArray();op=t[0];
  }else if(op.StartsWith("TITL_",StringComparison.Ordinal)&&t.Length==1){
   op="TITL";t=new[]{op,line.Substring(5)};
  }else return;
  line=string.Join(" ",t);
  Notices.Add("INS line "+no+" normalized to "+line);
 }
 // Assess whether a non-integral secondary lattice can rescue a forbidden
 // primary reflection. This test is distinct from the calculation of Fc
 // for an ordinary allowed primary. Window derived from XL reference runs.
 static bool SecondaryOverlaps(double[] t,int h,int k,int l,int u,int v,int w){
  const double window=.20;
  return Math.Abs(t[0]*h+t[1]*k+t[2]*l-u)<window-1e-9&&
         Math.Abs(t[3]*h+t[4]*k+t[5]*l-v)<window-1e-9&&
         Math.Abs(t[6]*h+t[7]*k+t[8]*l-w)<window-1e-9;
 }
 // Exact reference for the narrow selection window in ResolutionWindow.
 internal double AngleBoundS2(){
  double limit=Math.Sin(OmitTwoTheta*Math.PI/360)/Cell[0];
  return limit*limit;
 }
 // In untwinned HKLF 4 some exporters mark a subset by negating
 // batch 1. Do not read this as overlap data if every row has |m|=1
 // and there is clear evidence of multiple independent measurements.
 // A mixed-domain or ambiguous file still requires explicit handling.
 void ValidateSignedBatches(IList<RawHklRow> rows){
  if(Centric&&Merge==2&&!TwinExplicit&&BasfInitialValues.Count==0&&!HasHklfTransform&&
     rows.Count>0&&rows.Count%2==0){
   bool matched=true;
   for(int i=0;i<rows.Count;i+=2){
    var x=rows[i];var y=rows[i+1];
    if(!x.HasBatchM||!y.HasBatchM||x.BatchM!=-2||y.BatchM!=1||
       x.H!=-y.H||x.K!=-y.K||x.L!=-y.L||x.Intensity!=y.Intensity||x.Sigma!=y.Sigma){
     matched=false;break;
    }
   }
   if(matched){
    Notices.Add("WARNING: HKLF 4 with "+rows.Count/2+" exact signed Friedel duplicate pairs. Both rows enter MERG 2 as deposited. Check for repeated measurements and underestimated sigmas.");
    return;
   }
  }
  int count=0,independent=0;
  bool uniform=!TwinExplicit&&BasfInitialValues.Count==0;
  for(int i=0;i<rows.Count;i++){
   var a=rows[i];
   if(!a.HasBatchM||(a.BatchM!=1&&a.BatchM!=-1))uniform=false;
   if(a.BatchM!=-1)continue;
   count++;
   if(i+1<rows.Count&&(a.Intensity!=rows[i+1].Intensity||a.Sigma!=rows[i+1].Sigma))independent++;
  }
  if(!uniform||independent<2||independent*10<count*9||2*count>=rows.Count)
   throw new Exception("Negative twin overlap column or ambiguous batch: check HKLF 5 versus HKLF 4");
  Notices.Add("WARNING: "+count+" negative batch flags in HKLF 4 (+/-1). All measurements are eligible. No free-R set excluded. Verify flags and HKLF type.");
 }
}
}
