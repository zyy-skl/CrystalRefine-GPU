using System;
using System.Globalization;
using System.Linq;
using System.Text.RegularExpressions;

namespace XtalRefine {
public sealed partial class Model {
 // Only rewrite unambiguous syntax. Labels, numerical values and their
 // ordering within each group are preserved. Normal validators still run.
 void NormalizeTableToken(ref string key,ref string[] t,ref string line,int lineNumber){
  if(key=="CONN"||key=="RIGU"||key=="SIMU"||key=="ISOR"){
   int end=t.Length;
   double number;
   if(end<3||double.TryParse(t[1],NumberStyles.Float,CI,out number))return;
   while(end>1&&double.TryParse(t[end-1],NumberStyles.Float,CI,out number))end--;
   if(end==t.Length||end<2||t.Length-end>(key=="SIMU"?3:2))return;
   for(int j=1;j<end;j++)if(double.TryParse(t[j],NumberStyles.Float,CI,out number))return;
   t=new[]{key}.Concat(t.Skip(end)).Concat(t.Skip(1).Take(end-1)).ToArray();
  }else if(key.StartsWith("CONN",StringComparison.Ordinal)&&Regex.IsMatch(key,@"^CONN\d+$")){
   t=new[]{"CONN",key.Substring(4)}.Concat(t.Skip(1)).ToArray();
  }else if(key=="SYMM"&&line.EndsWith(",")&&line.Count(c=>c==',')==3){
   string op=line.Substring(4,line.Length-5).Trim();
   if(op.Split(',').Any(s=>string.IsNullOrWhiteSpace(s)))return;
   t=new[]{"SYMM",op};
  }else if(key=="EQIV"||key.StartsWith("EQIV_$",StringComparison.Ordinal)){
   var match=Regex.Match(line,@"(?i)^EQIV(?:_|\s+)(\$[1-9]\d*)(?:_|\s+)(.+)$");
   if(!match.Success||(!key.Contains("_")&&!t[1].Contains("_")))return;
   string xyz=match.Groups[2].Value.Trim();
   if(xyz.EndsWith(","))xyz=xyz.Substring(0,xyz.Length-1);
   if(xyz.Count(c=>c==',')!=2)return;
   t=new[]{"EQIV",match.Groups[1].Value,xyz};
  }else return;
  key=t[0].ToUpperInvariant();
  line=string.Join(" ",t);
  Notices.Add("INS line "+lineNumber+": normalized token order or separator to "+line);
 }

 string HtabPartLabel(string token,int line){
  var m=Regex.Match(token,@"^(.+)\^([a-zA-Z])(_\$\d+)?$");
  if(!m.Success)return token;
  int atom=Label(m.Groups[1].Value,line);
  int part=char.ToLowerInvariant(m.Groups[2].Value[0])-'a'+1;
  if(Math.Abs((long)Atoms[atom].Part)!=part)throw Error(line,"HTAB PART qualifier does not match atom "+token);
  return m.Groups[1].Value+m.Groups[3].Value;
 }
}
}
