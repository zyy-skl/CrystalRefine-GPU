using System;
using System.Collections.Generic;
using System.Linq;
using System.Text.RegularExpressions;

namespace XtalRefine {
public sealed partial class Model {
 internal double UisoFloor;
 internal int TwinStatisticsDomain=1;
 internal bool TwstSpecified=false;
 internal bool SignedDifferencePeaks=false;
 internal static bool HydrogenSymbol(string s){return s.Equals("H",StringComparison.OrdinalIgnoreCase)||s.Equals("D",StringComparison.OrdinalIgnoreCase);}
 // SFAC name a1 b1 ... a4 b4 c fp fpp mu r wt.
 void ReadSfac(string[] t,int line,Dictionary<string,Element> table){
  if(t.Length==1){Notices.Add("Empty SFAC at line "+line+" contributes no scattering entries.");return;}
  if(t.Length==16&&!table.ContainsKey(t[2])){
   Element source;
   if(!table.TryGetValue(t[1],out source))throw Error(line,"Explicit SFAC requires a recognized element label");
   var f=new Element{Name=source.Name,ExplicitFactor=true,HasDisp=true,ExplicitDisp=true,
    DispersionSource="User supplied SFAC coefficients and dispersion terms (INS)"};
   for(int j=0;j<4;j++){f.A[j]=Number(t[2+2*j]);f.B[j]=Number(t[3+2*j]);}
   f.C=Number(t[10]);f.Fp=Number(t[11]);f.Fpp=Number(t[12]);
   f.ExplicitMu=Number(t[13]);f.ExplicitRadius=Number(t[14]);f.ExplicitMass=Number(t[15]);
   if(f.ExplicitMu<0||f.ExplicitRadius<0||f.ExplicitMass<=0)throw Error(line,"Invalid explicit SFAC mu, radius or weight");
   Elements.Add(f);
   Notices.Add("Explicit SFAC "+f.Name+" at INS "+line+": using four supplied exponential terms, constant, fp, fpp, mu, radius and mass. Verify probe and units before publication.");
   return;
  }
  foreach(string name in t.Skip(1)){
   bool d=name.Equals("D",StringComparison.OrdinalIgnoreCase);
   Element e;string alias=null;
   if(!table.TryGetValue(d?"H":name,out e)){
    var m=Regex.Match(name,@"^([A-Za-z]{1,2})([0-9]{1,2})$");
    if(!m.Success||HydrogenSymbol(m.Groups[1].Value)||!table.TryGetValue(m.Groups[1].Value,out e))
      throw Error(line,"SFAC requires known symbols or one complete four-Gaussian coefficient record");
    // SHELXL short-form SFAC uses neutral element factors with the
    // unsigned numeric suffix kept as a site type. A charge sign is
    // never removed. Do not reinterpret H/D isotope designations.
    alias=e.Name+m.Groups[2].Value;
    Notices.Add("WARNING: SFAC "+name+" is an unsigned type label. Using neutral "+e.Name+" factors. Supply explicit coefficients if a different form factor was intended.");
   }
   Elements.Add(new Element{Name=d?"D":e.Name,SfacAlias=alias,A=e.A,B=e.B,C=e.C});
   if(d)Notices.Add("Deuterium: hydrogen X-ray form factor, deuterium mass. No neutron approximation is made.");
  }
 }
 static string[] ReadEqivTokens(string line,string[] t,int ln){
  var trailing=Regex.Match(line,@"(?i)^EQIV\s+(.+?)_(\$[1-9]\d*)\s*$");
  if(trailing.Success&&!t[1].StartsWith("$"))return new[]{"EQIV",trailing.Groups[2].Value,trailing.Groups[1].Value.Replace(" ","").Replace("\t","")};
  string expr=string.Join("",t.Skip(2));
  if(expr.StartsWith("[")&&expr.EndsWith("]"))return new[]{"EQIV",t[1],expr.Substring(1,expr.Length-2)};
  return t;
 }
 // Extra numeric records from fixed-column integration exports. Do not
 // reinterpret the signed domain field in an HKLF5 group as metadata.
 static int HklExtraLayout(string s,int start,int end){
  int n=end-start;
  if(n==46){
   ParseSpanInt(s,start+28,start+32);
   ParseSpanDouble(s,start+32,start+39);
   ParseSpanDouble(s,start+39,start+46);
   return 46;
  }
  if(n==80){
   ParseSpanInt(s,start+28,start+32);
   for(int j=32;j<80;j+=8){
    double v=ParseSpanDouble(s,start+j,start+j+8);
    if(Math.Abs(v)>1.0001)throw new FormatException("Invalid direction cosine in HKL suffix");
   }
   return 80;
  }
  if(n==38){
   int j=start+28;while(j<end&&s[j]<=' ')j++;
   if(j==end)return 0;
   ParseSpanDouble(s,j,end);return n;
  }
  if(n==65||n==113){
   int k=n==65?41:88;
   if(n==113&&s[end-1]>' ')return 0;
   ParseSpanInt(s,start+28,start+k);
   for(int j=k;j<k+24;j+=8)ParseSpanDouble(s,start+j,start+j+8);
   return n;
  }
  if(n==62){
   ParseSpanDouble(s,start+28,start+38);
   for(int j=38;j<62;j+=8)ParseSpanDouble(s,start+j,start+j+8);
   return 62;
  }
  return 0;
 }
}
}
