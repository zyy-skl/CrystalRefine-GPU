using System;
using System.Globalization;
using System.Text.RegularExpressions;
namespace XtalRefine {
public sealed partial class Model {
 // Small rounding errors in a printed Uij tensor can move an eigenvalue
 // just below XNPD. Apply an isotropic lift in Cartesian space only to
 // independent positive tensors, never to fixed/linked or indefinite ones.
 void RestoreAnisotropicFloor(){
  var p=Packed();
  double[] direction={1,1,1,InverseMetric[5]/(Reciprocal[1]*Reciprocal[2]),
   InverseMetric[4]/(Reciprocal[0]*Reciprocal[2]),InverseMetric[3]/(Reciprocal[0]*Reciprocal[1])};
  for(int a=0;a<Atoms.Count;a++){
   if(Atoms[a].Isotropic)continue;
   double lo,mid,hi;ComputePrincipalAdpValues(p,a,out lo,out mid,out hi);
   if(lo>=UisoFloor-1e-12)continue;
   if(!(lo>0&&UisoFloor-lo<=1.5e-5)||SiteOrders[a]!=1)
    throw Error(Atoms[a].Line,"ADP principal value below XNPD; inspect input tensor");
   int offset=10*a+4;
   for(int j=0;j<6;j++){
    int index=Map[offset+j];
    if(index<0||Coefficient[offset+j]!=1||Parameters[index].Name!=Atoms[a].Name+"."+(j+4)||
     Array.IndexOf(Map,index)!=offset+j||Array.LastIndexOf(Map,index)!=offset+j)
     throw Error(Atoms[a].Line,"XNPD rounding repair requires independent Uij");
   }
   double lift=UisoFloor-lo+1e-12;
   for(int j=0;j<6;j++)Parameters[Map[offset+j]].Value+=direction[j]*lift;
   Notices.Add("XNPD: "+Atoms[a].Name+" minimum "+lo.ToString("G9",CI)+"; isotropic lift "+lift.ToString("G9",CI)+" A^2 at input precision. Review boundary.");
  }
 }
 bool dampingSeen;
 void ReadDamping(string[] t,int no){
  double d=.7;
  if(dampingSeen&&t.Length==1&&RequestedDamping==.7*.001){Notices.Add("Duplicate default DAMP ignored at line "+no);return;}
  if(dampingSeen||t.Length>2||(t.Length==2&&!double.TryParse(t[1],NumberStyles.Float,CI,out d))||!(d>=0&&d<=10000))
    throw Error(no,"Supported DAMP [0..10000] once, without a separate limse argument");
  dampingSeen=true;RequestedDamping=d*.001;
  Notices.Add("DAMP "+d.ToString("G12",CI)+": diagonal damping floor d/1000; adaptive step rejection and undamped stationarity check retained. XTR does not emulate SHELXL limse clipping.");
 }
 void NormalizeArchiveToken(ref string key,ref string[] t,ref string line,int no){
  if(key=="PART"&&t.Length==1)t=new[]{"PART","0"};
  else if(key=="MERG"&&t.Length==1)t=new[]{"MERG","2"};
  else if(key=="DISP"&&t.Length>=4&&Regex.IsMatch(t[1],@"^\$[a-zA-Z]{1,2}$"))t[1]=t[1].Substring(1);
  else if(key=="OMIT"&&t.Length==3&&Regex.IsMatch(t[2],@"^[0-9]+,[0-9]+$"))t[2]=t[2].Replace(',','.');
  else if(key=="OMIT"&&t.Length>=5&&Regex.IsMatch(line,@"(?i)^OMIT\s+[-+]?\d+\s+[-+]?\d+\s+[-+]?\d+\s+'[^']*'\s*$"))Array.Resize(ref t,4);
  else if(key.Length>4&&((t.Length==1&&Regex.IsMatch(key,@"^(PART|MORE|ACTA)[+-]?\d+$"))||
       (key.StartsWith("UNIT",StringComparison.Ordinal)&&Atoms.Count==0&&t.Length<7&&t.Length==Elements.Count&&
        Regex.IsMatch(key,@"^UNIT\d+$")&&Array.TrueForAll(t,x=>Regex.IsMatch(x,@"^(?:[Uu][Nn][Ii][Tt])?\d+$"))&&
        !Records.Exists(r=>r.Atom==null&&Regex.IsMatch(r.Text,@"(?i)^UNIT\s"))))){
    var raw=t;t=new string[raw.Length+1];t[0]=key.Substring(0,4);t[1]=key.Substring(4);
    Array.Copy(raw,1,t,2,raw.Length-1);key=t[0];
  }else return;
  string original=line;line=string.Join(" ",t);
  Notices.Add("INS line "+no+" normalized "+original+" as "+line);
 }
}
}
