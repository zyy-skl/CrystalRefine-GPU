using System;
using System.Globalization;

namespace XtalRefine {
// Cell indices 1..6 are a,b,c,alpha,beta,gamma. ZERR provides marginal
// standard uncertainties, not a general 6x6 covariance matrix. In the
// settings in spacegroups.dat the only shared lengths are a=b or a=b=c.
// Rhombohedral groups are tabulated in hexagonal axes. Equal numbers alone
// (e.g. an accidentally cubic triclinic cell) never create a correlation.
internal sealed class CellUncertainty {
 readonly double[] cell;
 readonly double[] sigma=new double[7];
 readonly int linkedLengths;
 public readonly bool HasSu;
 public readonly string Details;

 public static CellUncertainty FromModel(Model m){
  string[] zerr=null;
  foreach(Record rec in m.Records){
   if(rec.Atom!=null)continue;
   string text=rec.Text;
   if(text.Length>4&&text.StartsWith("ZERR",StringComparison.OrdinalIgnoreCase)&&text[4]<=' '){
    zerr=text.Split((char[])null,StringSplitOptions.RemoveEmptyEntries);
    break;
   }
  }
  return new CellUncertainty(m.Cell,m.SpaceGroupNumber,m.Setting,zerr);
 }

 internal CellUncertainty(double[] inputCell,int group,string setting,string[] zerr){
  cell=inputCell;
  linkedLengths=group>=195?3:group>=75?2:1;
  bool ignoredAngle=false,inconsistent=false,invalid=false;
  // Monoclinic settings include e.g. b, -a1 and c3. The angle opposite
  // the unique axis can vary even if its current value happens to be 90.
  int freeAngle=0;
  if(group>=3&&group<=15){
   string axes=(setting??"").TrimStart('-').ToLowerInvariant();
   int axis=axes.Length==0?-1:"abc".IndexOf(axes[0]);
   if(axis<0)throw new Exception("Unknown monoclinic setting for ZERR propagation: "+setting);
   freeAngle=4+axis;
  }
  for(int i=1;zerr!=null&&i<=6&&i+1<zerr.Length;i++){
   double su;
   if(!double.TryParse(zerr[i+1].Replace('D','E').Replace('d','e'),NumberStyles.Float,Model.CI,out su)
      ||double.IsNaN(su)||double.IsInfinity(su)||su<0){invalid=true;continue;}
   if(su==0)continue;
   if(i>=4&&group>=3&&i!=freeAngle){ignoredAngle=true;continue;}
   sigma[i]=su;
   HasSu=true;
  }
  double shared=0.0;
  for(int i=1;i<=linkedLengths;i++){
   if(shared>0&&sigma[i]>0&&sigma[i]!=shared)inconsistent=true;
   shared=Math.Max(shared,sigma[i]);
  }
  for(int i=1;i<=linkedLengths;i++)sigma[i]=shared;

  Details=HasSu
   ?"Cell volume and geometry use ZERR uncertainties for independent cell parameters. Symmetry-fixed angles are held constant."
   :"No positive ZERR uncertainties for independent cell parameters were available.";
  if(HasSu&&linkedLengths>1)Details+=" The symmetry-linked lengths "+(linkedLengths==3?"a=b=c":"a=b")+" vary together as one parameter.";
  if(HasSu)Details+=" Other cell correlations and correlations with atomic parameters are unavailable and treated as zero.";
  if(inconsistent)Details+=" WARNING: inconsistent nonzero ZERR values for symmetry-linked lengths. The largest was used for the common parameter.";
  if(ignoredAngle)Details+=" Nonzero ZERR values on symmetry-fixed angles were excluded.";
  if(invalid)Details+=" WARNING: invalid ZERR uncertainties were excluded.";
 }

 public double Su(int i){return sigma[i];}

 // For a tied group, the directional derivative along (1,1[,1])
 // includes all covariance cross terms. Perturbations are in A or degrees.
 public double Variance(Func<double[],double> evaluate){
  if(!HasSu)return 0;
  double total=0;
  var c=(double[])cell.Clone();
  for(int i=1;i<=6;i++){
   if((i>1&&i<=linkedLengths)||sigma[i]<=0)continue;
   int last=i==1?linkedLengths:i;
   double h=1e-5*Math.Max(1.0,Math.Abs(cell[i]));
   for(int j=i;j<=last;j++)c[j]=cell[j]+h;
   double plus=evaluate(c);
   for(int j=i;j<=last;j++)c[j]=cell[j]-h;
   double minus=evaluate(c);
   for(int j=i;j<=last;j++)c[j]=cell[j];
   if(double.IsNaN(plus)||double.IsNaN(minus)||double.IsInfinity(plus)||double.IsInfinity(minus))
    return double.NaN;
   double diff=plus-minus;
   if(Math.Abs(diff)<=3e-14*Math.Max(1.0,Math.Max(Math.Abs(plus),Math.Abs(minus))))continue;
   double term=diff/(2*h)*sigma[i];
   total+=term*term;
  }
  return total;
 }
}
}
