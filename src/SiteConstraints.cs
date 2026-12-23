using System;
using System.Linq;
using System.Collections.Generic;
namespace XtalRefine {
public sealed partial class Model {
 Dictionary<int,double>[] siteLinear;double[] siteOffsets;
 // All physical-slot derivatives, including coupled exact site restrictions.
 public Dictionary<int,double> LinearDependencies(int slot){if(siteLinear!=null)return new Dictionary<int,double>(siteLinear[slot]);var result=new Dictionary<int,double>();if(Map[slot]>=0)result[Map[slot]]=Coefficient[slot];return result;}
 void ApplySiteParameters(double[] packed){if(siteLinear==null)return;for(int i=0;i<packed.Length;i++){double value=siteOffsets[i];foreach(var kv in siteLinear[i])value+=kv.Value*Parameters[kv.Key].Value;packed[i]=value;}}
 static bool AddLinearRow(List<double[]> rows,List<int> pivots,double[] row,int columns,double tolerance){
  foreach(var pair in rows.Select((r,i)=>new{Row=r,Pivot=pivots[i]})){double c=row[pair.Pivot];if(Math.Abs(c)<1e-14)continue;for(int j=0;j<=columns;j++)row[j]-=c*pair.Row[j];}
  int pivot=-1;for(int j=columns-1;j>=0;j--)if(Math.Abs(row[j])>tolerance){pivot=j;break;}
  if(pivot<0){if(Math.Abs(row[columns])>1e-6)throw new Exception("Inconsistent exact site restrictions/fixed input parameters");return false;}
  double scale=row[pivot];for(int j=0;j<=columns;j++)row[j]/=scale;
  for(int i=0;i<rows.Count;i++){double c=rows[i][pivot];if(Math.Abs(c)<1e-14)continue;for(int j=0;j<=columns;j++)rows[i][j]-=c*row[j];}
  rows.Add(row);pivots.Add(pivot);return true;
 }
 void SetOriginGauge(){
  // Nullspace of all R-I gives allowed continuous origin shifts. Unlike an
  // axis-only check this also handles coupled translation directions.
  var equations=new List<double[]>();var pivots=new List<int>();foreach(var op in Symmetry)for(int i=0;i<3;i++){var row=new double[4];for(int j=0;j<3;j++)row[j]=op.R[i*3+j]-(i==j?1:0);AddLinearRow(equations,pivots,row,3,1e-10);}
  int[] free=Enumerable.Range(0,3).Where(j=>!pivots.Contains(j)).ToArray();if(free.Length==0)return;var shifts=new double[3,free.Length];for(int j=0;j<free.Length;j++){shifts[free[j],j]=1;for(int r=0;r<equations.Count;r++)shifts[pivots[r],j]=-equations[r][free[j]];}
  var gaugeRows=new List<double[]>();var gaugePivots=new List<int>();for(int ai=0;ai<Atoms.Count;ai++)for(int axis=0;axis<3;axis++){double raw=Atoms[ai].Raw[axis];int code=(int)Math.Round(raw/10,MidpointRounding.AwayFromZero);if(!Atoms[ai].AfixFixedXyz&&(code!=1||Atoms[ai].HasConstrainedXyz))continue;var row=new double[free.Length+1];for(int j=0;j<free.Length;j++)row[j]=shifts[axis,j];AddLinearRow(gaugeRows,gaugePivots,row,free.Length,1e-10);}
  // EXYZ-independent coordinate pair v=f and v'=1-f has a fixed
  // midpoint even when neither coordinate is explicitly fixed. A
  // common shift along this axis is already excluded by the model.
  // Do not also remove a degree of freedom from an unrelated atom.
  for(int axis=0;axis<3&&gaugeRows.Count<free.Length;axis++){
   bool movable=false;
   for(int j=0;j<free.Length;j++)if(shifts[axis,j]!=0)movable=true;
   if(!movable)continue;
   var encoded=new HashSet<double>();
   for(int ai=0;ai<Atoms.Count;ai++){
    var a=Atoms[ai];
    if(a.HasConstrainedXyz||SharedSlot(ai,axis)!=10*ai+axis)continue;
    double raw=a.Raw[axis];
    int code=(int)Math.Round(raw/10,MidpointRounding.AwayFromZero);
    if(Math.Abs((long)code)<2||Math.Abs(raw-10*code)<1e-12)continue;
    if(!encoded.Contains(-raw)){encoded.Add(raw);continue;}
    var row=new double[free.Length+1];
    for(int j=0;j<free.Length;j++)row[j]=shifts[axis,j];
    if(AddLinearRow(gaugeRows,gaugePivots,row,free.Length,1e-10))
     Notices.Add("Origin: complementary FVAR"+Math.Abs(code)+" pair fixes midpoint on "+"xyz"[axis]+".");
    break;
   }
  }
  for(int axis=0;axis<3&&gaugeRows.Count<free.Length;axis++){var row=new double[free.Length+1];for(int j=0;j<free.Length;j++)row[j]=shifts[axis,j];int before=gaugeRows.Count;if(!AddLinearRow(gaugeRows,gaugePivots,row,free.Length,1e-10))continue;int atom=Atoms.FindIndex(a=>!a.HasConstrainedXyz&&(int)Math.Round(a.Raw[axis]/10,MidpointRounding.AwayFromZero)==0);if(atom<0)throw new Exception("Free origin direction has no unencoded coordinate available; supply an explicit fixed origin coordinate");Atoms[atom].Anchor[axis]=true;Notices.Add("Origin: "+Atoms[atom].Name+"."+"xyz"[axis]+" fixed along an independent free origin direction");}
 }
 List<double[]> SiteEquations(int atom,List<SymOp> site){var rows=new List<double[]>();var pivots=new List<int>();double[] x=Enumerable.Range(0,3).Select(j=>Initial(Atoms[atom],j)).ToArray();int[][] slots={new[]{0,0},new[]{1,1},new[]{2,2},new[]{1,2},new[]{0,2},new[]{0,1}};
  foreach(var op in site){
   double[] transformed=op.Apply(x);for(int i=0;i<3;i++){var row=new double[11];for(int j=0;j<3;j++)row[j]=op.R[i*3+j]-(i==j?1:0);row[10]=Math.Round(transformed[i]-x[i])-op.T[i]/24.0;AddLinearRow(rows,pivots,row,10,1e-10);}
   if(Atoms[atom].Isotropic||(sharedTensorOrbits!=null&&sharedTensorOrbits.Contains(atom)))continue;double[,] a=new double[3,3];for(int i=0;i<3;i++)for(int j=0;j<3;j++)a[i,j]=op.R[i*3+j]*Reciprocal[j]/Reciprocal[i];
   for(int target=0;target<6;target++){var row=new double[11];int i=slots[target][0],j=slots[target][1];for(int source=0;source<6;source++){int k=slots[source][0],l=slots[source][1];row[4+source]=a[i,k]*a[j,l]+(k==l?0:a[i,l]*a[j,k]);}row[4+target]-=1;AddLinearRow(rows,pivots,row,10,1e-10);}
  }
  return rows;
 }
 List<double[]> PhysicalSiteRows(int atom){
  var rows=SiteEquations(atom,siteStabilizers[atom]);
  foreach(double[] row in rows){double residual=-row[10];for(int j=0;j<10;j++)residual+=row[j]*Initial(Atoms[atom],j);if(Math.Abs(residual)>1e-5+1e-12)throw Error(Atoms[atom].Line,"Input coordinates/ADPs violate coupled special-position site symmetry");}return rows;
 }
 void InitializeSiteParameters(){
  if(siteStabilizers==null||!SiteOrders.Any(n=>n>1))return;int oldCount=Parameters.Count;var equations=new List<double[]>();var pivots=new List<int>();
  for(int atom=0;atom<Atoms.Count;atom++)if(SiteOrders[atom]>1)foreach(double[] physical in PhysicalSiteRows(atom)){var row=new double[oldCount+1];double rhs=physical[10];for(int j=0;j<10;j++){int slot=atom*10+j;rhs-=physical[j]*Atoms[atom].Base[j];if(Map[slot]>=0)row[Map[slot]]+=physical[j]*Coefficient[slot];}row[oldCount]=rhs;AddLinearRow(equations,pivots,row,oldCount,1e-10);}
  if(equations.Count==0)return;if(pivots.Any(p=>p==0||Parameters[p].Name.StartsWith("FVAR",StringComparison.Ordinal)))throw new Exception("Coupled special-site constraints may not eliminate the overall scale or an encoded FVAR; supply explicit symmetry-compatible site values");
  int[] retained=Enumerable.Range(0,oldCount).Where(p=>!pivots.Contains(p)).ToArray();var newIndex=Enumerable.Repeat(-1,oldCount).ToArray();for(int i=0;i<retained.Length;i++)newIndex[retained[i]]=i;
  var expressions=new Dictionary<int,double>[oldCount];var offsets=new double[oldCount];for(int i=0;i<oldCount;i++)expressions[i]=new Dictionary<int,double>();foreach(int old in retained)expressions[old][newIndex[old]]=1;
  for(int row=0;row<equations.Count;row++){int pivot=pivots[row];offsets[pivot]=equations[row][oldCount];foreach(int old in retained)if(Math.Abs(equations[row][old])>1e-12)expressions[pivot][newIndex[old]]=-equations[row][old];}
  var linear=new Dictionary<int,double>[Map.Length];var values=new double[Map.Length];for(int slot=0;slot<Map.Length;slot++){int old=Map[slot];linear[slot]=new Dictionary<int,double>();values[slot]=Atoms[slot/10].Base[slot%10];if(old>=0){values[slot]+=Coefficient[slot]*offsets[old];foreach(var kv in expressions[old])if(Math.Abs(Coefficient[slot]*kv.Value)>1e-14)linear[slot][kv.Key]=Coefficient[slot]*kv.Value;}}
  var reduced=retained.Select(i=>Parameters[i]).ToList();Parameters.Clear();Parameters.AddRange(reduced);foreach(var key in fvMap.Keys.ToArray()){int old=fvMap[key];if(newIndex[old]<0)throw new Exception("Special-site reduction cannot remove FVAR"+key);fvMap[key]=newIndex[old];}foreach(HydrogenGroup h in Hydrogens){if(h.TorsionParameter>=0)h.TorsionParameter=newIndex[h.TorsionParameter];if(h.ScaleParameter>=0)h.ScaleParameter=newIndex[h.ScaleParameter];}foreach(RigidGroup rg in RigidGroups){if(rg.RxParameter>=0)rg.RxParameter=newIndex[rg.RxParameter];if(rg.RyParameter>=0)rg.RyParameter=newIndex[rg.RyParameter];if(rg.RzParameter>=0)rg.RzParameter=newIndex[rg.RzParameter];if(rg.ScaleParameter>=0)rg.ScaleParameter=newIndex[rg.ScaleParameter];}if(SwatIndex>=0)SwatIndex=newIndex[SwatIndex];if(ExtinctionIndex>=0)ExtinctionIndex=newIndex[ExtinctionIndex];if(FlackIndex>=0)FlackIndex=newIndex[FlackIndex];if(BasfParameterIndices!=null){for(int bi=0;bi<BasfParameterIndices.Length;bi++)if(BasfParameterIndices[bi]>=0)BasfParameterIndices[bi]=newIndex[BasfParameterIndices[bi]];}
  siteLinear=linear;siteOffsets=values;for(int slot=0;slot<Map.Length;slot++){Atoms[slot/10].Base[slot%10]=values[slot];if(linear[slot].Count==1){var pair=linear[slot].First();Map[slot]=pair.Key;Coefficient[slot]=pair.Value;}else {Map[slot]=-1;Coefficient[slot]=0;}}
 }
}
}
