using System;
using System.Linq;
using System.Collections.Generic;
namespace XtalRefine {
public sealed partial class Model {
 int[] xyzSource,adpSource;
 List<int> rigidFollowers;
 List<int> hydroxylFollowers;
 internal int CoordinateRidingParent(int i){return Atoms[hydroxylFollowers!=null&&hydroxylFollowers.Contains(i)?xyzSource[i]:i].RidingParent;}
 // An explicit two-site EXYZ can locate a shared proton in alternative
 // parts. Require a deposited common position and a unique first AFIX 83
 // donor, no torsion/stretch parameters and independent parent-Ueq links.
 bool HydroxylPair(int[] pair){
  if(pair.Length!=2||pair[0]>=pair[1])return false;
  Atom a=Atoms[pair[0]],b=Atoms[pair[1]];
  if(a.Part<=0||b.Part<=0||a.Part==b.Part||a.Element!=b.Element||
     !a.Isotropic||!b.Isotropic||a.Raw[3]<=10||b.Raw[3]<=10||
     Math.Abs(a.Raw[3]+b.Raw[3]-21)>1e-8||
     !Enumerable.Range(0,3).All(j=>a.Raw[j]==b.Raw[j]&&Math.Abs(a.Raw[j])<5))return false;
  foreach(int h in pair){
   Atom t=Atoms[h];int o=t.RidingParent;
   if(o<0||!IsHydrogen(h)||t.UParent!=o||t.AfixFixedXyz||t.AfixFixedSofU||
      Atoms[o].Part!=t.Part||Atoms[o].HasConstrainedXyz||Atoms[o].Raw[3]!=t.Raw[3]||
      Absorption.Symbol(Elements[Atoms[o].Element].Name)!="O"||
      !Hydrogens.Any(g=>g.Parent==o&&g.Code==83&&!g.ExplicitDistance&&g.Atoms.Count==1&&g.Atoms[0]==h))return false;
   double[] delta=Enumerable.Range(0,3).Select(j=>Initial(t,j)-Initial(Atoms[o],j)).ToArray();
   double dist=Math.Sqrt(Quadratic(Metric,delta[0],delta[1],delta[2]));
   if(!(dist>.6&&dist<(h==pair[0]?1.1:1.4)))return false;
  }
  return true;
 }
 // A twofold special-site orbit can consist of two half-weight tensor
 // orientations related by the mirror. Accept only an explicit EADP to a
 // complementary general-position component with identical input tensors.
 HashSet<int> sharedTensorOrbits;
 HashSet<int> explicitTensorPairs;
 bool SharedTensorOrbit(int i){
  int o=adpSource[i];
  if(o>=i||explicitTensorPairs==null||!explicitTensorPairs.Contains(i)||
     SiteOrders[o]!=1||SiteOrders[i]!=2||Atoms[i].Part!=0||Atoms[o].Part!=0||
     xyzSource[i]!=i||xyzSource[o]!=o||adpSource.Count(k=>k==o)!=2||
     !siteStabilizers[i].Any(op=>op.IsDiagonal&&op.R[0]+op.R[4]+op.R[8]==1))return false;
  double v=Atoms[o].Raw[3],w=Atoms[i].Raw[3];
  if(Math.Abs(v+w)>1e-8||Math.Abs(v)<20||Math.Abs(Math.Abs(v)%10-.5)>1e-8)return false;
  if(!Enumerable.Range(4,6).All(j=>Math.Abs(Atoms[o].Raw[j])<5))return false;
  // Invariant tensors continue to use ordinary special-position equations.
  int[] left={1,0,0},right={2,2,1};
  if(!Enumerable.Range(0,3).Any(j=>Math.Abs(Initial(Atoms[o],7+j))>1e-5&&
      siteStabilizers[i].Any(op=>op.R[4*left[j]]*op.R[4*right[j]]==-1)))return false;
  if(sharedTensorOrbits==null)sharedTensorOrbits=new HashSet<int>();
  sharedTensorOrbits.Add(i);
  Notices.Add("WARNING: EADP "+Atoms[o].Name+" "+Atoms[i].Name+" with complementary half-site SOFs. Full symmetry sum uses both mirror-related tensor orientations at the special site. Review disorder and ADP interpretation.");
  return true;
 }

 // EXYZ may copy the dependent position of a rigid body onto an otherwise
 // independent atom in another PART. Never replace a riding position, merge
 // two rigid bodies or infer a coincidence from the labels.
 bool RigidPair(int[] pair){
  if(pair.Length!=2||pair[0]>=pair[1])return false;
  Atom a=Atoms[pair[0]],b=Atoms[pair[1]];
  return a.RigidGroup>=0&&!a.IsRigidPivot&&RigidGroups[a.RigidGroup].Code==6&&a.RidingParent<0&&
   !a.AfixFixedXyz&&!b.HasConstrainedXyz&&b.RigidGroup<0&&a.Element==b.Element&&
   a.Part!=0&&b.Part!=0&&a.Part!=b.Part&&Enumerable.Range(0,3).All(j=>a.Raw[j]==b.Raw[j]&&Math.Abs(b.Raw[j])<5);
 }
 void InitializeRigidFollowers(){
  for(int i=0;i<Atoms.Count;i++){
   int master=xyzSource[i];if(master==i)continue;
   if(!Atoms[master].HasConstrainedXyz&&!Atoms[i].HasConstrainedXyz)continue;
   if(HydroxylPair(new[]{master,i})&&xyzSource.Count(x=>x==master)==2){
    if(hydroxylFollowers==null)hydroxylFollowers=new List<int>();
    hydroxylFollowers.Add(i);
    Notices.Add("WARNING: EXYZ "+Atoms[master].Name+" "+Atoms[i].Name+" shares the first AFIX 83 position, with separate parent Ueq links. Review the second O-H contact.");
    continue;
   }
   if(!RigidPair(new[]{master,i})||xyzSource.Count(x=>x==master)!=2)
    throw Error(Atoms[i].Line,"EXYZ cannot merge constrained positions or rigid groups");
   if(rigidFollowers==null)rigidFollowers=new List<int>();
   rigidFollowers.Add(i);
   Notices.Add("EXYZ "+Atoms[i].Name+" follows AFIX 6 atom "+Atoms[master].Name+" including rotation derivatives.");
  }
 }
 void ApplyRigidFollowers(double[] p){
  foreach(int target in rigidFollowers)Array.Copy(p,10*xyzSource[target],p,10*target,3);
 }
 static int Root(int[] parent,int i){while(parent[i]!=i){parent[i]=parent[parent[i]];i=parent[i];}return i;}
 int Label(string label,int line){int i=Atoms.FindIndex(a=>a.Name.Equals(label,StringComparison.OrdinalIgnoreCase));if(i<0)throw Error(line,"Expected an explicit atom label; unsupported selector or unknown atom: "+label);return i;}
 void InitializeExactConstraints(List<Tuple<int,string[]>> lines){
  xyzSource=Enumerable.Range(0,Atoms.Count).ToArray();adpSource=(int[])xyzSource.Clone();
  foreach(var row in lines){string[] t=row.Item2;bool xyz=t[0].Equals("EXYZ",StringComparison.OrdinalIgnoreCase);if(t.Length<2)throw Error(row.Item1,t[0]+" needs at least two atoms");int[] atoms=SelectAtomsFlexible(t,1,row.Item1,true,true).ToArray();if(atoms.Length<2)throw Error(row.Item1,"Exact constraint needs distinct atoms");
   if(!xyz&&Atoms[atoms[0]].UParent>=0&&atoms.All(a=>Atoms[a].Isotropic&&Atoms[a].UParent==Atoms[atoms[0]].UParent&&Atoms[a].UMultiplier==Atoms[atoms[0]].UMultiplier&&!Atoms[a].AfixFixedSofU)){
    Notices.Add("INS line "+row.Item1+": EADP is enforced identically by the common parent Ueq and equal multipliers; no extra parameter.");
    continue;
   }
   if(!xyz&&atoms.Length==2&&atoms[0]<atoms[1]&&!Atoms[atoms[0]].Isotropic&&!Atoms[atoms[1]].Isotropic&&
      Enumerable.Range(4,6).All(j=>Atoms[atoms[0]].Raw[j]==Atoms[atoms[1]].Raw[j])){
    if(explicitTensorPairs==null)explicitTensorPairs=new HashSet<int>();
    explicitTensorPairs.Add(atoms[1]);
   }
   if(!(xyz&&(RigidPair(atoms)||HydroxylPair(atoms)))&&atoms.Any(a=>xyz?Atoms[a].HasConstrainedXyz:(Atoms[a].UParent>=0||Atoms[a].AfixFixedSofU)))throw Error(row.Item1,"EXYZ/EADP cannot override riding/rigid/fixed AFIX or parent-Ueq dependencies");
   int[] source=xyz?xyzSource:adpSource;int first=atoms[0];foreach(int a in atoms){int x=Root(source,first),y=Root(source,a);source[Math.Max(x,y)]=Math.Min(x,y);}
  }
  for(int i=0;i<Atoms.Count;i++){xyzSource[i]=Root(xyzSource,i);adpSource[i]=Root(adpSource,i);if(Atoms[i].Isotropic!=Atoms[adpSource[i]].Isotropic)throw Error(Atoms[i].Line,"EADP requires all atoms to be isotropic or all anisotropic");}
  InitializeRigidFollowers();
  for(int i=0;i<Atoms.Count;i++)for(int j=0;j<(Atoms[i].Isotropic?5:10);j++){int source=j<3?xyzSource[i]:j>=4?adpSource[i]:i;if(source!=i)Atoms[i].Raw[j]=Atoms[source].Raw[j];}
 }
 void ValidateExactSites(){
  if(hydroxylFollowers!=null)foreach(int i in hydroxylFollowers)foreach(int h in new[]{i,xyzSource[i]})
   if(SiteOrders[h]!=1||SiteOrders[Atoms[h].RidingParent]!=1)throw Error(Atoms[i].Line,"Hydroxyl EXYZ requires general positions");
  if(rigidFollowers!=null)foreach(int i in rigidFollowers)if(SiteOrders[i]!=1||SiteOrders[xyzSource[i]]!=1)throw Error(Atoms[i].Line,"Rigid EXYZ followers require general positions");
  // A shared ADP must satisfy the intersection of all participating site restrictions.
  // For diagonal rotations the only ADP site restrictions are zero cross terms.
  for(int i=0;i<Atoms.Count;i++)if(adpSource[i]!=i&&!Atoms[i].Isotropic)for(int j=7;j<10;j++){
   int master=adpSource[i];if(Atoms[i].Raw[j]==10||Atoms[master].Raw[j]==10){if(Math.Abs(Initial(Atoms[master],j))>1e-5)throw Error(Atoms[i].Line,"EADP conflicts with a special-position ADP restriction");Atoms[master].Raw[j]=10;}
  }
  for(int i=0;i<Atoms.Count;i++)if(adpSource[i]!=i)for(int j=4;j<(Atoms[i].Isotropic?5:10);j++)Atoms[i].Raw[j]=Atoms[adpSource[i]].Raw[j];
 }
 int SharedSlot(int atom,int slot){return (slot<3?xyzSource[atom]:slot>=4?adpSource[atom]:atom)*10+slot;}
 public string ExactConstraintDescription(int atom){var details=new List<string>();int x=xyzSource[atom],u=adpSource[atom];if(x!=atom||xyzSource.Count(a=>a==x)>1)details.Add("EXYZ shared with "+Atoms[x].Name);if(u!=atom||adpSource.Count(a=>a==u)>1)details.Add("EADP shared with "+Atoms[u].Name);return string.Join("; ",details);}
 void ApplySharedMappings(){for(int i=0;i<Atoms.Count;i++)for(int j=0;j<(Atoms[i].Isotropic?5:10);j++){int target=i*10+j,source=SharedSlot(i,j);if(target==source)continue;Map[target]=Map[source];Coefficient[target]=Coefficient[source];Atoms[i].Base[j]=Atoms[source/10].Base[j];}}
}
}
