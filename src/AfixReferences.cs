using System;
using System.Collections.Generic;
using System.Linq;

namespace XtalRefine {
public sealed partial class Model {
 // An AFIX reference set describes geometry. It need not be the entire
 // connectivity list, e.g. pi-coordinated carbons in a metallocene.
 static readonly HashSet<string> CoordinationMetals = new HashSet<string>(
  "Li Na K Rb Cs Be Mg Ca Sr Ba Al Ga In Sn Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Th U".Split(' '),
  StringComparer.OrdinalIgnoreCase);
 bool IsMetalContact(int parent,Neighbour n){
  if(!CoordinationMetals.Contains(Absorption.Symbol(Elements[Atoms[n.Atom].Element].Name)))return false;
  return !HasBoundPair(parent,n.Atom);
 }
 bool HasBoundPair(int i,int j){return bindEntries.Any(q=>(q.A==i&&q.B==j)||(q.B==i&&q.A==j));}
 bool SplitReferences(List<Neighbour> list){
  for(int i=0;i<list.Count;i++)for(int j=0;j<i;j++)
   if(!PartsCompatible(list[i].Atom,list[j].Atom))return true;
  return false;
 }
 Exception AmbiguousAfix(int parent){
  return new Exception("Ambiguous disorder direction at "+Atoms[parent].Name+"; put the riding H group in its nonzero PART or supply an unambiguous supported AFIX model");
 }
 bool SameReference(Neighbour a,Neighbour b){
  if(a.Op!=b.Op||a.S0!=b.S0||a.S1!=b.S1||a.S2!=b.S2)return false;
  if(a.Atom==b.Atom||(xyzSource!=null&&xyzSource[a.Atom]==xyzSource[b.Atom]))return true;
  // One-shot AFIX 91 runs before InitializeExactConstraints. At this stage
  // require both equal input xyz and an explicit EXYZ naming this pair.
  if(xyzSource==null&&Atoms[a.Atom].Raw.Take(3).SequenceEqual(Atoms[b.Atom].Raw.Take(3))){
   foreach(Record record in Records){
    if(record.Atom!=null||string.IsNullOrEmpty(record.Text)||!record.Text.StartsWith("EXYZ ",StringComparison.OrdinalIgnoreCase))continue;
    string[] fields=Tokens(record.Text);
    if(fields.Length==3&&fields.Skip(1).Contains(Atoms[a.Atom].Name,StringComparer.OrdinalIgnoreCase)&&
       fields.Skip(1).Contains(Atoms[b.Atom].Name,StringComparer.OrdinalIgnoreCase))return true;
   }
  }
  // Shared encoded coordinates are the same linear expressions even if
  // the depositor used FVAR in place of EXYZ. Equal *free* xyz do not qualify.
  if(Atoms[a.Atom].HasConstrainedXyz||Atoms[b.Atom].HasConstrainedXyz)return false;
  for(int j=0;j<3;j++){
   double raw=Atoms[a.Atom].Raw[j];
   if(Math.Abs(raw)<5.0||raw!=Atoms[b.Atom].Raw[j])return false;
  }
  return true;
 }
 // Compare dimensionless unit vectors. A deposited idealized model typically
 // matches far more closely than 0.005 rad. Require a unique match, never
 // simply the closest neighbour, highest occupancy or first PART encountered.
 static bool MatchesRidingInput(int m,List<Neighbour> ns,double[][] old,double tol=.005){
  double[] h=Unit(old[0]),u=Unit(ns[0].Vector);
  if(m==13||m==3){
   if(old.Length!=3)return false;
   double[] b=Unit(old[1]),c=Unit(old[2]);
   return Length(Add(Add(Add(h,b),c),u))<tol&&
    Math.Abs(Dot(u,h)+1.0/3)<tol&&Math.Abs(Dot(u,b)+1.0/3)<tol&&Math.Abs(Dot(u,c)+1.0/3)<tol&&
    Math.Abs(Dot(h,b)+1.0/3)<tol&&Math.Abs(Dot(h,c)+1.0/3)<tol&&Math.Abs(Dot(b,c)+1.0/3)<tol;
  }
  if(m==8||m==14)return Math.Abs(Dot(h,u)+1.0/3)<tol;
  if(m==9){
   double[] sum=Add(h,Unit(old[1]));
   return Length(Add(sum,u))<tol;
  }
  double[] v=Unit(ns[1].Vector);
  if(m==1){
   double[] w=Unit(ns[2].Vector);
   double[] n=Cross(Sub(u,v),Sub(u,w));
   if(Length(n)<1e-7||Dot(h,Add(Add(u,v),w))>=0)return false;
   return Length(Cross(h,Unit(n)))<tol;
  }
  double[] away=Mul(Add(u,v),-1.0);
  if(Length(away)<1e-7)return false;
  if(m==4)return Length(Sub(h,Unit(away)))<tol;
  if(m==2){
   double[] b=Unit(old[1]),mid=Add(h,b),diff=Sub(h,b),axis=Cross(u,v);
   return Length(mid)>1e-7&&Length(diff)>1e-7&&Length(axis)>1e-7&&
     Length(Sub(Unit(mid),Unit(away)))<tol&&Length(Cross(Unit(diff),Unit(axis)))<tol;
  }
  return false;
 }
 List<Neighbour> ResolveAfixReferences(int code,int parent,List<Neighbour> all,
    IList<int> atoms,double[][] old,bool[] dummy,double[] p,int contextPart){
  int m=code/10,needed=m==1?3:((m==2||m==4)?2:1);
  bool split=SplitReferences(all);
  if(code==23&&!split&&all.Count==1&&old.Length==2&&!dummy.Any(v=>v)&&
     old.All(v=>Length(v)>.4&&Length(v)<1.7)&&atoms.All(i=>IsHydrogen(i))){
   var wide=Neighbours(parent,p,contextPart,atoms,BuildBondGraph(p,false,true),true);
   if(wide.Count==2&&wide.Any(q=>SameReference(all[0],q))&&!SplitReferences(wide)&&MatchesRidingInput(m,wide,old)){
    Notices.Add("AFIX 23 "+Atoms[parent].Name+": both deposited H directions confirm "+
     string.Join(",",wide.Select(q=>Atoms[q.Atom].Name))+" using ADP connectivity radii.");
    return wide;
   }
  }
  // Metal coordination may require the full SHELX connectivity radii
  // already used for ADP bonds even without an explicit CONN.
  // Require both original neighbours and one unique additional metal
  // reproducing the existing AFIX 13 direction. Keep BIND/FREE active.
  if(code==13&&!split&&all.Count==2&&
     !dummy[0]&&Length(old[0])>.4&&Length(old[0])<1.7&&
     Absorption.Symbol(Elements[Atoms[atoms[0]].Element].Name).Equals("H",StringComparison.OrdinalIgnoreCase)){
   var wide=Neighbours(parent,p,contextPart,atoms,BuildBondGraph(p,false,true),true);
   var extra=wide.Where(q=>!all.Any(r=>SameReference(q,r))).ToList();
   if(wide.Count==3&&extra.Count==1&&
      IsMetalContact(parent,extra[0])&&!SplitReferences(wide)&&MatchesRidingInput(m,wide,old)){
    Notices.Add("AFIX "+code+" "+Atoms[parent].Name+": metal coordination and deposited H confirm "+
     Atoms[extra[0].Atom].Name+" using ADP connectivity radii.");
    return wide;
   }
  }
  if(!split&&all.Count<=needed)return all;
  if((m==1||m==2||m==4||m==8||m==9||m==14||code==137||code==33)&&
     !dummy.Any(v=>v)&&old.All(v=>Length(v)>.4&&Length(v)<1.7)&&
     atoms.All(k=>Absorption.Symbol(Elements[Atoms[k].Element].Name).Equals("H",StringComparison.OrdinalIgnoreCase))){
   // An explicit BIND can represent a distant contact, e.g. H bonding.
   // Keep it in the graph. For geometry accept the shorter set only if
   // the extra contact exceeds both covalent radii plus 0.50 Angstrom
   // and the stored H vectors independently confirm that shorter set.
   if(!split&&(code==13||code==23||code==43)&&all.Count==needed+1){
    var far=all[needed];
    double a,b;
    if(HasBoundPair(parent,far.Atom)&&far.Length>all[needed-1].Length+.1&&
       AdpRadii.TryGetValue(Absorption.Symbol(Elements[Atoms[parent].Element].Name),out a)&&
       AdpRadii.TryGetValue(Absorption.Symbol(Elements[Atoms[far.Atom].Element].Name),out b)&&
       (far.Length>a+b+.5||(code==43&&CoordinationMetals.Contains(Absorption.Symbol(Elements[Atoms[far.Atom].Element].Name))&&
        all.Take(2).All(q=>!CoordinationMetals.Contains(Absorption.Symbol(Elements[Atoms[q.Atom].Element].Name)))))&&
       MatchesRidingInput(m,all,old)){
     Notices.Add("AFIX "+code+" "+Atoms[parent].Name+": distant BIND to "+Atoms[far.Atom].Name+
      " retained in connectivity but excluded from H direction (stored H geometry confirmed).");
     return all.Take(needed).ToList();
    }
   }
   if(!split&&code==43&&all.Count==3&&Atoms[parent].Raw[3]==11&&
      Atoms[atoms[0]].Raw[3]>10&&Atoms[atoms[0]].Raw[3]<11&&
      Math.Abs(Atoms[all[2].Atom].Raw[3]+Atoms[atoms[0]].Raw[3]-21)<1e-6&&
      all[0].Length>.9&&all[2].Length>all[1].Length+.1&&
      !HasBoundPair(parent,all[2].Atom)&&MatchesRidingInput(m,all,old)){
    Notices.Add("AFIX 43 "+Atoms[parent].Name+": partial H confirmed by complementary substitution at "+Atoms[all[2].Atom].Name+" and input bisector.");
    return all.Take(2).ToList();
   }
   if(!split&&code==147&&Atoms[parent].Raw[3]>10&&Atoms[parent].Raw[3]<11&&
      all.Count>1&&all[0].Length>.9&&all[0].Length+.01<all[1].Length&&all.All(q=>!HasBoundPair(parent,q.Atom))&&
      all.Count(q=>MatchesRidingInput(m,new List<Neighbour>{q},old))==1&&MatchesRidingInput(m,all,old)){
    Notices.Add("AFIX 147 "+Atoms[parent].Name+": stored H angle confirms unique shortest axis to "+Atoms[all[0].Atom].Name+".");
    return all.Take(1).ToList();
   }
   int[] parts=split?all.Select(q=>Atoms[q.Atom].Part).Where(k=>k!=0).Distinct().ToArray():new[]{0};
   List<Neighbour> match=null;
   foreach(int part in parts){
    List<Neighbour> ns=all.Where(q=>CanConnectParts(part,Atoms[q.Atom].Part)).ToList();
    if(SplitReferences(ns))continue;
    var candidates=new List<List<Neighbour>>();
    if(ns.Count>needed){
     // A methyl axis is independently specified by all three idealized H
     // vectors. Require the unique match to also be the shortest bond.
     if(code==137&&ns.All(q=>!HasBoundPair(parent,q.Atom)))
      foreach(var q in ns)candidates.Add(new List<Neighbour>{q});
     if(code==43&&ns.Count==3&&Atoms[parent].Part!=0){
      var far=ns.OrderByDescending(q=>q.Length).First();
      if(!HasBoundPair(parent,far.Atom)&&(far.Atom==parent||
         Absorption.Symbol(Elements[Atoms[far.Atom].Element].Name).Equals("Si",StringComparison.OrdinalIgnoreCase))&&
         ns.Where(q=>q!=far).All(q=>q.Length<far.Length-1e-5))candidates.Add(ns.Where(q=>q!=far).ToList());
     }
     // A short transannular contact can occur in a split solvent ring.
     // For an underoccupied negative PART, test all CH2 reference pairs
     // against both stored H directions. Do not remove any graph edge.
     if(code==23&&Atoms[parent].Part<0&&Atoms[parent].Raw[3]>10&&Atoms[parent].Raw[3]<11&&
        ns.All(q=>Atoms[q.Atom].Part==Atoms[parent].Part&&Atoms[q.Atom].Raw[3]==Atoms[parent].Raw[3]&&
          !HasBoundPair(parent,q.Atom)&&!IsMetalContact(parent,q))&&
        atoms.All(i=>Atoms[i].Part==Atoms[parent].Part&&Atoms[i].Raw[3]==Atoms[parent].Raw[3])){
      for(int i=0;i<ns.Count;i++)for(int j=0;j<i;j++)candidates.Add(new List<Neighbour>{ns[j],ns[i]});
     }
     var metals=ns.Where(q=>IsMetalContact(parent,q)).ToList();
     ns.RemoveAll(q=>IsMetalContact(parent,q));
     if((code==13&&ns.Count==2)||(code==91&&ns.Count==0))
      foreach(var metal in metals)candidates.Add(new List<Neighbour>(ns){metal});
    }
    if(ns.Count==needed)candidates.Add(ns);
    foreach(var candidate in candidates){
     if(!MatchesRidingInput(m,candidate,old))continue;
     if(match!=null&&!candidate.All(a=>match.Any(b=>SameReference(a,b)))){
      // Nearby disordered carbons may both pass the angular screen.
      // Require one unambiguous high-precision match, not a nearest tie-break.
      if(code!=13||!split)throw AmbiguousAfix(parent);
      bool first=MatchesRidingInput(m,match,old,.00025),second=MatchesRidingInput(m,candidate,old,.00025);
      if(first==second)throw AmbiguousAfix(parent);
      if(first)continue;
     }
     match=candidate;
    }
   }
   if(match!=null){
    if(code==137&&!split&&all.Any(q=>!match.Contains(q)&&q.Length<=match[0].Length+1e-5))throw AmbiguousAfix(parent);
    if(code==23&&Atoms[parent].Part<0&&all.Any(q=>!match.Contains(q)&&!IsMetalContact(parent,q)&&
       q.Length<=match.Max(r=>r.Length)+1e-5))throw AmbiguousAfix(parent);
    Notices.Add("AFIX "+code+" "+Atoms[parent].Name+": input H geometry identifies "+
     string.Join(",",match.Select(q=>Atoms[q.Atom].Name))+" as direction references among "+
     string.Join(",",all.Select(q=>Atoms[q.Atom].Name))+"; connectivity unchanged.");
    return match;
   }
  }
  if(split)throw AmbiguousAfix(parent);
  return all;
 }
 List<Neighbour> ResolveStaggerRefs(int code,int parent,Neighbour nb,List<Neighbour> refs,
     double[] axis,double[] radial,bool dummy){
  if(!SplitReferences(refs))return refs;
  if((code!=33&&code!=93)||dummy||Length(radial)<.2)throw AmbiguousAfix(nb.Atom);
  Neighbour found=null;
  foreach(Neighbour r in refs){
   double[] reference=Cartesian(Symmetry[nb.Op].ApplyVector(Fractional(r.Vector)));
   double[] proj=Sub(reference,Mul(axis,Dot(reference,axis)));
   if(Length(proj)<1e-6||Length(Add(Unit(proj),Mul(Unit(radial),code==93?-1:1)))>=.005)continue;
   if(found!=null&&!SameReference(found,r))throw AmbiguousAfix(nb.Atom);
   found=r;
  }
  if(found==null)throw AmbiguousAfix(nb.Atom);
  Notices.Add("AFIX "+code+" "+Atoms[parent].Name+": input H1 stagger identifies "+Atoms[found.Atom].Name+" as secondary reference.");
  return new List<Neighbour>{found};
 }
 // The stabilizer of the parent may exchange H atoms or generate a second
 // orientation. The structure-factor sum already expands the full orbit.
 // Check the occupation at every generated site, retaining the input SOFs.
 bool SpecialRiderOrbit(HydrogenGroup group,List<SymOp> site,double[] x){
  Atom parent=Atoms[group.Parent];int part=Atoms[group.Atoms[0]].Part;
  int fvar=(int)Math.Round(parent.Raw[3]/10,MidpointRounding.AwayFromZero);
  bool linked=(group.Code==23||group.Code==33||group.Code==44||group.Code==84||group.Code==3)&&
    site.Count==2&&Math.Abs((long)fvar)>=2&&
    Math.Abs(parent.Raw[3]-10.0*fvar-Math.Sign(fvar)*0.5)<1e-8&&group.Atoms.All(i=>Atoms[i].Raw[3]==parent.Raw[3]);
  bool waterPair=site.Count==2&&group.Code==3&&group.Atoms.Count==1&&
   Math.Abs((long)fvar)>=2&&Math.Abs(parent.Raw[3]-10.0*fvar-Math.Sign(fvar)*0.5)<1e-8&&
   Math.Abs(Atoms[group.Atoms[0]].Raw[3]-10.0*fvar-Math.Sign(fvar))<1e-8&&
   Absorption.Symbol(Elements[parent.Element].Name).Equals("O",StringComparison.OrdinalIgnoreCase);
  // A single riding H with the same multiplicity-scaled FVAR on a
  // threefold axis may represent three alternatives, one H in total.
  bool splitRider=site.Count==3&&group.Code==3&&group.Atoms.Count==1&&
   parent.Part>0&&part==parent.Part&&Math.Abs((long)fvar)>=2&&
   Math.Abs(parent.Raw[3]-10.0*fvar-Math.Sign(fvar)/3.0)<=5.0001e-6&&
   Atoms[group.Atoms[0]].Raw[3]==parent.Raw[3];
  linked|=waterPair||splitRider;
  if(!linked&&(parent.Raw[3]<=10||parent.Raw[3]>11))return false;
  bool negative=part<0;
  bool splitPair=site.Count==2&&group.Code==23&&parent.Part==0&&part>0&&
   Math.Abs(parent.Raw[3]-10.5)<1e-8&&group.Atoms.Count==2&&group.Atoms.All(i=>Atoms[i].Raw[3]==10.25)&&
   Atoms.Any(q=>q.Part>0&&q.Part!=part&&q.Raw[3]==10.25&&
     Absorption.Symbol(Elements[q.Element].Name).Equals("O",StringComparison.OrdinalIgnoreCase)&&
     Math.Abs(Length(NearestVector(Sub(Enumerable.Range(0,3).Select(k=>Initial(q,k)).ToArray(),x)))-1.23)<.2);
  bool methyl=site.Count==2&&group.Code==137&&parent.Raw[3]>10&&parent.Raw[3]<10.5&&
   group.Atoms.Count==3&&group.Atoms.All(i=>Atoms[i].Raw[3]<=parent.Raw[3]&&parent.Raw[3]-Atoms[i].Raw[3]<.00005);
  bool rotating=!negative&&(methyl||site.Count==2&&Math.Abs(parent.Raw[3]-10.5)<1e-8&&
   ((group.Code==137&&group.Atoms.Count==3)||(group.Code==8&&group.Atoms.Count==2)||
    (group.Code==7&&group.Atoms.Count==2&&Absorption.Symbol(Elements[parent.Element].Name).Equals("O",StringComparison.OrdinalIgnoreCase)))&&
   group.Atoms.All(i=>Atoms[i].Raw[3]==parent.Raw[3]));
  if(!negative&&!rotating&&!linked&&group.Code!=3&&group.Code!=23&&group.Code!=83&&group.Code!=147)return false;
  if(negative&&group.Code!=137&&group.Code!=3&&group.Code!=23)return false;
  double sof=Initial(parent,3),capacity=sof*site.Count;
  var orbit=new List<Tuple<double[],double>>();
  foreach(int idx in group.Atoms){
   Atom h=Atoms[idx];
   if(!h.Isotropic||h.Part!=part||!Absorption.Symbol(Elements[h.Element].Name).Equals("H",StringComparison.OrdinalIgnoreCase)||
       (!linked&&(h.Raw[3]<=10||h.Raw[3]>11)))return false;
   double occ=Initial(h,3);
   if((negative||group.Code==23)&&!splitPair&&Math.Abs(occ-sof)>1e-6)return false;
   double[] raw=Enumerable.Range(0,3).Select(j=>Initial(h,j)).ToArray();
   double[] v=negative?Sub(raw,x):Fractional(NearestVector(Sub(raw,x)));
   double r=Length(Cartesian(v));
   if(r<.4||r>1.7||IsDummyZeroPosition(raw,Cartesian(v)))return false;
   foreach(var op in site)orbit.Add(Tuple.Create(Cartesian(op.ApplyVector(v)),occ));
  }
  foreach(var pt in orbit){
   double occ=0;
   foreach(var q in orbit)if(Length(Sub(q.Item1,pt.Item1))<.001)occ+=q.Item2;
   if(occ>capacity+1e-5)return false;
   // A mirror can exchange H2/H3 on a staggered methyl or keep a
   // stretching direction invariant. Require complete occupied orbits.
   if(splitRider&&Math.Abs(occ-sof)>1e-5)return false;
   if(linked&&!splitRider&&Math.Abs(occ-capacity)>1e-5)return false;
   // A symmetry mate can be the second H of a pair, or a split
   // orientation when one of the secondary sites is in a negative PART.
   if(!negative&&group.Code==23&&Math.Abs(occ-capacity)>1e-5){
    if(splitPair&&Math.Abs(occ-sof)<1e-6)continue;
    if(linked)return false;
    if(!Atoms.Any(t=>{
     if(t.Part>=0||Math.Abs(Initial(t,3)-sof)>1e-6)return false;
     double radius;
     if(!Radii.TryGetValue(Absorption.Symbol(Elements[t.Element].Name),out radius))return false;
     var delta=Sub(Enumerable.Range(0,3).Select(k=>Initial(t,k)).ToArray(),x);
     double distance=Length(Cartesian(delta));
     return distance>0.6&&distance<.76+radius+.35;
    }))return false;
   }
  }
  if(splitPair)Notices.Add("AFIX 23 "+parent.Name+": partial CH2 at shared parent with complementary carbonyl site. Verify alternative assignment.");
  Notices.Add("AFIX "+group.Code+" on "+parent.Name+": verified H orbit under parent site order "+site.Count+" with input site-scaled SOFs; PART "+part+".");
  return true;
 }
 bool SpecialWaterPivot(int index,List<SymOp> site,double[] x){
  Atom p=Atoms[index];
  if(!p.IsRigidPivot||p.Part!=0||p.RigidGroup<0||site.Count!=2||!site.All(s=>s.IsDiagonal)||
     !Absorption.Symbol(Elements[p.Element].Name).Equals("O",StringComparison.OrdinalIgnoreCase))return false;
  var g=RigidGroups[p.RigidGroup];
  if(g.Code!=6||g.Pivot!=index)return false;
  if(g.Atoms.Count==2&&IsHydrogen(g.Atoms[1])&&Atoms[g.Atoms[1]].Part==0&&
     Math.Abs(p.Raw[3]-10.5)<1e-8&&Atoms[g.Atoms[1]].Raw[3]==p.Raw[3]){
   var delta=Cartesian(Sub(Enumerable.Range(0,3).Select(k=>Initial(Atoms[g.Atoms[1]],k)).ToArray(),x));
   if(Length(delta)<.4||Length(delta)>1.7)return false;
   Notices.Add("WARNING: AFIX 6 "+p.Name+": special-site O-H diatomic, only one H per O by SOF. Verify composition. Retained two independent rotations.");
   return true;
  }
  if(g.Atoms.Count!=3)return false;
  if(p.Raw[3]>10&&p.Raw[3]<=10.5&&g.Atoms.Skip(1).All(h=>IsHydrogen(h)&&Atoms[h].Raw[3]>10&&Atoms[h].Raw[3]<=11)){
   double hSof=g.Atoms.Skip(1).Sum(h=>Initial(Atoms[h],3));
   if(Math.Abs(hSof-2*Initial(p,3))>1e-5)
    throw Error(p.Line,"AFIX 6 water "+p.Name+" on a special site: sum of H SOFs "+hSof.ToString("G8",CI)+
     " does not equal twice the O SOF "+Initial(p,3).ToString("G8",CI)+". Check the H orbits and occupancy before refinement.");
  }
  if(Math.Abs(p.Raw[3]-10.5)>1e-8)return false;
  var v=new List<double[]>();
  foreach(int h in g.Atoms.Skip(1)){
   if(!IsHydrogen(h)||Atoms[h].Part!=0||Atoms[h].Raw[3]!=p.Raw[3])return false;
   var delta=Cartesian(Sub(Enumerable.Range(0,3).Select(k=>Initial(Atoms[h],k)).ToArray(),x));
   if(Length(delta)<.4||Length(delta)>1.7)return false;
   v.Add(Unit(delta));
  }
  if(Length(Cross(v[0],v[1]))<1e-5)return false;
  Notices.Add("AFIX 6 "+p.Name+": special-position water pivot uses the site-constrained oxygen and two half-occupied hydrogen orbits.");
  return true;
 }
}
}
