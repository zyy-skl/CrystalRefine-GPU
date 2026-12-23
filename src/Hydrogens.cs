using System;
using System.Linq;
using System.Collections.Generic;

namespace XtalRefine {
public sealed class HydrogenGroup {
 public int Code,Line,Parent,TorsionParameter=-1,ScaleParameter=-1;
 public double Distance,Occupancy=11,UOverride=10.08;
 public bool ExplicitDistance;
 public readonly List<int> Atoms=new List<int>();
 public double[][] Offsets;public double[] Axis;
 internal List<Model.Neighbour> InitialNeighbours,InitialStaggerRefs;
 public static bool Supported(int code){
  if(code<=0)return false;
  int m=code/10,n=code%10;
  if((m==1||m==15||m==16)&&(n==7||n==8))return false;
  return m<=16||(m>=17);
 }
}
public sealed class DependencyMap {public int[] Starts,Indices;public double[] Values;}
public sealed partial class Model {
 public readonly List<HydrogenGroup> Hydrogens=new List<HydrogenGroup>();
 static double[] Add(double[] a,double[] b){return new[]{a[0]+b[0],a[1]+b[1],a[2]+b[2]};}
 static double[] Sub(double[] a,double[] b){return new[]{a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
 static double[] Mul(double[] a,double s){return new[]{s*a[0],s*a[1],s*a[2]};}
 static double Dot(double[] a,double[] b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
 static double[] Cross(double[] a,double[] b){return new[]{a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
 static double Length(double[] a){return Math.Sqrt(Dot(a,a));}
 static double[] Unit(double[] a){double n=Length(a);if(n<1e-10)throw new Exception("Degenerate AFIX geometry (coincident or collinear reference atoms)");return Mul(a,1/n);}
 static double[] Rotate(double[] v,double[] axis,double theta){if(theta==0)return v;double c=Math.Cos(theta),s=Math.Sin(theta);return Add(Add(Mul(v,c),Mul(Cross(axis,v),s)),Mul(axis,Dot(axis,v)*(1-c)));}
 double[] Orthogonal(){
  if(cachedOrthogonal!=null)return cachedOrthogonal;
  double cg=Metric[3]/(Cell[1]*Cell[2]),sg=Math.Sqrt(1-cg*cg),cb=Metric[4]/(Cell[1]*Cell[3]),ca=Metric[5]/(Cell[2]*Cell[3]);
  double cy=(ca-cb*cg)/sg;
  cachedOrthogonal=new[]{Cell[1],Cell[2]*cg,Cell[3]*cb,Cell[2]*sg,Cell[3]*cy,Cell[3]*Math.Sqrt(1-cb*cb-cy*cy)};
  return cachedOrthogonal;
 }
 public double[] Cartesian(double[] v){double[] a=Orthogonal();return new[]{a[0]*v[0]+a[1]*v[1]+a[2]*v[2],a[3]*v[1]+a[4]*v[2],a[5]*v[2]};}
 public double[] Fractional(double[] v){double[] a=Orthogonal();double z=v[2]/a[5],y=(v[1]-a[4]*z)/a[3];return new[]{(v[0]-a[1]*y-a[2]*z)/a[0],y,z};}
 static double[] Position(double[] p,int atom){return new[]{p[10*atom],p[10*atom+1],p[10*atom+2]};}
 double[] OffsetVector(double[] p,int atom,int parent){
  double[] delta=Sub(Position(p,atom),Position(p,parent));
  if(Atoms[atom].Part<0||Atoms[parent].Part<0)return Cartesian(delta);
  return NearestVector(delta);
 }
 double[] NearestVector(double[] delta){
  double[] o=Orthogonal();
  double t0=delta[0]-Math.Round(delta[0]),t1=delta[1]-Math.Round(delta[1]),t2=delta[2]-Math.Round(delta[2]);
  // Every nonzero lattice vector is at least 1/max(|a*|,|b*|,|c*|)
  // long. Inside half of that bound no translated image can be closer.
  // This is the common path for X-H offsets after re-idealization.
  double vx=o[0]*t0+o[1]*t1+o[2]*t2,vy=o[3]*t1+o[4]*t2,vz=o[5]*t2;
  double maxRec=Math.Max(Reciprocal[0],Math.Max(Reciprocal[1],Reciprocal[2]));
  if(4*(vx*vx+vy*vy+vz*vz)*maxRec*maxRec<1-1e-12)return new[]{vx,vy,vz};
  double bestD=double.PositiveInfinity,bx=0,by=0,bz=0;
  for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++)for(int c=-1;c<=1;c++){
   double f0=t0+a,f1=t1+b,f2=t2+c;
   double qx=o[0]*f0+o[1]*f1+o[2]*f2,qy=o[3]*f1+o[4]*f2,qz=o[5]*f2;
   double d=qx*qx+qy*qy+qz*qz;if(d<bestD){bestD=d;bx=qx;by=qy;bz=qz;}
  }
  return new[]{bx,by,bz};
 }
 internal static readonly Dictionary<string,double> Radii=MakeCovalentRadii();
 static Dictionary<string,double> MakeCovalentRadii(){
  var d=new Dictionary<string,double>(StringComparer.OrdinalIgnoreCase){
   {"Li",1.28},{"Be",0.96},{"B",0.84},{"C",0.76},{"N",0.71},{"O",0.66},{"F",0.57},
   {"Na",1.66},{"Mg",1.41},{"Al",1.21},{"Si",1.11},{"P",1.07},{"S",1.05},{"Cl",1.02},
   {"K",2.03},{"Ca",1.76},{"Sc",1.70},{"Ti",1.60},{"V",1.53},{"Cr",1.39},{"Mn",1.39},
   {"Fe",1.32},{"Co",1.26},{"Ni",1.24},{"Cu",1.32},{"Zn",1.22},{"Ga",1.22},{"Ge",1.20},
   {"As",1.19},{"Se",1.20},{"Br",1.20},{"Rb",2.20},{"Sr",1.95},{"Y",1.90},{"Zr",1.75},
   {"Nb",1.64},{"Mo",1.54},{"Tc",1.47},{"Ru",1.46},{"Rh",1.42},{"Pd",1.39},{"Ag",1.45},
   {"Cd",1.44},{"In",1.42},{"Sn",1.39},{"Sb",1.39},{"Te",1.38},{"I",1.39},{"Cs",2.44},
   {"Ba",2.15},{"La",2.07},{"Ce",2.04},{"Pr",2.03},{"Nd",2.01},{"Sm",1.98},{"Eu",1.98},
   {"Gd",1.96},{"Tb",1.94},{"Dy",1.92},{"Ho",1.92},{"Er",1.89},{"Tm",1.90},{"Yb",1.87},
   {"Lu",1.87},{"Hf",1.75},{"Ta",1.70},{"W",1.62},{"Re",1.51},{"Os",1.44},{"Ir",1.41},
   {"Pt",1.36},{"Au",1.36},{"Hg",1.32},{"Tl",1.45},{"Pb",1.46},{"Bi",1.48},{"Th",2.06},{"U",1.96}
  };
  return d;
 }
 double TempCelsius(){
  for(int i=Records.Count-1;i>=0;i--){
   Record rec=Records[i];if(rec.Atom!=null)continue;
   string txt=rec.Text;
   if(txt.Length>=4&&txt.StartsWith("TEMP",StringComparison.OrdinalIgnoreCase)&&(txt.Length==4||txt[4]<=' ')){
    string[] t=Tokens(txt);double val;
    if(t.Length>=2&&double.TryParse(t[1],System.Globalization.NumberStyles.Float,CI,out val)&&!double.IsNaN(val)&&!double.IsInfinity(val))
     return val;
   }
  }
  return 20.0;
 }
 static int ExpectedLocalAtomCount(int m){
  return m==2||m==9?2:(m==3||m==13?3:(m==12?6:1));
 }
 static double DefaultXHLength(int m,string parentElement,double tempC){
  string sym=Absorption.Symbol(parentElement).ToUpperInvariant();
  double d=0.96;
  if(m==1)d=sym=="O"?0.85:0.98;
  else if(m==2)d=sym=="N"?0.89:0.97;
  else if(m==3||m==12||m==13)d=sym=="N"?0.89:0.96;
  else if(m==4||m==9)d=sym=="N"?0.86:0.93;
  else if(m==8||m==14)d=sym=="S"?1.20:(sym=="N"?0.89:0.82);
  else if(m==15)d=1.10;
  else if(m==16)d=sym=="N"?0.86:0.93;
  if(tempC<-70.0)d+=0.02;
  else if(tempC<-20.0)d+=0.01;
  return d;
 }
 int[] cachedNonHAtoms;
 double[] cachedAtomRadii;
 void EnsureAtomRadiiCache(){
  if(cachedAtomRadii!=null&&cachedAtomRadii.Length==Atoms.Count)return;
  var nonH=new List<int>(Atoms.Count);
  var rad=new double[Atoms.Count];
  for(int i=0;i<Atoms.Count;i++){
   string sym=Absorption.Symbol(Elements[Atoms[i].Element].Name);
   if(sym.Equals("H",StringComparison.OrdinalIgnoreCase)){rad[i]=-1.0;continue;}
   double r=Elements[Atoms[i].Element].ExplicitRadius;
   if(r>0||Radii.TryGetValue(sym,out r)){rad[i]=r;nonH.Add(i);}
   else rad[i]=-1.0;
  }
  cachedNonHAtoms=nonH.ToArray();
  cachedAtomRadii=rad;
 }

 internal sealed class Neighbour {public int Atom,Op,S0,S1,S2;public double[] Vector;public double Length;}
 List<Neighbour> RefreshCachedNeighbours(int fromAtom,List<Neighbour> cached,double[] p){
  double ox=p[10*fromAtom],oy=p[10*fromAtom+1],oz=p[10*fromAtom+2];
  double[] o=Orthogonal();
  var res=new List<Neighbour>(cached.Count);
  for(int i=0;i<cached.Count;i++){
   Neighbour nb=cached[i];
   double ax=p[10*nb.Atom],ay=p[10*nb.Atom+1],az=p[10*nb.Atom+2];
   double f0,f1,f2;
   if(nb.Op==0&&nb.S0==0&&nb.S1==0&&nb.S2==0){
    f0=ax-ox;f1=ay-oy;f2=az-oz;
   }else{
    SymOp op=Symmetry[nb.Op];int[] r=op.R,tr=op.T;
    f0=(r[0]*ax+r[1]*ay+r[2]*az+tr[0]/24.0+nb.S0)-ox;
    f1=(r[3]*ax+r[4]*ay+r[5]*az+tr[1]/24.0+nb.S1)-oy;
    f2=(r[6]*ax+r[7]*ay+r[8]*az+tr[2]/24.0+nb.S2)-oz;
   }
   double vx=o[0]*f0+o[1]*f1+o[2]*f2,vy=o[3]*f1+o[4]*f2,vz=o[5]*f2;
   double len=Math.Sqrt(vx*vx+vy*vy+vz*vz);
   res.Add(new Neighbour{Atom=nb.Atom,Op=nb.Op,S0=nb.S0,S1=nb.S1,S2=nb.S2,Vector=new[]{vx,vy,vz},Length=len});
  }
  return res;
 }
 List<Neighbour> Neighbours(int parent,double[] p,int contextPart=0,IList<int> excluded=null,List<ResolvedBond>[] prebuiltGraph=null,bool resolvePartLater=false){
  if(HasCustomConnectivity||prebuiltGraph!=null){
   int parentPartCustom=Atoms[parent].Part;
   if(contextPart==0)contextPart=parentPartCustom;
   List<ResolvedBond> custom=(prebuiltGraph??BuildBondGraph(p,false,false))[parent];
   var cResult=new List<Neighbour>(custom.Count);
   int exN=excluded==null?0:excluded.Count;
   for(int ci=0;ci<custom.Count;ci++){
    ResolvedBond rb=custom[ci];
    bool skip=false;
    for(int ei=0;ei<exN;ei++)if(excluded[ei]==rb.Atom){skip=true;break;}
    if(skip)continue;
    int aiPart=Atoms[rb.Atom].Part;
    if(!CanConnectParts(parentPartCustom,aiPart)||!CanConnectParts(contextPart,aiPart))continue;
    cResult.Add(new Neighbour{Atom=rb.Atom,Op=rb.Op,S0=rb.S0,S1=rb.S1,S2=rb.S2,Vector=new[]{rb.Cx,rb.Cy,rb.Cz},Length=rb.Length});
   }
   if(!resolvePartLater&&contextPart==0&&cResult.Count>1){
    int firstNz=0;
    for(int i=0;i<cResult.Count;i++){
     int rp=Atoms[cResult[i].Atom].Part;
     if(rp==0)continue;
     if(firstNz==0)firstNz=rp;
     else if(rp!=firstNz)throw new Exception("Ambiguous disorder direction at "+Atoms[parent].Name+"; put the riding H group in its nonzero PART or supply an unambiguous supported AFIX model");
    }
   }
   cResult.Sort((a,b)=>a.Length.CompareTo(b.Length));
   return cResult;
  }
  EnsureAtomRadiiCache();
  var result=new List<Neighbour>(4);
  double pr=cachedAtomRadii[parent];
  if(pr<=0){
   string parentSym=Absorption.Symbol(Elements[Atoms[parent].Element].Name);
   if(!Radii.TryGetValue(parentSym,out pr))throw new Exception("No covalent radius for "+Atoms[parent].Name);
  }
  int parentPart=Atoms[parent].Part;
  if(contextPart==0)contextPart=parentPart;
  double ox=p[10*parent],oy=p[10*parent+1],oz=p[10*parent+2];
  double[] o=Orthogonal();
  double o0=o[0],o1=o[1],o2=o[2],o3=o[3],o4=o[4],o5=o[5];
  double rec0=Reciprocal[0],rec1=Reciprocal[1],rec2=Reciprocal[2];
  int exCount=excluded==null?0:excluded.Count;
  for(int ni=0;ni<cachedNonHAtoms.Length;ni++){
   int ai=cachedNonHAtoms[ni];
   if(exCount>0){
    bool skip=false;
    for(int ei=0;ei<exCount;ei++)if(excluded[ei]==ai){skip=true;break;}
    if(skip)continue;
   }
   int aiPart=Atoms[ai].Part;
   if((parentPart!=0&&aiPart!=0&&parentPart!=aiPart)||(contextPart!=0&&aiPart!=0&&aiPart!=contextPart))continue;
   double radius=cachedAtomRadii[ai];
   double maxD=pr+radius+.35,maxD2=maxD*maxD;
   double ax=p[10*ai],ay=p[10*ai+1],az=p[10*ai+2];
   if(parentPart<0||aiPart<0){
    if(ai==parent)continue;
    double f0=ax-ox,f1=ay-oy,f2=az-oz;
    double vx=o0*f0+o1*f1+o2*f2,vy=o3*f1+o4*f2,vz=o5*f2;
    double d2=vx*vx+vy*vy+vz*vz;
    if(d2>.0225&&d2<maxD2)result.Add(new Neighbour{Atom=ai,Op=0,Vector=new[]{vx,vy,vz},Length=Math.Sqrt(d2)});
    continue;
   }
   double lim0=maxD*rec0+1e-8,lim1=maxD*rec1+1e-8,lim2=maxD*rec2+1e-8;
   for(int oi=0;oi<Symmetry.Count;oi++){
    SymOp op=Symmetry[oi];int[] r=op.R,tr=op.T;
    double dx=(r[0]*ax+r[1]*ay+r[2]*az+tr[0]/24.0)-ox;
    int rx0=(int)Math.Round(dx);
    double t0=dx-rx0;
    if(Math.Abs(t0)>=lim0)continue;
    double dy=(r[3]*ax+r[4]*ay+r[5]*az+tr[1]/24.0)-oy;
    int ry0=(int)Math.Round(dy);
    double t1=dy-ry0;
    if(Math.Abs(t1)>=lim1)continue;
    double dz=(r[6]*ax+r[7]*ay+r[8]*az+tr[2]/24.0)-oz;
    int rz0=(int)Math.Round(dz);
    double t2=dz-rz0;
    if(Math.Abs(t2)>=lim2)continue;
    for(int z=-1;z<=1;z++){
     double f2=t2+z,vz=o5*f2,vz2=vz*vz;
     if(vz2>=maxD2)continue;
     for(int y=-1;y<=1;y++){
      double f1=t1+y,vy=o3*f1+o4*f2,vyz2=vy*vy+vz2;
      if(vyz2>=maxD2)continue;
      double baseX=o1*f1+o2*f2;
      for(int x=-1;x<=1;x++){
       double vx=o0*(t0+x)+baseX;
       double d2=vx*vx+vyz2;
       if(d2<=.0225||d2>=maxD2)continue;
       bool dup=false;
       for(int k=0;k<result.Count;k++){
        Neighbour n=result[k];
        if(n.Atom==ai){double ex=n.Vector[0]-vx,ey=n.Vector[1]-vy,ez=n.Vector[2]-vz;if(ex*ex+ey*ey+ez*ez<1e-12){dup=true;break;}}
       }
       if(!dup)result.Add(new Neighbour{Atom=ai,Op=oi,S0=x-rx0,S1=y-ry0,S2=z-rz0,Vector=new[]{vx,vy,vz},Length=Math.Sqrt(d2)});
      }
     }
    }
   }
  }
  if(!resolvePartLater&&contextPart==0&&result.Count>1){
   int firstNz=0;
   for(int i=0;i<result.Count;i++){
    int rp=Atoms[result[i].Atom].Part;
    if(rp==0)continue;
    if(firstNz==0)firstNz=rp;
    else if(rp!=firstNz)throw new Exception("Ambiguous disorder direction at "+Atoms[parent].Name+"; put the riding H group in its nonzero PART or supply an unambiguous supported AFIX model");
   }
  }
  result.Sort((a,b)=>a.Length.CompareTo(b.Length));
  return result;
 }

 static bool IsDummyZeroPosition(double[] atomFrac,double[] offsetCart){
  double len=Length(offsetCart);
  if(len<0.15)return true;
  return Math.Abs(atomFrac[0])+Math.Abs(atomFrac[1])+Math.Abs(atomFrac[2])<1e-10&&len>1.6;
 }

 double[][] ComputeLocalDirections(int m,int n,int parent,double[] p,double[][] previous,bool[] isDummy,IList<int> groupAtoms,out double[] axis,List<ResolvedBond>[] prebuiltGraph=null,HydrogenGroup cacheGroup=null,bool useCache=false){
  int code=m*10+n;
  int contextPart=Atoms[parent].Part;
  for(int i=0;i<groupAtoms.Count;i++){
   int ap=Atoms[groupAtoms[i]].Part;
   if(ap!=0){
    if(contextPart!=0&&contextPart!=ap)throw new Exception("AFIX group spans incompatible nonzero PARTs");
    contextPart=ap;
   }
  }
  List<Neighbour> neighbours=(useCache&&cacheGroup!=null&&cacheGroup.InitialNeighbours!=null)
   ?RefreshCachedNeighbours(parent,cacheGroup.InitialNeighbours,p)
   :Neighbours(parent,p,contextPart,groupAtoms,prebuiltGraph,true);
  if(!useCache)neighbours=ResolveAfixReferences(code,parent,neighbours,groupAtoms,previous,isDummy,p,contextPart);
  if(!useCache&&cacheGroup!=null)cacheGroup.InitialNeighbours=neighbours;
  if(m==15){
   if(neighbours.Count!=4&&neighbours.Count!=5)
    throw new Exception("AFIX "+code+" on "+Atoms[parent].Name+": expected 4 or 5 non-H bonds, found "+neighbours.Count+"; inspect connectivity");
   var sum=new[]{0.0,0.0,0.0};
   for(int i=0;i<neighbours.Count;i++)sum=Add(sum,Unit(neighbours[i].Vector));
   double[] dir=Unit(Mul(sum,-1.0));
   axis=dir;
   return new[]{dir};
  }
  int required=m==1?3:(m==2||m==4?2:1);
  if(neighbours.Count!=required)
   throw new Exception("AFIX "+code+" on "+Atoms[parent].Name+": expected "+required+" non-H bonds, found "+neighbours.Count+"; inspect connectivity");
  var u=new double[neighbours.Count][];
  for(int i=0;i<neighbours.Count;i++)u[i]=Unit(neighbours[i].Vector);
  axis=Mul(u[0],-1.0);
  if(m==4)return new[]{Unit(Mul(Add(u[0],u[1]),-1.0))};
  if(m==1){
   double[] v=Unit(Cross(Sub(u[0],u[1]),Sub(u[0],u[2])));
   // The three unit bonds have the same projection on the normal.
   // Within one degree of coplanarity its sign is unreliable. During
   // refinement preserve the previous face if the normal still agrees
   // within 30 degrees. Keep the original initial placement rule.
   double side=Dot(v,Add(Add(u[0],u[1]),u[2]))/3.0;
   if(side>0)v=Mul(v,-1.0);
   if(useCache&&!isDummy[0]&&Math.Abs(side)<0.01745240643728351&&
      Dot(v,previous[0]) < -0.8660254037844386*Length(previous[0])){
    v=Mul(v,-1.0);
    if(PlanarAfixParents==null)PlanarAfixParents=new System.Collections.Generic.SortedSet<int>();
    PlanarAfixParents.Add(parent);
   }
   return new[]{v};
  }
  if(m==2){
   double cosAlpha=Dot(u[0],u[1]);
   if(cosAlpha<-0.999999||cosAlpha>0.999999)throw new Exception("Invalid CH2 geometry");
   double[] away=Unit(Mul(Add(u[0],u[1]),-1.0)),normal=Unit(Cross(u[0],u[1]));
   double halfBeta=0.9678+0.0698*cosAlpha;
   double a=Math.Cos(halfBeta),b=Math.Sin(halfBeta);
   if(!isDummy[0]&&Dot(previous[0],normal)<0)normal=Mul(normal,-1.0);
   return new[]{Add(Mul(away,a),Mul(normal,b)),Sub(Mul(away,a),Mul(normal,b))};
  }
  if(m==16)return new[]{Mul(u[0],-1.0)};

  // m in {3, 8, 9, 12, 13, 14}
  bool rotating=(n==7||n==8);
  bool dummy0=isDummy[0];
  bool mustStagger=(m==9)||(m==3&&(!rotating||dummy0));
  bool tryStagger=dummy0&&(m==8||m==12||m==13||m==14);
  double[] radial=dummy0?new[]{0.0,0.0,0.0}:Sub(previous[0],Mul(axis,Dot(previous[0],axis)));
  if(mustStagger||tryStagger){
   Neighbour nb=neighbours[0];
   List<Neighbour> refs=(useCache&&cacheGroup!=null&&cacheGroup.InitialStaggerRefs!=null)
    ?RefreshCachedNeighbours(nb.Atom,cacheGroup.InitialStaggerRefs,p)
    :Neighbours(nb.Atom,p,contextPart,groupAtoms,prebuiltGraph,true).Where(q=>q.Atom!=parent).ToList();
   if(!useCache)refs=ResolveStaggerRefs(code,parent,nb,refs,axis,radial,dummy0);
   if(!useCache&&cacheGroup!=null)cacheGroup.InitialStaggerRefs=refs;
   if(refs.Count==0){
    if(m==3&&mustStagger)throw new Exception("AFIX "+code+" needs a substituent to define staggering; use AFIX 133 or 137");
    if(m==9)throw new Exception("AFIX "+code+" needs a substituent to define its plane");
   }else{
    double[] reference=Cartesian(Symmetry[nb.Op].ApplyVector(Fractional(refs[0].Vector)));
    radial=Sub(reference,Mul(axis,Dot(reference,axis)));
    if(m!=9)radial=Mul(radial,-1.0);
   }
  }
  if(Length(radial)<1e-10)radial=Cross(axis,Math.Abs(axis[0])<.8?new[]{1.0,0.0,0.0}:new[]{0.0,1.0,0.0});
  radial=Unit(radial);
  double polar=m==9?0.5:(1.0/3.0),perpendicular=Math.Sqrt(1.0-polar*polar);
  int count=groupAtoms.Count;
  var directions=new double[count][];
  if(m==12){
   for(int i=0;i<3;i++){
    double ang1=i*2.0*Math.PI/3.0,ang2=ang1+Math.PI;
    directions[i]=Add(Mul(axis,polar),Mul(Rotate(radial,axis,ang1),perpendicular));
    directions[3+i]=Add(Mul(axis,polar),Mul(Rotate(radial,axis,ang2),perpendicular));
   }
   if(count>=3&&!isDummy[1]&&Dot(directions[1],previous[1])<Dot(directions[2],previous[1])){
    double[] temp=directions[1];directions[1]=directions[2];directions[2]=temp;
   }
   if(count==6&&!isDummy[4]&&Dot(directions[4],previous[4])<Dot(directions[5],previous[4])){
    double[] temp=directions[4];directions[4]=directions[5];directions[5]=temp;
   }
   return directions;
  }
  for(int i=0;i<count;i++){
   double angle=m==9?i*Math.PI:i*2.0*Math.PI/3.0;
   directions[i]=Add(Mul(axis,polar),Mul(Rotate(radial,axis,angle),perpendicular));
  }
  if(count==3&&!isDummy[1]&&Dot(directions[1],previous[1])<Dot(directions[2],previous[1])){
   double[] temp=directions[1];directions[1]=directions[2];directions[2]=temp;
  }
  return directions;
 }

 void IdealizeInitialLocalGroup(int m,int n,int parent,double explicitDistance,IList<int> atoms,int line){
  if(parent<0||Absorption.Symbol(Elements[Atoms[parent].Element].Name).Equals("H",StringComparison.OrdinalIgnoreCase))
   throw Error(line,"AFIX "+(m*10+n)+" parent must be a preceding non-H atom");
  int expected=ExpectedLocalAtomCount(m);
  if(atoms.Count!=expected)
   throw Error(line,"AFIX "+(m*10+n)+" on "+Atoms[parent].Name+" requires "+expected+" atoms, found "+atoms.Count);
  var rawPacked=new double[Atoms.Count*10];
  for(int i=0;i<Atoms.Count;i++)for(int j=0;j<(Atoms[i].Isotropic?5:10);j++)rawPacked[i*10+j]=Initial(Atoms[i],j);
  var previous=new double[atoms.Count][];
  var isDummy=new bool[atoms.Count];
  for(int i=0;i<atoms.Count;i++){
   double[] af=Position(rawPacked,atoms[i]);
   previous[i]=OffsetVector(rawPacked,atoms[i],parent);
   isDummy[i]=IsDummyZeroPosition(af,previous[i]);
  }
  double dist=explicitDistance>0?explicitDistance:DefaultXHLength(m,Elements[Atoms[parent].Element].Name,TempCelsius());
  double[] axis;
  double[][] dirs=ComputeLocalDirections(m,n,parent,rawPacked,previous,isDummy,atoms,out axis);
  double[] parentFrac=Position(rawPacked,parent);
  for(int i=0;i<atoms.Count;i++){
   double[] df=Fractional(Mul(dirs[i],dist));
   Atom a=Atoms[atoms[i]];
   for(int j=0;j<3;j++){
    int code=(int)Math.Round(a.Raw[j]/10.0,MidpointRounding.AwayFromZero);
    double val=parentFrac[j]+df[j];
    a.Raw[j]=code==1?(10.0+val):val;
   }
  }
 }

 // In an isolated AFIX 7 water there is no external bond about which to
 // refine a torsion. A zero column makes the normal matrix singular. Keep
 // the measured offsets and the original AFIX record. No inferred axis,
 // H position or additional orientational degree of freedom is introduced.
 void ResolveIsolatedWaters(){
  double[] p=null;
  List<ResolvedBond>[] wide=null,narrow=null;
  foreach(var g in Hydrogens){
   if(g.Code!=7||g.Atoms.Count<1||g.Atoms.Count>2||
      !Absorption.Symbol(Elements[Atoms[g.Parent].Element].Name).Equals("O",StringComparison.OrdinalIgnoreCase)||
      g.Atoms.Any(i=>!IsHydrogen(i)||!Atoms[i].Isotropic||Atoms[i].Part!=Atoms[g.Parent].Part))continue;
   if(p==null){
    p=new double[10*Atoms.Count];
    for(int i=0;i<Atoms.Count;i++)for(int j=0;j<3;j++)p[10*i+j]=Initial(Atoms[i],j);
    if(HasCustomConnectivity)narrow=BuildBondGraph(p,false,false);
   }
   if(Neighbours(g.Parent,p,0,g.Atoms,narrow,true).Count!=0)continue;
   if(wide==null)wide=BuildBondGraph(p,false,true);
   if(Neighbours(g.Parent,p,0,g.Atoms,wide,true).Count!=0)continue;
   var oh=g.Atoms.Select(i=>OffsetVector(p,i,g.Parent)).ToList();
   if(oh.Any(v=>Length(v)<.6||Length(v)>1.2))continue;
   var o=Atoms[g.Parent];
   if(o.Raw[3]<=10||o.Raw[3]>11)continue;
   if(g.Atoms.Count==2){
    if(g.Atoms.Any(i=>Atoms[i].Raw[3]!=o.Raw[3])||Math.Abs(Dot(Unit(oh[0]),Unit(oh[1])))>.75)continue;
   }else{
    if(o.Part<0||Atoms[g.Atoms[0]].Raw[3]<=10||Atoms[g.Atoms[0]].Raw[3]>11)continue;
    var pos=Position(p,g.Parent);
    var site=Symmetry.Where(op=>Length(NearestVector(Sub(op.Apply(pos),pos)))<1e-8).ToList();
    if(site.Count!=2||Math.Abs(Initial(Atoms[g.Atoms[0]],3)-2*Initial(o,3))>2e-5)continue;
    var other=Cartesian(site[1].ApplyVector(Fractional(oh[0])));
    if(Math.Abs(Dot(Unit(oh[0]),Unit(other)))>.75)
     throw Error(o.Line,"AFIX 7 "+o.Name+": no external axis; the symmetry-related O-H vectors do not form a plausible isolated water. Verify H positions.");
   }
   g.Code=3;
   Notices.Add("WARNING: AFIX 7 "+o.Name+": isolated water, no external bond in either radius set. Undefined torsion omitted; H offsets ride unchanged. Verify orientation.");
  }
 }

 void ValidateHydrogens(){
  foreach(HydrogenGroup g in Hydrogens){
   if(g.Parent<0||Absorption.Symbol(Elements[Atoms[g.Parent].Element].Name).Equals("H",StringComparison.OrdinalIgnoreCase))
    throw new Exception("AFIX parent must be a non-H atom");
   int m=g.Code/10;
   if(m==0||IsFragmentM(m)){
    if(g.Atoms.Count==0)throw new Exception("Empty AFIX "+g.Code+" group");
   }else if(IsLocalAfixM(m)){
    int count=ExpectedLocalAtomCount(m);
    if(g.Atoms.Count!=count)
     throw new Exception("AFIX "+g.Code+" on "+Atoms[g.Parent].Name+" requires "+count+" H atoms, found "+g.Atoms.Count);
   }else{
    throw new Exception("Unsupported AFIX "+g.Code);
   }
  }
  ResolveIsolatedWaters();
 }

 double[] ExternalRotationAxis(HydrogenGroup g,double[] p,List<ResolvedBond>[] prebuiltGraph=null,bool useCache=false){
  int contextPart=Atoms[g.Parent].Part;
  for(int i=0;i<g.Atoms.Count;i++){
   int ap=Atoms[g.Atoms[i]].Part;
   if(ap!=0){
    if(contextPart!=0&&contextPart!=ap)throw new Exception("AFIX group spans incompatible nonzero PARTs");
    contextPart=ap;
   }
  }
  List<Neighbour> neighbours=(useCache&&g.InitialNeighbours!=null)
   ?RefreshCachedNeighbours(g.Parent,g.InitialNeighbours,p)
   :Neighbours(g.Parent,p,contextPart,g.Atoms,prebuiltGraph);
  if(!useCache&&neighbours.Count==0&&g.Code==7&&g.Atoms.Count==2&&g.Atoms.All(i=>IsHydrogen(i))&&
     Absorption.Symbol(Elements[Atoms[g.Parent].Element].Name).Equals("O",StringComparison.OrdinalIgnoreCase)){
   var wide=Neighbours(g.Parent,p,contextPart,g.Atoms,BuildBondGraph(p,false,true));
   if(wide.Count==1&&(IsMetalContact(g.Parent,wide[0])||Absorption.Symbol(Elements[Atoms[wide[0].Atom].Element].Name).Equals("Pb",StringComparison.OrdinalIgnoreCase))){
    Notices.Add("AFIX 7 "+Atoms[g.Parent].Name+": unique coordinated water axis to "+Atoms[wide[0].Atom].Name+" using ADP connectivity radii.");
    neighbours=wide;
   }
  }
  if(!useCache)g.InitialNeighbours=neighbours;
  if(neighbours.Count==0)
   throw new Exception("Rotating AFIX "+g.Code+" on "+Atoms[g.Parent].Name+" requires at least one external non-H bond to define the rotation axis");
  return Mul(Unit(neighbours[0].Vector),-1.0);
 }

 void InitializeHydrogens(){
  if(Hydrogens.Count>0){
   double[] p=Packed();

   double tempC=TempCelsius();
   foreach(HydrogenGroup g in Hydrogens){
    int m=g.Code/10,n=g.Code%10;
    g.Offsets=new double[g.Atoms.Count][];
    var isDummy=new bool[g.Atoms.Count];
    double sum=0,maxLen=0;
    int validCount=0;
    for(int i=0;i<g.Atoms.Count;i++){
     double[] af=Position(p,g.Atoms[i]);
     g.Offsets[i]=OffsetVector(p,g.Atoms[i],g.Parent);
     isDummy[i]=IsDummyZeroPosition(af,g.Offsets[i]);
     if(!isDummy[i]){
      double len=Length(g.Offsets[i]);
      sum+=len;if(len>maxLen)maxLen=len;validCount++;
     }
    }
    if(m==0||IsFragmentM(m)){
     if(validCount<g.Atoms.Count&&m==0)
      throw new Exception("AFIX "+g.Code+" (m=0) requires existing non-zero coordinates");
     if(maxLen<0.1)throw new Exception("AFIX "+g.Code+" atoms coincide with parent "+Atoms[g.Parent].Name);
     if(g.Distance==0)g.Distance=validCount>0?sum/validCount:1.0;
     g.Axis=new[]{1.0,0.0,0.0}; // ReidealizeHydrogens resolves the actual axis once below.
    }else{
     if(g.Distance==0){
      if((n==4||n==8)&&validCount==g.Atoms.Count){
       double avg=sum/g.Atoms.Count;
       g.Distance=(avg>=0.2&&avg<=2.5)?avg:DefaultXHLength(m,Elements[Atoms[g.Parent].Element].Name,tempC);
      }else{
       g.Distance=DefaultXHLength(m,Elements[Atoms[g.Parent].Element].Name,tempC);
      }
     }
     g.Axis=new[]{1.0,0.0,0.0};
    }
   }
  }
  ReidealizeHydrogens(true);
 }

 void RebaseRigidGroups(){
  for(int gi=0;gi<RigidGroups.Count;gi++){
   RigidGroup rg=RigidGroups[gi];
   if(rg.Offsets==null||rg.LocalFrame!=null||rg.Atoms.Count<2)continue;
   double ax=rg.RxParameter>=0?Parameters[rg.RxParameter].Value:0.0;
   double ay=rg.RyParameter>=0?Parameters[rg.RyParameter].Value:0.0;
   double az=rg.RzParameter>=0?Parameters[rg.RzParameter].Value:0.0;
   if(ax==0&&ay==0&&az==0)continue;
   double[] rot,drx,dry,drz;
   EulerMatrixAndDerivatives(ax,ay,az,out rot,out drx,out dry,out drz);
   for(int i=1;i<rg.Atoms.Count;i++)rg.Offsets[i]=ApplyMat3(rot,rg.Offsets[i]);
   if(rg.RxParameter>=0)Parameters[rg.RxParameter].Value=0.0;
   if(rg.RyParameter>=0)Parameters[rg.RyParameter].Value=0.0;
   if(rg.RzParameter>=0)Parameters[rg.RzParameter].Value=0.0;
  }
 }

 public void ReidealizeHydrogens(){ReidealizeHydrogens(false);}
 // The accepted trial already contains the exact input to the next
 // idealization. Read it without modifying it. Rigid-group rebasing can
 // change the parameterization and must precede a fresh pack.
 internal double[] PrepareCycleAtoms(double[] accepted){
  if(RigidGroups.Count!=0)accepted=null;
  if(accepted!=null&&Hydrogens.Count==0)return accepted;
  ReidealizeHydrogens(false,accepted);
  return Atoms.Count>0?Packed():null;
 }
 void ReidealizeHydrogens(bool initialPass,double[] accepted=null){
  RebaseRigidGroups();
  if(Hydrogens.Count==0)return;
  double[] p=accepted??Packed();
  List<ResolvedBond>[] bondGraph=(initialPass&&HasCustomConnectivity)?BuildBondGraph(p,false,false):null;
  foreach(HydrogenGroup g in Hydrogens){
   int m=g.Code/10,n=g.Code%10;
   double scale=g.ScaleParameter>=0?Parameters[g.ScaleParameter].Value:1.0;
   if(Math.Abs(scale)<1e-12)scale=1.0;
   var previous=new double[g.Atoms.Count][];
   var isDummy=new bool[g.Atoms.Count];
   for(int i=0;i<g.Atoms.Count;i++){
    Atom ha=Atoms[g.Atoms[i]];
    double[] af=initialPass?new[]{Initial(ha,0),Initial(ha,1),Initial(ha,2)}:Position(p,g.Atoms[i]);
    previous[i]=OffsetVector(p,g.Atoms[i],g.Parent);
    isDummy[i]=initialPass&&IsDummyZeroPosition(af,previous[i]);
   }
   bool keepRotatedOffsets=(m==0||IsFragmentM(m))||(!initialPass&&(n==7||n==8)&&(m==2||m==4||m==9));
   if(keepRotatedOffsets){
    var unscaled=new double[g.Atoms.Count][];
    for(int i=0;i<g.Atoms.Count;i++)unscaled[i]=Mul(previous[i],1.0/scale);
    g.Offsets=unscaled;
    if(n==7||n==8){
     g.Axis=ExternalRotationAxis(g,p,bondGraph,!initialPass);
     double maxLever=0;
     for(int i=0;i<g.Offsets.Length;i++){
      double lv=Length(Cross(g.Axis,g.Offsets[i]));
      if(lv>maxLever)maxLever=lv;
     }
     if(maxLever<1e-6)throw new Exception("Degenerate rotating AFIX "+g.Code+": all atoms lie on the rotation axis");
    }
    if(g.TorsionParameter>=0)Parameters[g.TorsionParameter].Value=0.0;
    continue;
   }
   double[] axis;
   double[][] directions=ComputeLocalDirections(m,n,g.Parent,p,previous,isDummy,g.Atoms,out axis,bondGraph,g,!initialPass);
   g.Axis=axis;
   for(int i=0;i<directions.Length;i++)directions[i]=Mul(directions[i],g.Distance);
   g.Offsets=directions;
   if(n==7||n==8){
    double maxLever=0;
    for(int i=0;i<g.Offsets.Length;i++){
     double lv=Length(Cross(g.Axis,g.Offsets[i]));
     if(lv>maxLever)maxLever=lv;
    }
    if(maxLever<1e-6)throw new Exception("Degenerate rotating AFIX "+g.Code+": all atoms lie on the rotation axis");
   }
   if(g.TorsionParameter>=0)Parameters[g.TorsionParameter].Value=0.0;
  }
 }

 internal double[] UeqCoefficients(){
  if(cachedUeq!=null)return cachedUeq;
  cachedUeq=new[]{Metric[0]*Reciprocal[0]*Reciprocal[0]/3,Metric[1]*Reciprocal[1]*Reciprocal[1]/3,Metric[2]*Reciprocal[2]*Reciprocal[2]/3,2*Metric[5]*Reciprocal[1]*Reciprocal[2]/3,2*Metric[4]*Reciprocal[0]*Reciprocal[2]/3,2*Metric[3]*Reciprocal[0]*Reciprocal[1]/3};
  return cachedUeq;
 }
 void ApplyHydrogens(double[] p){
  double[] o=Orthogonal();
  for(int gi=0;gi<Hydrogens.Count;gi++){
   HydrogenGroup g=Hydrogens[gi];
   if(g.Offsets==null||g.Axis==null)continue;
   double theta=g.TorsionParameter>=0?Parameters[g.TorsionParameter].Value:0;
   double scale=g.ScaleParameter>=0?Parameters[g.ScaleParameter].Value:1.0;
   int po=g.Parent*10;
   for(int i=0;i<g.Atoms.Count;i++){
    double[] rot=Rotate(g.Offsets[i],g.Axis,theta);
    double rx=scale*rot[0],ry=scale*rot[1],rz=scale*rot[2];
    double fz=rz/o[5],fy=(ry-o[4]*fz)/o[3],fx=(rx-o[1]*fy-o[2]*fz)/o[0];
    int ao=g.Atoms[i]*10;
    p[ao]=p[po]+fx;p[ao+1]=p[po+1]+fy;p[ao+2]=p[po+2]+fz;
   }
  }
  if(hydroxylFollowers!=null)foreach(int i in hydroxylFollowers)
   Array.Copy(p,10*xyzSource[i],p,10*i,3);
  double[] eq=UeqCoefficients();
  for(int a=0;a<Atoms.Count;a++){
   Atom h=Atoms[a];if(h.UParent<0)continue;
   if(heldRidingU!=null&&IsHydrogen(a)){
    p[a*10+4]=heldRidingU[a];continue;
   }
   int parent=h.UParent,po=parent*10+4;double u=p[po];
   if(!Atoms[parent].Isotropic)u=eq[0]*p[po]+eq[1]*p[po+1]+eq[2]*p[po+2]+eq[3]*p[po+3]+eq[4]*p[po+4]+eq[5]*p[po+5];
   p[a*10+4]=h.UMultiplier*u;
  }
 }
 struct DynRigidSlot {
  public int GroupIndex,AtomInGroup;
  public int RxOffset0,RyOffset0,RzOffset0,ScOffset0;
 }
 struct DynHydAtom {
  public int GroupIndex,AtomInGroup;
  public int ParentSlot0,TargetStart0,ParentCopyCount0;
  public int ParentSlot1,TargetStart1,ParentCopyCount1;
  public int ParentSlot2,TargetStart2,ParentCopyCount2;
  public int TorOffset0,TorOffset1,TorOffset2;
  public int ScOffset0,ScOffset1,ScOffset2;
  public bool CopyParent;
 }
 int depCachedParamCount=-1;
 int[] depTemplateStarts,depTemplateIndices;
 double[] depTemplateBaseValues;
 DynRigidSlot[] depDynRigid;
 DynHydAtom[] depDynHyd;
 DependencyMap depStaticCached;

 void BuildDependencyTemplate(){
  int count=Atoms.Count*10;
  var slots=new Dictionary<int,double>[count];
  for(int i=0;i<count;i++)slots[i]=LinearDependencies(i);
  double[] eq=UeqCoefficients();
  for(int a=0;a<Atoms.Count;a++){
   Atom h=Atoms[a];if(h.UParent<0)continue;
   var target=slots[a*10+4];target.Clear();
   if(heldRidingU!=null&&IsHydrogen(a))continue;
   int parent=h.UParent;
   for(int j=0;j<(Atoms[parent].Isotropic?1:6);j++){
    double coeff=h.UMultiplier*(Atoms[parent].Isotropic?1:eq[j]);
    foreach(var kv in slots[parent*10+4+j]){
     double old;target.TryGetValue(kv.Key,out old);
     target[kv.Key]=old+coeff*kv.Value;
    }
   }
  }
  var slotKeys=new List<int>[count];
  var slotVals=new List<double>[count];
  var isDyn=new bool[count];
  for(int i=0;i<count;i++){
   var ks=new List<int>(slots[i].Count+4);
   var vs=new List<double>(slots[i].Count+4);
   foreach(var kv in slots[i])if(kv.Value!=0){ks.Add(kv.Key);vs.Add(kv.Value);}
   slotKeys[i]=ks;slotVals[i]=vs;
  }
  var rigidList=new List<Tuple<int,int,int[],int[],int[],int[]>>();
  for(int gi=0;gi<RigidGroups.Count;gi++){
   RigidGroup rg=RigidGroups[gi];
   if(rg.Offsets==null||rg.Atoms.Count<2)continue;
   for(int i=1;i<rg.Atoms.Count;i++){
    int ai=rg.Atoms[i];
    int[] rxPos={-1,-1,-1},ryPos={-1,-1,-1},rzPos={-1,-1,-1},scPos={-1,-1,-1};
    for(int j=0;j<3;j++){
     int pSlot=rg.Pivot*10+j,tSlot=ai*10+j;
     var ks=new List<int>(slotKeys[pSlot]);
     var vs=new List<double>(slotVals[pSlot]);
     if(rg.RxParameter>=0){rxPos[j]=ks.Count;ks.Add(rg.RxParameter);vs.Add(0.0);}
     if(rg.RyParameter>=0){ryPos[j]=ks.Count;ks.Add(rg.RyParameter);vs.Add(0.0);}
     if(rg.RzParameter>=0){rzPos[j]=ks.Count;ks.Add(rg.RzParameter);vs.Add(0.0);}
     if(rg.ScaleParameter>=0){scPos[j]=ks.Count;ks.Add(rg.ScaleParameter);vs.Add(0.0);}
     slotKeys[tSlot]=ks;slotVals[tSlot]=vs;isDyn[tSlot]=true;
    }
    rigidList.Add(Tuple.Create(gi,i,rxPos,ryPos,rzPos,scPos));
   }
  }
  if(rigidFollowers!=null)foreach(int ai in rigidFollowers)for(int j=0;j<3;j++){
   int source=xyzSource[ai]*10+j,target=ai*10+j;
   slotKeys[target]=slotKeys[source];slotVals[target]=slotVals[source];isDyn[target]=isDyn[source];
  }
  var hydList=new List<Tuple<int,int,bool,int[],int[],int[]>>();
  for(int gi=0;gi<Hydrogens.Count;gi++){
   HydrogenGroup g=Hydrogens[gi];
   bool hasOwnDyn=(g.TorsionParameter>=0||g.ScaleParameter>=0);
   bool parentDyn=(isDyn[g.Parent*10]||isDyn[g.Parent*10+1]||isDyn[g.Parent*10+2]);
   for(int a=0;a<g.Atoms.Count;a++){
    int hi=g.Atoms[a];
    int[] pCnt={0,0,0},torPos={-1,-1,-1},scPos={-1,-1,-1};
    for(int j=0;j<3;j++){
     int pSlot=g.Parent*10+j,tSlot=hi*10+j;
     var ks=new List<int>(slotKeys[pSlot]);
     var vs=new List<double>(slotVals[pSlot]);
     pCnt[j]=ks.Count;
     if(g.TorsionParameter>=0){torPos[j]=ks.Count;ks.Add(g.TorsionParameter);vs.Add(0.0);}
     if(g.ScaleParameter>=0){scPos[j]=ks.Count;ks.Add(g.ScaleParameter);vs.Add(0.0);}
     slotKeys[tSlot]=ks;slotVals[tSlot]=vs;
     if(parentDyn||hasOwnDyn)isDyn[tSlot]=true;
    }
    if(parentDyn||hasOwnDyn)hydList.Add(Tuple.Create(gi,a,parentDyn,pCnt,torPos,scPos));
   }
  }
  if(hydroxylFollowers!=null)foreach(int i in hydroxylFollowers)for(int j=0;j<3;j++){
   int source=xyzSource[i]*10+j,target=i*10+j;
   if(isDyn[source]||isDyn[target])throw Error(Atoms[i].Line,"Dynamic EXYZ hydroxyl dependencies are unsupported");
   slotKeys[target]=slotKeys[source];slotVals[target]=slotVals[source];
  }
  var starts=new int[count+1];
  int total=0;for(int i=0;i<count;i++){starts[i]=total;total+=slotKeys[i].Count;}
  starts[count]=total;
  var indices=new int[total];
  var baseVals=new double[total];
  for(int i=0;i<count;i++){
   int st=starts[i];List<int> ks=slotKeys[i];List<double> vs=slotVals[i];
   for(int k=0;k<ks.Count;k++){indices[st+k]=ks[k];baseVals[st+k]=vs[k];}
  }
  depDynRigid=new DynRigidSlot[rigidList.Count];
  for(int k=0;k<rigidList.Count;k++){
   var item=rigidList[k];int gi=item.Item1,i=item.Item2;
   int ai=RigidGroups[gi].Atoms[i];
   int st0=starts[ai*10];
   depDynRigid[k]=new DynRigidSlot{
    GroupIndex=gi,AtomInGroup=i,
    RxOffset0=item.Item3[0]>=0?st0+item.Item3[0]:-1,
    RyOffset0=item.Item4[0]>=0?st0+item.Item4[0]:-1,
    RzOffset0=item.Item5[0]>=0?st0+item.Item5[0]:-1,
    ScOffset0=item.Item6[0]>=0?st0+item.Item6[0]:-1
   };
   // Store exact per-axis absolute index in dedicated helper arrays via start+localPos:
   // Note axis 1 and axis 2 offsets can differ in stride if pivot slots have different key counts (e.g. special position x free, y=x, z=0.25!)
  }
  // Use exact per-axis offsets for rigid slots as well so unequal pivot axis lengths work 100%!
  depRigidOffsets=new int[rigidList.Count*12];
  for(int k=0;k<rigidList.Count;k++){
   var item=rigidList[k];int ai=RigidGroups[item.Item1].Atoms[item.Item2];
   for(int j=0;j<3;j++){
    int st=starts[ai*10+j],bo=k*12+j*4;
    depRigidOffsets[bo]=item.Item3[j]>=0?st+item.Item3[j]:-1;
    depRigidOffsets[bo+1]=item.Item4[j]>=0?st+item.Item4[j]:-1;
    depRigidOffsets[bo+2]=item.Item5[j]>=0?st+item.Item5[j]:-1;
    depRigidOffsets[bo+3]=item.Item6[j]>=0?st+item.Item6[j]:-1;
   }
  }
  depDynHyd=new DynHydAtom[hydList.Count];
  for(int k=0;k<hydList.Count;k++){
   var item=hydList[k];int gi=item.Item1,a=item.Item2;
   HydrogenGroup g=Hydrogens[gi];int hi=g.Atoms[a],pi=g.Parent;
   int ts0=starts[hi*10],ts1=starts[hi*10+1],ts2=starts[hi*10+2];
   depDynHyd[k]=new DynHydAtom{
    GroupIndex=gi,AtomInGroup=a,CopyParent=item.Item3,
    ParentSlot0=starts[pi*10],TargetStart0=ts0,ParentCopyCount0=item.Item4[0],
    ParentSlot1=starts[pi*10+1],TargetStart1=ts1,ParentCopyCount1=item.Item4[1],
    ParentSlot2=starts[pi*10+2],TargetStart2=ts2,ParentCopyCount2=item.Item4[2],
    TorOffset0=item.Item5[0]>=0?ts0+item.Item5[0]:-1,
    TorOffset1=item.Item5[1]>=0?ts1+item.Item5[1]:-1,
    TorOffset2=item.Item5[2]>=0?ts2+item.Item5[2]:-1,
    ScOffset0=item.Item6[0]>=0?ts0+item.Item6[0]:-1,
    ScOffset1=item.Item6[1]>=0?ts1+item.Item6[1]:-1,
    ScOffset2=item.Item6[2]>=0?ts2+item.Item6[2]:-1
   };
  }
  depTemplateStarts=starts;
  depTemplateIndices=indices;
  depTemplateBaseValues=baseVals;
  depCachedParamCount=Parameters.Count;
  depStaticCached=(depDynRigid.Length==0&&depDynHyd.Length==0)
   ?new DependencyMap{Starts=starts,Indices=indices,Values=baseVals}:null;
 }
 int[] depRigidOffsets;

 public DependencyMap Dependencies(){
  if(depTemplateStarts==null||depCachedParamCount!=Parameters.Count)BuildDependencyTemplate();
  if(depStaticCached!=null)return depStaticCached;
  var vals=new double[depTemplateBaseValues.Length];
  Buffer.BlockCopy(depTemplateBaseValues,0,vals,0,vals.Length*8);
  if(depDynRigid.Length>0){
   int curGi=-1;
   double scale=1.0;
   double[] rot=null,drx=null,dry=null,drz=null;
   RigidGroup rg=null;
   for(int k=0;k<depDynRigid.Length;k++){
    DynRigidSlot ds=depDynRigid[k];
    if(ds.GroupIndex!=curGi){
     curGi=ds.GroupIndex;rg=RigidGroups[curGi];
     double ax=rg.RxParameter>=0?Parameters[rg.RxParameter].Value:0.0;
     double ay=rg.RyParameter>=0?Parameters[rg.RyParameter].Value:0.0;
     double az=rg.RzParameter>=0?Parameters[rg.RzParameter].Value:0.0;
     scale=rg.ScaleParameter>=0?Parameters[rg.ScaleParameter].Value:1.0;
     EulerMatrixAndDerivatives(ax,ay,az,out rot,out drx,out dry,out drz);
    }
    double[] d0=rg.Offsets[ds.AtomInGroup];
    double[] fRx=rg.RxParameter>=0?Fractional(Mul(LocalToWorld(rg.LocalFrame,ApplyMat3(drx,d0)),scale)):null;
    double[] fRy=rg.RyParameter>=0?Fractional(Mul(LocalToWorld(rg.LocalFrame,ApplyMat3(dry,d0)),scale)):null;
    double[] fRz=rg.RzParameter>=0?Fractional(Mul(LocalToWorld(rg.LocalFrame,ApplyMat3(drz,d0)),scale)):null;
    double[] fSc=rg.ScaleParameter>=0?Fractional(LocalToWorld(rg.LocalFrame,ApplyMat3(rot,d0))):null;
    int bo=k*12;
    for(int j=0;j<3;j++){
     int o=bo+j*4;
     if(depRigidOffsets[o]>=0)vals[depRigidOffsets[o]]=fRx[j];
     if(depRigidOffsets[o+1]>=0)vals[depRigidOffsets[o+1]]=fRy[j];
     if(depRigidOffsets[o+2]>=0)vals[depRigidOffsets[o+2]]=fRz[j];
     if(depRigidOffsets[o+3]>=0)vals[depRigidOffsets[o+3]]=fSc[j];
    }
   }
  }
  if(rigidFollowers!=null)foreach(int ai in rigidFollowers){
   int target=ai*10;
   Array.Copy(vals,depTemplateStarts[xyzSource[ai]*10],vals,depTemplateStarts[target],depTemplateStarts[target+3]-depTemplateStarts[target]);
  }
  if(depDynHyd.Length>0){
   for(int k=0;k<depDynHyd.Length;k++){
    DynHydAtom dh=depDynHyd[k];
    HydrogenGroup g=Hydrogens[dh.GroupIndex];
    if(dh.CopyParent){
     for(int c=0;c<dh.ParentCopyCount0;c++)vals[dh.TargetStart0+c]=vals[dh.ParentSlot0+c];
     for(int c=0;c<dh.ParentCopyCount1;c++)vals[dh.TargetStart1+c]=vals[dh.ParentSlot1+c];
     for(int c=0;c<dh.ParentCopyCount2;c++)vals[dh.TargetStart2+c]=vals[dh.ParentSlot2+c];
    }
    if(g.TorsionParameter>=0||g.ScaleParameter>=0){
     double theta=g.TorsionParameter>=0?Parameters[g.TorsionParameter].Value:0.0;
     double scale=g.ScaleParameter>=0?Parameters[g.ScaleParameter].Value:1.0;
     double[] rot=Rotate(g.Offsets[dh.AtomInGroup],g.Axis,theta);
     if(g.TorsionParameter>=0){
      double[] tangent=Fractional(Mul(Cross(g.Axis,rot),scale));
      vals[dh.TorOffset0]=tangent[0];vals[dh.TorOffset1]=tangent[1];vals[dh.TorOffset2]=tangent[2];
     }
     if(g.ScaleParameter>=0){
      double[] stretch=Fractional(rot);
      vals[dh.ScOffset0]=stretch[0];vals[dh.ScOffset1]=stretch[1];vals[dh.ScOffset2]=stretch[2];
     }
    }
   }
  }
  return new DependencyMap{Starts=depTemplateStarts,Indices=depTemplateIndices,Values=vals};
 }
}
}
