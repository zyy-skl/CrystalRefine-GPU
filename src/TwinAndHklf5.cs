using System;
using System.IO;
using System.Linq;
using System.Text;
using System.Threading.Tasks;
using System.Collections.Generic;

namespace XtalRefine {
public struct TwinSubReflection {
 public int H,K,L,Domain;
 public double S2,ExtinctionG;
}

public sealed partial class Model {
 public int HklfCode=4;
 public double HklfScale=1.0;
 public double[] HklfMatrix;
 public double HklfWeightScale=1.0;
 public bool HasHklfTransform {get{return HklfMatrix!=null||Math.Abs(HklfScale-1.0)>1e-12||Math.Abs(HklfWeightScale-1.0)>1e-12;}}
 public bool TwinExplicit;
 public double[] TwinMatrix;
 public double TwinMatrixDet=1.0;
 public int TwinN=2;
 public readonly List<double> BasfInitialValues=new List<double>();
 public double[][] TwinDomainMatrices;
 public int TwinComponentCount=1;
 public int[] BasfParameterIndices;
 internal bool EqualInversionDomains;
 public bool IsMultiDomainTwin;
 public bool IsHklf5 {get{return HklfCode==5;}}
 public bool UseMultiTwinPath {get{return IsMultiDomainTwin||IsHklf5;}}

 public TwinSubReflection[] SubReflections;
 public int[] ObsSubStarts;
 public double[] SubScattering;
 public double[] SubFabContribution;
 public bool SubFabHasNonZeroImag;
 internal List<Reflection> Hklf5Domain1RawRows;

 static double Mat3Det(double[] r){
  return r[0]*(r[4]*r[8]-r[5]*r[7])-r[1]*(r[3]*r[8]-r[5]*r[6])+r[2]*(r[3]*r[7]-r[4]*r[6]);
 }
 static double[] Mat3Mul(double[] a,double[] b){
  var c=new double[9];
  for(int i=0;i<3;i++)for(int j=0;j<3;j++)c[i*3+j]=a[i*3]*b[j]+a[i*3+1]*b[3+j]+a[i*3+2]*b[6+j];
  return c;
 }
 static bool IsNegativeIdentity3(double[] r){
  if(r==null)return false;
  double[] exp={-1,0,0,0,-1,0,0,0,-1};
  for(int i=0;i<9;i++)if(Math.Abs(r[i]-exp[i])>1e-9)return false;
  return true;
 }
 static bool IsPositiveIdentity3(double[] r){
  if(r==null)return false;
  double[] exp={1,0,0,0,1,0,0,0,1};
  for(int i=0;i<9;i++)if(Math.Abs(r[i]-exp[i])>1e-9)return false;
  return true;
 }

 internal void ParseTwinInstruction(string[] t,int lineNumber){
  if(TwinExplicit)throw Error(lineNumber,"Use at most one TWIN instruction");
  double[] mat;int nVal=2;
  if(t.Length==1){
   mat=new double[]{-1,0,0,0,-1,0,0,0,-1};
   nVal=2;
  }else if(t.Length==10||t.Length==11){
   mat=new double[9];
   for(int i=0;i<9;i++)mat[i]=Number(t[1+i]);
   if(t.Length==11)nVal=Integer(t[10]);
  }else{
   throw Error(lineNumber,"TWIN expects [r11 r12 r13 r21 r22 r23 r31 r32 r33 [N]]");
  }
  if(!((nVal>=2&&nVal<=16)||(nVal<=-4&&nVal>=-16&&(nVal%2)==0))){
   throw Error(lineNumber,"TWIN component count N="+nVal+" out of range (expected N=2..16 or even negative N=-4..-16 for composite inversion twinning)");
  }
  double det=Mat3Det(mat);
  if(Math.Abs(det)<0.05)throw Error(lineNumber,"TWIN matrix is singular or nearly singular (det="+det.ToString("G6",CI)+")");
  if(IsPositiveIdentity3(mat))throw Error(lineNumber,"TWIN matrix cannot be the identity matrix");
  TwinExplicit=true;
  TwinMatrix=mat;
  TwinMatrixDet=det;
  TwinN=nVal;
 }

 internal void ParseBasfInstruction(string[] t,int lineNumber){
  if(t.Length<2)throw Error(lineNumber,"BASF requires at least one twin fraction");
  for(int i=1;i<t.Length;i++)BasfInitialValues.Add(Number(t[i]));
 }

 internal string FormatHklfInstructionLine(){
  if(!HasHklfTransform)return "HKLF "+HklfCode.ToString(CI);
  var sb=new StringBuilder("HKLF ");
  sb.Append(HklfCode.ToString(CI)).Append(' ').Append(HklfScale.ToString("G14",CI));
  if(HklfMatrix!=null||Math.Abs(HklfWeightScale-1.0)>1e-12){
   double[] m=HklfMatrix??new double[]{1,0,0,0,1,0,0,0,1};
   for(int i=0;i<9;i++)sb.Append(' ').Append(m[i].ToString("G14",CI));
   if(Math.Abs(HklfWeightScale-1.0)>1e-12)sb.Append(' ').Append(HklfWeightScale.ToString("G14",CI));
  }
  return sb.ToString();
 }

 internal void ParseHklfInstruction(string[] t,int lineNumber){
  if(t.Length<2)throw Error(lineNumber,"HKLF needs format code 4 or 5");
  int code=Integer(t[1]);
  if(code!=4&&code!=5)throw Error(lineNumber,"Only HKLF 4 and HKLF 5 are supported (got HKLF "+code+")");
  double s=1.0,wt=1.0;double[] mat=null;
  if(t.Length>2){
   s=Number(t[2]);
   if(s<=0.0||double.IsNaN(s)||double.IsInfinity(s))throw Error(lineNumber,"HKLF scale factor s must be positive");
   if(t.Length>=12){
    var cand=new double[9];
    for(int j=0;j<9;j++)cand[j]=Number(t[3+j]);
    double det=Mat3Det(cand);
    if(Math.Abs(det)<1e-6||double.IsNaN(det)||double.IsInfinity(det))throw Error(lineNumber,"HKLF index transformation matrix is singular (det="+det.ToString("G6",CI)+")");
    if(!IsPositiveIdentity3(cand))mat=cand;
   }else if(t.Length!=3){
    throw Error(lineNumber,"Malformed HKLF arguments");
   }
   if(t.Length>=13){
    wt=Number(t[12]);
    if(wt<=0.0||double.IsNaN(wt)||double.IsInfinity(wt))throw Error(lineNumber,"HKLF sigma multiplier wt must be positive");
   }
   if(t.Length>=14&&Integer(t[13])!=0)throw Error(lineNumber,"Non-zero HKLF batch offset m is not supported");
   if(t.Length>14)throw Error(lineNumber,"Too many HKLF arguments");
  }
  HklfCode=code;
  HklfScale=s;
  HklfMatrix=mat;
  // wt multiplies the standard deviation before merging. The
  // equivalent inverse-variance weight scales by 1/(wt*wt).
  HklfWeightScale=wt;
  if(wt!=1)Notices.Add("HKLF wt scales input standard deviations by "+wt.ToString("G12",CI)+" before merging.");
 }

 internal void PrepareTwinConfiguration(){
  if(HklfCode==5){
   if(TwinExplicit)throw new Exception("ILLEGAL TWIN/HKLF COMBINATION: TWIN instruction cannot be used with HKLF 5 (HKLF 5 encodes twin domain indices in column 6; specify domain fractions via BASF only)");
   if(Merge!=0){
    Merge=0;
   }
   TwinComponentCount=1+BasfInitialValues.Count;
   if(TwinComponentCount>16)throw new Exception("HKLF 5 supports at most 16 twin components (got "+TwinComponentCount+")");
   return;
  }

  // HKLF 4:
  if(!TwinExplicit&&BasfInitialValues.Count==0){
   TwinComponentCount=1;
   IsMultiDomainTwin=false;
   return;
  }
  if(!TwinExplicit){
   if(BasfInitialValues.Count==1){
    InversionTwinRequested=true;
    InitialTwinFraction=BasfInitialValues[0];
    TwinComponentCount=2;
    IsMultiDomainTwin=false;
    return;
   }
   throw new Exception("Multi-component BASF ("+BasfInitialValues.Count+" parameters) in HKLF 4 requires an explicit TWIN matrix instruction (or HKLF 5)");
  }

  // Inversion is already an exact space-group operation. Its two
  // intensities coincide, so an inversion fraction cannot be estimated.
  // Do not fit it or publish the archived input as a measured Flack x.
  if(Centric&&TwinN==2&&IsNegativeIdentity3(TwinMatrix)&&BasfInitialValues.Count<=1){
   Notices.Add("WARNING: redundant centrosymmetric inversion TWIN. BASF "+
    (BasfInitialValues.Count==1?BasfInitialValues[0].ToString("G12",CI):"(absent)")+
    " not identifiable. Refining single domain, no inversion fraction reported. Verify space group.");
   TwinComponentCount=1;IsMultiDomainTwin=false;TwinExplicit=false;TwinMatrix=null;
   BasfInitialValues.Clear();return;
  }
  // TwinExplicit == true in HKLF 4:
  if(TwinN==2&&IsNegativeIdentity3(TwinMatrix)&&BasfInitialValues.Count==0){
   // Explicit TWIN -I without BASF denotes a fixed equal mixture.
   // The multi-domain path differentiates only physical model parameters.
   TwinComponentCount=2;IsMultiDomainTwin=true;EqualInversionDomains=true;
   TwinDomainMatrices=new[]{new double[]{1,0,0,0,1,0,0,0,1},TwinMatrix};
   Notices.Add("TWIN inversion without BASF: fixed equal fractions 0.5 and 0.5. No Flack parameter refined.");
   return;
  }
  if(TwinN==2&&IsNegativeIdentity3(TwinMatrix)&&BasfInitialValues.Count==1){
   InversionTwinRequested=true;
   InitialTwinFraction=BasfInitialValues.Count==1?BasfInitialValues[0]:0.1;
   TwinComponentCount=2;
   IsMultiDomainTwin=false;
   return;
  }

  if(TwinN<0){
   if(Centric)throw new Exception("TWIN with negative N ("+TwinN+", composite inversion twinning) is undefined in centrosymmetric space group "+SpaceGroupName+"; use positive N="+(Math.Abs(TwinN)/2));
   if(!Elements.Any(e=>e.Fpp!=0))throw new Exception("TWIN with negative N ("+TwinN+") requires nonzero anomalous dispersion f-double-prime");
  }
  int totalComp=Math.Abs(TwinN);
  int rotComp=TwinN>0?TwinN:(-TwinN)/2;
  if(BasfInitialValues.Count==0){
   double defFrac=Math.Round(0.5/totalComp,4);
   for(int i=0;i<totalComp-1;i++)BasfInitialValues.Add(defFrac);
   Notices.Add("TWIN without explicit BASF: initialized "+(totalComp-1)+" BASF fraction(s) to "+defFrac.ToString("G6",CI));
  }else if(BasfInitialValues.Count!=totalComp-1){
   throw new Exception("TWIN with "+totalComp+" components requires "+(totalComp-1)+" BASF parameter(s), got "+BasfInitialValues.Count);
  }
  TwinComponentCount=totalComp;
  IsMultiDomainTwin=true;
  TwinDomainMatrices=new double[totalComp][];
  TwinDomainMatrices[0]=new double[]{1,0,0,0,1,0,0,0,1};
  for(int c=1;c<rotComp;c++)TwinDomainMatrices[c]=Mat3Mul(TwinMatrix,TwinDomainMatrices[c-1]);
  if(TwinN<0){
   for(int c=0;c<rotComp;c++){
    var inv=new double[9];
    for(int j=0;j<9;j++)inv[j]=-TwinDomainMatrices[c][j];
    TwinDomainMatrices[rotComp+c]=inv;
   }
  }
 }

 internal void AddMultiTwinBasfParameters(){
  if(!UseMultiTwinPath||TwinComponentCount<=1||EqualInversionDomains||FixedSeparateDomains)return;
  BasfParameterIndices=new int[TwinComponentCount-1];
  for(int i=0;i<BasfInitialValues.Count;i++){
   BasfParameterIndices[i]=Parameters.Count;
   Parameters.Add(new Parameter("BASF"+(i+1),BasfInitialValues[i]));
  }
 }

 public double[] GetTwinDomainWeights(){
  if(EqualInversionDomains)return new[]{.5,.5};
  if(FixedSeparateDomains)return Enumerable.Repeat(1.0/TwinComponentCount,TwinComponentCount).ToArray();
  if(UseMultiTwinPath){
   var w=new double[TwinComponentCount];
   double sum=0;
   if(BasfParameterIndices!=null){
    for(int i=0;i<BasfParameterIndices.Length;i++){
     double v=Parameters[BasfParameterIndices[i]].Value;
     w[i+1]=v;
     sum+=v;
    }
   }
   w[0]=1.0-sum;
   return w;
  }
  if(FlackIndex>=0){
   double x=Parameters[FlackIndex].Value;
   return new[]{1.0-x,x};
  }
  return new[]{1.0};
 }

 double ComputeExtinctionGForS2(double s2,int line){
  double lambda=Cell[0],lambda3=0.001*lambda*lambda*lambda;
  double st=lambda*Math.Sqrt(s2);
  if(st<=0.0||st>=1.0){
   if(ExtinctionRequested)throw new Exception("HKL line "+line+": Reflection sin(theta)="+st.ToString("G8",CI)+" is outside (0,1) for EXTI at wavelength "+lambda.ToString("G8",CI));
   return 0.0;
  }
  return lambda3/(2.0*st*Math.Sqrt(1.0-st*st));
 }

 static int RoundShelxIndex(double x){
  return (int)Math.Round(x,MidpointRounding.AwayFromZero);
 }

 // HKLF 4: only overlapping domains contribute, with their original
 // volume fractions. The per-index window is empirical for XL 2025/1.
 internal int TwinLattice;
 // The empirical cutoff applies to indices participating in centring.
 // For example, in C centring, l is not involved. Keep the existing
 // rounding behaviour on primitive axes and for rhombohedral settings.
 internal bool TwinIndex(double[] t,int h,int k,int l,out int u,out int v,out int w){
  double x=t[0]*h+t[1]*k+t[2]*l,y=t[3]*h+t[4]*k+t[5]*l,z=t[6]*h+t[7]*k+t[8]*l;
  u=RoundShelxIndex(x);v=RoundShelxIndex(y);w=RoundShelxIndex(z);
  if(u==0&&v==0&&w==0)return false; // F(000) cannot overlap a measured reflection.
  const double window=0.399965;
  int a=TwinLattice;
  if(a==1||a==3||a==0)return true;
  return (a==5||Math.Abs(x-u)<window)&&(a==6||Math.Abs(y-v)<window)&&(a==7||Math.Abs(z-w)<window);
 }

 internal void BuildTwinSubReflections(List<TwinSubReflection[]> hklf5KeptClusters){
  if(!UseMultiTwinPath)return;
  int nr=Reflections.Count;
  ObsSubStarts=new int[nr+1];
  if(IsHklf5){
   int totalSub=0;
   for(int r=0;r<nr;r++){ObsSubStarts[r]=totalSub;totalSub+=hklf5KeptClusters[r].Length;}
   ObsSubStarts[nr]=totalSub;
   ModelLimits.SubReflections(totalSub,Parameters.Count);
   SubReflections=new TwinSubReflection[totalSub];
   int pos=0,overlapObs=0;
   for(int r=0;r<nr;r++){
    TwinSubReflection[] cl=hklf5KeptClusters[r];
    if(cl.Length>1)overlapObs++;
    for(int j=0;j<cl.Length;j++)SubReflections[pos++]=cl[j];
   }
   Notices.Add(string.Format(CI,"Twin: HKLF 5 ({0} domains, {1} observation clusters, {2} overlapping)",
    TwinComponentCount,nr,overlapObs));
  }else{
   int C=TwinComponentCount;
   int totalSub=nr*C;
   ModelLimits.SubReflections(totalSub,Parameters.Count);
   SubReflections=new TwinSubReflection[totalSub];
   int used=0;
   for(int r=0;r<nr;r++){
    ObsSubStarts[r]=used;
    Reflection q=Reflections[r];
    SubReflections[used++]=new TwinSubReflection{H=q.H,K=q.K,L=q.L,Domain=0,S2=q.S2,ExtinctionG=q.ExtinctionG};
    for(int c=1;c<C;c++){
     double[] dm=TwinDomainMatrices[c];
     int hc,kc,lc;
     if(!TwinIndex(dm,q.H,q.K,q.L,out hc,out kc,out lc))continue;
     // SHELXL TWIN (HKLF 4) evaluates atomic form factor f(s) and Uiso at the observed spot's S2(h0):
     SubReflections[used++]=new TwinSubReflection{H=hc,K=kc,L=lc,Domain=c,S2=q.S2,ExtinctionG=q.ExtinctionG};
    }
   }
   ObsSubStarts[nr]=used;
   if(used<totalSub){
    Array.Resize(ref SubReflections,used);
    Notices.Add("HKLF 4 non-integral twin: omitted "+(totalSub-used)+" nonoverlapping domain contributions, retaining original domain fractions.");
   }
   Notices.Add(string.Format(CI,"Twin: {0} domains (N={1}, matrix [{2}])",
    C,TwinN,string.Join(" ",TwinMatrix.Select(v=>v.ToString("G6",CI)))));
  }

  int nSub=SubReflections.Length,ne=Elements.Count;
  SubScattering=new double[nSub*ne*2];
  Parallel.For(0,nSub,s=>{
   double s2=SubReflections[s].S2;
   int ro=s*ne;
   for(int e=0;e<ne;e++){
    Element el=Elements[e];double f=el.C+el.Fp;
    f+=el.A[0]*Math.Exp(-el.B[0]*s2)+el.A[1]*Math.Exp(-el.B[1]*s2)+el.A[2]*Math.Exp(-el.B[2]*s2)+el.A[3]*Math.Exp(-el.B[3]*s2);
    int o=(ro+e)*2;SubScattering[o]=f;SubScattering[o+1]=el.Fpp;
   }
  });
 }

 internal string FormatTwinInstructionLine(){
  if(!TwinExplicit||TwinMatrix==null)return null;
  var sb=new StringBuilder("TWIN");
  for(int i=0;i<9;i++)sb.Append(' ').Append(DecimalToken(TwinMatrix[i].ToString("G12",CI)));
  if(TwinN!=2)sb.Append(' ').Append(TwinN.ToString(CI));
  return sb.ToString();
 }

 internal string FormatBasfInstructionLine(){
  if(BasfParameterIndices!=null&&BasfParameterIndices.Length>0){
   var sb=new StringBuilder("BASF");
   for(int i=0;i<BasfParameterIndices.Length;i++)sb.Append(' ').Append(DecimalToken(Parameters[BasfParameterIndices[i]].Value.ToString("G14",CI)));
   return sb.ToString();
  }
  if(FlackIndex>=0)return "BASF "+DecimalToken(Parameters[FlackIndex].Value.ToString("G14",CI));
  return null;
 }
}

public static partial class Calculation {
 public static Eval CpuMultiTwin(Model m,bool derivatives){
  int nr=m.Reflections.Count,nSub=m.SubReflections.Length,np=m.Parameters.Count,na=m.Atoms.Count,ne=m.Elements.Count,ns=m.Symmetry.Count;
  double[] atoms=m.Packed();DependencyMap deps=derivatives?m.Dependencies():null;
  double scale=m.Parameters[0].Value;
  int extIdx=m.ExtinctionIndex;double extX=extIdx>=0?m.Parameters[extIdx].Value:0.0;
  double[] wDom=m.GetTwinDomainWeights();
  int nBasf=m.BasfParameterIndices!=null?m.BasfParameterIndices.Length:0;

  var subRe=new double[nSub];
  var subIm=new double[nSub];
  var subF2=new double[nSub];
  var subJac=derivatives?new double[(long)nSub*np]:null;

  double rec0=m.Reciprocal[0],rec1=m.Reciprocal[1],rec2=m.Reciprocal[2];
  var isIso=new bool[na];var elems=new int[na];
  for(int a=0;a<na;a++){isIso[a]=m.Atoms[a].Isotropic;elems[a]=m.Atoms[a].Element;}
  double[] sym=m.SymmetryPacked();
  double[] fab=m.SubFabContribution;
  double[] scat=m.SubScattering;
  const double twoPi=2.0*Math.PI,minusTwoPi2=-2.0*Math.PI*Math.PI,minusEightPi2=-8.0*Math.PI*Math.PI;

  Parallel.For(0,nSub,s=>{
   TwinSubReflection sr=m.SubReflections[s];
   if(sr.H==0&&sr.K==0&&sr.L==0)return;
   double hv0=sr.H,hv1=sr.K,hv2=sr.L,ss=sr.S2;
   double fr=fab!=null?fab[s*2]:0.0,fi=fab!=null?fab[s*2+1]:0.0;
   double isoZ=minusEightPi2*ss;
   double[] dFr=derivatives?new double[np]:null,dFi=derivatives?new double[np]:null;
   double[] dr=derivatives?new double[10]:null,di=derivatives?new double[10]:null;
   for(int a=0;a<na;a++){
    int off=a*10,e=elems[a];bool iso=isIso[a];
    double p0=atoms[off],p1=atoms[off+1],p2=atoms[off+2],p3=atoms[off+3],p4=atoms[off+4],p5=atoms[off+5],p6=atoms[off+6],p7=atoms[off+7],p8=atoms[off+8],p9=atoms[off+9];
    double f=scat[(s*ne+e)*2],g=scat[(s*ne+e)*2+1];
    double isoDw=iso?Math.Exp(isoZ*p4):0;
    if(derivatives){int jmax=iso?5:10;for(int j=0;j<jmax;j++){dr[j]=0;di[j]=0;}}
    for(int oi=0;oi<ns;oi++){
     int so=oi*12;
     double q0=hv0*sym[so]+hv1*sym[so+3]+hv2*sym[so+6];
     double q1=hv0*sym[so+1]+hv1*sym[so+4]+hv2*sym[so+7];
     double q2=hv0*sym[so+2]+hv1*sym[so+5]+hv2*sym[so+8];
     double dw,uc0=0,uc1=0,uc2=0,uc3=0,uc4=0,uc5=0;
     if(iso)dw=isoDw;
     else{
      double h=q0*rec0,k=q1*rec1,l=q2*rec2;
      uc0=h*h;uc1=k*k;uc2=l*l;uc3=2*k*l;uc4=2*h*l;uc5=2*h*k;
      dw=Math.Exp(minusTwoPi2*(uc0*p4+uc1*p5+uc2*p6+uc3*p7+uc4*p8+uc5*p9));
     }
     double phase=twoPi*(q0*p0+q1*p1+q2*p2+hv0*sym[so+9]+hv1*sym[so+10]+hv2*sym[so+11]);
     double c=Math.Cos(phase),sn=Math.Sin(phase),br=dw*(f*c-g*sn),bi=dw*(f*sn+g*c),ar=p3*br,ai=p3*bi;
     fr+=ar;fi+=ai;
     if(derivatives){
      dr[0]+=-twoPi*q0*ai;di[0]+=twoPi*q0*ar;
      dr[1]+=-twoPi*q1*ai;di[1]+=twoPi*q1*ar;
      dr[2]+=-twoPi*q2*ai;di[2]+=twoPi*q2*ar;
      dr[3]+=br;di[3]+=bi;
      if(iso){dr[4]+=isoZ*ar;di[4]+=isoZ*ai;}
      else{
       dr[4]+=minusTwoPi2*uc0*ar;di[4]+=minusTwoPi2*uc0*ai;
       dr[5]+=minusTwoPi2*uc1*ar;di[5]+=minusTwoPi2*uc1*ai;
       dr[6]+=minusTwoPi2*uc2*ar;di[6]+=minusTwoPi2*uc2*ai;
       dr[7]+=minusTwoPi2*uc3*ar;di[7]+=minusTwoPi2*uc3*ai;
       dr[8]+=minusTwoPi2*uc4*ar;di[8]+=minusTwoPi2*uc4*ai;
       dr[9]+=minusTwoPi2*uc5*ar;di[9]+=minusTwoPi2*uc5*ai;
      }
     }
    }
    if(derivatives){
     int jmax=iso?5:10;
     for(int j=0;j<jmax;j++)for(int v=deps.Starts[off+j];v<deps.Starts[off+j+1];v++){
      int pidx=deps.Indices[v];double cv=deps.Values[v];
      dFr[pidx]+=dr[j]*cv;dFi[pidx]+=di[j]*cv;
     }
    }
   }
   double f2=fr*fr+fi*fi;
   subRe[s]=fr;subIm[s]=fi;subF2[s]=f2;
   if(derivatives){
    long roff=(long)s*np;
    for(int p=0;p<np;p++)subJac[roff+p]=2.0*(fr*dFr[p]+fi*dFi[p]);
   }
  });

  var result=new Eval(nr,np,derivatives);
  if(extIdx>=0)result.UnextinguishedF2=new double[nr];
  int[] starts=m.ObsSubStarts,basfIdx=m.BasfParameterIndices;
  bool isHklf5=m.IsHklf5;
  double k2=scale*scale;

  Parallel.For(0,nr,r=>{
   int s0=starts[r],s1=starts[r+1];
   int sPrim=isHklf5?(s1-1):s0;
   result.Real[r]=subRe[sPrim];
   result.Imag[r]=subIm[sPrim];
   double uf2=0,dom0F2=0;
   for(int s=s0;s<s1;s++){
    int dom=m.SubReflections[s].Domain;
    double sf2=subF2[s];
    uf2+=wDom[dom]*sf2;
    if(dom==0)dom0F2+=sf2;
   }
   double dIdF2=k2;
   if(extIdx>=0){
    result.UnextinguishedF2[r]=uf2;
    double gh=m.Reflections[r].ExtinctionG,c=gh*extX,u=1.0+c*uf2,invSqrtU=1.0/Math.Sqrt(u),invU32=invSqrtU/u;
    result.Intensity[r]=k2*uf2*invSqrtU;
    dIdF2=k2*(1.0+0.5*c*uf2)*invU32;
    if(derivatives){
     int outOff=r*np;
     for(int s=s0;s<s1;s++){
      double wd=wDom[m.SubReflections[s].Domain]*dIdF2;
      long inOff=(long)s*np;
      for(int p=0;p<np;p++)result.Jacobian[outOff+p]+=wd*subJac[inOff+p];
     }
     result.Jacobian[outOff]=2.0*scale*uf2*invSqrtU;
     result.Jacobian[outOff+extIdx]=-0.5*k2*gh*uf2*uf2*invU32;
     for(int b=0;b<nBasf;b++){
      int targetDom=b+1;double domBF2=0;
      for(int s=s0;s<s1;s++)if(m.SubReflections[s].Domain==targetDom)domBF2+=subF2[s];
      result.Jacobian[outOff+basfIdx[b]]=dIdF2*(domBF2-dom0F2);
     }
    }
   }else{
    result.Intensity[r]=k2*uf2;
    if(derivatives){
     int outOff=r*np;
     for(int s=s0;s<s1;s++){
      double wd=wDom[m.SubReflections[s].Domain]*k2;
      long inOff=(long)s*np;
      for(int p=0;p<np;p++)result.Jacobian[outOff+p]+=wd*subJac[inOff+p];
     }
     result.Jacobian[outOff]=2.0*scale*uf2;
     for(int b=0;b<nBasf;b++){
      int targetDom=b+1;double domBF2=0;
      for(int s=s0;s<s1;s++)if(m.SubReflections[s].Domain==targetDom)domBF2+=subF2[s];
      result.Jacobian[outOff+basfIdx[b]]=k2*(domBF2-dom0F2);
     }
    }
   }
  });
  return result;
 }
}
}
