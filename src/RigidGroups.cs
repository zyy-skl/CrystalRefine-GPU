using System;
using System.Linq;
using System.Collections.Generic;

namespace XtalRefine {
public sealed class FragTemplate {
 public int Code,Line;
 public double[] Cell;
 public readonly List<double[]> Points=new List<double[]>();
}
public sealed class RigidGroup {
 public int Code,M,N,Pivot=-1,IdealizeParent=-1,Line;
 public double Distance,Occupancy=11,UOverride=10.08;
 public readonly List<int> Atoms=new List<int>();
 public double[][] Offsets,LocalFrame;
 public int RxParameter=-1,RyParameter=-1,RzParameter=-1,ScaleParameter=-1;
}
public sealed class OneShotAfixGroup {
 public int Code,M,N,Parent=-1,Line;
 public double Distance;
 public readonly List<int> Atoms=new List<int>();
}
public sealed partial class Model {
 public readonly Dictionary<int,FragTemplate> FragTemplates=new Dictionary<int,FragTemplate>();
 public readonly List<RigidGroup> RigidGroups=new List<RigidGroup>();
 public readonly List<OneShotAfixGroup> OneShotAfixGroups=new List<OneShotAfixGroup>();

 public static bool IsFragmentM(int m){return m==5||m==6||m==7||m==10||m==11||m>=17;}
 public static bool IsLocalAfixM(int m){return m==1||m==2||m==3||m==4||m==8||m==9||m==12||m==13||m==14||m==15||m==16;}

 static double[] OrthogonalForCell(double a,double b,double c,double alphaDeg,double betaDeg,double gammaDeg){
  if(a<=0||b<=0||c<=0||alphaDeg<=0||alphaDeg>=180||betaDeg<=0||betaDeg>=180||gammaDeg<=0||gammaDeg>=180)
   throw new Exception("Invalid FRAG cell parameters");
  double ca=Math.Cos(alphaDeg*Math.PI/180.0),cb=Math.Cos(betaDeg*Math.PI/180.0),cg=Math.Cos(gammaDeg*Math.PI/180.0);
  double sg=Math.Sqrt(Math.Max(0.0,1.0-cg*cg));
  if(sg<1e-10)throw new Exception("Degenerate FRAG cell gamma angle");
  double cy=(ca-cb*cg)/sg;
  double cz2=1.0-cb*cb-cy*cy;
  if(cz2<=1e-12)throw new Exception("Degenerate FRAG cell metric");
  return new[]{a,b*cg,c*cb,b*sg,c*cy,c*Math.Sqrt(cz2)};
 }

 FragTemplate ParseFragHeader(string[] t,int line){
  if(t.Length!=2&&t.Length!=8)throw Error(line,"FRAG needs code [a b c alpha beta gamma]");
  int code=Integer(t[1]);
  if(code<17)throw Error(line,"FRAG code must be >= 17 (codes 1..16 are built-in SHELXL AFIX geometries)");
  double[] cell=t.Length==8?new[]{Number(t[2]),Number(t[3]),Number(t[4]),Number(t[5]),Number(t[6]),Number(t[7])}:new[]{1.0,1.0,1.0,90.0,90.0,90.0};
  OrthogonalForCell(cell[0],cell[1],cell[2],cell[3],cell[4],cell[5]);
  var frag=new FragTemplate{Code=code,Line=line,Cell=cell};
  FragTemplates[code]=frag;
  return frag;
 }

 void AddFragAtom(FragTemplate frag,string[] t,int line){
  int start;
  int dummySfac;
  if(t.Length==4)start=1;
  else if(t.Length>=5&&int.TryParse(t[1],out dummySfac))start=2;
  else throw Error(line,"Malformed atom inside FRAG "+frag.Code+": expected label [sfac] x y z");
  double fx=Number(t[start]),fy=Number(t[start+1]),fz=Number(t[start+2]);
  double[] o=OrthogonalForCell(frag.Cell[0],frag.Cell[1],frag.Cell[2],frag.Cell[3],frag.Cell[4],frag.Cell[5]);
  frag.Points.Add(new[]{o[0]*fx+o[1]*fy+o[2]*fz,o[3]*fy+o[4]*fz,o[5]*fz});
 }

 static double[][] GenerateRing2D(int edges,double radius){
  var pts=new double[edges][];
  double step=2.0*Math.PI/edges;
  for(int i=0;i<edges;i++){
   double ang=-step*i;
   pts[i]=new[]{radius*Math.Cos(ang),radius*Math.Sin(ang),0.0};
  }
  return pts;
 }

 double[][] GetFragmentTemplatePoints(int m,double distance,int line){
  if(m==5){
   double d=distance>0?distance:1.42;
   return GenerateRing2D(5,0.5*d/Math.Sin(Math.PI/5.0));
  }
  if(m==6||m==7){
   double d=distance>0?distance:1.39;
   return GenerateRing2D(6,d);
  }
  if(m==10){
   double d=distance>0?distance:1.42;
   double r=0.5*d/Math.Sin(Math.PI/5.0),rMe=r+1.063*d;
   double[][] inner=GenerateRing2D(5,r),outer=GenerateRing2D(5,rMe);
   var all=new double[10][];
   for(int i=0;i<5;i++){all[i]=inner[i];all[5+i]=outer[i];}
   return all;
  }
  if(m==11){
   double d=distance>0?distance:1.39;
   double[][] hex=GenerateRing2D(6,d);
   var all=new double[10][];
   for(int i=0;i<6;i++)all[i]=hex[i];
   double sx=hex[4][0]+hex[5][0],sy=hex[4][1]+hex[5][1];
   double slen=Math.Sqrt(sx*sx+sy*sy);
   double scale=(2.0*d*Math.Cos(Math.PI/6.0))/slen;
   sx*=scale;sy*=scale;
   all[6]=new[]{hex[0][0]+sx,hex[0][1]+sy,0.0};
   all[7]=new[]{hex[5][0]+sx,hex[5][1]+sy,0.0};
   all[8]=new[]{hex[4][0]+sx,hex[4][1]+sy,0.0};
   all[9]=new[]{hex[3][0]+sx,hex[3][1]+sy,0.0};
   return all;
  }
  FragTemplate frag;
  if(!FragTemplates.TryGetValue(m,out frag))throw Error(line,"AFIX references undefined FRAG "+m);
  if(frag.Points.Count<3)throw Error(frag.Line,"FRAG "+m+" must contain at least 3 atoms");
  var copy=new double[frag.Points.Count][];
  for(int i=0;i<copy.Length;i++){
   double[] p=frag.Points[i];
   double s=distance>0?distance:1.0;
   copy[i]=new[]{p[0]*s,p[1]*s,p[2]*s};
  }
  return copy;
 }

 static void JacobiEigen4(double[,] a,out double[] evals,out double[,] evecs){
  evecs=new double[4,4];
  for(int i=0;i<4;i++)evecs[i,i]=1.0;
  for(int sweep=0;sweep<40;sweep++){
   double off=0;
   for(int p=0;p<4;p++)for(int q=p+1;q<4;q++)off+=Math.Abs(a[p,q]);
   if(off<1e-15)break;
   for(int p=0;p<4;p++)for(int q=p+1;q<4;q++){
    double apq=a[p,q];
    if(Math.Abs(apq)<1e-16)continue;
    double tau=(a[q,q]-a[p,p])/(2.0*apq);
    double t=tau>=0?1.0/(tau+Math.Sqrt(1.0+tau*tau)):-1.0/(-tau+Math.Sqrt(1.0+tau*tau));
    double c=1.0/Math.Sqrt(1.0+t*t),s=t*c;
    double app=a[p,p],aqq=a[q,q];
    a[p,p]=app-t*apq;a[q,q]=aqq+t*apq;a[p,q]=0;a[q,p]=0;
    for(int r=0;r<4;r++)if(r!=p&&r!=q){
     double arp=a[r,p],arq=a[r,q];
     a[r,p]=a[p,r]=c*arp-s*arq;
     a[r,q]=a[q,r]=s*arp+c*arq;
    }
    for(int r=0;r<4;r++){
     double vrp=evecs[r,p],vrq=evecs[r,q];
     evecs[r,p]=c*vrp-s*vrq;
     evecs[r,q]=s*vrp+c*vrq;
    }
   }
  }
  evals=new[]{a[0,0],a[1,1],a[2,2],a[3,3]};
 }

 void FitFragmentToAtoms(int m,double distance,IList<int> atoms,int line){
  double[][] tmpl=GetFragmentTemplatePoints(m,distance,line);
  if(atoms.Count!=tmpl.Length)
   throw Error(line,"AFIX fragment m="+m+" requires "+tmpl.Length+" atoms, found "+atoms.Count);
  var ctrl=new List<int>(atoms.Count);
  var targetCart=new double[atoms.Count][];
  for(int i=0;i<atoms.Count;i++){
   Atom a=Atoms[atoms[i]];
   double fx=Initial(a,0),fy=Initial(a,1),fz=Initial(a,2);
   if(Math.Abs(fx)+Math.Abs(fy)+Math.Abs(fz)>1e-10){
    ctrl.Add(i);
    targetCart[i]=Cartesian(new[]{fx,fy,fz});
   }
  }
  if(ctrl.Count<3)throw Error(line,"AFIX fragment fit (m="+m+") requires at least 3 non-zero target atoms");
  var cq=new double[3];var cx=new double[3];
  for(int k=0;k<ctrl.Count;k++){
   int idx=ctrl[k];
   for(int j=0;j<3;j++){cq[j]+=tmpl[idx][j];cx[j]+=targetCart[idx][j];}
  }
  for(int j=0;j<3;j++){cq[j]/=ctrl.Count;cx[j]/=ctrl.Count;}
  // Check non-collinearity of control points in target space and template space
  double maxCrossTarget=0,maxCrossTmpl=0;
  double[] u0=Sub(targetCart[ctrl[1]],targetCart[ctrl[0]]),w0=Sub(tmpl[ctrl[1]],tmpl[ctrl[0]]);
  for(int k=2;k<ctrl.Count;k++){
   double ct=Length(Cross(u0,Sub(targetCart[ctrl[k]],targetCart[ctrl[0]])));
   double cq2=Length(Cross(w0,Sub(tmpl[ctrl[k]],tmpl[ctrl[0]])));
   if(ct>maxCrossTarget)maxCrossTarget=ct;
   if(cq2>maxCrossTmpl)maxCrossTmpl=cq2;
  }
  if(maxCrossTarget<1e-6||maxCrossTmpl<1e-6)
   throw Error(line,"AFIX fragment fit (m="+m+") control atoms are collinear or coincident");

  double sxx=0,sxy=0,sxz=0,syx=0,syy=0,syz=0,szx=0,szy=0,szz=0;
  for(int k=0;k<ctrl.Count;k++){
   int idx=ctrl[k];
   double qx=tmpl[idx][0]-cq[0],qy=tmpl[idx][1]-cq[1],qz=tmpl[idx][2]-cq[2];
   double px=targetCart[idx][0]-cx[0],py=targetCart[idx][1]-cx[1],pz=targetCart[idx][2]-cx[2];
   sxx+=qx*px;sxy+=qx*py;sxz+=qx*pz;
   syx+=qy*px;syy+=qy*py;syz+=qy*pz;
   szx+=qz*px;szy+=qz*py;szz+=qz*pz;
  }
  var nMat=new double[4,4];
  nMat[0,0]=sxx+syy+szz;nMat[0,1]=nMat[1,0]=syz-szy;nMat[0,2]=nMat[2,0]=szx-sxz;nMat[0,3]=nMat[3,0]=sxy-syx;
  nMat[1,1]=sxx-syy-szz;nMat[1,2]=nMat[2,1]=sxy+syx;nMat[1,3]=nMat[3,1]=szx+sxz;
  nMat[2,2]=-sxx+syy-szz;nMat[2,3]=nMat[3,2]=syz+szy;
  nMat[3,3]=-sxx-syy+szz;
  double[] evals;double[,] evecs;
  JacobiEigen4(nMat,out evals,out evecs);
  int best=0;for(int i=1;i<4;i++)if(evals[i]>evals[best])best=i;
  double q0=evecs[0,best],q1=evecs[1,best],q2=evecs[2,best],q3=evecs[3,best];
  double qn=Math.Sqrt(q0*q0+q1*q1+q2*q2+q3*q3);
  q0/=qn;q1/=qn;q2/=qn;q3/=qn;
  double r00=1-2*(q2*q2+q3*q3),r01=2*(q1*q2-q0*q3),r02=2*(q1*q3+q0*q2);
  double r10=2*(q1*q2+q0*q3),r11=1-2*(q1*q1+q3*q3),r12=2*(q2*q3-q0*q1);
  double r20=2*(q1*q3-q0*q2),r21=2*(q2*q3+q0*q1),r22=1-2*(q1*q1+q2*q2);
  for(int i=0;i<atoms.Count;i++){
   double dx=tmpl[i][0]-cq[0],dy=tmpl[i][1]-cq[1],dz=tmpl[i][2]-cq[2];
   var fittedCart=new[]{
    cx[0]+r00*dx+r01*dy+r02*dz,
    cx[1]+r10*dx+r11*dy+r12*dz,
    cx[2]+r20*dx+r21*dy+r22*dz
   };
   double[] frac=Fractional(fittedCart);
   Atom a=Atoms[atoms[i]];
   for(int j=0;j<3;j++){
    int code=(int)Math.Round(a.Raw[j]/10.0,MidpointRounding.AwayFromZero);
    a.Raw[j]=(code==1&&ctrl.Contains(i))?(10.0+frac[j]):frac[j];
   }
  }
 }

 // A continued AFIX 65 can append a second ideal ring to the same
 // rigid body. Keep their relative orientation and one set of rotations.
 // Require full, already idealized rings, including all fifteen distances.
 bool MultiRingContinuation(RigidGroup rg){
  if(rg.Code!=66||rg.Atoms.Count<=6||rg.Atoms.Count%6!=0)return false;
  var template=GetFragmentTemplatePoints(6,rg.Distance,rg.Line);
  for(int start=0;start<rg.Atoms.Count;start+=6){
   var coords=rg.Atoms.Skip(start).Take(6).Select(i=>
    Cartesian(Enumerable.Range(0,3).Select(k=>Initial(Atoms[i],k)).ToArray())).ToArray();
   for(int i=0;i<6;i++)for(int j=0;j<i;j++)
    if(Math.Abs(Length(Sub(coords[i],coords[j]))-Length(Sub(template[i],template[j])))>.0002)return false;
  }
  Notices.Add("AFIX 66/65 "+Atoms[rg.Pivot].Name+": "+rg.Atoms.Count/6+" ideal rings verified; one shared rigid rotation.");
  return true;
 }
 void PreparePreParameterAfix(){
  // 1. Validate rigid groups & fit any fragment templates
  foreach(RigidGroup rg in RigidGroups){
   if(rg.Atoms.Count==0)throw Error(rg.Line,"Empty AFIX "+rg.Code+" rigid group");
   if(MultiRingContinuation(rg))continue;
   if(rg.Code==66&&rg.Atoms.Count==1&&rg.Pivot==rg.Atoms[0]&&Atoms[rg.Pivot].IsRigidPivot&&
      !IsHydrogen(rg.Pivot)&&rg.Distance==0&&Enumerable.Range(0,3).Any(j=>Initial(Atoms[rg.Pivot],j)!=0)){
    Notices.Add("WARNING: AFIX 66 "+Atoms[rg.Pivot].Name+": single pivot only, no ring constraints or independent rotations. Check AFIX 65 continuation.");
    continue;
   }
   if(IsFragmentM(rg.M))FitFragmentToAtoms(rg.M,rg.Distance,rg.Atoms,rg.Line);
   else if(IsLocalAfixM(rg.M))IdealizeInitialLocalGroup(rg.M,rg.N,rg.IdealizeParent,rg.Distance,rg.Atoms,rg.Line);
   else if(rg.Code==6&&rg.Atoms.Count==1&&rg.Pivot==rg.Atoms[0]&&Atoms[rg.Pivot].IsRigidPivot)
    Notices.Add("WARNING: AFIX 6 "+Atoms[rg.Pivot].Name+": one pivot only. Translational parameters retained, no independent rotations.");
   else if(rg.Atoms.Count<2)throw Error(rg.Line,"Rigid group AFIX "+rg.Code+" requires at least 2 atoms");
  }
  // 2. Validate and apply one-shot AFIX groups (n = 0, 1, 2)
  foreach(OneShotAfixGroup og in OneShotAfixGroups){
   if(og.Atoms.Count==0)throw Error(og.Line,"Empty AFIX "+og.Code+" group");
   if(IsFragmentM(og.M))FitFragmentToAtoms(og.M,og.Distance,og.Atoms,og.Line);
   else if(IsLocalAfixM(og.M))IdealizeInitialLocalGroup(og.M,og.N,og.Parent,og.Distance,og.Atoms,og.Line);
  }
  // 3. Validate and pre-fit any fragment templates used with riding/rotating n in {3,4,7,8} (e.g. AFIX 63, 67, 73, 77)
  foreach(HydrogenGroup hg in Hydrogens){
   if(hg.Atoms.Count==0)throw Error(hg.Line,"Empty AFIX "+hg.Code+" group");
   int m=hg.Code/10;
   if(IsFragmentM(m))FitFragmentToAtoms(m,hg.Distance,hg.Atoms,hg.Line);
  }
 }

 void AddRigidGroupParameters(){
  foreach(RigidGroup rg in RigidGroups){
   if(rg.Atoms.Count<2)continue;
   double[] p0=Cartesian(new[]{Initial(Atoms[rg.Pivot],0),Initial(Atoms[rg.Pivot],1),Initial(Atoms[rg.Pivot],2)});
   rg.Offsets=new double[rg.Atoms.Count][];
   rg.Offsets[0]=new[]{0.0,0.0,0.0};
   double maxLen=0;int farthest=1;
   for(int i=1;i<rg.Atoms.Count;i++){
    int ai=rg.Atoms[i];
    double[] pi=Cartesian(new[]{Initial(Atoms[ai],0),Initial(Atoms[ai],1),Initial(Atoms[ai],2)});
    rg.Offsets[i]=Sub(pi,p0);
    double len=Length(rg.Offsets[i]);
    if(len>maxLen){maxLen=len;farthest=i;}
   }
   if(maxLen<1e-6)throw Error(rg.Line,"Degenerate rigid group AFIX "+rg.Code+": coincident atoms");
   double[] e3=Unit(rg.Offsets[farthest]);
   double maxPerp=0;
   for(int i=1;i<rg.Atoms.Count;i++){
    double perp=Length(Cross(e3,rg.Offsets[i]));
    if(perp>maxPerp)maxPerp=perp;
   }
   string prefix=Atoms[rg.Pivot].Name;
   if(maxPerp<1e-5){
    // Collinear rigid group (e.g. 2-atom diatom): build local frame with e3 along axis; 2 independent rotations
    double[] refAxis=Math.Abs(e3[0])<0.8?new[]{1.0,0.0,0.0}:new[]{0.0,1.0,0.0};
    double[] e1=Unit(Cross(refAxis,e3));
    double[] e2=Cross(e3,e1);
    rg.LocalFrame=new[]{e1,e2,e3};
    for(int i=1;i<rg.Atoms.Count;i++){
     double[] v=rg.Offsets[i];
     rg.Offsets[i]=new[]{Dot(e1,v),Dot(e2,v),Dot(e3,v)};
    }
    rg.RxParameter=Parameters.Count;Parameters.Add(new Parameter(prefix+".rigid_rx(rad)",0.0));
    rg.RyParameter=Parameters.Count;Parameters.Add(new Parameter(prefix+".rigid_ry(rad)",0.0));
    rg.RzParameter=-1;
   }else{
    rg.LocalFrame=null;
    rg.RxParameter=Parameters.Count;Parameters.Add(new Parameter(prefix+".rigid_rx(rad)",0.0));
    rg.RyParameter=Parameters.Count;Parameters.Add(new Parameter(prefix+".rigid_ry(rad)",0.0));
    rg.RzParameter=Parameters.Count;Parameters.Add(new Parameter(prefix+".rigid_rz(rad)",0.0));
   }
   if(rg.N==9){
    rg.ScaleParameter=Parameters.Count;
    Parameters.Add(new Parameter(prefix+".rigid_scale",1.0));
   }
  }
 }

 static void EulerMatrixAndDerivatives(double ax,double ay,double az,out double[] r,out double[] drx,out double[] dry,out double[] drz){
  double cx=Math.Cos(ax),sx=Math.Sin(ax),cy=Math.Cos(ay),sy=Math.Sin(ay),cz=Math.Cos(az),sz=Math.Sin(az);
  // R = Rz(az) * Ry(ay) * Rx(ax)
  r=new[]{
   cz*cy, cz*sy*sx-sz*cx, cz*sy*cx+sz*sx,
   sz*cy, sz*sy*sx+cz*cx, sz*sy*cx-cz*sx,
   -sy,   cy*sx,          cy*cx
  };
  drx=new[]{
   0.0, cz*sy*cx+sz*sx, -cz*sy*sx+sz*cx,
   0.0, sz*sy*cx-cz*sx, -sz*sy*sx-cz*cx,
   0.0, cy*cx,          -cy*sx
  };
  dry=new[]{
   -cz*sy, cz*cy*sx, cz*cy*cx,
   -sz*sy, sz*cy*sx, sz*cy*cx,
   -cy,    -sy*sx,   -sy*cx
  };
  drz=new[]{
   -sz*cy, -sz*sy*sx-cz*cx, -sz*sy*cx+cz*sx,
    cz*cy,  cz*sy*sx-sz*cx,  cz*sy*cx+sz*sx,
    0.0,    0.0,             0.0
  };
 }

 static double[] ApplyMat3(double[] m,double[] v){
  return new[]{
   m[0]*v[0]+m[1]*v[1]+m[2]*v[2],
   m[3]*v[0]+m[4]*v[1]+m[5]*v[2],
   m[6]*v[0]+m[7]*v[1]+m[8]*v[2]
  };
 }

 static double[] LocalToWorld(double[][] frame,double[] v){
  if(frame==null)return v;
  double[] e1=frame[0],e2=frame[1],e3=frame[2];
  return new[]{
   e1[0]*v[0]+e2[0]*v[1]+e3[0]*v[2],
   e1[1]*v[0]+e2[1]*v[1]+e3[1]*v[2],
   e1[2]*v[0]+e2[2]*v[1]+e3[2]*v[2]
  };
 }

 void ApplyRigidGroups(double[] p){
  if(RigidGroups.Count==0)return;
  double[] o=Orthogonal();
  for(int gi=0;gi<RigidGroups.Count;gi++){
   RigidGroup rg=RigidGroups[gi];
   if(rg.Offsets==null||rg.Atoms.Count<2)continue;
   double ax=rg.RxParameter>=0?Parameters[rg.RxParameter].Value:0.0;
   double ay=rg.RyParameter>=0?Parameters[rg.RyParameter].Value:0.0;
   double az=rg.RzParameter>=0?Parameters[rg.RzParameter].Value:0.0;
   double scale=rg.ScaleParameter>=0?Parameters[rg.ScaleParameter].Value:1.0;
   double[] rot,drx,dry,drz;
   EulerMatrixAndDerivatives(ax,ay,az,out rot,out drx,out dry,out drz);
   int po=rg.Pivot*10;
   for(int i=1;i<rg.Atoms.Count;i++){
    double[] w=LocalToWorld(rg.LocalFrame,ApplyMat3(rot,rg.Offsets[i]));
    double wx=scale*w[0],wy=scale*w[1],wz=scale*w[2];
    double fz=wz/o[5],fy=(wy-o[4]*fz)/o[3],fx=(wx-o[1]*fy-o[2]*fz)/o[0];
    int ao=rg.Atoms[i]*10;
    p[ao]=p[po]+fx;p[ao+1]=p[po+1]+fy;p[ao+2]=p[po+2]+fz;
   }
  }
 }

 void AddRigidGroupDependencies(Dictionary<int,double>[] slots){
  if(RigidGroups.Count==0)return;
  for(int gi=0;gi<RigidGroups.Count;gi++){
   RigidGroup rg=RigidGroups[gi];
   if(rg.Offsets==null||rg.Atoms.Count<2)continue;
   double ax=rg.RxParameter>=0?Parameters[rg.RxParameter].Value:0.0;
   double ay=rg.RyParameter>=0?Parameters[rg.RyParameter].Value:0.0;
   double az=rg.RzParameter>=0?Parameters[rg.RzParameter].Value:0.0;
   double scale=rg.ScaleParameter>=0?Parameters[rg.ScaleParameter].Value:1.0;
   double[] rot,drx,dry,drz;
   EulerMatrixAndDerivatives(ax,ay,az,out rot,out drx,out dry,out drz);
   for(int i=1;i<rg.Atoms.Count;i++){
    int ai=rg.Atoms[i];
    double[] d0=rg.Offsets[i];
    double[] fRx=rg.RxParameter>=0?Fractional(Mul(LocalToWorld(rg.LocalFrame,ApplyMat3(drx,d0)),scale)):null;
    double[] fRy=rg.RyParameter>=0?Fractional(Mul(LocalToWorld(rg.LocalFrame,ApplyMat3(dry,d0)),scale)):null;
    double[] fRz=rg.RzParameter>=0?Fractional(Mul(LocalToWorld(rg.LocalFrame,ApplyMat3(drz,d0)),scale)):null;
    double[] fSc=rg.ScaleParameter>=0?Fractional(LocalToWorld(rg.LocalFrame,ApplyMat3(rot,d0))):null;
    for(int j=0;j<3;j++){
     var dict=new Dictionary<int,double>(slots[rg.Pivot*10+j]);
     if(rg.RxParameter>=0&&fRx[j]!=0)dict[rg.RxParameter]=fRx[j];
     if(rg.RyParameter>=0&&fRy[j]!=0)dict[rg.RyParameter]=fRy[j];
     if(rg.RzParameter>=0&&fRz[j]!=0)dict[rg.RzParameter]=fRz[j];
     if(rg.ScaleParameter>=0&&fSc[j]!=0)dict[rg.ScaleParameter]=fSc[j];
     slots[ai*10+j]=dict;
    }
   }
  }
 }
}
}
