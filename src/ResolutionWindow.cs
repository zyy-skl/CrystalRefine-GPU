using System;

namespace XtalRefine {
public sealed partial class Model {
 // A SHEL or OMIT angular boundary is a selection decision, independent of the FP64
 // reciprocal metric used for structure factors, scattering and maps.
 // The ordering and rounding below reproduce measured LIST 6 decisions
 // on synthetic shells. Algebraic reassociation changes tied indices.
 sealed class ResolutionWindow {
  readonly double high,low,angularS2,braggS2;
  readonly float angle2;
  readonly float lo2,hi2,hh,kk,ll,hk,hl,kl;
  readonly bool valid;
  // A narrow relative window selects the comparison precision. This
  // does not add a tolerance to the cutoff itself. Outside it all
  // decisions use the physical double-precision metric.
  readonly double edge;
  static float Square(float v){return v*v;}
  static float Input(double value){
   if(value==0||double.IsInfinity(value))return (float)value;
   // Accumulate fractional digits in binary32. A direct cast can change
   // the wavelength by one ulp. The parsed model itself stays unchanged.
   string s=value.ToString("0.####################",CI);
   int dot=s.IndexOf('.');
   float x=(float)Math.Truncate(value),power=1;
   if(dot>=0)for(int i=dot+1;i<s.Length;i++){
    power*=0.1f;
    x+=(s[i]-'0')*power;
   }
   return x;
  }
  static float Radians(double angle){
   return Input(angle)*0.0174533f;
  }
  internal ResolutionWindow(Model m){
   low=m.LowResolution;high=m.HighResolution;
   edge=8e-6;
   braggS2=1.0/(m.Cell[0]*m.Cell[0]);
   angularS2=m.AngleBoundS2();
   // OMIT uses half of the supplied scattering angle in degrees.
   angle2=4*Square((float)Math.Sin(Input(m.OmitTwoTheta)*(float)(Math.PI/360)));
   float w=Input(m.Cell[0]),a=Input(m.Cell[1]),b=Input(m.Cell[2]),c=Input(m.Cell[3]);
   float alpha=Radians(m.Cell[4]),beta=Radians(m.Cell[5]),gamma=Radians(m.Cell[6]);
   float ca=(float)Math.Cos(alpha),cb=(float)Math.Cos(beta),cg=(float)Math.Cos(gamma);
   float sb=(float)Math.Sin(beta),sg=(float)Math.Sin(gamma);
   float caStar=(cb*cg-ca)/(sb*sg);
   if(!(Math.Abs(caStar)<1))return;
   float saStar=(float)Math.Sqrt(1-caStar*caStar);
   // For an oblique cell the reciprocal metric is more sensitive
   // to the last digit of the input angles. Scale the screening band
   // by the inverse squared normalized cell volume, capped at 100 ppm.
   edge=Math.Min(1e-4,edge/Square(sg*sb*saStar));
   // Product of the three diagonal entries of the orthogonalization
   // matrix. Form cofactors before applying the wavelength scale.
   float volume=a*(b*sg)*(c*saStar*sb),abc=a*b*c,vol2=abc*abc;
   float scale=Square(w/volume);
   float bc=abc*ca/a,ac=abc*cb/b,ab=abc*cg/c;
   hh=(vol2/(a*a)-bc*bc)*scale;
   kk=(vol2/(b*b)-ac*ac)*scale;
   ll=(vol2/(c*c)-ab*ab)*scale;
   hk=2*(bc*ac*scale-c*c*scale*ab);
   hl=2*(bc*ab*scale-b*b*scale*ac);
   kl=2*(ac*ab*scale-a*a*scale*bc);
   lo2=Square(w/Input(low));
   hi2=high==0?float.PositiveInfinity:Square(w/Input(high));
   valid=hh>0&&kk>0&&ll>0&&!float.IsInfinity(hh+kk+ll)&&lo2<=hi2;
  }
  float ScaledNorm(int h,int k,int l){
   float x=h*(h*hh+k*hk+l*hl),y=k*(k*kk+l*kl),z=l*(l*ll);
   return (z+y)+x;
  }
  internal bool ExcludesAngle(int h,int k,int l,double s2){
   // Preserve the physical bound independently of rounded cutoffs.
   if(s2>braggS2+1e-12||s2>angularS2*(1+2*edge))return true;
   if(s2<angularS2*(1-2*edge))return false;
   if(!valid)return s2>angularS2;
   float v=ScaledNorm(h,k,l);
   return v>0&&!float.IsInfinity(v)?v>angle2:s2>angularS2;
  }
  internal bool Excludes(int h,int k,int l,double d){
   if(d<high*(1-edge)||d>low*(1+edge))return true;
   if(d>high*(1+edge)&&d<low*(1-edge))return false;
   if(!valid)return d<high||d>low;
   float v=ScaledNorm(h,k,l);
   if(!(v>0)||float.IsInfinity(v))return d<high||d>low;
   return v<lo2||v>hi2;
  }
 }
}
}
