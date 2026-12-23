using System;
using System.Linq;
using System.Threading.Tasks;
namespace XtalRefine {
public sealed partial class Model {
 internal int SwatIndex=-1;
 internal bool SwatRequested;
 double swatG,swatU;
 internal void ReadSwat(string[] t,int line) {
  if(SwatRequested||t.Length!=3)throw Error(line,"Use one SWAT g U with explicit starting values");
  swatG=Number(t[1]);swatU=Number(t[2]);SwatRequested=true;
  if(swatG<0||swatG>=1||swatU<0)throw Error(line,"SWAT requires 0 <= g < 1 and U >= 0");
  Notices.Add("SWAT: Babinet diffuse solvent, g and U variable, low-angle plateau at d = 6.5 A. Inspect the OSF/g/U correlation.");
 }
 internal void AddSwat(){
  if(!SwatRequested)return;
  if(ExtinctionRequested||IsHklf5||InversionTwinRequested||IsMultiDomainTwin)
   throw new Exception("SWAT + EXTI or twinning is unsupported");
  if(HasAbIn)Notices.Add("WARNING: SWAT applied to the total structure factor including ABIN. Review possible solvent double counting and OSF / SWAT correlation.");
  SwatIndex=Parameters.Count;Parameters.Add(new Parameter("SWAT_g",swatG));Parameters.Add(new Parameter("SWAT_U",swatU));
 }
 internal string SwatLine(){return "SWAT "+Parameters[SwatIndex].Value.ToString("G16",CI)+" "+Parameters[SwatIndex+1].Value.ToString("G16",CI);}
 internal Eval Swat(Eval e,double[] multipliers=null,double[] logDerivatives=null){
  if(SwatIndex<0)return e;
  int n=Parameters.Count,p=SwatIndex;
  double g=Parameters[p].Value,u=Parameters[p+1].Value;
  for(int r=0;r<Reflections.Count;r++){
   double q=8.0*Math.PI*Math.PI*Math.Max(1.0/169.0,Reflections[r].S2);
   double v=Math.Exp(-q*u),amp=1.0-g*v,m=amp*amp;
   double orig=e.Intensity[r],dg=-2.0*orig*v*amp,du=-q*g*dg;
   if(multipliers!=null){multipliers[r]=m;logDerivatives[r]=dg/m;logDerivatives[r+Reflections.Count]=du/m;}
   if(e.Jacobian!=null){
    int off=r*n;
    for(int k=0;k<n;k++)e.Jacobian[off+k]*=m;
    e.Jacobian[off+p]=dg;e.Jacobian[off+p+1]=du;
   }
   e.Intensity[r]=orig*m;e.Real[r]*=amp;e.Imag[r]*=amp;
  }
  return e;
 }
}
}
