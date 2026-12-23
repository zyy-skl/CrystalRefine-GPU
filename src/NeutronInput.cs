using System;
using System.Collections.Generic;
using System.Linq;

namespace XtalRefine {
public sealed partial class Model {
 internal bool NeutronProbe;
 // Bound coherent scattering lengths (fm), natural isotope composition.
 // Neutron News 3(3), 29-37 (1992), tabulated by NIST Center for Neutron Research.
 // https://www.ncnr.nist.gov/resources/n-lengths/list.html
 static double NaturalNeutronLength(string symbol){
  switch(symbol.ToUpperInvariant()){
   case "C":return 6.6460;
   case "H":return -3.7390;
   case "N":return 9.36;
   case "O":return 5.803;
   default:throw new Exception("NEUT short SFAC supports natural C, H, N, O only. Supply explicit scattering lengths for other species.");
  }
 }
 void ConfigureNeutrons(List<string[]> disp,bool normal){
  if(normal||HasAbIn||SwatRequested||ExtinctionRequested||IsHklf5||TwinExplicit||BasfInitialValues.Count>0)
   throw new Exception("NEUT requires HKLF 4 without anomalous override, ABIN, SWAT, EXTI or twinning");
  if(Atoms.Any(a=>a.HasConstrainedXyz||a.UParent>=0||a.AfixFixedSofU)||Hydrogens.Count!=0||RigidGroups.Count!=0)
   throw new Exception("NEUT requires independently specified H/D geometry and displacement parameters; AFIX and riding atoms are unsupported");
  if(Elements.Any(e=>e.SfacAlias!=null)||Elements.Select(e=>e.Name.ToUpperInvariant()).Distinct().Count()!=Elements.Count)
   throw new Exception("NEUT requires unique unaliased SFAC labels");
  if(disp.Any(d=>d.Length!=5))throw new Exception("NEUT DISP needs explicit fp, fpp and atomic mu; X-ray attenuation is never substituted");
  foreach(Element e in Elements){
   int count=disp.Count(d=>d[1].Equals(e.Name,StringComparison.OrdinalIgnoreCase));
   if(e.ExplicitFactor){
    if(count!=0||e.A.Any(v=>v!=0)||e.B.Any(v=>v!=0)||e.C==0)
     throw new Exception("NEUT explicit SFAC requires a nonzero constant scattering length, zero Gaussian parameters and no overriding DISP");
    e.DispersionSource="Nuclear scattering length in fm, explicit constant SFAC from input";
   }else{
    if(count!=1)throw new Exception("NEUT short SFAC requires one complete DISP per element including atomic mu");
    // Never modify a cached X-ray coefficient array.
    e.A=new double[4];e.B=new double[4];e.C=NaturalNeutronLength(e.Name);
    e.DispersionSource="Bound coherent nuclear scattering length in fm, NIST NCNR (Neutron News 3(3), 1992), supplied DISP";
   }
  }
  Notices.Add("NEUT: nuclear scattering lengths in fm. Verify isotope composition, input corrections and atomic mu. No X-ray factors or tabulated attenuation used.");
  if(disp.Count!=0)Notices.Add("WARNING: NEUT plus DISP. Explicit real and imaginary corrections and atomic mu retained. Verify that supplied corrections are appropriate for the neutron experiment.");
 }
}
}
