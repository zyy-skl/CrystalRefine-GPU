using System;

namespace XtalRefine {
public sealed partial class Model {
 // PART describes mutually exclusive atom sets, not incoherent diffraction
 // domains. Occupancy-weighted atom amplitudes still enter the same F(hkl).
 // Positive PARTs retain special-position constraints and symmetry bonds;
 // negative PARTs suppress special-position constraints and non-direct
 // symmetry/lattice-translated bonds for disorder across symmetry elements.
 public bool HasPartOccupancyOverride;
 public static bool PartNumbersCompatible(int first,int second){return first==0||second==0||first==second;}
 public bool PartsCompatible(int firstAtom,int secondAtom){return CanConnectParts(Atoms[firstAtom].Part,Atoms[secondAtom].Part);}
 public bool PartImageCompatible(int firstAtom,int secondAtom,bool isDirect){
  return PartsCompatible(firstAtom,secondAtom)&&(isDirect||(Atoms[firstAtom].Part>=0&&Atoms[secondAtom].Part>=0));
 }

 void ReadPart(string[] tokens,int line,out int part,out double? occupancy){
  part=0;occupancy=null;
  if(tokens.Length<2||tokens.Length>3||!int.TryParse(tokens[1],out part))throw Error(line,"PART needs an integer n [sof]");
  if(tokens.Length==3){occupancy=Number(tokens[2]);HasPartOccupancyOverride=true;}
 }

 void ValidatePartParents(Atom atom){
  if(atom.RidingParent>=0&&!PartNumbersCompatible(atom.Part,Atoms[atom.RidingParent].Part))throw Error(atom.Line,"Riding H and parent have mutually exclusive nonzero PART numbers");
  // A following alternative site can carry EADP to the preceding
  // parent. Check the actual Ueq source after all EADP records resolve.
 }
 void ValidatePartUeq(Atom atom){
  if(atom.UParent<0||!HydrogenSymbol(Elements[atom.Element].Name))return;
  Atom parent=Atoms[atom.UParent];
  if(PartNumbersCompatible(atom.Part,parent.Part))return;
  if(atom.RidingParent<0&&Math.Abs(parent.Raw[3])>=20&&adpSource!=null){
   int equivalent=-1;
   for(int i=0;i<Atoms.Count;i++){
    Atom other=Atoms[i];
    if(other.Part!=atom.Part||other.Element!=parent.Element||other.Raw[3]!=-parent.Raw[3]||
       adpSource[i]!=adpSource[atom.UParent])continue;
    if(equivalent>=0)throw Error(atom.Line,"Ambiguous EADP-linked parent in PART "+atom.Part);
    equivalent=i;
   }
   if(equivalent>=0){
    Notices.Add("H "+atom.Name+": Ueq of "+parent.Name+" equals "+Atoms[equivalent].Name+" in its own PART by EADP. No coordinate link.");
    return;
   }
  }
  throw Error(atom.Line,"Ueq-linked H and parent have mutually exclusive nonzero PART numbers");
 }

 static string NormalizeAfixOccupancy(string text){
  string[] tokens=Tokens(text);
  // Every atom already carries its effective SOF. A retained AFIX sof would
  // override the normalized PART atom values when the RES is read again.
  if(tokens.Length>3)tokens[3]="11";
  return string.Join(" ",tokens);
 }
}
}
