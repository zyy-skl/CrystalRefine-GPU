using System;
using System.Linq;
using System.Collections.Generic;
namespace XtalRefine {
public sealed partial class Model {
 // SHELX/Olex2 require a complete primitive SYMM list, not only generators.
 // Remove exactly the operations generated automatically by the written LATT.
 public List<SymOp> InstructionOperators(){
  int lattice=int.Parse(Records.Last(r=>Key(Tokens(r.Text))=="LATT").Text.Split((char[])null,StringSplitOptions.RemoveEmptyEntries)[1]);
  var generators=new List<SymOp>();int[][] translations;
  switch(Math.Abs(lattice)){
   case 2:translations=new[]{new[]{12,12,12}};break;
   case 3:translations=new[]{new[]{16,8,8},new[]{8,16,16}};break;
   case 4:translations=new[]{new[]{0,12,12},new[]{12,0,12}};break;
   case 5:translations=new[]{new[]{0,12,12}};break;
   case 6:translations=new[]{new[]{12,0,12}};break;
   case 7:translations=new[]{new[]{12,12,0}};break;
   default:translations=new int[0][];break;
  }
  foreach(int[] t in translations)generators.Add(new SymOp(new[]{1,1,1},t));
  if(lattice>0)generators.Add(new SymOp(new[]{-1,-1,-1},new int[3]));
  var automatic=new List<SymOp>{SymOp.Identity};var keys=new HashSet<string>{SymOp.Identity.Key};
  for(int i=0;i<automatic.Count;i++)foreach(var g in generators){SymOp op=automatic[i].Compose(g);if(keys.Add(op.Key))automatic.Add(op);}
  var covered=new HashSet<string>(keys);var result=new List<SymOp>();
  foreach(var op in Symmetry)if(!covered.Contains(op.Key)){result.Add(op);foreach(var a in automatic)covered.Add(a.Compose(op).Key);}
  if(covered.Count!=Symmetry.Count)throw new Exception("Cannot form a complete SYMM/LATT representation");
  return result;
 }
}
}
