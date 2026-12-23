using System;
namespace XtalRefine {
public sealed partial class Model {
 public int[] MapMinimum=new int[3];
 void ReadFmap(string[] t,int line){
  SignedDifferencePeaks=t.Length>=2&&Number(t[1])==-2;
  if(t.Length>4||(t.Length>1&&Math.Abs(Number(t[1]))!=2))throw Error(line,"Supported map: FMAP 2 [axis [nl]], or Olex2 FMAP 2 N shorthand; other map codes are not implemented");
  MapMinimum=new int[3];
  if(t.Length<=2)return;
  int axis=Integer(t[2]);
  if((t.Length==3||(t.Length==4&&Integer(t[3])==axis))&&axis>=4){
   if(axis>4096)throw Error(line,"FMAP minimum grid count must be 4..4096");
   for(int j=0;j<3;j++)MapMinimum[j]=axis;
   return;
  }
  if(axis<0||axis>3)throw Error(line,"FMAP axis must be 0 (automatic), 1, 2 or 3; Olex2 grid shorthand accepts one count only");
  int count=t.Length==4?Integer(t[3]):53;
  if(count<4||count>4096)throw Error(line,"FMAP layer count must be 4..4096");
  if(axis>0)MapMinimum[axis-1]=count;
  else if(t.Length==4)for(int j=0;j<3;j++)MapMinimum[j]=count;
 }
}
}
