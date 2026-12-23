// Compile against XtalRefine.exe and place this executable next to it.
// Pass tests/data/origin_afix1/m.hkl and an empty scratch directory.
using System;
using System.IO;
using System.Linq;
using XtalRefine;

class PlanarAfix17Probe {
 static double Height(Model model) {
  double[] p=model.Packed();
  return model.Cell[3]*(p[4*10+2]-p[3*10+2]);
 }
 static void Main(string[] args){
  if(args.Length!=2)throw new ArgumentException("Expected reference HKL path and scratch directory");
  Directory.CreateDirectory(args[1]);
  string path=Path.Combine(args[1],"afix17.ins");
  if(File.Exists(path))throw new IOException("Scratch file already exists");
  File.WriteAllText(path,@"TITL AFIX 13 near-planar continuity
CELL 0.71073 10 10 10 90 90 90
ZERR 1 0.001 0.001 0.001 0 0 0
LATT -1
SFAC C H
UNIT 4 1
L.S. 0
FVAR 1
AFIX 1
C1 1 .65 .5 .5 11 .02
AFIX 0
C2 1 .425 .6299038 .5 11 .02
C3 1 .425 .3700962 .5 11 .02
C4 1 .5 .5 .4999 11 .02
AFIX 13
H4 2 .5 .5 .4 11 -1.2
AFIX 0
HKLF 4
END
");
  var model=Model.Read(path,args[0],0,false);
  var z=model.Parameters.Single(k=>k.Name=="C4.2");
  double h0=Height(model);
  z.Value=.5001;
  model.ReidealizeHydrogens();
  double h1=Height(model);
  z.Value=.54;
  model.ReidealizeHydrogens();
  double h2=Height(model);
  Console.WriteLine("AFIX 13 signed heights (A): {0:G6}, {1:G6}, {2:G6}",h0,h1,h2);
  if(!(h0<-.85 && Math.Abs(h1-h0)<1e-8 && h2>.85))throw new Exception("Hydrogen side changed near the plane or stayed fixed far from it");
 }
}
