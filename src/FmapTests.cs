using System;
using System.IO;
using System.Linq;
using System.Text;
namespace XtalRefine {
public static class FmapTests {
 static void Check(bool value,string text){if(!value)throw new Exception("FMAP test failed: "+text);Console.WriteLine("PASS FMAP: "+text);}
 static Model Read(string directory,string name,string instruction){string stem=Path.Combine(directory,name);File.WriteAllText(stem+".ins","TITL Synthetic FMAP compatibility test\nCELL .71073 3 3 3 90 90 90\nZERR 1 0 0 0 0 0 0\nLATT -1\nSFAC C O\nDISP C .003 .002 0\nDISP O .01 .006 0\nUNIT 1 1\nFVAR 1\nWGHT 0 0\nMERG 0\nL.S. 0\n"+instruction+"\nC1 1 .137 .257 .391 11 .024\nO2 2 .371 .453 .713 11 .028\nHKLF 4\nEND\n");var b=new StringBuilder();for(int h=-2;h<=2;h++)for(int k=-2;k<=2;k++)for(int l=-2;l<=2;l++)if(h!=0||k!=0||l!=0)b.AppendLine(h+" "+k+" "+l+" 100 2");b.AppendLine("0 0 0 0 0");File.WriteAllText(stem+".hkl",b.ToString());return Model.Read(stem+".ins",stem+".hkl",0,false);}
 // Five nonzero harmonics, all real. Along x the grid winner is x=0,
 // but after continuous refinement the +/-1/6 pair wins. The analogous
 // inversion occurs for the hole (1/4 to about 5/12). Test both polarities.
 static void CheckPeakRanking(string directory){
  string stem=Path.Combine(directory,"peak-rank");
  File.WriteAllText(stem+".ins","TITL Synthetic off-grid extrema\nCELL .71073 3 3 3 90 90 90\nZERR 1 0 0 0 0 0 0\nLATT 1\nSFAC Zn\nDISP Zn 0 0 0\nUNIT 1\nFVAR 1\nWGHT 0 0\nMERG 2\nL.S. 0\nFMAP 2\nZn1 1 10 10 10 10.5 10.02\nHKLF 4\nEND\n");
  var lines=new StringBuilder();
  for(int h=1;h<=6;h++)lines.AppendLine(h+" 0 0 100 2");
  lines.AppendLine("0 1 0 100 2\n0 0 1 100 2\n0 0 0 0 0");
  File.WriteAllText(stem+".hkl",lines.ToString());
  Model m=Model.Read(stem+".ins",stem+".hkl",0,false);
  Eval e=Calculation.Cpu(m,false);
  foreach(int sign in new[]{1,-1}){
   for(int i=0;i<m.Reflections.Count;i++){
    Reflection r=m.Reflections[i];
    double amplitude=r.K!=0?.2:r.L!=0?.1:Math.Abs(r.H)==6?1:Math.Abs(r.H)==3?-.015:Math.Abs(r.H)==1?.02:0;
    r.Sigma=.01*e.Intensity[i];
    double fo=Math.Sqrt(e.Intensity[i])+sign*amplitude*(1+4*.01*.01);
    r.Observed=fo*fo;
   }
   m.SignedDifferencePeaks=false;
   FourierMap reference=FourierMap.Compute(m,e,0);
   double high=2*(1.02500414984+.3)/27,low=-2*(1.01733751091+.3)/27;
   Check(reference.Peaks.Count==0&&Math.Abs(reference.Maximum-(sign>0?high:-low))<1e-9&&
    Math.Abs(reference.Minimum-(sign>0?low:-high))<1e-9,"both off-grid global extrema with no Q list");
   Check(reference.Maximum>reference.Density.Max()+.001&&reference.Minimum<reference.Density.Min()-.001,
    "both global winners improve upon the strongest grid samples");
   foreach(bool signed in new[]{false,true}){
    m.SignedDifferencePeaks=signed;
    var all=FourierMap.Compute(m,e,100);
    Check(all.Peaks.Count==(signed?7:(sign>0?4:3)),"unique inversion orbits for the requested signs");
    Check(signed||all.Peaks.All(p=>p.Height>0),"FMAP 2 reports only positive maxima");
    Check(Math.Abs(all.Peaks[0].Height-(signed&&sign<0?all.Minimum:all.Maximum))<1e-12,
     "first Q follows the refined ordering, including a dominant hole in FMAP -2");
    for(int i=0;i<all.Peaks.Count;i++){
     DensityPeak p=all.Peaks[i];
     if(p.Height>all.Maximum||p.Height<all.Minimum||Math.Abs(all.At(p.X,p.Y,p.Z)-p.Height)>1e-10||
        (i>0&&Math.Abs(p.Height)>Math.Abs(all.Peaks[i-1].Height)))throw new Exception("Incorrect Q ranking or density");
    }
    foreach(int n in new[]{0,1,2,20,100}){
     FourierMap map=n==100?all:FourierMap.Compute(m,e,n);
     if(map.Maximum!=reference.Maximum||map.Minimum!=reference.Minimum||map.Rms!=reference.Rms||
        !map.Peaks.Select(p=>p.Height).SequenceEqual(all.Peaks.Take(n).Select(p=>p.Height)))
      throw new Exception("FMAP extrema or Q ordering changed with requested list length");
    }
    Check(true,"Q list prefixes and extrema independent of length for "+(signed?"FMAP -2":"FMAP 2"));
   }
  }
  // The same FP64 scanner handles GPU overflow. More than 65,536 candidates
  // include boundary points on both sublattices of this periodic test grid.
  var probe=new FourierMap{Nx=64,Ny=64,Nz=128};
  var grid=new double[64*64*128];
  for(int z=0;z<128;z++)for(int y=z%2;y<64;y+=2)for(int x=z%2;x<64;x+=2)
   grid[(z*64+y)*64+x]=z%2==0?1:-1;
  var candidates=probe.GridExtrema(grid);
  Check(candidates.Count==131072&&candidates.Count(p=>p.Height>0)==65536,
   "uncapped FP64 fallback scans all signed periodic extrema");
 }
 public static int Run(string directory){Directory.CreateDirectory(directory);CheckPeakRanking(directory);Model baseline=Read(directory,"automatic","FMAP 2");Eval e=Calculation.Cpu(baseline,false);FourierMap basic=FourierMap.Compute(baseline,e,0);Check(basic.Nx==32&&basic.Ny==32&&basic.Nz==32,"automatic resolution grid");
  foreach(int request in new[]{53,103}){Model m=Read(directory,"olex"+request,"fmap 2 "+request);FourierMap map=FourierMap.Compute(m,Calculation.Cpu(m,false),0);int expected=request==53?64:128;Check(map.Nx==expected&&map.Ny==expected&&map.Nz==expected,"Olex2 shorthand "+request+" changes the actual full-cell FFT grid");Check(Math.Abs(map.At(.173,.291,.637)-basic.At(.173,.291,.637))<1e-12&&Math.Abs(map.Rms-basic.Rms)<1e-10,"shorthand keeps Fourier coefficients and absolute density scale");m.WriteRes(Path.Combine(directory,"roundtrip"+request+".res"),new Stats());Model rt=Model.Read(Path.Combine(directory,"roundtrip"+request+".res"),m.Hkl,0,false);Check(rt.MapMinimum.SequenceEqual(m.MapMinimum)&&rt.Parameters.Count==m.Parameters.Count,"FMAP fields and independent parameters survive RES reload");if(request==53){string stem=Path.Combine(directory,"shorthand-map");map.Write(stem,m);using(var reader=new BinaryReader(File.OpenRead(stem+".ccp4"))){Check(reader.ReadInt32()==64&&reader.ReadInt32()==64&&reader.ReadInt32()==64,"CCP4 header reports the requested grid");}}}
  Model signed=Read(directory,"signed","FMAP -2");FourierMap neg=FourierMap.Compute(signed,Calculation.Cpu(signed,false),20);
  Check(signed.SignedDifferencePeaks&&neg.Peaks.Any(p=>p.Height<0)&&neg.Peaks.Any(p=>p.Height>0),"signed positive and negative extrema");
  Model axis=Read(directory,"axis","FMAP 2 1 129");FourierMap axisMap=FourierMap.Compute(axis,Calculation.Cpu(axis,false),0);Check(axisMap.Nx==256&&axisMap.Ny==32&&axisMap.Nz==32,"explicit axis/layers affect the selected full-cell axis");
  Check(Read(directory,"layers","FMAP 2 3").MapMinimum.SequenceEqual(new[]{0,0,53}),"explicit axis uses default53 layers");Check(Read(directory,"auto-layers","FMAP 2 0 65").MapMinimum.SequenceEqual(new[]{65,65,65}),"automatic axis with explicit layers conservatively samples all axes");
  foreach(string bad in new[]{"FMAP 3","FMAP -3","FMAP 2 -1","FMAP 2 1 0","FMAP 2 53 99","FMAP 2 1 4 5","FMAP 2 4097"}){bool rejected=false;try{Read(directory,"invalid",bad);}catch(Exception ex){rejected=ex.Message.Contains("INS line");}Check(rejected,"explicit rejection: "+bad);}
  Model huge=Read(directory,"huge","FMAP 2 4096");bool limited=false;try{FourierMap.Compute(huge,Calculation.Cpu(huge,false),0);}catch(Exception ex){limited=ex.Message.Contains("16 million");}Check(limited,"oversized FFT fails explicitly before allocating the grid");File.WriteAllText(Path.Combine(directory,"fmap-validation.txt"),"PASS: off-grid positive and negative extrema, Q ordering and symmetry, signed overflow scan, actual Olex2 shorthand grids53/103, explicit axis/layers, Fo-Fc coefficients and absolute scale, CCP4 dimensions, RES, strict code/field rejection, and preallocation memory limit. Full-cell FFT sampling is documented; SHELXL unique-volume grid is not emulated.\n");return 0;
 }
}
}
