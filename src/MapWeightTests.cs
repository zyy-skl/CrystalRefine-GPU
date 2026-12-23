using System;
using System.IO;
using System.Linq;
using System.Text;
namespace XtalRefine {
public static class MapWeightTests {
 static void Check(bool v,string text){if(!v)throw new Exception("Map weight test: "+text);Console.WriteLine("PASS MAP: "+text);}
 public static int Run(string directory){Directory.CreateDirectory(directory);
  Check(FourierMap.NoiseWeight(100,25)==.8&&FourierMap.NoiseWeight(100,50)==.5&&FourierMap.NoiseWeight(100,100)==.2,"analytical noise attenuation at three signal/noise ratios");
  Check(FourierMap.NoiseWeight(0,1)==0&&FourierMap.NoiseWeight(1,0)==1&&FourierMap.NoiseWeight(1e-300,1e300)==0&&FourierMap.NoiseWeight(1e300,1e-300)==1,"zero and extreme inputs remain finite");
  string stem=Path.Combine(directory,"single-harmonic");
  File.WriteAllText(stem+".ins","TITL Synthetic Fourier noise test\nCELL .71073 3 3 3 90 90 90\nZERR 1 0 0 0 0 0 0\nLATT -1\nSFAC Zn\nDISP Zn 0 0 0\nUNIT 1\nFVAR 1\nWGHT 0 0\nMERG 2\nL.S. 0\nFMAP 2\nZn1 1 10 10 10 11 10.02\nHKLF 4\nEND\n");
  var b=new StringBuilder();for(int h=1;h<=20;h++)b.AppendLine(h+" 0 0 100 2");b.AppendLine("0 0 0 0 0");File.WriteAllText(stem+".hkl",b.ToString());
  Model m=Model.Read(stem+".ins",stem+".hkl",0,false);Eval e=Calculation.Cpu(m,false);
  foreach(var r in m.Reflections){int i=m.Reflections.IndexOf(r);r.Observed=e.Intensity[i];r.Sigma=Math.Max(1e-8,e.Intensity[i]*.01);}
  m.Reflections[0].Observed=e.Intensity[0]*4;m.Reflections[0].Sigma=e.Intensity[0]*.5;
  FourierMap map=FourierMap.Compute(m,e,3);double amplitude=Math.Sqrt(e.Intensity[0]);
  Check(Math.Abs(map.At(0,.27,.39)-amplitude/27)<1e-10&&Math.Abs(map.At(.5,.27,.39)+amplitude/27)<1e-10,"single-harmonic peak and hole equal independent analytical half-weight amplitudes");
  Check(Math.Abs(map.Maximum-amplitude/27)<1e-10&&Math.Abs(map.Minimum+amplitude/27)<1e-10&&Math.Abs(map.Rms-amplitude/(27*Math.Sqrt(2)))<1e-10,"maximum, minimum and full-grid RMS share the attenuated coefficients");
  Check(Math.Abs(map.Coefficients.Sum(c=>2*(c[3]*c[3]+c[4]*c[4]))/(27*27)-map.Rms*map.Rms)<1e-12,"Parseval equality independently checks Fourier normalization and RMS");
  map.WriteFcf(stem+".fcf",m);string row=File.ReadAllLines(stem+".fcf").First(s=>s.StartsWith("1 0 0 "));double[] values=row.Split(' ').Select(s=>double.Parse(s,Model.CI)).ToArray();
  Check(Math.Abs(values[3]-m.Reflections[0].Observed)<1e-9&&Math.Abs(values[4]-m.Reflections[0].Sigma)<1e-9,"LIST6 keeps physical Fo-squared and sigma, preventing a second attenuation in Olex2");
  foreach(var r in m.Reflections){r.Observed*=9;r.Sigma*=9;}m.Parameters[0].Value*=3;for(int i=0;i<e.Intensity.Length;i++)e.Intensity[i]*=9;
  m.WeightA=5;m.WeightB=100;FourierMap scaled=FourierMap.Compute(m,e,0);
  Check(Math.Abs(scaled.Maximum-map.Maximum)<1e-10&&Math.Abs(scaled.Minimum-map.Minimum)<1e-10&&Math.Abs(scaled.Rms-map.Rms)<1e-10,"arbitrary observed-intensity scale and least-squares WGHT leave the map unchanged");
  return 0;
 }
}
}
