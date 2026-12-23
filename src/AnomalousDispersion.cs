using System;
using System.IO;
using System.Collections.Generic;

namespace XtalRefine {
public static class AnomalousDispersion {
 const double EvAngstrom=12398.419843320026;
 struct Pair { public double Fp,Fpp; }
 sealed class GridEntry {
  public readonly List<double> Energy=new List<double>(64);
  public readonly List<double> Fp=new List<double>(64);
  public readonly List<double> Fpp=new List<double>(64);
 }
 static readonly Tuple<string,double>[] CharacteristicAnodes=new[]{
  Tuple.Create(@"InK\a",0.51359),
  Tuple.Create(@"AgK\a",0.560865),
  Tuple.Create(@"MoK\a",0.71073),
  Tuple.Create(@"GaK\a",1.34139),
  Tuple.Create(@"CuK\a",1.54181)
 };
 static readonly double[] AnodeTabulatedWavelengths=new[]{0.51359,0.56086,0.71073,1.34139,1.54178};
 static readonly string[] AnodeCodes=new[]{@"InK\a",@"AgK\a",@"MoK\a",@"GaK\a",@"CuK\a"};
 static readonly object gate=new object();
 static Dictionary<string,Dictionary<string,Pair>> anodeTable;
 static Dictionary<string,GridEntry> gridTable;

 static void EnsureLoaded(){
  lock(gate){
   if(anodeTable!=null&&gridTable!=null)return;
   string csvPath=Path.Combine(AppDomain.CurrentDomain.BaseDirectory,"anomalous_dispersion.csv");
   if(!File.Exists(csvPath))throw new Exception("Missing anomalous_dispersion.csv in "+AppDomain.CurrentDomain.BaseDirectory);
   var anodes=new Dictionary<string,Dictionary<string,Pair>>(StringComparer.OrdinalIgnoreCase);
   var grids=new Dictionary<string,GridEntry>(StringComparer.OrdinalIgnoreCase);
   foreach(string raw in File.ReadLines(csvPath)){
    if(string.IsNullOrWhiteSpace(raw)||raw[0]=='#')continue;
    string[] f=raw.Split(',');
    if(f[0]=="ANODE"){
     if(f.Length!=6)throw new Exception("Invalid ANODE row in anomalous_dispersion.csv");
     Dictionary<string,Pair> bySym;
     if(!anodes.TryGetValue(f[1],out bySym)){bySym=new Dictionary<string,Pair>(128,StringComparer.OrdinalIgnoreCase);anodes.Add(f[1],bySym);}
     bySym[f[3]]=new Pair{Fp=double.Parse(f[4],Model.CI),Fpp=double.Parse(f[5],Model.CI)};
    }else if(f[0]=="GRID"){
     if(f.Length!=5)throw new Exception("Invalid GRID row in anomalous_dispersion.csv");
     GridEntry g;
     if(!grids.TryGetValue(f[1],out g)){g=new GridEntry();grids.Add(f[1],g);}
     g.Energy.Add(double.Parse(f[2],Model.CI));
     g.Fp.Add(double.Parse(f[3],Model.CI));
     g.Fpp.Add(double.Parse(f[4],Model.CI));
    }
   }
   if(anodes.Count<5||grids.Count!=92)throw new Exception("Incomplete anomalous_dispersion.csv table");
   anodeTable=anodes;
   gridTable=grids;
  }
 }

 public static string CharacteristicRadiationType(double wavelength){
  if(!(wavelength>0)||double.IsNaN(wavelength)||double.IsInfinity(wavelength))return "?";
  for(int i=0;i<CharacteristicAnodes.Length;i++){
   if(Math.Abs(wavelength-CharacteristicAnodes[i].Item2)<=0.00055)return CharacteristicAnodes[i].Item1;
  }
  return "?";
 }

 public static bool TryLookup(string sfacName,double wavelength,out double fp,out double fpp,out string source){
  fp=0;fpp=0;source="";
  if(!(wavelength>0)||double.IsNaN(wavelength)||double.IsInfinity(wavelength))return false;
  EnsureLoaded();
  string symbol=Absorption.Symbol(sfacName);
  string rad=CharacteristicRadiationType(wavelength);
  if(rad!="?"){
   Dictionary<string,Pair> bySym;Pair p;
   if(anodeTable.TryGetValue(rad,out bySym)&&bySym.TryGetValue(symbol,out p)){
    fp=p.Fp;fpp=p.Fpp;
    source="International Tables Vol C Tables 4.2.6.8 and 6.1.1.4";
    return true;
   }
  }
  if(symbol.Equals("H",StringComparison.OrdinalIgnoreCase)||symbol.Equals("He",StringComparison.OrdinalIgnoreCase)){
   fp=0.0;fpp=0.0;
   source="International Tables Vol C Tables 4.2.6.8 and 6.1.1.4";
   return true;
  }
  GridEntry g;
  if(gridTable.TryGetValue(symbol,out g)){
   double energyEv=EvAngstrom/wavelength;
   int cnt=g.Energy.Count;
   if(cnt==0||energyEv<g.Energy[0]||energyEv>g.Energy[cnt-1])return false;
   int right=0;
   while(right<cnt&&g.Energy[right]<=energyEv)right++;
   if(right==cnt){
    fp=g.Fp[cnt-1];fpp=g.Fpp[cnt-1];
   }else if(right==0){
    fp=g.Fp[0];fpp=g.Fpp[0];
   }else{
    int left=right-1;
    double e0=g.Energy[left],e1=g.Energy[right];
    if(e1<=e0*(1.0+1e-12)){
     fp=g.Fp[right];fpp=g.Fpp[right];
    }else{
     double frac=Math.Log(energyEv/e0)/Math.Log(e1/e0);
     fp=g.Fp[left]+frac*(g.Fp[right]-g.Fp[left]);
     if(g.Fpp[left]>0&&g.Fpp[right]>0)fpp=Math.Exp(Math.Log(g.Fpp[left])+frac*Math.Log(g.Fpp[right]/g.Fpp[left]));
     else fpp=g.Fpp[left]+frac*(g.Fpp[right]-g.Fpp[left]);
    }
   }
   fp=Math.Round(fp,4,MidpointRounding.AwayFromZero);
   fpp=Math.Round(fpp,4,MidpointRounding.AwayFromZero);
   source="International Tables Vol C Table 6.1.1.4; Cromer-Liberman anomalous dispersion";
   return true;
  }
  if(wavelength>=AnodeTabulatedWavelengths[0]&&wavelength<=AnodeTabulatedWavelengths[AnodeTabulatedWavelengths.Length-1]){
   int k=0;
   while(k+1<AnodeTabulatedWavelengths.Length&&AnodeTabulatedWavelengths[k+1]<wavelength)k++;
   Dictionary<string,Pair> b0,b1;Pair p0,p1;
   if(anodeTable.TryGetValue(AnodeCodes[k],out b0)&&b0.TryGetValue(symbol,out p0)&&
      anodeTable.TryGetValue(AnodeCodes[k+1],out b1)&&b1.TryGetValue(symbol,out p1)){
    double w0=AnodeTabulatedWavelengths[k],w1=AnodeTabulatedWavelengths[k+1];
    double frac=(wavelength-w0)/(w1-w0);
    fp=Math.Round(p0.Fp+frac*(p1.Fp-p0.Fp),4,MidpointRounding.AwayFromZero);
    fpp=Math.Round(p0.Fpp+frac*(p1.Fpp-p0.Fpp),4,MidpointRounding.AwayFromZero);
    source="International Tables Vol C Tables 4.2.6.8 and 6.1.1.4 (interpolated)";
    return true;
   }
  }
  return false;
 }
}
}
