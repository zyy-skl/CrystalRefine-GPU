using System;
using System.IO;
using System.Text;
using System.Threading.Tasks;
using System.Collections.Generic;

namespace XtalRefine {
public static class FcfWriter {
 internal static void DescribeScaling(Model model){
  if(!model.HasExplicitListMultiplier||model.ListMultiplier==1.0)return;
  int code=model.ListCode;
  string factor=MultiplierText(model.ListMultiplier);
  if(code>=7&&code<=10)
   model.Notices.Add("LIST "+code+" uses native unscaled values. Requested multiplier "+factor+" is not applied in this format.");
  else if(code==1||code==2||code==5)
   model.Notices.Add("LIST "+code+" legacy output rounds amplitudes to 2 decimals, scaled by sqrt("+factor+"). The file has no multiplier field. Use LIST 4 for quantitative exchange.");
  else if(code==0||code==6)
   model.Notices.Add("LIST "+code+" scales Fo^2 AND sigma(Fo^2) by "+factor+", Fc by sqrt("+factor+"). This differs from legacy unscaled sigma output.");
  else if(code==11)
   model.Notices.Add("LIST 11 uses Fc^2 times "+factor+" as map data. Sigma 0.01 is a placeholder, not a measured uncertainty.");
  else if(code==3)
   model.Notices.Add("LIST 3 amplitudes and amplitude sigmas use sqrt("+factor+").");
 }
 static string MultiplierText(double mult){
  if(!(mult>0.0)||double.IsInfinity(mult))
   throw new Exception("LIST multiplier must be finite and positive.");
  // Preserve the historical 2.000 etc. when exact. Never advertise a rounded
  // factor: it is the denominator needed to recover the absolute scale.
  if(mult<1e10){
   string simple=mult.ToString("F3",Model.CI);
   if(double.Parse(simple,Model.CI)==mult)return simple;
  }
  return mult.ToString("R",Model.CI);
 }
 static double Scaled(double value,double mult){
  double result=value*mult;
  if(double.IsInfinity(result)||double.IsNaN(result)||(value!=0.0&&Math.Abs(result)<2.2250738585072014e-308))
   throw new Exception("LIST scaling outside the finite normal range. Choose a different multiplier.");
  return result;
 }
 static void AppendScaled(StringBuilder sb,double value,double mult){
  FastFmt.AppendG15(sb,Scaled(value,mult));
  sb.Append(' ');
 }
 static readonly double[] TrigCos24=MakeTrig(true),TrigSin24=MakeTrig(false);
 // The legacy LIST 1/2/5 files have no scale field. Keep their normal
 // rounding, but never let a field grow into an adjacent fixed column or
 // let a requested reduction erase a value visible at unit scale.
 static string LegacyAmplitude(double value,double ampMult,int width,int code){
  double scaled=Scaled(value,ampMult);
  string token=scaled.ToString("F2",Model.CI);
  if(width>0&&token.Length>width)
   throw new Exception("LIST "+code+" amplitude exceeds its fixed output width. Use a smaller multiplier or LIST 4.");
  if(ampMult<1.0&&token=="0.00"&&value.ToString("F2",Model.CI)!="0.00")
   throw new Exception("LIST "+code+" multiplier rounds a nonzero amplitude or sigma to zero. Use a larger multiplier or LIST 4.");
  return token.PadLeft(width);
 }
 // Retain precision in the common path. Some older CIF consumers accept
 // at most 80 columns. Only compact unusually long records and never emit
 // adjacent numeric fields without a separator. Extreme exponents can
 // require a standard CIF loop continuation even at 12 significant digits.
 static void FinishCifRow(StringBuilder sb,int start,int scaledColumns){
  int len=sb.Length-start;
  if(len>80){
   string[] fields=sb.ToString(start,len).Split(' ');
   sb.Length=start;
   for(int digits=14;digits>=12;digits--){
    for(int i=3;i<3+scaledColumns;i++){
     double value=double.Parse(fields[i],Model.CI);
     string token=value.ToString("G"+digits,Model.CI);
     int e=token.IndexOf('E');
     if(e>=0)token=token.Substring(0,e+1)+int.Parse(token.Substring(e+1),Model.CI).ToString(Model.CI);
     fields[i]=token;
    }
    int width=fields.Length-1;
    foreach(string token in fields)width+=token.Length;
    if(width<=80)break;
   }
   for(int i=0;i<fields.Length;i++){
    if(i>0){
     if(sb.Length-start+fields[i].Length+1>80){sb.AppendLine();start=sb.Length;}
     else sb.Append(' ');
    }
    sb.Append(fields[i]);
   }
  }
  sb.AppendLine();
 }
 static void AppendFixedHkl(StringBuilder sb,int h,int k,int l){
  if(h < -999||k < -999||l < -999||h>9999||k>9999||l>9999)
   throw new Exception("LIST reflection index exceeds a four-column field. Use LIST 4.");
  sb.AppendFormat(Model.CI,"{0,4}{1,4}{2,4}",h,k,l);
 }
 static double[] MakeTrig(bool cosine){
  var a=new double[24];
  for(int i=0;i<24;i++){double ang=2.0*Math.PI*i/24.0;a[i]=cosine?Math.Cos(ang):Math.Sin(ang);}
  return a;
 }

 static double PhaseDeg0To360(double im,double re){
  double phi=Math.Atan2(im,re)*(180.0/Math.PI);
  if(phi<0.0)phi+=360.0;
  if(phi>=359.995)phi=0.0;
  return phi;
 }

 static double PhaseDeg0To360OneDec(double im,double re){
  double phi=Math.Atan2(im,re)*(180.0/Math.PI);
  if(phi<0.0)phi+=360.0;
  if(phi>=359.95)phi=0.0;
  return phi;
 }

 static string BuildCifFcfHeader(string basename,Model model,int headerListCode,string commentBlock,double maxFc,double maxS2,bool includeF2Multiplier,double f2Multiplier){
  double f000=CifOutput.ComputeCellF000(model,null);
  double dHigh=maxS2>1e-30?1.0/(2.0*Math.Sqrt(maxS2)):0.8000;
  string blkName=CifOutput.SanitizeBlockName(basename);
  string rawTitle=(model.Title??Path.GetFileName(basename)??"").Replace('\'',' ').Replace("\r","").Replace('\n',' ');
  if(rawTitle.Length>68)rawTitle=rawTitle.Substring(0,68);
  var hb=new StringBuilder(768);
  hb.Append(commentBlock);
  hb.Append("data_").AppendLine(blkName);
  hb.Append("_shelx_title ' ").Append(rawTitle).AppendLine("'");
  hb.Append("_shelx_refln_list_code").AppendLine(headerListCode.ToString(Model.CI).PadLeft(11));
  hb.Append("_shelx_F_calc_maximum      ").AppendLine(maxFc.ToString("F2",Model.CI));
  hb.Append("_exptl_crystal_F_000      ").AppendLine(f000.ToString("F2",Model.CI));
  hb.Append("_reflns_d_resolution_high  ").AppendLine(dHigh.ToString("F4",Model.CI));
  hb.AppendLine("\nloop_\n _space_group_symop_operation_xyz");
  for(int oi=0;oi<model.Symmetry.Count;oi++)hb.Append(" '").Append(model.Symmetry[oi].Xyz).AppendLine("'");
  hb.AppendLine();
  hb.Append("_cell_length_a    ").AppendLine(model.Cell[1].ToString("F4",Model.CI));
  hb.Append("_cell_length_b    ").AppendLine(model.Cell[2].ToString("F4",Model.CI));
  hb.Append("_cell_length_c    ").AppendLine(model.Cell[3].ToString("F4",Model.CI));
  hb.Append("_cell_angle_alpha ").AppendLine(model.Cell[4].ToString("F3",Model.CI));
  hb.Append("_cell_angle_beta  ").AppendLine(model.Cell[5].ToString("F3",Model.CI));
  hb.Append("_cell_angle_gamma ").AppendLine(model.Cell[6].ToString("F3",Model.CI));
  if(includeF2Multiplier){
   hb.Append("\n_shelx_F_squared_multiplier     ").AppendLine(MultiplierText(f2Multiplier));
   if(f2Multiplier!=1.0){
    hb.AppendLine("# XTR: divide scaled intensities and their sigmas by the multiplier.");
    hb.AppendLine("# Divide scaled amplitudes and their sigmas by its square root.");
   }
  }
  hb.AppendLine();
  return hb.ToString();
 }

 static void ComputeUnextinguishedScale(Model model,Eval finalEval,int r,double osf2,out double unextFc2,out double effScale){
  double rawFc2=finalEval.Intensity[r];
  double[] unext=finalEval.UnextinguishedF2;
  if(unext!=null&&r<unext.Length){
   unextFc2=unext[r];
   effScale=(unextFc2>1e-18&&rawFc2>1e-30)?(rawFc2/unextFc2):osf2;
  }else{
   unextFc2=rawFc2/osf2;
   effScale=osf2;
  }
  if(effScale<1e-30)effScale=1e-30;
 }

 public static void WriteList4(string path,string basename,Model model,Eval finalEval,bool honorModelMultiplier=false){
  var utf8=new UTF8Encoding(false);
  int nr=model.Reflections.Count;
  double osf=model.Parameters.Count>0?model.Parameters[0].Value:1.0;
  double osf2=Math.Max(1e-30,osf*osf);
  double mult=1.0;
  if(honorModelMultiplier&&model.HasExplicitListMultiplier){
   mult=model.ListMultiplier;
  }else{
   double maxAbs=0.0;
   for(int r=0;r<nr;r++){
    Reflection q=model.Reflections[r];
    double fc2,eff;
    ComputeUnextinguishedScale(model,finalEval,r,osf2,out fc2,out eff);
    double fo2=Math.Abs(q.Observed/eff);
    if(fc2>maxAbs)maxAbs=fc2;
    if(fo2>maxAbs)maxAbs=fo2;
   }
   while(maxAbs*mult>=1e8&&mult>0.001)mult*=0.1;
  }
  int chunk=Math.Max(512,(nr+7)/8),nChunks=Math.Max(1,(nr+chunk-1)/chunk);
  var parts=new string[nChunks];
  var chunkMaxFc2=new double[nChunks];
  var chunkMaxS2=new double[nChunks];
  Parallel.For(0,nChunks,ci=>{
   int s0=ci*chunk,s1=Math.Min(nr,s0+chunk);
   var f=new StringBuilder((s1-s0)*60);
   double localMaxFc2=0.0,localMaxS2=0.0;
   for(int r=s0;r<s1;r++){
    Reflection q=model.Reflections[r];
    double fc2,effScale;
    ComputeUnextinguishedScale(model,finalEval,r,osf2,out fc2,out effScale);
    double invScale=1.0/effScale;
    double fo2=q.Observed*invScale;
    double sig=q.Sigma*invScale;
    if(fc2>localMaxFc2)localMaxFc2=fc2;
    if(q.S2>localMaxS2)localMaxS2=q.S2;
    int rowStart=f.Length;
    // For a mixed HKLF 5 observation only the LIST 4 label changes.
    // Its physical closure, domain, weight and original hkl are immutable.
    int[] label=q.ReportHkl;
    FastFmt.AppendInt(f,label==null?q.H:label[0]);f.Append(' ');
    FastFmt.AppendInt(f,label==null?q.K:label[1]);f.Append(' ');
    FastFmt.AppendInt(f,label==null?q.L:label[2]);f.Append(' ');
    AppendScaled(f,fc2,mult);
    AppendScaled(f,fo2,mult);
    AppendScaled(f,sig,mult);
    f.Append(q.UseForRefinement?"o":"<");
    FinishCifRow(f,rowStart,3);
   }
   parts[ci]=f.ToString();
   chunkMaxFc2[ci]=localMaxFc2;
   chunkMaxS2[ci]=localMaxS2;
  });
  double maxFc2=0.0,maxS2=0.0;
  for(int i=0;i<nChunks;i++){
   if(chunkMaxFc2[i]>maxFc2)maxFc2=chunkMaxFc2[i];
   if(chunkMaxS2[i]>maxS2)maxS2=chunkMaxS2[i];
  }
  string hdr=BuildCifFcfHeader(
   basename,model,4,
   "#\n# h,k,l, Fc-squared, Fo-squared, sigma(Fo-squared), status flag\n#\n",
   Math.Sqrt(Math.Max(0.0,maxFc2)),maxS2,true,mult)+
   "loop_\n _refln_index_h\n _refln_index_k\n _refln_index_l\n _refln_F_squared_calc\n _refln_F_squared_meas\n _refln_F_squared_sigma\n _refln_observed_status\n";
  using(var sw=new StreamWriter(path,false,utf8,65536)){
   sw.Write(hdr);
   for(int i=0;i<nChunks;i++)if(parts[i]!=null)sw.Write(parts[i]);
  }
 }

 sealed class Hklf5DetwinGroup {
  public int H,K,L;
  public double S2,Fc1Sq,PhiDeg,SumW,SumWObs;
 }

 static Eval EvaluateDispersionFreeSingle(Model model,Eval fallbackSingle,Gpu gpu){
  int nr=model.Reflections.Count,ne=model.Elements.Count;
  bool anyFpp=false;
  for(int e=0;e<ne;e++)if(model.Elements[e].Fpp!=0.0){anyFpp=true;break;}
  if(!anyFpp&&!model.UseMultiTwinPath&&model.FlackIndex<0&&fallbackSingle!=null)return fallbackSingle;
  double[] saved=model.Scattering;
  var dispFree=(double[])saved.Clone();
  if(anyFpp){
   for(int r=0;r<nr;r++)for(int e=0;e<ne;e++)dispFree[(r*ne+e)*2+1]=0.0;
  }
  try{
   model.Scattering=dispFree;
   return gpu!=null?gpu.EvaluateSingle(model,false):Calculation.CpuSingle(model,false);
  }finally{
   model.Scattering=saved;
  }
 }

 static void WriteList8Or9Or10(string path,string basename,Model model,Eval finalEval,Gpu gpu,int code){
  var utf8=new UTF8Encoding(false);
  int nr=model.Reflections.Count;
  double osf=model.Parameters.Count>0?model.Parameters[0].Value:1.0;
  double osf2=Math.Max(1e-30,osf*osf);
  bool isTwinned=model.UseMultiTwinPath||model.FlackIndex>=0;
  string banner;
  if(code==9){
   banner="#\n# Reflections used to calculate R-free only\n# h,k,l, Fo-squared, sigma(Fo-squared), Fc-squared, phi(calc),\n# d-spacing and 1/sqrt(w), where w is weight used in the refinement\n#\n";
  }else if(code==10){
   banner="#\n# All data excluding those used to calculate R-free\n# h,k,l, Fo-squared, sigma(Fo-squared), Fc-squared, phi(calc),\n# d-spacing and 1/sqrt(w), where w is weight used in the refinement\n#\n";
  }else{
   banner="#\n# All data including reflections used to calculate R-free\n# h,k,l, Fo-squared, sigma(Fo-squared), Fc-squared, phi(calc),\n# d-spacing and 1/sqrt(w), where w is weight used in the refinement\n#\n";
  }
  const string loopCols="loop_\n _refln_index_h\n _refln_index_k\n _refln_index_l\n _refln_F_squared_meas\n _refln_F_squared_sigma\n _refln_F_squared_calc\n _refln_phase_calc\n _refln_d_spacing\n _shelx_refinement_sigma\n";

  if(code==9){
   double maxFc29=0.0,maxS29=0.0;
   for(int r=0;r<nr;r++){
    double fc2,eff;ComputeUnextinguishedScale(model,finalEval,r,osf2,out fc2,out eff);
    if(fc2>maxFc29)maxFc29=fc2;
    if(model.Reflections[r].S2>maxS29)maxS29=model.Reflections[r].S2;
   }
   string hdr9=BuildCifFcfHeader(basename,model,9,banner,Math.Sqrt(Math.Max(0.0,maxFc29)),maxS29,false,1.0)+loopCols;
   File.WriteAllText(path,hdr9,utf8);
   return;
  }

  Eval phaseEval=EvaluateDispersionFreeSingle(model,finalEval,gpu);

  if(model.IsHklf5){
   int ns=model.Symmetry.Count;
   var groups=new Dictionary<HklKey,Hklf5DetwinGroup>(nr);
   var order=new List<Hklf5DetwinGroup>(nr);
   double maxFc2H5=0.0,maxS2H5=0.0;
   for(int r=0;r<nr;r++){
    Reflection q=model.Reflections[r];
    double fr1=finalEval.Real[r],fi1=finalEval.Imag[r];
    double fc1Sq=fr1*fr1+fi1*fi1;
    double pRe=phaseEval.Real[r],pIm=phaseEval.Imag[r];
    double fcTotSq,effScale;
    ComputeUnextinguishedScale(model,finalEval,r,osf2,out fcTotSq,out effScale);
    if(fcTotSq>maxFc2H5)maxFc2H5=fcTotSq;
    if(fc1Sq>maxFc2H5)maxFc2H5=fc1Sq;
    if(q.S2>maxS2H5)maxS2H5=q.S2;
    double invScale=1.0/effScale;
    double foTotSq=q.Observed*invScale;
    double sig=q.Sigma*invScale;
    double foDetwin=fcTotSq>1e-18?foTotSq*(fc1Sq/fcTotSq):0.0;
    double w=1.0/Math.Max(1e-30,sig*sig);

    int bestH=q.H,bestK=q.K,bestL=q.L,bestOp=0;
    for(int oi=1;oi<ns;oi++){
     SymOp op=model.Symmetry[oi];int[] rot=op.R;
     int ch=rot[0]*q.H+rot[3]*q.K+rot[6]*q.L;
     int ck=rot[1]*q.H+rot[4]*q.K+rot[7]*q.L;
     int cl=rot[2]*q.H+rot[5]*q.K+rot[8]*q.L;
     if(cl>bestL||(cl==bestL&&(ck>bestK||(ck==bestK&&ch>bestH)))){bestH=ch;bestK=ck;bestL=cl;bestOp=oi;}
    }
    var bestKey=new HklKey(bestH,bestK,bestL);
    Hklf5DetwinGroup grp;
    if(!groups.TryGetValue(bestKey,out grp)){
     int[] tr=model.Symmetry[bestOp].T;
     int m24=(q.H*tr[0]+q.K*tr[1]+q.L*tr[2])%24;if(m24<0)m24+=24;
     double c=TrigCos24[m24],sn=-TrigSin24[m24];
     double rotRe=pRe*c-pIm*sn,rotIm=pRe*sn+pIm*c;
     grp=new Hklf5DetwinGroup{H=bestH,K=bestK,L=bestL,S2=q.S2,Fc1Sq=fc1Sq,PhiDeg=PhaseDeg0To360(rotIm,rotRe)};
     groups.Add(bestKey,grp);
     order.Add(grp);
    }
    grp.SumW+=w;
    grp.SumWObs+=w*foDetwin;
   }
   var sb5=new StringBuilder(order.Count*72);
   double wa=model.WeightA,wb=model.WeightB;
   for(int i=0;i<order.Count;i++){
    Hklf5DetwinGroup g=order[i];
    double fo2=g.SumWObs/g.SumW;
    double sig=1.0/Math.Sqrt(g.SumW);
    double d=g.S2>1e-30?1.0/(2.0*Math.Sqrt(g.S2)):99.99999;
    double p=model.WeightP(fo2,g.Fc1Sq);
    double refSig=Math.Sqrt(sig*sig+(wa*p)*(wa*p)+wb*p);
    sb5.Append(' ').Append(g.H.ToString(Model.CI)).Append(' ').Append(g.K.ToString(Model.CI)).Append(' ').Append(g.L.ToString(Model.CI)).Append(' ')
       .Append(fo2.ToString("F3",Model.CI)).Append(' ').Append(sig.ToString("F3",Model.CI)).Append(' ')
       .Append(g.Fc1Sq.ToString("F3",Model.CI)).Append(' ').Append(g.PhiDeg.ToString("F2",Model.CI)).Append(' ')
       .Append(d.ToString("F5",Model.CI)).Append(' ').AppendLine(refSig.ToString("F3",Model.CI));
   }
   string hdr5=BuildCifFcfHeader(basename,model,code,banner,Math.Sqrt(Math.Max(0.0,maxFc2H5)),maxS2H5,false,1.0)+loopCols;
   File.WriteAllText(path,hdr5+sb5.ToString(),utf8);
   return;
  }

  int chunk=Math.Max(512,(nr+7)/8),nChunks=Math.Max(1,(nr+chunk-1)/chunk);
  var parts=new string[nChunks];
  var chunkMaxFc2=new double[nChunks];
  var chunkMaxS2=new double[nChunks];
  double wa4=model.WeightA,wb4=model.WeightB;
  Parallel.For(0,nChunks,ci=>{
   int s0=ci*chunk,s1=Math.Min(nr,s0+chunk);
   var f=new StringBuilder((s1-s0)*72);
   double localMaxFc2=0.0,localMaxS2=0.0;
   for(int r=s0;r<s1;r++){
    Reflection q=model.Reflections[r];
    double fr1=finalEval.Real[r],fi1=finalEval.Imag[r];
    double fc1Sq=fr1*fr1+fi1*fi1;
    double fcTotSq,effScale;
    ComputeUnextinguishedScale(model,finalEval,r,osf2,out fcTotSq,out effScale);
    if(fcTotSq>localMaxFc2)localMaxFc2=fcTotSq;
    if(fc1Sq>localMaxFc2)localMaxFc2=fc1Sq;
    if(q.S2>localMaxS2)localMaxS2=q.S2;
    double invScale=1.0/effScale;
    double foTotSq=q.Observed*invScale;
    double sig=q.Sigma*invScale;
    double foDetwin=isTwinned?(fcTotSq>1e-18?foTotSq*(fc1Sq/fcTotSq):0.0):foTotSq;
    double phi=PhaseDeg0To360(phaseEval.Imag[r],phaseEval.Real[r]);
    double d=q.S2>1e-30?1.0/(2.0*Math.Sqrt(q.S2)):99.99999;
    double p=model.WeightP(foDetwin,fc1Sq);
    double refSig=Math.Sqrt(sig*sig+(wa4*p)*(wa4*p)+wb4*p);
    f.Append(' ');
    FastFmt.AppendInt(f,q.H);f.Append(' ');
    FastFmt.AppendInt(f,q.K);f.Append(' ');
    FastFmt.AppendInt(f,q.L);f.Append(' ');
    f.Append(foDetwin.ToString("F3",Model.CI)).Append(' ');
    f.Append(sig.ToString("F3",Model.CI)).Append(' ');
    f.Append(fc1Sq.ToString("F3",Model.CI)).Append(' ');
    f.Append(phi.ToString("F2",Model.CI)).Append(' ');
    f.Append(d.ToString("F5",Model.CI)).Append(' ');
    f.AppendLine(refSig.ToString("F3",Model.CI));
   }
   parts[ci]=f.ToString();
   chunkMaxFc2[ci]=localMaxFc2;
   chunkMaxS2[ci]=localMaxS2;
  });
  double maxFc2=0.0,maxS2=0.0;
  for(int i=0;i<nChunks;i++){
   if(chunkMaxFc2[i]>maxFc2)maxFc2=chunkMaxFc2[i];
   if(chunkMaxS2[i]>maxS2)maxS2=chunkMaxS2[i];
  }
  string hdr=BuildCifFcfHeader(basename,model,code,banner,Math.Sqrt(Math.Max(0.0,maxFc2)),maxS2,false,1.0)+loopCols;
  using(var sw=new StreamWriter(path,false,utf8,65536)){
   sw.Write(hdr);
   for(int i=0;i<nChunks;i++)if(parts[i]!=null)sw.Write(parts[i]);
  }
 }

 static void WriteList7(string path,Model model,Eval finalEval,Gpu gpu){
  var utf8=new UTF8Encoding(false);
  if(!model.UseMultiTwinPath&&model.FlackIndex<0){
   File.WriteAllText(path,"",utf8);
   return;
  }
  int nr=model.Reflections.Count;
  double osf=model.Parameters.Count>0?model.Parameters[0].Value:1.0;
  double osf2=Math.Max(1e-30,osf*osf);
  var sb=new StringBuilder(nr*64);

  if(!model.UseMultiTwinPath&&model.FlackIndex>=0){
   double x=model.Parameters[model.FlackIndex].Value;
   Eval minus=AbsoluteStructure.Inverse(model,()=>gpu!=null?gpu.EvaluateSingle(model,false):Calculation.CpuSingle(model,false));
   for(int r=0;r<nr;r++){
    Reflection q=model.Reflections[r];
    if(!q.UseForRefinement)continue;
    double fo2=q.Observed/osf2,sig=q.Sigma/osf2;
    double f2Plus=finalEval.Real[r]*finalEval.Real[r]+finalEval.Imag[r]*finalEval.Imag[r];
    double f2Minus=minus.Real[r]*minus.Real[r]+minus.Imag[r]*minus.Imag[r];
    sb.Append(q.H.ToString(Model.CI)).Append(' ').Append(q.K.ToString(Model.CI)).Append(' ').Append(q.L.ToString(Model.CI)).Append(' ')
      .Append(fo2.ToString("F2",Model.CI)).Append(' ').Append(sig.ToString("F2",Model.CI)).Append(' ')
      .Append(((1.0-x)*f2Plus).ToString("F2",Model.CI)).Append(' ').AppendLine((x*f2Minus).ToString("F2",Model.CI));
   }
   File.WriteAllText(path,sb.ToString(),utf8);
   return;
  }

  int nSub=model.SubReflections.Length,na=model.Atoms.Count,ne=model.Elements.Count,ns=model.Symmetry.Count;
  double[] atoms=model.Packed();
  double rec0=model.Reciprocal[0],rec1=model.Reciprocal[1],rec2=model.Reciprocal[2];
  var isIso=new bool[na];var elems=new int[na];
  for(int a=0;a<na;a++){isIso[a]=model.Atoms[a].Isotropic;elems[a]=model.Atoms[a].Element;}
  double[] sym=model.SymmetryPacked();
  double[] fab=model.SubFabContribution;
  double[] scat=model.SubScattering;
  var subF2=new double[nSub];
  const double twoPi=2.0*Math.PI,minusTwoPi2=-2.0*Math.PI*Math.PI,minusEightPi2=-8.0*Math.PI*Math.PI;
  Parallel.For(0,nSub,s=>{
   TwinSubReflection sr=model.SubReflections[s];
   if(sr.H==0&&sr.K==0&&sr.L==0)return;
   double hv0=sr.H,hv1=sr.K,hv2=sr.L,ss=sr.S2;
   double fr=fab!=null?fab[s*2]:0.0,fi=fab!=null?fab[s*2+1]:0.0;
   double isoZ=minusEightPi2*ss;
   for(int a=0;a<na;a++){
    int off=a*10,e=elems[a];bool iso=isIso[a];
    double p0=atoms[off],p1=atoms[off+1],p2=atoms[off+2],p3=atoms[off+3],p4=atoms[off+4],p5=atoms[off+5],p6=atoms[off+6],p7=atoms[off+7],p8=atoms[off+8],p9=atoms[off+9];
    double f=scat[(s*ne+e)*2],g=scat[(s*ne+e)*2+1];
    double isoDw=iso?Math.Exp(isoZ*p4):0;
    for(int oi=0;oi<ns;oi++){
     int so=oi*12;
     double q0=hv0*sym[so]+hv1*sym[so+3]+hv2*sym[so+6];
     double q1=hv0*sym[so+1]+hv1*sym[so+4]+hv2*sym[so+7];
     double q2=hv0*sym[so+2]+hv1*sym[so+5]+hv2*sym[so+8];
     double dw;
     if(iso)dw=isoDw;
     else{
      double h=q0*rec0,k=q1*rec1,l=q2*rec2;
      dw=Math.Exp(minusTwoPi2*(h*h*p4+k*k*p5+l*l*p6+2*k*l*p7+2*h*l*p8+2*h*k*p9));
     }
     double phase=twoPi*(q0*p0+q1*p1+q2*p2+hv0*sym[so+9]+hv1*sym[so+10]+hv2*sym[so+11]);
     double c=Math.Cos(phase),sn=Math.Sin(phase);
     fr+=p3*dw*(f*c-g*sn);
     fi+=p3*dw*(f*sn+g*c);
    }
   }
   subF2[s]=fr*fr+fi*fi;
  });

  double[] wDom=model.GetTwinDomainWeights();
  int C=model.TwinComponentCount;
  int[] starts=model.ObsSubStarts;
  var domContrib=new double[C];
  for(int r=0;r<nr;r++){
   Reflection q=model.Reflections[r];
   if(!q.UseForRefinement)continue;
   for(int c=0;c<C;c++)domContrib[c]=0.0;
   for(int s=starts[r];s<starts[r+1];s++){
    int d=model.SubReflections[s].Domain;
    domContrib[d]+=wDom[d]*subF2[s];
   }
   sb.Append(q.H.ToString(Model.CI)).Append(' ').Append(q.K.ToString(Model.CI)).Append(' ').Append(q.L.ToString(Model.CI)).Append(' ')
     .Append((q.Observed/osf2).ToString("F2",Model.CI)).Append(' ').Append((q.Sigma/osf2).ToString("F2",Model.CI));
   for(int c=0;c<C;c++)sb.Append(' ').Append(domContrib[c].ToString("F2",Model.CI));
   sb.AppendLine();
  }
  File.WriteAllText(path,sb.ToString(),utf8);
 }

 static void WritePhasedLaueMergedList(string path,string basename,Model model,Eval finalEval,Gpu gpu,int code){
  var utf8=new UTF8Encoding(false);
  int nr=model.Reflections.Count,ne=model.Elements.Count;
  double osf=model.Parameters.Count>0?model.Parameters[0].Value:1.0;
  double osf2=Math.Max(1e-30,osf*osf);

  double[] saved=model.Scattering;
  var dispFree=(double[])saved.Clone();
  for(int r=0;r<nr;r++)for(int e=0;e<ne;e++)dispFree[(r*ne+e)*2+1]=0.0;
  Eval f0;
  try{
   model.Scattering=dispFree;
   f0=gpu!=null?gpu.EvaluateSingle(model,false):Calculation.CpuSingle(model,false);
  }finally{
   model.Scattering=saved;
  }

  int nsAll=model.Symmetry.Count;
  var uniqueOps=new List<SymOp>(nsAll);
  for(int i=0;i<nsAll;i++){
   SymOp cand=model.Symmetry[i];
   bool dup=false;
   for(int j=0;j<uniqueOps.Count;j++){
    int[] rj=uniqueOps[j].R,rc=cand.R;
    bool eqPos=true,eqNeg=true;
    for(int k=0;k<9;k++){if(rj[k]!=rc[k])eqPos=false;if(rj[k]!=-rc[k])eqNeg=false;}
    if(eqPos||eqNeg){dup=true;break;}
   }
   if(!dup)uniqueOps.Add(cand);
  }
  int ns=uniqueOps.Count;
  int estCap=Math.Max(64,nr*ns);
  int hashPow=64;while(hashPow<estCap*2)hashPow<<=1;
  int hashMask=hashPow-1;
  var buckets=new int[hashPow];
  for(int i=0;i<hashPow;i++)buckets[i]=-1;
  int arrCap=Math.Max(64,nr*Math.Max(1,ns/2+1));
  var gKeys=new long[arrCap];
  var gNext=new int[arrCap];
  var gh=new int[arrCap];var gk=new int[arrCap];var gl=new int[arrCap];
  var gWObs=new double[arrCap];var gW=new double[arrCap];
  var gFr=new double[arrCap];var gFi=new double[arrCap];var gFn2=new double[arrCap];
  int gCount=0;
  var seenOps=new long[ns];
  double maxFc2=0.0,maxS2=0.0;

  for(int r=0;r<nr;r++){
   Reflection q=model.Reflections[r];
   double fcTotSq,effScale;
   ComputeUnextinguishedScale(model,finalEval,r,osf2,out fcTotSq,out effScale);
   if(fcTotSq>maxFc2)maxFc2=fcTotSq;
   if(q.S2>maxS2)maxS2=q.S2;
   if(!q.UseForRefinement)continue;
   double fn2=f0.Real[r]*f0.Real[r]+f0.Imag[r]*f0.Imag[r];
   if(fn2>maxFc2)maxFc2=fn2;
   if(fcTotSq<1e-20)continue;
   double invScale=1.0/effScale;
   double obsCorr=(q.Observed*invScale)*(fn2/fcTotSq);
   double sigUnext=q.Sigma*invScale;
   double w=1.0/Math.Max(1e-30,sigUnext*sigUnext),wObs=w*obsCorr;
   int seenCount=0;
   for(int oi=0;oi<ns;oi++){
    SymOp op=uniqueOps[oi];int[] rot=op.R,tr=op.T;
    int h=rot[0]*q.H+rot[3]*q.K+rot[6]*q.L;
    int k=rot[1]*q.H+rot[4]*q.K+rot[7]*q.L;
    int l=rot[2]*q.H+rot[5]*q.K+rot[8]*q.L;
    int sign=h<0||(h==0&&k<0)||(h==0&&k==0&&l<0)?-1:1;
    h*=sign;k*=sign;l*=sign;
    long key=(((long)(uint)(h+32768))<<32)|(((long)(uint)(k+32768))<<16)|(long)(uint)(l+32768);
    bool dup=false;for(int s=0;s<seenCount;s++)if(seenOps[s]==key){dup=true;break;}
    if(dup)continue;
    seenOps[seenCount++]=key;
    int bIdx=(int)((key^(key>>21)^(key>>42))&hashMask);
    int idx=buckets[bIdx];
    while(idx>=0&&gKeys[idx]!=key)idx=gNext[idx];
    if(idx<0){
     if(gCount==arrCap){
      arrCap*=2;
      Array.Resize(ref gKeys,arrCap);Array.Resize(ref gNext,arrCap);
      Array.Resize(ref gh,arrCap);Array.Resize(ref gk,arrCap);Array.Resize(ref gl,arrCap);
      Array.Resize(ref gWObs,arrCap);Array.Resize(ref gW,arrCap);
      Array.Resize(ref gFr,arrCap);Array.Resize(ref gFi,arrCap);Array.Resize(ref gFn2,arrCap);
     }
     idx=gCount++;
     int m24=(q.H*tr[0]+q.K*tr[1]+q.L*tr[2])%24;if(m24<0)m24+=24;
     double c=TrigCos24[m24],sn=-TrigSin24[m24];
     double fr=f0.Real[r]*c-f0.Imag[r]*sn,fi=f0.Real[r]*sn+f0.Imag[r]*c;
     gKeys[idx]=key;gNext[idx]=buckets[bIdx];buckets[bIdx]=idx;
     gh[idx]=h;gk[idx]=k;gl[idx]=l;
     gWObs[idx]=wObs;gW[idx]=w;gFr[idx]=fr;gFi[idx]=fi*sign;gFn2[idx]=fn2;
    }else{
     gWObs[idx]+=wObs;gW[idx]+=w;
    }
   }
  }

  double fMult=model.HasExplicitListMultiplier?model.ListMultiplier:1.0;
  double ampMult=Math.Sqrt(fMult);
  double invSqrt2=1.0/Math.Sqrt(2.0);
  var sb=new StringBuilder(gCount*56+768);

  if(code==0||code==6||code==11){
   sb.Append(BuildCifFcfHeader(
    basename,model,6,
    code==11?"#\n# LIST 11: scaled Fc-squared map values. 0.01 and 0.00 are placeholders.\n#\n":
     "#\n# h,k,l, Fo-squared, sigma(Fo-squared), Fc and phi(calc)\n#\n",
    Math.Sqrt(Math.Max(0.0,maxFc2)),maxS2,model.HasExplicitListMultiplier,fMult));
   sb.Append("loop_\n _refln_index_h\n _refln_index_k\n _refln_index_l\n _refln_F_squared_meas\n _refln_F_squared_sigma\n _refln_F_calc\n _refln_phase_calc\n");
   for(int i=0;i<gCount;i++){
    int rowStart=sb.Length;
    double fn2=gFn2[i],fc=Math.Sqrt(fn2),phi=PhaseDeg0To360OneDec(gFi[i],gFr[i]);
    if(code==11){
     sb.Append(gh[i].ToString(Model.CI)).Append(' ').Append(gk[i].ToString(Model.CI)).Append(' ').Append(gl[i].ToString(Model.CI)).Append(' ');
     AppendScaled(sb,fn2,fMult);
     sb.Append("0.01 0.00 ").Append(phi.ToString("F1",Model.CI));
    }else{
     double fo2=Math.Max(0.0,gWObs[i]/gW[i]);
     double sigFo2=1.0/Math.Sqrt(gW[i]);
     sb.Append(gh[i].ToString(Model.CI)).Append(' ').Append(gk[i].ToString(Model.CI)).Append(' ').Append(gl[i].ToString(Model.CI)).Append(' ');
     AppendScaled(sb,fo2,fMult);
     AppendScaled(sb,sigFo2,fMult);
     AppendScaled(sb,fc,ampMult);
     sb.Append(phi.ToString("F1",Model.CI));
    }
    FinishCifRow(sb,rowStart,code==11?1:3);
   }
  }else if(code==3){
   sb.Append(BuildCifFcfHeader(
    basename,model,3,
    "#\n# Unique observed reflections after correcting\n# for dispersion and merging Friedel opposites\n#\n",
    Math.Sqrt(Math.Max(0.0,maxFc2)),maxS2,model.HasExplicitListMultiplier,fMult));
   sb.Append("loop_\n _refln_index_h\n _refln_index_k\n _refln_index_l\n _refln_F_meas\n _refln_F_sigma\n _refln_A_calc\n _refln_B_calc\n");
   for(int i=0;i<gCount;i++){
    double fo2=gWObs[i]/gW[i];
    if(fo2<=0.0)continue;
    double rawFo=Math.Sqrt(fo2),sigFo2=1.0/Math.Sqrt(gW[i]);
    int rowStart=sb.Length;
    sb.Append(gh[i].ToString(Model.CI)).Append(' ').Append(gk[i].ToString(Model.CI)).Append(' ').Append(gl[i].ToString(Model.CI)).Append(' ');
    AppendScaled(sb,rawFo,ampMult);
    AppendScaled(sb,sigFo2*invSqrt2/rawFo,ampMult);
    AppendScaled(sb,gFr[i],ampMult);
    FastFmt.AppendG15(sb,Scaled(gFi[i],ampMult));
    FinishCifRow(sb,rowStart,4);
   }
  }else if(code==1){
   for(int i=0;i<gCount;i++){
    double fo2=gWObs[i]/gW[i];
    if(fo2<=0.0)continue;
    double phi=PhaseDeg0To360OneDec(gFi[i],gFr[i]);
    string fo=LegacyAmplitude(Math.Sqrt(fo2),ampMult,0,1),fc=LegacyAmplitude(Math.Sqrt(gFn2[i]),ampMult,0,1);
    sb.AppendFormat(Model.CI,"index {0} {1} {2} fobs {3} fcalc {4} {5:F1}\n",gh[i],gk[i],gl[i],fo,fc,phi);
   }
  }else if(code==2){
   for(int i=0;i<gCount;i++){
    double fo2=gWObs[i]/gW[i];
    if(fo2<=0.0)continue;
    double rawFo=Math.Sqrt(fo2),sigFo2=1.0/Math.Sqrt(gW[i]);
    int phiInt=(int)Math.Floor(PhaseDeg0To360(gFi[i],gFr[i])+1e-9);
    if(phiInt>=360)phiInt=0;
    AppendFixedHkl(sb,gh[i],gk[i],gl[i]);
    sb.Append(LegacyAmplitude(rawFo,ampMult,8,2));
    sb.Append(LegacyAmplitude(sigFo2*invSqrt2/rawFo,ampMult,8,2));
    sb.AppendFormat(Model.CI,"{0,4}\n",phiInt);
   }
   sb.AppendLine();
  }else if(code==5){
   for(int i=0;i<gCount;i++){
    double fo2=gWObs[i]/gW[i];
    if(fo2<=0.0)continue;
    double phi=PhaseDeg0To360(gFi[i],gFr[i]);
    AppendFixedHkl(sb,gh[i],gk[i],gl[i]);
    sb.Append(LegacyAmplitude(Math.Sqrt(fo2),ampMult,10,5));
    sb.Append(LegacyAmplitude(Math.Sqrt(gFn2[i]),ampMult,10,5));
    sb.AppendFormat(Model.CI,"{0,7:F2}\n",phi);
   }
  }
  File.WriteAllText(path,sb.ToString(),utf8);
 }

 public static void Write(string path,string basename,Model model,Eval finalEval,Gpu gpu){
  int code=model.HasExplicitList?Math.Abs(model.ListCode):4;
  switch(code){
   case 4:
    WriteList4(path,basename,model,finalEval,true);
    break;
   case 8:
   case 9:
   case 10:
    WriteList8Or9Or10(path,basename,model,finalEval,gpu,code);
    break;
   case 7:
    WriteList7(path,model,finalEval,gpu);
    break;
   case 0:
   case 1:
   case 2:
   case 3:
   case 5:
   case 6:
   case 11:
    WritePhasedLaueMergedList(path,basename,model,finalEval,gpu,code);
    break;
   default:
    throw new Exception("Unsupported LIST code: "+model.RawListCode+" (expected -11..11)");
  }
 }
}
}
