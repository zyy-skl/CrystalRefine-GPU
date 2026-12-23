using System;
using System.IO;
using System.Linq;
using System.Text;
using System.Diagnostics;
using System.Globalization;
using System.Collections.Generic;
using System.Security.Cryptography;
using System.Text.RegularExpressions;
using System.Threading;

namespace XtalRefine {
public sealed class MaskVoidEntry {
 public string Nr="1",X="0.000",Y="0.000",Z="0.000",Volume="0",Electrons="0",Content="?";
}
public sealed class ParsedMaskCifMetadata {
 public string Kind; // "platon_squeeze" or "smtbx_masks"
 public string ProbeRadius,TruncationRadius,Details,SpecialDetails;
 public readonly List<MaskVoidEntry> Voids=new List<MaskVoidEntry>();
}
public static class SolventMaskCifParser {
 static List<string> TokenizeCif(string text){
  var tokens=new List<string>();
  if(string.IsNullOrEmpty(text))return tokens;
  string norm=text.Replace("\r\n","\n").Replace('\r','\n');
  int i=0,n=norm.Length;
  while(i<n){
   bool atLineStart=(i==0||norm[i-1]=='\n');
   if(atLineStart&&norm[i]==';'){
    int start=i+1;
    if(start<n&&norm[start]=='\n')start++;
    int end=start;
    while(end<n){
     int nl=norm.IndexOf('\n',end);
     if(nl<0){end=n;break;}
     if(nl+1<n&&norm[nl+1]==';'&&(nl+2>=n||norm[nl+2]=='\n'||norm[nl+2]==' '||norm[nl+2]=='\t')){
      string body=norm.Substring(start,nl-start);
      tokens.Add("\0"+body);
      i=nl+2;
      while(i<n&&norm[i]!='\n')i++;
      if(i<n&&norm[i]=='\n')i++;
      end=-1;
      break;
     }
     end=nl+1;
    }
    if(end>=0){
     tokens.Add("\0"+norm.Substring(start));
     break;
    }
    continue;
   }
   char c=norm[i];
   if(c<=' '){i++;continue;}
   if(c=='#'){while(i<n&&norm[i]!='\n')i++;continue;}
   if(c=='\''||c=='"'){
    char q=c;int start=i+1;i++;
    while(i<n){
     if(norm[i]==q&&(i+1>=n||norm[i+1]<=' '))break;
     i++;
    }
    tokens.Add("\0"+norm.Substring(start,i-start));
    if(i<n&&norm[i]==q)i++;
    continue;
   }
   int s=i;
   while(i<n&&norm[i]>' ')i++;
   tokens.Add(norm.Substring(s,i-s));
  }
  return tokens;
 }
 static string Unwrap(string tok){
  if(string.IsNullOrEmpty(tok))return "";
  return tok[0]=='\0'?tok.Substring(1):tok;
 }
 static bool IsTag(string tok){return !string.IsNullOrEmpty(tok)&&tok[0]=='_';}
 static bool IsLoop(string tok){return string.Equals(tok,"loop_",StringComparison.OrdinalIgnoreCase);}
 static bool IsData(string tok){return !string.IsNullOrEmpty(tok)&&tok[0]!='\0'&&tok.StartsWith("data_",StringComparison.OrdinalIgnoreCase);}

 public static void MergeInto(ParsedMaskCifMetadata target,string cifFragment){
  List<string> toks=TokenizeCif(cifFragment);
  int i=0,n=toks.Count;
  while(i<n){
   string t=toks[i];
   if(IsData(t)){i++;continue;}
   if(IsLoop(t)){
    i++;
    var cols=new List<string>();
    while(i<n&&IsTag(toks[i])){cols.Add(toks[i].ToLowerInvariant());i++;}
    var vals=new List<string>();
    while(i<n&&!IsTag(toks[i])&&!IsLoop(toks[i])&&!IsData(toks[i])){vals.Add(Unwrap(toks[i]));i++;}
    if(cols.Count>0&&vals.Count>=cols.Count){
     string prefix=null;
     if(cols.Any(c=>c.StartsWith("_platon_squeeze_void_",StringComparison.Ordinal)))prefix="_platon_squeeze_void_";
     else if(cols.Any(c=>c.StartsWith("_smtbx_masks_void_",StringComparison.Ordinal)))prefix="_smtbx_masks_void_";
     if(prefix!=null){
      if(target.Kind==null)target.Kind=prefix.StartsWith("_platon_",StringComparison.Ordinal)?"platon_squeeze":"smtbx_masks";
      int rows=vals.Count/cols.Count;
      var parsedRows=new List<MaskVoidEntry>(rows);
      for(int r=0;r<rows;r++){
       var e=new MaskVoidEntry();
       for(int c=0;c<cols.Count;c++){
        string col=cols[c],val=vals[r*cols.Count+c];
        if(col==prefix+"nr")e.Nr=val;
        else if(col==prefix+"average_x")e.X=val;
        else if(col==prefix+"average_y")e.Y=val;
        else if(col==prefix+"average_z")e.Z=val;
        else if(col==prefix+"volume")e.Volume=val;
        else if(col==prefix+"count_electrons")e.Electrons=val;
        else if(col==prefix+"content")e.Content=val;
       }
       parsedRows.Add(e);
      }
      if(target.Voids.Count==0){
       target.Voids.AddRange(parsedRows);
      }else if(target.Voids.Count==parsedRows.Count){
       for(int r=0;r<rows;r++){
        string nc=parsedRows[r].Content;
        if(!string.IsNullOrWhiteSpace(nc)&&nc!="?")target.Voids[r].Content=nc;
       }
      }
     }
    }
    continue;
   }
   if(IsTag(t)&&i+1<n){
    string key=t.ToLowerInvariant(),val=Unwrap(toks[i+1]);
    i+=2;
    if(key.StartsWith("_platon_squeeze_",StringComparison.Ordinal)){
     if(target.Kind==null)target.Kind="platon_squeeze";
     if(key=="_platon_squeeze_void_probe_radius"&&!string.IsNullOrWhiteSpace(val)&&val!="?")target.ProbeRadius=val;
     else if(key=="_platon_squeeze_details"&&!string.IsNullOrWhiteSpace(val)&&val!="?")target.Details=val;
     else if(key=="_platon_squeeze_special_details"&&!string.IsNullOrWhiteSpace(val)&&val!="?")target.SpecialDetails=val;
    }else if(key.StartsWith("_smtbx_masks_",StringComparison.Ordinal)){
     if(target.Kind==null)target.Kind="smtbx_masks";
     if(key=="_smtbx_masks_void_probe_radius"&&!string.IsNullOrWhiteSpace(val)&&val!="?")target.ProbeRadius=val;
     else if(key=="_smtbx_masks_void_truncation_radius"&&!string.IsNullOrWhiteSpace(val)&&val!="?")target.TruncationRadius=val;
     else if(key=="_smtbx_masks_special_details"&&!string.IsNullOrWhiteSpace(val)&&val!="?")target.SpecialDetails=val;
     else if(key=="_smtbx_masks_details"&&!string.IsNullOrWhiteSpace(val)&&val!="?")target.Details=val;
    }
    continue;
   }
   i++;
  }
 }
}

public sealed partial class Model {
 public bool HasAbIn;
 public string ExplicitFabPath,PublishedFabPath;
 public string FabPath,FabSha256,FabRawText,FabEscapedArchiveText,FabTrailingCifText;
 public int FabArchiveChecksum,FabRawRowCount,FabMatchedReflections;
 public long FabFileLength;public DateTime FabLastWriteUtc;
 public string FabOrigin;
 public double FabVoidVolume=double.NaN,FabVoidElectrons=double.NaN;
 public int FabVoidCount;
 public string CompanionSqfPath,CompanionSqfText;
 public ParsedMaskCifMetadata MaskCifMetadata;
 public double[] FabContribution;
 public bool FabHasNonZeroImag;

 struct RawFabRow { public int H,K,L,Line; public double Real,Imag; }
 struct ComplexPair { public double Re,Im; public ComplexPair(double r,double i){Re=r;Im=i;} }
 sealed class CachedFabFile {
  public string Path,Sha256,RawText,EscapedArchiveText,TrailingCifText;
  public int ArchiveChecksum;
  public long Length;public DateTime LastWriteUtc;
  public RawFabRow[] Rows;
  public string LookupSymKey;
  public Dictionary<HklKey,ComplexPair> Lookup;
 }
 static CachedFabFile lastFabCache;
 static readonly object fabCacheLock=new object();
 static readonly double[] FabCos24=MakeFabTrig(true),FabSin24=MakeFabTrig(false);
 static double[] MakeFabTrig(bool cosine){
  var a=new double[24];
  for(int i=0;i<24;i++){double ang=2.0*Math.PI*i/24.0;a[i]=cosine?Math.Cos(ang):Math.Sin(ang);}
  return a;
 }
 bool TryLookupShelxFab(Dictionary<HklKey,ComplexPair> canonLookup,int hq,int kq,int lq,out ComplexPair cp){
  int hu,ku,lu,opIdx;bool friedel;
  MapToShelxCanonical(hq,kq,lq,false,out hu,out ku,out lu,out opIdx,out friedel);
  ComplexPair cu;
  if(!canonLookup.TryGetValue(new HklKey(hu,ku,lu),out cu)){cp=default(ComplexPair);return false;}
  double au=cu.Re,bTmp=friedel?-cu.Im:cu.Im;
  int to=opIdx*3;
  int m24=(hq*shelxBaseTransFlat[to]+kq*shelxBaseTransFlat[to+1]+lq*shelxBaseTransFlat[to+2])%24;
  if(m24<0)m24+=24;
  double c=FabCos24[m24],sn=FabSin24[m24];
  cp=new ComplexPair(au*c-bTmp*sn,au*sn+bTmp*c);
  return true;
 }

 public static string EscapeFabForShelxArchive(string rawFab){
  if(string.IsNullOrEmpty(rawFab))return "";
  string norm=rawFab.Replace("\r\n","\n").Replace('\r','\n').TrimEnd('\n');
  if(norm.Length==0)return "";
  bool needsEscape=(norm[0]==';'||norm.IndexOf("\n;",StringComparison.Ordinal)>=0);
  if(!needsEscape)return norm;
  string[] lines=norm.Split('\n');
  for(int i=0;i<lines.Length;i++){
   if(lines[i].Length>0&&lines[i][0]==';')lines[i]=")"+lines[i].Substring(1);
  }
  return string.Join("\n",lines);
 }

 static string StripMaskSuffix(string stem){
  if(stem.EndsWith("_sqd",StringComparison.OrdinalIgnoreCase))return stem.Substring(0,stem.Length-4);
  if(stem.EndsWith("_sq",StringComparison.OrdinalIgnoreCase))return stem.Substring(0,stem.Length-3);
  if(stem.EndsWith("-mask",StringComparison.OrdinalIgnoreCase))return stem.Substring(0,stem.Length-5);
  return stem;
 }

 string ResolveFabPath(){
  if(!string.IsNullOrEmpty(ExplicitFabPath)){
   string full=Path.GetFullPath(ExplicitFabPath);
   if(!File.Exists(full))throw new FileNotFoundException("Specified --fab file not found: "+full,full);
   return full;
  }
  string inDir=Path.GetDirectoryName(Input),inStem=Path.GetFileNameWithoutExtension(Input);
  string hklDir=Path.GetDirectoryName(Hkl),hklStem=Path.GetFileNameWithoutExtension(Hkl);
  string hklBaseStem=StripMaskSuffix(hklStem),inBaseStem=StripMaskSuffix(inStem);
  var candidates=new List<string>{
   Path.Combine(inDir,inStem+".fab"),
   Path.Combine(hklDir,hklStem+".fab"),
   Path.Combine(hklDir,hklBaseStem+".fab"),
   Path.Combine(inDir,inBaseStem+".fab"),
   Path.Combine(inDir,inStem+"_sq.fab"),
   Path.Combine(hklDir,hklBaseStem+"_sq.fab")
  };
  for(int i=0;i<candidates.Count;i++){
   string c=Path.GetFullPath(candidates[i]);
   if(File.Exists(c))return c;
  }
  throw new Exception("ABIN instruction requires a matching .fab solvent-mask file (expected "+Path.Combine(inDir,inStem+".fab")+"); compute a mask with Olex2/Mask or PLATON/SQUEEZE, pass --fab <file.fab>, or remove ABIN");
 }

 void DiscoverCompanionSqf(bool fabHasPlaton){
  string fabDir=Path.GetDirectoryName(FabPath),fabStem=StripMaskSuffix(Path.GetFileNameWithoutExtension(FabPath));
  string hklDir=Path.GetDirectoryName(Hkl),hklStem=StripMaskSuffix(Path.GetFileNameWithoutExtension(Hkl));
  string inDir=Path.GetDirectoryName(Input),inStem=StripMaskSuffix(Path.GetFileNameWithoutExtension(Input));
  var candidates=new List<string>();
  // A just-computed mask has its own isolated companion set. Never attach
  // an older SQF found next to the user's HKL or INS to a new FAB.
  if(Path.GetFileName(fabDir).StartsWith(".xtr-mask-",StringComparison.OrdinalIgnoreCase)){
   string baseName=Path.Combine(fabDir,Path.GetFileNameWithoutExtension(FabPath));
   candidates.Add(baseName+"_sqd.sqf");
   candidates.Add(baseName+"_sq.sqf");
   candidates.Add(baseName+".sqf");
  }else if(fabHasPlaton){
   string[] dirs={fabDir,hklDir,inDir};string[] stems={fabStem,hklStem,inStem};
   for(int i=0;i<dirs.Length;i++){
    candidates.Add(Path.Combine(dirs[i],stems[i]+"_sqd.sqf"));
    candidates.Add(Path.Combine(dirs[i],stems[i]+"_sq.sqf"));
   }
  }else{
   string[] dirs={fabDir,hklDir,inDir};string[] stems={fabStem,hklStem,inStem};
   for(int i=0;i<dirs.Length;i++)candidates.Add(Path.Combine(dirs[i],stems[i]+".sqf"));
   for(int i=0;i<dirs.Length;i++){
    candidates.Add(Path.Combine(dirs[i],stems[i]+"_sqd.sqf"));
    candidates.Add(Path.Combine(dirs[i],stems[i]+"_sq.sqf"));
   }
  }
  for(int i=0;i<candidates.Count;i++){
   string p=Path.GetFullPath(candidates[i]);
   if(File.Exists(p)){
    CompanionSqfPath=p;
    CompanionSqfText=Decode(Snapshot(p,out SqfSha256));
    return;
   }
  }
 }

 void LoadSolventMask(){
  FabPath=ResolveFabPath();
  var fi=new FileInfo(FabPath);
  FabFileLength=fi.Length;FabLastWriteUtc=fi.LastWriteTimeUtc;
  byte[] rawBytes=Snapshot(FabPath,out FabSha256);
  CachedFabFile cached=null;
  lock(fabCacheLock){
   if(lastFabCache!=null&&lastFabCache.Sha256==FabSha256){
    cached=lastFabCache;
   }
  }
  RawFabRow[] rows;
  if(cached!=null){
   FabSha256=cached.Sha256;FabRawText=cached.RawText;FabEscapedArchiveText=cached.EscapedArchiveText;
   FabArchiveChecksum=cached.ArchiveChecksum;FabTrailingCifText=cached.TrailingCifText;rows=cached.Rows;
  }else{
   FabRawText=Encoding.UTF8.GetString(rawBytes);
   if(FabRawText.Length>0&&FabRawText[0]=='\uFEFF')FabRawText=FabRawText.Substring(1);
   FabEscapedArchiveText=EscapeFabForShelxArchive(FabRawText);
   FabArchiveChecksum=CifOutput.ShelxChecksum(FabEscapedArchiveText);
   var parsed=new List<RawFabRow>(Math.Max(1024,(int)(rawBytes.Length/32)));
   int line=0,pos=0,len=FabRawText.Length;
   int[] tokStart=new int[6],tokEnd=new int[6];
   bool terminated=false;
   while(pos<len){
    int lineStart=pos;
    while(pos<len&&FabRawText[pos]!='\n'&&FabRawText[pos]!='\r')pos++;
    int lineEnd=pos;
    if(pos<len&&FabRawText[pos]=='\r')pos++;
    if(pos<len&&FabRawText[pos]=='\n')pos++;
    line++;
    int p=lineStart;
    while(p<lineEnd&&FabRawText[p]<=' ')p++;
    if(p>=lineEnd||FabRawText[p]=='#'||FabRawText[p]=='!')continue;
    int tc=0,q=p;
    while(q<lineEnd){
     while(q<lineEnd&&FabRawText[q]<=' ')q++;
     if(q>=lineEnd)break;
     int ts=q;
     while(q<lineEnd&&FabRawText[q]>' ')q++;
     if(tc<6){tokStart[tc]=ts;tokEnd[tc]=q;}
     tc++;
    }
    if(tc==0)continue;
    try{
     int h,k,l;double re,im;
     if(tc==5){
      h=ParseSpanInt(FabRawText,tokStart[0],tokEnd[0]);
      k=ParseSpanInt(FabRawText,tokStart[1],tokEnd[1]);
      l=ParseSpanInt(FabRawText,tokStart[2],tokEnd[2]);
      re=ParseSpanDouble(FabRawText,tokStart[3],tokEnd[3]);
      im=ParseSpanDouble(FabRawText,tokStart[4],tokEnd[4]);
     }else if(lineEnd-lineStart>=28){
      h=ParseSpanInt(FabRawText,lineStart,lineStart+4);
      k=ParseSpanInt(FabRawText,lineStart+4,lineStart+8);
      l=ParseSpanInt(FabRawText,lineStart+8,lineStart+12);
      int rem=lineEnd-(lineStart+12),half=rem/2;
      re=ParseSpanDouble(FabRawText,lineStart+12,lineStart+12+half);
      im=ParseSpanDouble(FabRawText,lineStart+12+half,lineEnd);
     }else throw new Exception("Expected five fields: h k l A_fab B_fab");
     if(double.IsNaN(re)||double.IsInfinity(re)||double.IsNaN(im)||double.IsInfinity(im))throw new Exception("Non-finite FAB structure factor");
     if(h==0&&k==0&&l==0){terminated=true;break;}
     parsed.Add(new RawFabRow{H=h,K=k,L=l,Real=re,Imag=im,Line=line});
    }catch(Exception e){throw new Exception("FAB line "+line+" ("+Path.GetFileName(FabPath)+"): "+e.Message);}
   }
   if(!terminated||parsed.Count==0)throw new Exception("Invalid or incomplete .fab file ("+Path.GetFileName(FabPath)+"): requires h k l A B rows terminated by 0 0 0");
   FabTrailingCifText=pos<len?FabRawText.Substring(pos).Trim():"";
   rows=parsed.ToArray();
   lock(fabCacheLock){
    lastFabCache=new CachedFabFile{
     Path=FabPath,Length=FabFileLength,LastWriteUtc=FabLastWriteUtc,Sha256=FabSha256,
     RawText=FabRawText,EscapedArchiveText=FabEscapedArchiveText,ArchiveChecksum=FabArchiveChecksum,
     TrailingCifText=FabTrailingCifText,Rows=rows
    };
   }
  }
  FabRawRowCount=rows.Length;
  bool fabHasPlaton=!string.IsNullOrEmpty(FabTrailingCifText)&&FabTrailingCifText.IndexOf("_platon_squeeze",StringComparison.OrdinalIgnoreCase)>=0;
  DiscoverCompanionSqf(fabHasPlaton);
  var meta=new ParsedMaskCifMetadata();
  if(!string.IsNullOrEmpty(FabTrailingCifText))SolventMaskCifParser.MergeInto(meta,FabTrailingCifText);
  if(!string.IsNullOrEmpty(CompanionSqfText))SolventMaskCifParser.MergeInto(meta,CompanionSqfText);
  MaskCifMetadata=meta.Kind!=null?meta:null;
  if(meta.Kind=="platon_squeeze")FabOrigin="PLATON/SQUEEZE";
  else if(meta.Kind=="smtbx_masks")FabOrigin="Olex2/smtbx.masks";
  else FabOrigin="SHELX .fab";
  if(meta.Voids.Count>0){
   FabVoidCount=meta.Voids.Count;
   double volSum=0,elSum=0;bool okV=true,okE=true;
   for(int i=0;i<meta.Voids.Count;i++){
    double vv,ve;
    if(double.TryParse(meta.Voids[i].Volume,NumberStyles.Float,CI,out vv))volSum+=vv;else okV=false;
    if(double.TryParse(meta.Voids[i].Electrons,NumberStyles.Float,CI,out ve))elSum+=ve;else okE=false;
   }
   if(okV)FabVoidVolume=volSum;
   if(okE)FabVoidElectrons=elSum;
  }

  string symKey=(Centric?"C|":"A|")+string.Join(";",ShelxBaseSymOps.Select(op=>op.Xyz));
  Dictionary<HklKey,ComplexPair> lookup=null;
  lock(fabCacheLock){
   if(lastFabCache!=null&&lastFabCache.Sha256==FabSha256&&lastFabCache.LookupSymKey==symKey&&lastFabCache.Lookup!=null){
    lookup=lastFabCache.Lookup;
   }
  }
  if(lookup==null){
   var exactSeen=new Dictionary<HklKey,ComplexPair>(rows.Length);
   lookup=new Dictionary<HklKey,ComplexPair>(rows.Length);
   EnsureShelxBaseFlat();
   for(int i=0;i<rows.Length;i++){
    RawFabRow r=rows[i];
    var rawKey=new HklKey(r.H,r.K,r.L);
    ComplexPair existing;
    if(exactSeen.TryGetValue(rawKey,out existing)){
     if(Math.Abs(existing.Re-r.Real)>1e-3||Math.Abs(existing.Im-r.Imag)>1e-3)
      throw new Exception("FAB line "+r.Line+" ("+Path.GetFileName(FabPath)+"): conflicting duplicate entry for ("+r.H+","+r.K+","+r.L+")");
    }else{
     exactSeen[rawKey]=new ComplexPair(r.Real,r.Imag);
    }
    int hf=r.H,kf=r.K,lf=r.L,hu,ku,lu,opIdx;bool friedel;
    MapToShelxCanonical(hf,kf,lf,true,out hu,out ku,out lu,out opIdx,out friedel);
    int to=opIdx*3;
    int m24=(hf*shelxBaseTransFlat[to]+kf*shelxBaseTransFlat[to+1]+lf*shelxBaseTransFlat[to+2])%24;
    if(m24<0)m24+=24;
    double c=FabCos24[m24],sn=-FabSin24[m24];
    double au=r.Real*c-r.Imag*sn;
    double bu=r.Real*sn+r.Imag*c;
    if(friedel)bu=-bu;
    lookup[new HklKey(hu,ku,lu)]=new ComplexPair(au,bu);
   }
   lock(fabCacheLock){
    if(lastFabCache!=null&&lastFabCache.Sha256==FabSha256){
     lastFabCache.LookupSymKey=symKey;
     lastFabCache.Lookup=lookup;
    }
   }
  }

  EnsureShelxBaseFlat();
  int nr=Reflections.Count,missing=0;
  string firstMissing=null;
  var contrib=new double[nr*2];
  bool anyImag=false;
  for(int r=0;r<nr;r++){
   Reflection q=Reflections[r];
   ComplexPair cp;
   if(UseMultiTwinPath&&Absent(q.H,q.K,q.L))continue;
   if(!TryLookupShelxFab(lookup,q.H,q.K,q.L,out cp)){
    missing++;
    if(firstMissing==null)firstMissing="("+q.H+" "+q.K+" "+q.L+")";
    continue;
   }
   contrib[r*2]=cp.Re;
   contrib[r*2+1]=cp.Im;
   if(cp.Im!=0.0)anyImag=true;
  }
  if(missing>0){
   throw new Exception("ABIN .fab file ("+Path.GetFileName(FabPath)+") is missing "+missing+" partial structure factor(s) required by HKL (first missing: "+firstMissing+"); recompute the solvent mask for the current reflection set");
  }
  FabContribution=contrib;
  FabHasNonZeroImag=anyImag;
  FabMatchedReflections=nr;
  if(UseMultiTwinPath&&SubReflections!=null){
   int nSub=SubReflections.Length;
   var subContrib=new double[nSub*2];
   bool subAnyImag=false;
   int subMissing=0;string firstSubMissing=null;
   // Non-integral laws can contribute different numbers of domains
   // to successive observations. Use the packed offsets, including
   // after the first omitted component, to locate the true primary.
   for(int owner=0;owner<nr;owner++)
   for(int s=ObsSubStarts[owner];s<ObsSubStarts[owner+1];s++){
    TwinSubReflection sr=SubReflections[s];
    if((sr.H==0&&sr.K==0&&sr.L==0)||Absent(sr.H,sr.K,sr.L))continue;
    ComplexPair scp;
    if(TryLookupShelxFab(lookup,sr.H,sr.K,sr.L,out scp)){
     subContrib[s*2]=scp.Re;
     subContrib[s*2+1]=scp.Im;
     if(scp.Im!=0.0)subAnyImag=true;
    }else if(IsHklf5||sr.Domain==0||Absent(Reflections[owner].H,Reflections[owner].K,Reflections[owner].L)){
     subMissing++;
     if(firstSubMissing==null)firstSubMissing="("+sr.H+" "+sr.K+" "+sr.L+")";
    }
   }
   if(subMissing>0){
    throw new Exception("ABIN .fab file ("+Path.GetFileName(FabPath)+") is missing "+subMissing+" partial structure factor(s) required by HKLF 5 / primary domain (first missing: "+firstSubMissing+"); recompute the solvent mask for the current reflection set");
   }
   SubFabContribution=subContrib;
   SubFabHasNonZeroImag=subAnyImag;
  }
  string voidSummary=FabVoidCount>0&&!double.IsNaN(FabVoidVolume)&&!double.IsNaN(FabVoidElectrons)
   ?string.Format(CI,"; {0} void(s), V={1:F0} A^3, {2:F0} e-/cell",FabVoidCount,FabVoidVolume,FabVoidElectrons)
   :"";
  Notices.Add(string.Format(CI,"ABIN solvent mask: {0} ({1}, {2}/{2} reflections{3})",
   FabOrigin,Path.GetFileName(FabPath),FabMatchedReflections,voidSummary));
 }

 public string GetCurrentFabSha256(){return FabSha256;}
}

public static class SolventMaskCliGenerator {
 static string FindExecutableInPath(string exeName,params string[] extraCandidates){
  string pathEnv=Environment.GetEnvironmentVariable("PATH")??"";
  string[] dirs=pathEnv.Split(new[]{Path.PathSeparator},StringSplitOptions.RemoveEmptyEntries);
  for(int i=0;i<dirs.Length;i++){
   try{
    string cand=Path.Combine(dirs[i].Trim().Trim('"'),exeName);
    if(File.Exists(cand))return Path.GetFullPath(cand);
   }catch{}
  }
  for(int i=0;i<extraCandidates.Length;i++){
   if(!string.IsNullOrEmpty(extraCandidates[i])&&File.Exists(extraCandidates[i]))return Path.GetFullPath(extraCandidates[i]);
  }
  return null;
 }

 static string CleanInsForMaskTool(string rawIns){
  string norm=rawIns.Replace("\r\n","\n").Replace('\r','\n');
  string[] lines=norm.Split('\n');
  var sb=new StringBuilder(norm.Length+32);
  for(int i=0;i<lines.Length;i++){
   string ln=lines[i];
   string trimmed=ln.Trim();
   if(trimmed.StartsWith("ABIN",StringComparison.OrdinalIgnoreCase)&&(trimmed.Length==4||trimmed[4]<=' '||trimmed[4]=='!'))continue;
   if(trimmed.StartsWith("REM <HklSrc",StringComparison.OrdinalIgnoreCase))continue;
   if(trimmed.StartsWith("DISP ",StringComparison.OrdinalIgnoreCase)){
    int bang=trimmed.IndexOf('!');
    string body=(bang>=0?trimmed.Substring(0,bang):trimmed).Trim();
    string[] parts=body.Split((char[])null,StringSplitOptions.RemoveEmptyEntries);
    if(parts.Length==4)continue; // strip legacy 3-arg DISP for external tool compatibility
   }
   sb.AppendLine(ln);
  }
  return sb.ToString();
 }

 public static string EnsureAbinInInsText(string rawIns){
  string norm=rawIns.Replace("\r\n","\n").Replace('\r','\n');
  string[] lines=norm.Split('\n');
  for(int i=0;i<lines.Length;i++){
   string t=lines[i].Trim();
   if(t.StartsWith("ABIN",StringComparison.OrdinalIgnoreCase)&&(t.Length==4||t[4]<=' '||t[4]=='!'))return rawIns;
  }
  var sb=new StringBuilder(norm.Length+16);
  bool inserted=false;
  for(int i=0;i<lines.Length;i++){
   string t=lines[i].Trim();
   if(!inserted&&(t.StartsWith("WGHT",StringComparison.OrdinalIgnoreCase)||t.StartsWith("FVAR",StringComparison.OrdinalIgnoreCase)||t.StartsWith("HKLF",StringComparison.OrdinalIgnoreCase))){
    sb.AppendLine("ABIN");
    inserted=true;
   }
   sb.AppendLine(lines[i]);
  }
  if(!inserted)sb.AppendLine("ABIN");
  return sb.ToString();
 }

 public static void ComputeMask(string method,string inputIns,string hklPath,string outputStem,double probeRadius,double truncationRadius,out string stagedInsWithAbin,out string generatedFabPath,bool useGpu=true){
  string mode=(method??"").Trim().ToLowerInvariant();
  if(mode!="platon"&&mode!="squeeze"&&mode!="olex2"&&mode!="mask"&&mode!="smtbx")
   throw new Exception("--compute-mask must be 'olex2' (smtbx.masks) or 'platon' (PLATON/SQUEEZE)");
  string workRoot=Path.Combine(Path.GetTempPath(),"xtr_mask_"+Process.GetCurrentProcess().Id+"_"+Guid.NewGuid().ToString("N").Substring(0,8));
  Directory.CreateDirectory(workRoot);
  try{
   string rawIns=File.ReadAllText(inputIns,Encoding.UTF8);
   string cleanIns=CleanInsForMaskTool(rawIns);
   File.WriteAllText(Path.Combine(workRoot,"maskjob.ins"),cleanIns,new UTF8Encoding(false));
   File.Copy(hklPath,Path.Combine(workRoot,"maskjob.hkl"),true);

   string outDir=Path.GetDirectoryName(Path.GetFullPath(outputStem));
   Directory.CreateDirectory(outDir);
   generatedFabPath=Path.GetFullPath(outputStem+".fab");

   if(mode=="platon"||mode=="squeeze"){
    string platonExe=FindExecutableInPath("platon.exe",Environment.GetEnvironmentVariable("PLATON_EXE"));
    if(platonExe==null)throw new Exception("PLATON not found. Set PATH or PLATON_EXE");
    bool isTwinnedForPlaton=Regex.IsMatch(cleanIns,@"(?im)^\s*(?:TWIN\b|BASF\b|HKLF\s+5\b)");
    string platonTarget="maskjob.ins";
    if(isTwinnedForPlaton){
     string preIns=Regex.Replace(cleanIns,@"(?im)^\s*(?:LIST|ACTA)\b.*$\r?\n?","");
     preIns=Regex.Replace(preIns,@"(?im)^(\s*HKLF\b)","ACTA\nLIST 8\n$1");
     string preInsPath=Path.Combine(workRoot,"maskjob_pre.ins");
     File.WriteAllText(preInsPath,preIns,new UTF8Encoding(false));
     Model mPre=Model.Read(preInsPath,Path.Combine(workRoot,"maskjob.hkl"),0,false);
     using(var gPre=useGpu?new Gpu():null){
      if(gPre!=null)gPre.BindCurrentThread();
      var rPre=new Refiner(mPre,gPre){GenerateMap=false,MaxPeaks=0,ForceCif=true,FastIo=true};
      rPre.Run();
      OutputFiles.Write(Path.Combine(workRoot,"maskjob"),rPre);
     }
     platonTarget="maskjob.cif";
    }
    var psi=new ProcessStartInfo(platonExe,"-q "+platonTarget){
     WorkingDirectory=workRoot,UseShellExecute=false,CreateNoWindow=true,
     RedirectStandardOutput=true,RedirectStandardError=true
    };
    string chkDef=Path.Combine(Path.GetDirectoryName(platonExe),"check.def");
    if(File.Exists(chkDef)&&string.IsNullOrEmpty(Environment.GetEnvironmentVariable("CHECKDEF")))
     psi.EnvironmentVariables["CHECKDEF"]=chkDef;
    using(Process proc=Process.Start(psi)){
     proc.StandardOutput.ReadToEndAsync();
     proc.StandardError.ReadToEndAsync();
     string lisPath=Path.Combine(workRoot,"maskjob_sq.lis");
     string fabPath=Path.Combine(workRoot,"maskjob_sq.fab");
     var sw=Stopwatch.StartNew();
     long prevLen=-1;DateTime prevTime=DateTime.MinValue;long stableSinceMs=-1;
     while(!proc.HasExited){
      bool normalEnd=false;
      if(File.Exists(lisPath)){
       try{
        string lisTxt;
        using(var fs=new FileStream(lisPath,FileMode.Open,FileAccess.Read,FileShare.ReadWrite))
        using(var sr=new StreamReader(fs,Encoding.ASCII))lisTxt=sr.ReadToEnd();
        normalEnd=lisTxt.IndexOf("NORMAL END of PLATON",StringComparison.Ordinal)>=0;
       }catch{}
      }
      if(normalEnd&&File.Exists(fabPath)){
       var ffi=new FileInfo(fabPath);
       if(ffi.Length>0){
        if(ffi.Length==prevLen&&ffi.LastWriteTimeUtc==prevTime){
         if(stableSinceMs<0)stableSinceMs=sw.ElapsedMilliseconds;
         else if(sw.ElapsedMilliseconds-stableSinceMs>=800){
          try{proc.Kill();proc.WaitForExit(2000);}catch{}
          break;
         }
        }else{prevLen=ffi.Length;prevTime=ffi.LastWriteTimeUtc;stableSinceMs=-1;}
       }
      }
      if(sw.ElapsedMilliseconds>180000){
       try{proc.Kill();proc.WaitForExit(2000);}catch{}
       throw new Exception("PLATON SQUEEZE timed out after 180 s");
      }
      Thread.Sleep(150);
     }
     if(!File.Exists(fabPath)||new FileInfo(fabPath).Length==0)
      throw new Exception("PLATON SQUEEZE did not generate a .fab file (no solvent-accessible void found or input rejected)");
     if(!File.Exists(lisPath)||File.ReadAllText(lisPath).IndexOf("NORMAL END of PLATON",StringComparison.OrdinalIgnoreCase)<0)
      throw new Exception("PLATON did not confirm normal completion; no mask published");
     File.Copy(fabPath,generatedFabPath,true);
     string sqfSrc=Path.Combine(workRoot,"maskjob_sqd.sqf");
     if(!File.Exists(sqfSrc))sqfSrc=Path.Combine(workRoot,"maskjob_sq.sqf");
     if(File.Exists(sqfSrc))File.Copy(sqfSrc,Path.GetFullPath(outputStem+"_sqd.sqf"),true);
     string lisOut=Path.GetFullPath(outputStem+"_sq.lis");
     if(File.Exists(lisPath))File.Copy(lisPath,lisOut,true);
    }
   }else{
    string olexDir=Environment.GetEnvironmentVariable("OLEX2_DIR");
    string pylExe=FindExecutableInPath("pyl.exe",
     string.IsNullOrEmpty(olexDir)?null:Path.Combine(olexDir,"pyl.exe"),
     Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.ProgramFiles),"Olex2-1.5","pyl.exe"));
    if(pylExe==null)throw new Exception("Olex2 Python launcher (pyl.exe) not found for standalone --compute-mask olex2; set OLEX2_DIR or run inside Olex2");
    string olexRoot=Path.GetDirectoryName(pylExe);
    string scriptPath=Path.Combine(workRoot,"run_smtbx_mask.py");
    string dataName=Regex.Replace(Path.GetFileName(outputStem),@"[^A-Za-z0-9_-]","_");
    if(dataName.Length==0)dataName="xtalrefine";
    File.WriteAllText(scriptPath,BuildSmtbxScript(probeRadius,truncationRadius,dataName),new UTF8Encoding(false));
    var psi=new ProcessStartInfo(pylExe,"\""+scriptPath+"\""){
     WorkingDirectory=workRoot,UseShellExecute=false,CreateNoWindow=true,
     RedirectStandardOutput=true,RedirectStandardError=true
    };
    string pyHome=Path.Combine(olexRoot,"Python");
    string cctbxBuild=Path.Combine(olexRoot,@"cctbx\cctbx_build");
    string cctbxSrc=Path.Combine(olexRoot,@"cctbx\cctbx_sources");
    psi.EnvironmentVariables["PYTHONHOME"]=pyHome;
    psi.EnvironmentVariables["LIBTBX_BUILD"]=cctbxBuild;
    psi.EnvironmentVariables["PYTHONPATH"]=string.Join(";",new[]{cctbxSrc,Path.Combine(cctbxBuild,"lib"),Path.Combine(pyHome,"Lib"),Path.Combine(pyHome,@"Lib\site-packages")});
    psi.EnvironmentVariables["PATH"]=string.Join(";",new[]{olexRoot,pyHome,Path.Combine(cctbxBuild,"lib"),Path.Combine(cctbxBuild,"bin"),Environment.GetEnvironmentVariable("PATH")??""});
    using(Process proc=Process.Start(psi)){
     proc.StandardOutput.ReadToEndAsync();
     proc.StandardError.ReadToEndAsync();
     if(!proc.WaitForExit(180000)){
      try{proc.Kill();}catch{}
      throw new Exception("Olex2 smtbx.masks timed out after 180 s");
     }
     string errFile=Path.Combine(workRoot,"smtbx_error.txt");
     if(File.Exists(errFile))throw new Exception("Olex2 smtbx.masks failed: "+File.ReadAllText(errFile));
     string fabPath=Path.Combine(workRoot,"maskjob.fab");
     if(proc.ExitCode!=0||!File.Exists(fabPath)||new FileInfo(fabPath).Length==0)
      throw new Exception("Olex2 smtbx.masks did not produce a .fab file (exit code "+proc.ExitCode+")");
     File.Copy(fabPath,generatedFabPath,true);
     string sqfSrc=Path.Combine(workRoot,"maskjob.sqf");
     if(File.Exists(sqfSrc))File.Copy(sqfSrc,Path.GetFullPath(outputStem+".sqf"),true);
    }
   }
   stagedInsWithAbin=Path.GetFullPath(outputStem+".abin_staged.ins");
   File.WriteAllText(stagedInsWithAbin,EnsureAbinInInsText(rawIns),new UTF8Encoding(false));
  }finally{
   try{if(Directory.Exists(workRoot))Directory.Delete(workRoot,true);}catch{}
  }
 }

 static string BuildSmtbxScript(double solvR,double truncR,string dataName){
  return string.Format(Model.CI,
@"import sys, traceback
try:
    from iotbx.shelx import hklf as shelx_hklf
    from cctbx import xray, miller
    from cctbx.array_family import flex
    from cctbx.eltbx import van_der_waals_radii
    from smtbx import masks
    from libtbx.utils import xfrange
    from scitbx.math import approx_equal_relatively
    from iotbx.cif import model as cif_model

    xs = xray.structure.from_shelx(filename='maskjob.ins')
    xs.scattering_type_registry(table='it1992')
    hkl_in = shelx_hklf.reader(file_name='maskjob.hkl')
    fo2 = hkl_in.as_miller_arrays(crystal_symmetry=xs.crystal_symmetry())[0].set_observation_type_xray_intensity()
    fo2_merged = fo2.merge_equivalents(algorithm='shelx').array().average_bijvoet_mates()
    msk = masks.mask(xs, fo2_merged, use_set_completion=True)
    vdw = dict(van_der_waals_radii.vdw.table)
    solv_r = {0:G12}
    trunc_r = {1:G12}
    msk.compute(solvent_radius=solv_r, shrink_truncation_radius=trunc_r, resolution_factor=0.25,
                atom_radii_table=vdw, use_space_group_symmetry=True)
    if msk.n_voids() <= 0:
        raise RuntimeError('No solvent-accessible voids found')
    f_calc_set = msk.complete_set if msk.use_set_completion else msk.fo2.set()
    msk.f_calc = f_calc_set.structure_factors_from_scatterers(xs, algorithm='direct').f_calc()
    f_obs = msk.f_obs()
    msk.scale_factor = flex.sum(f_obs.data()) / flex.sum(flex.abs(msk.f_calc.data()))
    f_obs_minus_f_calc = f_obs.f_obs_minus_f_calc(1.0 / msk.scale_factor, msk.f_calc)
    msk.fft_scale = xs.unit_cell().volume() / msk.crystal_gridding.n_grid_points()
    eps_min = 2.0
    grid_pts = msk.flood_fill.grid_points_per_void()
    n_solv = msk.n_solvent_grid_points()
    prev_x = msk.n_voids() * [0]
    msk._electron_counts_per_void = msk.n_voids() * [0]
    grid_scale = msk.crystal_gridding.n_grid_points() / (msk.crystal_gridding.n_grid_points() - n_solv)
    for i in range(100):
        msk.diff_map = miller.fft_map(msk.crystal_gridding, f_obs_minus_f_calc)
        msk.diff_map.apply_volume_scaling()
        masked_diff_map = msk.diff_map.real_map_unpadded().set_selected(msk.mask.data.as_double() == 0, 0)
        msk.f_000 = 0
        for j in range(msk.n_voids()):
            sel = msk.mask.data == j + 2
            if msk.exclude_void_flags[j]:
                masked_diff_map.set_selected(sel, 0)
                continue
            dm = masked_diff_map.deep_copy().set_selected(~sel, 0)
            f000 = flex.sum(dm) * msk.fft_scale
            f000_s = f000 * grid_scale
            if i > 0 and f000_s - prev_x[j] < 0.1:
                if f000_s < 0:
                    masked_diff_map.set_selected(sel, 0)
                    msk.exclude_void_flags[j] = True
                    msk._electron_counts_per_void[j] = 0
                    n_solv -= grid_pts[j]
                    if msk.crystal_gridding.n_grid_points() > n_solv:
                        grid_scale = msk.crystal_gridding.n_grid_points() / (msk.crystal_gridding.n_grid_points() - n_solv)
                prev_x[j] = f000_s
                continue
            msk.f_000 += f000
            prev_x[j] = f000_s
            msk._electron_counts_per_void[j] = f000_s
        f000_s = msk.f_000 * grid_scale
        if msk.f_000_s is not None and approx_equal_relatively(msk.f_000_s, f000_s, 0.001):
            msk.f_000_s = f000_s
            break
        msk.f_000_s = f000_s
        masked_diff_map.add_selected(msk.mask.data.as_double() > 0, msk.f_000_s / xs.unit_cell().volume())
        msk._f_mask = f_obs.structure_factors_from_map(map=masked_diff_map)
        msk._f_mask *= msk.fft_scale
        min_res = 1000.0
        sc_min = msk.scale_factor
        for eps in xfrange(eps_min, 0.9, -0.2):
            fm = msk.f_model(epsilon=eps)
            sc = flex.sum(f_obs.data()) / flex.sum(flex.abs(fm.data()))
            sfo = (1.0 / sc) * flex.abs(f_obs.data())
            res = flex.sum(flex.abs(sfo - flex.abs(fm.data()))) / flex.sum(sfo)
            if res < min_res:
                min_res = res; sc_min = sc; eps_min = eps
        msk.scale_factor = sc_min
        f_model = msk.f_model(epsilon=eps_min)
        f_obs = msk.f_obs()
        f_obs_minus_f_calc = f_obs.phase_transfer(f_model).f_obs_minus_f_calc(1.0 / msk.scale_factor, msk.f_calc)
    msk.f_000_s = 0
    for j in range(msk.n_voids()):
        msk._electron_counts_per_void[j] = round(msk._electron_counts_per_void[j], 1)
        msk.f_000_s += msk._electron_counts_per_void[j]
    f_mask = msk.f_mask()
    with open('maskjob.fab', 'w', encoding='ascii', newline='\n') as f:
        for idx, h in enumerate(f_mask.indices()):
            f.write('%d %d %d %.4f %.4f\n' % (h[0], h[1], h[2], f_mask.data()[idx].real, f_mask.data()[idx].imag))
        f.write('0 0 0 0.0 0.0\n')
    cb = cif_model.block()
    cb['_smtbx_masks_void_probe_radius'] = solv_r
    cb['_smtbx_masks_void_truncation_radius'] = trunc_r
    cb.update(msk.as_cif_block())
    cf = cif_model.cif()
    cf['{2}'] = cb
    with open('maskjob.sqf', 'w', encoding='ascii', newline='\n') as f:
        print(cf, file=f)
except Exception as e:
    with open('smtbx_error.txt', 'w', encoding='utf-8') as ef:
        ef.write(str(e) + '\n' + traceback.format_exc())
    sys.exit(2)
",solvR,truncR,dataName);
 }
}
}
