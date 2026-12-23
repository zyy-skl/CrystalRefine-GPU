using System;
using System.IO;
using System.Linq;
using System.Collections.Generic;
using System.Runtime.InteropServices;

namespace XtalRefine {
// Stage even a first run. A failed writer or changed HKL must never expose
// partially generated RES/CIF/FCF files at the working basename.
public static class OutputFiles {
 public static readonly string[] Suffixes={".absolute.txt",".absolute.csv",".res",".lst",".fcf",".phases.fcf",".cif",".intensities.fcf",".ccp4",".peaks.csv",".planes.csv",".cycles.csv",".parameters.csv",".restraints.csv",".reflections.csv",".outliers.csv",".outliers.html",".reflection_selection.csv",".reflection-summary.json",".uncertainty-summary.json","_tables.html",".error.txt"};
 internal static readonly string[] MaskSuffixes={".fab",".sqf","_sqd.sqf","_sq.sqf","_sq.lis"};
 // Dispose only after the input lease releases its staged INS/FAB/SQF handles.
 internal sealed class MaskStage : IDisposable {
  public string Stem {get;private set;}
  public string Create(string output){
   string dir=Path.Combine(Path.GetDirectoryName(output),".xtr-mask-"+Guid.NewGuid().ToString("N").Substring(0,12));
   Directory.CreateDirectory(dir);
   Stem=Path.Combine(dir,Path.GetFileName(output));
   return Stem;
  }
  public void Dispose(){
   if(Stem==null)return;
   try{
    foreach(string suffix in MaskSuffixes)File.Delete(Stem+suffix);
    File.Delete(Stem+".abin_staged.ins");
    Directory.Delete(Path.GetDirectoryName(Stem),false);
   }catch(Exception err){Console.WriteLine("WARNING: check mask staging area "+Stem+" ("+err.Message+")");}
  }
 }
 public static void Write(string output,Refiner refiner){Write(output,refiner,null);}
 // Only move known, fully written private files on the same volume.
 // MoveFileW never replaces a file created between inspection and commit.
 [DllImport("kernel32.dll",EntryPoint="MoveFileW",ExactSpelling=true,CharSet=CharSet.Unicode,SetLastError=true)]
 static extern bool MoveStagedFile(string source,string destination);
 static void PublishFile(string source,string destination){
  if(Environment.OSVersion.Platform!=PlatformID.Win32NT||source.Length>=260||destination.Length>=260){
   File.Move(source,destination);return;
  }
  if(!MoveStagedFile(source,destination)){
   int code=Marshal.GetLastWin32Error();
   throw new IOException("Could not publish "+destination,new System.ComponentModel.Win32Exception(code));
  }
 }
 static bool MayHavePriorFiles(string dir,string name,string[] suffixes){
  // A single bounded scan is sufficient to rule out older generations
  // in empty directories and directories containing only an INS/HKL.
  try{
   int inspected=0;
   foreach(string f in Directory.EnumerateFileSystemEntries(dir,name+"*")){
    if(++inspected>32)return true;
    string file=Path.GetFileName(f);
    if(!file.StartsWith(name,StringComparison.OrdinalIgnoreCase))return true;
    string ext=file.Substring(name.Length);
    foreach(string s in suffixes)if(string.Equals(s,ext,StringComparison.OrdinalIgnoreCase))return true;
   }
   return false;
  }catch(UnauthorizedAccessException){return true;}catch(IOException){return true;}
 }
 static string HistoryPath(string dir,string name){
  return Path.Combine(dir,"xtalrefine_history",name,DateTime.Now.ToString("yyyyMMdd-HHmmss-fffffff")+"-"+Guid.NewGuid().ToString("N").Substring(0,6));
 }
 static HashSet<string> StagedNames(string work){
  try{
   var names=new HashSet<string>(StringComparer.OrdinalIgnoreCase);
   foreach(var file in Directory.EnumerateFiles(work))names.Add(Path.GetFileName(file));
   return names;
  }catch(UnauthorizedAccessException){return null;}catch(IOException){return null;}
 }
 internal static void Write(string output,Refiner refiner,string maskStem){
  output=Path.GetFullPath(output);
  string dir=Path.GetDirectoryName(output), name=Path.GetFileName(output);
  // In a new output directory the entire result set can be committed
  // in one rename. Existing directories, including empty directories,
  // are never renamed. If a concurrent writer creates the destination,
  // Directory.Move fails without overwriting their files.
  bool newDirectory=maskStem==null&&!Directory.Exists(dir)&&Directory.GetParent(dir)!=null;
  string work=Path.Combine(newDirectory?Directory.GetParent(dir).FullName:dir,".xtr-"+Guid.NewGuid().ToString("N").Substring(0,12));
  string staged=Path.Combine(work,name);
  string archive=null,previous=null;
  var suffixes=maskStem==null?Suffixes:Suffixes.Concat(MaskSuffixes).ToArray();
  var old=new Dictionary<string,string>();
  var changed=new List<string>();
  bool published=false,movedDirectory=false;
  Directory.CreateDirectory(work);
  try{
   if(maskStem!=null){
    var mask=new FileInfo(maskStem+".fab");
    if(!mask.Exists||mask.Length==0)
     throw new IOException("No completed solvent mask to publish");
    foreach(string suffix in MaskSuffixes){
     if(File.Exists(maskStem+suffix))File.Copy(maskStem+suffix,staged+suffix,false);
    }
   }
StageWatch.Next("write");
   refiner.Write(staged);
StageWatch.Next("publish");
   var result=new FileInfo(staged+".res");
   if(!result.Exists||result.Length==0)
    throw new IOException("Missing or empty staged RES");
   var ready=newDirectory?null:StagedNames(work);
   bool prior=!newDirectory&&MayHavePriorFiles(dir,name,suffixes);
   refiner.ValidateInputSnapshot();
   if(newDirectory){
    Directory.Move(work,dir);
    published=movedDirectory=true;
    return;
   }
   if(refiner.Uncertainty!=null&&refiner.Uncertainty.CovarianceValid==false&&
      (File.Exists(output+".res")||File.Exists(output+".cif"))){
    archive=HistoryPath(dir,name);
    Directory.CreateDirectory(archive);
    string diagnostic=Path.Combine(archive,"diagnostic");
    Directory.Move(work,diagnostic);published=movedDirectory=true;
    throw new IOException("Covariance unavailable. Prior work retained. Diagnostic files: "+diagnostic);
   }
   foreach(string suffix in suffixes){
    string destination=output+suffix, source=staged+suffix;
    bool hasDest=prior&&File.Exists(destination);
    bool hasSource=ready!=null?ready.Contains(name+suffix):File.Exists(source);
    if(!hasDest&&!hasSource)continue;
    if(hasDest){
     if(old.Count==0){
      archive=HistoryPath(dir,name);
      previous=Path.Combine(archive,"previous");
      Directory.CreateDirectory(previous);
     }
     string backup=Path.Combine(previous,name+suffix);
     File.Move(destination,backup);
     old[suffix]=backup;
     // Register the old file BEFORE attempting to publish its replacement.
     changed.Add(suffix);
    }
    if(hasSource){
     PublishFile(source,destination);
     if(!hasDest)changed.Add(suffix);
    }
   }
   published=true;
  }catch(Exception failure){
   var errors=new List<Exception>();
   foreach(string suffix in changed.AsEnumerable().Reverse()){
    string destination=output+suffix;
    try{
     if(old.ContainsKey(suffix))File.Copy(old[suffix],destination,true);
     else if(File.Exists(destination))File.Delete(destination);
    }catch(Exception rollbackError){errors.Add(rollbackError);}
   }
   if(errors.Count>0){
    errors.Insert(0,failure);
    throw new AggregateException("Rollback incomplete. Check working files and saved originals under "+previous,errors);
   }
   throw;
  }finally{
   try{
    if(!published)foreach(string suffix in suffixes)File.Delete(staged+suffix);
    if(!movedDirectory&&Directory.Exists(work))Directory.Delete(work,false);
   }catch(Exception cleanupError){
    Console.WriteLine("WARNING: staging cleanup incomplete at "+work+" ("+cleanupError.Message+")");
   }
  }
  if(old.Count!=0)Console.WriteLine("History archived: "+archive);
 }
}
}
