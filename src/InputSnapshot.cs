using System;
using System.IO;
using System.Linq;
using System.Text;
using System.Security.Cryptography;
using System.Collections.Generic;
namespace XtalRefine {
// Windows CLI / worker: retain deny-write and deny-delete handles through publication.
// Library calls outside an input lease use a content check at commit.
internal sealed class InputLease : IDisposable {
 [ThreadStatic] internal static InputLease Current;
 readonly Dictionary<string,FileStream> handles=new Dictionary<string,FileStream>(StringComparer.OrdinalIgnoreCase);
 public InputLease(){if(Current!=null)throw new InvalidOperationException("Nested input lease");Current=this;}
 internal FileStream Lock(string path){
  path=Path.GetFullPath(path);
  FileStream f;
  if(!handles.TryGetValue(path,out f)){
   f=new FileStream(path,FileMode.Open,FileAccess.Read,FileShare.Read,65536,FileOptions.SequentialScan);
   handles.Add(path,f);
  }
  return f;
 }
 internal bool WorkerJob,CompactHkl;
 internal string Temporary;
 public void Dispose(){Current=null;foreach(var f in handles.Values)f.Dispose();handles.Clear();if(Temporary!=null)try{File.Delete(Temporary);}catch(IOException){}}
}
public sealed partial class Model {
 internal string InsSha256,SqfSha256;
 private InputLease sourceLease;
 internal static string Digest(byte[] data){
  using(var s=new SHA256Cng())return BitConverter.ToString(s.ComputeHash(data)).Replace("-","").ToLowerInvariant();
 }
 internal byte[] Snapshot(string file,out string hash){
  byte[] bytes;
  if(sourceLease==null)bytes=File.ReadAllBytes(file);
  else {
   FileStream f=sourceLease.Lock(file);f.Position=0;
   bytes=new byte[checked((int)f.Length)];
   int p=0;
   while(p<bytes.Length){int n=f.Read(bytes,p,bytes.Length-p);if(n==0)throw new EndOfStreamException(file);p+=n;}
  }
  hash=Digest(bytes);return bytes;
 }
 internal static string Decode(byte[] data){
  using(var t=new StreamReader(new MemoryStream(data,false),Encoding.UTF8,true))return t.ReadToEnd();
 }
 string[] ReadInput(){
  sourceLease=InputLease.Current;
  var data=Snapshot(Input,out InsSha256);
  var lines=new List<string>();
  using(var rd=new StreamReader(new MemoryStream(data,false),Encoding.UTF8,true)){
   string s;while((s=rd.ReadLine())!=null)lines.Add(s);
  }
  return lines.ToArray();
 }
 static void RequireUnchanged(string path,string digest){
  if(digest!=null&&Digest(File.ReadAllBytes(path))!=digest)
   throw new IOException("Input changed during refinement; refusing to publish. Reload "+path);
 }
 internal void ValidateSources(){
  if(sourceLease!=null&&sourceLease==InputLease.Current)return;
  RequireUnchanged(Input,InsSha256);RequireUnchanged(Hkl,HklSha256);
  RequireUnchanged(FabPath,FabSha256);RequireUnchanged(CompanionSqfPath,SqfSha256);
 }
 internal string HklfCacheKey(){
  return TwinStatisticsDomain+"|"+HklfCode+"|"+HklfScale.ToString("R",CI)+"|"+HklfWeightScale.ToString("R",CI)+"|"+
   (HklfMatrix==null?"I":string.Join(",",HklfMatrix.Select(x=>x.ToString("R",CI))));
 }
}
public sealed partial class Refiner {
 public void ValidateInputSnapshot(){model.ValidateSources();}
}
}