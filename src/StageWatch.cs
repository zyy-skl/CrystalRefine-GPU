using System;
using System.Collections.Generic;
using System.Globalization;
using System.Runtime.InteropServices;
using System.Diagnostics;
using System.Text;
namespace XtalRefine {
static class StageWatch {
 [DllImport("nvcuda.dll")] static extern int cuEventCreate(out IntPtr e,uint flags);
 [DllImport("nvcuda.dll")] static extern int cuEventRecord(IntPtr e,IntPtr stream);
 [DllImport("nvcuda.dll")] static extern int cuEventElapsedTime(out float ms,IntPtr x,IntPtr y);
 [DllImport("nvcuda.dll")] static extern int cuEventSynchronize(IntPtr e);
 [DllImport("nvcuda.dll")] static extern int cuEventDestroy_v2(IntPtr e);
 static readonly Dictionary<string,double> sums=new Dictionary<string,double>();
 static readonly List<IntPtr> ev=new List<IntPtr>();
 static readonly List<string> tags=new List<string>();
 static long last;
 static string label;
 static bool active,record;
 static int cur;
 static readonly string level=Environment.GetEnvironmentVariable("XTR_DETAIL");
 static readonly bool detailed=level=="1";
 static readonly bool enabled=detailed||level=="0";
 public static long Now(){return Stopwatch.GetTimestamp();}
 static double Ms(long x){return (x*1000.0)/Stopwatch.Frequency;}
 static void Add(string tag,double cost){double val;sums.TryGetValue(tag,out val);sums[tag]=val+cost;}
 public static void ParallelCost(string name,long start){long now=Now();if(active)lock(sums){Add("aux_"+name,Ms(now-start));}}
 public static void Count(string name){if(active)lock(sums){Add("n_"+name,1.0);}}
 public static void Begin(){if(!enabled)return;lock(sums)sums.Clear();tags.Clear();cur=0;record=false;active=true;last=Now();label="entry";}
 public static void Next(string name){if(!active)return;long t=Now();lock(sums)Add("wall_"+label,Ms(t-last));label=name;last=t;}
 static void Check(int rc){if(rc!=0)throw new Exception("cuda event error "+rc);}
 static void Grow(int n){while(ev.Count<n){IntPtr e;Check(cuEventCreate(out e,0));ev.Add(e);}}
 public static void Arm(){if(!active||!detailed)return;Grow(512);record=true;}
 static void Mark(){if(cur==ev.Count)Grow(cur+128);Check(cuEventRecord(ev[cur++],IntPtr.Zero));}
 public static void G(string name){if(!record)return;if((cur&1)!=0)throw new Exception("nested measurement "+name);tags.Add(name);Mark();}
 public static void H(){if(!record)return;if((cur&1)!=1)throw new Exception("orphan end");Mark();}
 public static void Drain(bool release){
  if(!record)return;
  record=false;
  if(cur!=tags.Count*2)throw new Exception("incomplete GPU events");
  if(cur>0)Check(cuEventSynchronize(ev[cur-1]));
  lock(sums){
   for(int j=0;j<tags.Count;j++){float ms;Check(cuEventElapsedTime(out ms,ev[2*j],ev[2*j+1]));Add("gpu_"+tags[j],ms);Add("calls_"+tags[j],1);}
  }
  if(release){foreach(IntPtr x in ev)Check(cuEventDestroy_v2(x));ev.Clear();}
 }
 public static void Emit(){
  if(!active)return;Next("none");active=false;StringBuilder b=new StringBuilder("__PROFILE__");
  lock(sums)foreach(var a in sums)b.Append('\t').Append(a.Key).Append('=').Append(a.Value.ToString("R",CultureInfo.InvariantCulture));
  Console.WriteLine(b.ToString());
 }
}
}
