using System;
using System.Reflection;
using XtalRefine;
public static class TrialDispatchProbe {
 public static int Main(){
  var k=typeof(Gpu).GetMethod("UseWarpTrial",BindingFlags.Static|BindingFlags.NonPublic);
  int checks=0;
  foreach(int sm in new[]{0,24,48,84}){
   foreach(int n in new[]{0,1,32,1536,3072,3073,4608,4609,6144,6145,9216,9217,12000}){
    foreach(int na in new[]{1,95,96,100,101,1385}){
     bool expected=sm==48&&na<=100&&n>0&&(n<=4608||(n>=6145&&n<=9216));
     if((bool)k.Invoke(null,new object[]{sm,n,na})!=expected)throw new Exception("dispatch boundary");
     checks++;
    }
   }
  }
  Console.WriteLine("PASS {0} dispatch decisions",checks);
  return 0;
 }
}
