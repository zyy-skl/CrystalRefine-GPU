using System;
using System.IO;
using System.Linq;
using System.Globalization;
using System.Threading;
using System.Threading.Tasks;

[assembly: System.Reflection.AssemblyTitle("XtalRefine")]
[assembly: System.Reflection.AssemblyProduct("XtalRefine")]
[assembly: System.Reflection.AssemblyDescription("Full-matrix least-squares refinement of single-crystal structures")]
[assembly: System.Reflection.AssemblyVersion("0.14.0.1")]
[assembly: System.Reflection.AssemblyFileVersion("0.14.0.1")]
[assembly: System.Reflection.AssemblyInformationalVersion(XtalRefine.Program.Version)]

namespace XtalRefine {
public static class Program {
 public const string Version="0.14.0-beta.1";
 static void CheckBackend(string backend){
  if(backend!="auto"&&backend!="gpu"&&backend!="cpu")throw new ArgumentException("--backend must be auto, gpu or cpu");
 }
 // Fall back only during CUDA bring-up, before doing work on the model.
 // Never retry numerical failures, bad inputs or publication errors on CPU.
 static Gpu OpenGpu(bool automatic,bool preboost){
  try{
   Gpu g=new Gpu();
   try{if(preboost)g.PreboostAsync();return g;}catch{g.Dispose();throw;}
  }catch(Exception error){
   if(!automatic)throw;
   string reason=error.Message.Replace('\r',' ').Replace('\n',' ').Replace('\t',' ');
   if(reason.Length>220)reason=reason.Substring(0,220);
   Console.WriteLine("WARNING: CUDA initialization unavailable. Falling back to CPU FP64. "+reason);
   return null;
  }
 }
 static int ExecuteJob(string[] args,ref Gpu sharedGpu,bool ownGpu,out string failedOutput){
  using(var maskFiles=new OutputFiles.MaskStage())
  using(var lease=new InputLease()){
  lease.WorkerJob=!ownGpu;
  failedOutput=null;
  bool compare=args[0]=="--compare";string name=compare?args[1]:args[0];string input=Path.GetFullPath(name);if(!File.Exists(input)){input=name.EndsWith(".ins",StringComparison.OrdinalIgnoreCase)?input:Path.GetFullPath(name+".ins");}string stem=Path.Combine(Path.GetDirectoryName(input),Path.GetFileNameWithoutExtension(input));string hkl=stem+".hkl",backend="auto",explicitFab=null,computeMask=null;double maskRadius=1.2,maskTruncation=1.2;int cycles=-1,peaks=20;bool normal=false,optimize=false,map=true,forceCif=false,refineFlack=false,tabulatedMu=false,fastIo=false,allowExtreme=false,literalRigu=false,requireConvergence=false;string output=stem;
  for(int i=compare?2:1;i<args.Length;i++){string key=args[i];switch(key){case "--require-convergence":requireConvergence=true;break;case "--backend":backend=args[++i].ToLowerInvariant();break;case "--cycles":cycles=int.Parse(args[++i],CultureInfo.InvariantCulture);break;case "--output":output=Path.GetFullPath(args[++i]);break;case "--hkl":hkl=Path.GetFullPath(args[++i]);break;case "--fab":explicitFab=Path.GetFullPath(args[++i]);break;case "--compute-mask":computeMask=args[++i];break;case "--mask-radius":maskRadius=double.Parse(args[++i],CultureInfo.InvariantCulture);if(!(maskRadius>0.1&&maskRadius<=10.0))throw new Exception("--mask-radius must be in (0.1, 10]");break;case "--mask-truncation":maskTruncation=double.Parse(args[++i],CultureInfo.InvariantCulture);if(!(maskTruncation>0.1&&maskTruncation<=10.0))throw new Exception("--mask-truncation must be in (0.1, 10]");break;case "--normal-scattering":normal=true;break;case "--optimize-weights":optimize=true;break;case "--refine-flack":refineFlack=true;break;case "--cif":forceCif=true;break;case "--tabulated-mu":tabulatedMu=true;break;case "--literal-rigu":literalRigu=true;break;case "--allow-extreme-restraints":allowExtreme=true;break;case "--fast-io":fastIo=true;break;case "--no-map":map=false;break;case "--peaks":peaks=int.Parse(args[++i],CultureInfo.InvariantCulture);if(peaks<0||peaks>100)throw new Exception("--peaks must be 0..100");break;default:throw new Exception("Unknown option: "+key);}}
  failedOutput=output;
  CheckBackend(backend);
  if(compare&&(backend=="cpu"||!ownGpu&&sharedGpu==null))throw new Exception("--compare needs an active GPU");
  if(!ownGpu&&backend=="gpu"&&sharedGpu==null)throw new Exception("CPU worker cannot run a GPU-only request. Restart with --worker --backend gpu.");
  if(!ownGpu&&backend=="auto")backend=sharedGpu==null?"cpu":"gpu";
  if(!File.Exists(input)||!File.Exists(hkl))throw new Exception("Input INS/HKL not found: "+input+" / "+hkl);
  if(Path.GetFullPath(output+".res").Equals(input,StringComparison.OrdinalIgnoreCase))throw new Exception("Output .res must not overwrite the input model; specify --output with another basename");
  if(backend=="gpu"&&!compare&&sharedGpu!=null)sharedGpu.PreboostAsync();
  Task<Gpu> gpuTask=(backend!="cpu"&&!compare&&sharedGpu==null)?
      Task.Run(()=>OpenGpu(backend=="auto",true)):null;
  Model m;
  string stagedMaskIns=null;
  try{
   string readInput=input,readFab=explicitFab;
   if(!string.IsNullOrEmpty(computeMask)){
    // Mask calculation can start a GPU pre-pass. Resolve auto first.
    if(gpuTask!=null){sharedGpu=gpuTask.GetAwaiter().GetResult();gpuTask=null;backend=sharedGpu==null?"cpu":"gpu";}
    lease.Lock(input);lease.Lock(hkl);
    string genFab;
    SolventMaskCliGenerator.ComputeMask(computeMask,input,hkl,maskFiles.Create(output),maskRadius,maskTruncation,out stagedMaskIns,out genFab,backend=="gpu");
    lease.Temporary=stagedMaskIns;readInput=stagedMaskIns;readFab=genFab;
   }
StageWatch.Next("ins");
   lease.CompactHkl=fastIo&&!compare;
   m=Model.Read(readInput,hkl,cycles,normal,readFab,literalRigu);if(maskFiles.Stem!=null)m.PublishedFabPath=output+".fab";if(tabulatedMu)Absorption.UseTabulated(m);AbsorptionResult absorption=Absorption.Calculate(m);m.CalculatedMu=absorption.Available?absorption.Mu:double.NaN;if(!absorption.Available&&!string.IsNullOrEmpty(absorption.Details))m.Notices.Add(absorption.Details);if(refineFlack)m.EnableInversionTwin();
  }
  catch{
   if(gpuTask!=null)try{sharedGpu=gpuTask.GetAwaiter().GetResult();}catch{}
   if(ownGpu&&sharedGpu!=null){sharedGpu.Dispose();sharedGpu=null;}
   throw;
  }
  if(compare){
   if(sharedGpu!=null){sharedGpu.BindCurrentThread();return Tests.Compare(m,sharedGpu,true);}
   using(var g=new Gpu())return Tests.Compare(m,g,true);
  }
StageWatch.Next("gpu_join");
  if(gpuTask!=null)sharedGpu=gpuTask.GetAwaiter().GetResult();
  Gpu activeGpu=backend=="cpu"?null:sharedGpu;
  string termination=null;
  Task release=null;
  try{
   if(activeGpu!=null){activeGpu.BindCurrentThread();if(!compare)activeGpu.Synchronize();}
StageWatch.Next("instrument");
   var refiner=new Refiner(m,activeGpu){OptimizeWeights=optimize,GenerateMap=map,MaxPeaks=peaks,ForceCif=forceCif,FastIo=fastIo,CompactDiagnostics=fastIo,AllowExtremeRestraints=allowExtreme};
   if(activeGpu!=null)StageWatch.Arm();
   StageWatch.Next("setup");
   refiner.Run();
   termination=refiner.Uncertainty==null?null:refiner.Uncertainty.Termination;
   // Only LIST 4 takes all FCF values from the completed host evaluation.
   // Other LIST modes can still submit kernels for phases or detwinning.
   // Leave the device alive if the map writer could need a lazy read.
   if(ownGpu&&activeGpu!=null&&m.ListCode==4&&
      (refiner.Map==null||refiner.Map.CanWriteWithoutDevice(fastIo))){
    StageWatch.Next("instrument");
    StageWatch.Drain(true);
    // Dispose binds this context on its own thread. Nothing may enqueue
    // CUDA work after this point, including on a failed publication.
    release=Task.Run((Action)activeGpu.Dispose);
    sharedGpu=null;
   }
   StageWatch.Next("publish");OutputFiles.Write(output,refiner,maskFiles.Stem);
  }finally{
   try{
    if(release==null){StageWatch.Next("instrument");StageWatch.Drain(ownGpu);}
   }finally{
    StageWatch.Next("cleanup");
    if(release!=null)release.GetAwaiter().GetResult();
    else if(ownGpu&&sharedGpu!=null){sharedGpu.Dispose();sharedGpu=null;}
   }
  }
StageWatch.Next("cleanup");
  Console.WriteLine("Result: "+output+".res");if(m.GenerateCif||forceCif)Console.WriteLine("CIF: "+output+".cif");else Console.WriteLine("No ACTA: CIF not generated.");
  if(requireConvergence&&termination!="shift_tests_passed"){
   Console.WriteLine("Review: --require-convergence not satisfied ("+(termination??"unknown")+"). Outputs retained.");
   return 3;
  }
  return 0;
  }
 }
 static void WarmupWorkerJit(Gpu gpu){
  string tmpDir=Path.Combine(Path.GetTempPath(),"xtr_warmup_"+Guid.NewGuid().ToString("N"));
  TextWriter savedOut=Console.Out;
  try{
   Directory.CreateDirectory(tmpDir);
   // Warm the normal worker path once, using the synthetic ACTA model.
   // Keep allocations demand-driven so idle sessions do not reserve a large pool.
   Console.SetOut(TextWriter.Null);
   string ins2=Path.Combine(tmpDir,"w2.ins"),hkl2=Path.Combine(tmpDir,"w2.hkl");
   var sbIns=new System.Text.StringBuilder("TITL warm96\nCELL 0.71073 15.0 15.0 15.0 90 90 90\nZERR 2 0.001 0.001 0.001 0 0 0\nLATT 1\nSFAC C O\nUNIT 30 2\nL.S. 1\nACTA\nEXTI 0.001\nWGHT 0.05 0\nSIMU 0.04 0.08 2.0\nRIGU 0.004 0.004\nSADI 0.02 C1 C2 C2 C3 C3 C4\nFVAR 1.0\n");
   for(int a=1;a<=16;a++){
    double fx=0.10+0.06*((a-1)%4),fy=0.10+0.06*(((a-1)/4)%4),fz=0.12+0.015*a;
    sbIns.AppendFormat(CultureInfo.InvariantCulture,"{0}{1} {2} {3:F4} {4:F4} {5:F4} 11 0.03 0.03 0.03 0 0 0\n",a==16?"O":"C",a,a==16?2:1,fx,fy,fz);
   }
   sbIns.Append("HKLF 4\nEND\n");
   File.WriteAllText(ins2,sbIns.ToString());
   var sbHkl=new System.Text.StringBuilder();
   for(int h=-8;h<=8;h++)for(int k=-8;k<=8;k++)for(int l=0;l<=6;l++){if(h==0&&k==0&&l==0)continue;double f2=50.0+((h*h+k*k+l*l)%37)*3.0;sbHkl.AppendFormat(CultureInfo.InvariantCulture,"{0,4}{1,4}{2,4}{3,8:F2}    2.00\n",h,k,l,f2);}
   sbHkl.Append("   0   0   0    0.00    0.00\n");
   File.WriteAllText(hkl2,sbHkl.ToString());
   Parallel.For(0,Math.Max(2,Environment.ProcessorCount),ti=>{});
   string unusedFail;
   ExecuteJob(new[]{ins2,"--output",Path.Combine(tmpDir,"wo2"),"--fast-io"},ref gpu,false,out unusedFail);
   int n=96;var idH=new double[n*n];var idB=new double[n];double[] dStep;
   for(int i=0;i<n;i++){idH[i*n+i]=1.0;idB[i]=0.01;}
   gpu.Solve(idH,idB,n,1e-3,out dStep,false);
   gpu.Synchronize();
  }catch(Exception error){
   savedOut.WriteLine("WARNING: Worker warm-up incomplete ("+error.GetType().Name+"). First refinement may take longer.");
  }finally{
   Console.SetOut(savedOut);
   try{if(Directory.Exists(tmpDir))Directory.Delete(tmpDir,true);}catch{}
  }
 }
 static int RunWorker(string[] args){
  if(args.Length!=1&&(args.Length!=3||args[1]!="--backend"))throw new ArgumentException("Usage: --worker [--backend auto|gpu|cpu]");
  string backend=args.Length==1?"auto":args[2].ToLowerInvariant();
  CheckBackend(backend);
  Gpu persistentGpu=null;
  try{
   if(backend!="cpu")persistentGpu=OpenGpu(backend=="auto",false);
   if(persistentGpu!=null){
    persistentGpu.ConfigureWorkerCache();
    WarmupWorkerJit(persistentGpu);
    persistentGpu.EndWorkerJob(true); // Release all disposable warm-up buffers before READY.
   }
   Console.WriteLine("__XTR_WORKER_READY__\t"+(persistentGpu==null?"CPU FP64":persistentGpu.Name));
   Console.Out.Flush();
   string line;
   while((line=Console.ReadLine())!=null){
    line=line.TrimStart('\uFEFF');
    if(line=="QUIT")break;
    if(line.Length==0)continue;
    string failedOutput=null;int code=0;
    try{
     string[] jobArgs=line.Split('\t');
     if(jobArgs.Length==1&&jobArgs[0]=="--ping"){Console.WriteLine("__XTR_PONG__");Console.Out.Flush();continue;}
     if(jobArgs.Length==1&&(jobArgs[0]=="--memory"||jobArgs[0]=="--trim")){
       if(persistentGpu!=null&&jobArgs[0]=="--trim")persistentGpu.EndWorkerJob(true);
       Console.WriteLine("__XTR_MEMORY__\t"+(persistentGpu==null?"0,0,0,0,0":persistentGpu.WorkerMemory()));Console.Out.Flush();continue;
     }
     bool completed=false;
     try{
StageWatch.Begin();
       code=ExecuteJob(jobArgs,ref persistentGpu,false,out failedOutput);
       completed=code==0||code==3;
     }finally{if(persistentGpu!=null)persistentGpu.EndWorkerJob(!completed);}
StageWatch.Emit();
    }catch(Exception e){
     Console.WriteLine("ERROR: "+e.Message);
     if(failedOutput!=null){try{Directory.CreateDirectory(Path.GetDirectoryName(Path.GetFullPath(failedOutput)));File.WriteAllText(failedOutput+".error.txt",e.ToString());}catch{}}
     code=2;
    }
    Console.WriteLine("__XTR_WORKER_DONE__\t"+code.ToString(CultureInfo.InvariantCulture));
    Console.Out.Flush();
   }
   return 0;
  }finally{
   if(persistentGpu!=null)persistentGpu.Dispose();
  }
 }
 public static int Main(string[] args){Thread.CurrentThread.CurrentCulture=CultureInfo.InvariantCulture;Thread.CurrentThread.CurrentUICulture=CultureInfo.InvariantCulture;
   Startup.PrepareForCommandLine(args);
   Console.InputEncoding=new System.Text.UTF8Encoding(false);Console.OutputEncoding=new System.Text.UTF8Encoding(false);string output=null;try{
   if(args.Length==0||args.Contains("--help")){Console.WriteLine("XtalRefine "+Version+" (full-matrix least-squares crystallographic refinement engine)\nUsage: XtalRefine.exe model [--backend auto|gpu|cpu] [--require-convergence] [--cycles 10] [--output result] [--hkl data.hkl] [--fab mask.fab] [--compute-mask olex2|platon] [--mask-radius 1.2] [--mask-truncation 1.2] [--normal-scattering] [--optimize-weights] [--peaks 20] [--no-map] [--cif] [--fast-io] [--allow-extreme-restraints] [--literal-rigu] [--refine-flack] [--tabulated-mu]\nAuto (default) uses CPU FP64 if CUDA initialization fails. Explicit gpu never falls back.\nStatus: exit 0 means completed, 2 indicates failure, 3 indicates a saved result failing --require-convergence. Check .uncertainty-summary.json.\nInfo: --version | --list-targets | --device-info\nWorker: --worker [--backend auto|gpu|cpu]. XTR_WORKER_CACHE_MB=0..4096 (default 384 MiB retained device buffers per worker, excludes CUDA context). Worker commands: --memory and --trim.\nRIGU: positive sigmas below 0.001 use the 0.001 compatibility floor. Specify --literal-rigu for literal positive sigmas.\nLimited NEUT: constant explicit nuclear SFAC or natural CHNO with complete DISP, independent H displacement parameters and RIGU. Untwinned HKLF 4 only.\nSupported: all seven crystal systems, conventional settings of groups 1..230 (R: hexagonal axes), HKLF 4 and HKLF 5 multi-domain overlap clusters (no BASF only for isolated positive contiguous domains with fixed equal fractions), general rotational/merohedral/pseudo-merohedral TWIN [3x3 [N]] (N=2..16 or composite inversion N=-4..-16) + multi-component BASF, full SHELXL LIST m [f] formats (m=-11..11 including LIST 4, LIST 6, detwinned LIST 8/9/10 for twinned PLATON/SQUEEZE, LIST 0/1/2/3/5/7/11), built-in International Tables Vol. C / Cromer-Liberman anomalous dispersion (explicit DISP optional), ABIN solvent masking (.fab + .sqf from PLATON/SQUEEZE and Olex2/Mask), HTAB/CONF/MPLA hydrogen-bond, torsion-angle and least-squares plane tables in CIF/LST, OMIT h k l / s 2theta, SHEL resolution limits, reflection/outlier reports, Uiso/Uij, ANIS [atoms/$elem/ranges], CONN/BIND/FREE connectivity control, EXTI [x] isotropic extinction, positive and negative PART n [sof] disorder with FVAR occupancy (negative PART suppresses special-position constraints and symmetry/lattice bonds), RESI number [class] or RESI class number (one contiguous block per positive number, RESI 0 resets scope, selected residue-scoped instructions only), WGHT a [b [0 0 0 f]] (0<=f<=1, default 1/3), MERG 0/1/2 (1 for untwinned HKLF 4 only, also 3 in centrosymmetric groups), explicit 4-Gaussian SFAC, XNPD for Uiso and principal ADPs, FMAP -2, TWST, DFIX/DANG/SADI/SAME/FLAT/CHIV/SUMP/BUMP with explicit labels and EQIV images; EXYZ/EADP exact parameter sharing; SIMU/DELU/RIGU/ISOR ADP restraints, PRIG, atom/element/range selections.\nMap selection: FMAP 2 or -2 and --peaks 0..100. PLAN and GRID are preserved without full SHELXL semantics. Full AFIX mn [d [sof [Uiso]]] (m=0..16 and FRAG m >= 17 .. FEND; n=0..9 including rigid groups AFIX 6/56/66/76/106/116/176+, variable-metric AFIX 9/59/69/109/119/179+, dependent AFIX m5, riding/stretching/rotating AFIX 1..4/7/8/13/23/33/43/83/93/123/127/133/137/147/153/163, parent-Ueq links). --refine-flack enables 2-component inversion Flack x; default untwinned: SHELXL-compatible Parsons quotient Flack x (plus classical intensity fit) and Gaussian Hooft y. Special sites use symmetry constraints and site-scaled SOF; experimental CIF metadata must be completed in Olex2.\nLimits: 3072 atoms, 8192 final independent parameters, 300000 retained reflections (900000 multi-twin sub-reflections), 1024 million device Jacobian doubles with automatic reflection-windowed accumulation (160 million single-array host Jacobian doubles).\nOther: --worker (XTR_WORKER_CACHE_MB=0..4096, default 384 MiB after requests; worker commands --memory and --trim) | --twin-geom-test directory | --mask-test directory | --disp-cif-test directory | --restraint-pack-test directory | --exti-test directory | --afix-test directory | --sadi-test directory | --capacity-test directory | --disorder-test directory | --device-info | --self-test directory | --monoclinic-test directory | --absolute-test directory | --orthorhombic-test directory | --constraint-test directory | --adp-test directory | --reflection-test directory | --higher-test directory | --matrix-test directory | --map-weight-test directory | --fmap-test directory | --mu-test directory | --merge-test directory | --uncertainty-test directory | --compare model | --compile-kernel file library-directory 86|89|120");return 0;}
   if(args[0]=="--version"){Console.WriteLine("XtalRefine "+Version);return 0;}
   if(args[0]=="--worker")return RunWorker(args);
   if(args[0]=="--compile-kernel"){if(args.Length!=4)throw new ArgumentException("--compile-kernel OUTPUT NVRTC_DIR 86|89|120");Gpu.Compile(args[1],args[2],int.Parse(args[3],CultureInfo.InvariantCulture));return 0;}
   if(args[0]=="--device-info"||args[0]=="--list-targets"){
    Console.WriteLine("XtalRefine "+Version+" | Windows x64 | CPU FP64 | embedded CUDA: "+
      (String.IsNullOrEmpty(Gpu.EmbeddedTargets)?"none":Gpu.EmbeddedTargets));
    if(args[0]=="--list-targets")return 0;
    using(var gpu=new Gpu())Console.WriteLine("GPU: "+gpu.Name+" | loaded sm_"+gpu.Capability+" | CUDA FP64");
    return 0;
   }
   if(args[0]=="--twin-geom-test")return TwinGeometryTests.Run(args.Length>1?args[1]:"twin-geom-test");
   if(args[0]=="--mask-test")return SolventMaskTests.Run(args.Length>1?args[1]:"mask-test");
   if(args[0]=="--disp-cif-test")return DispCifTests.Run(args.Length>1?args[1]:"disp-cif-test");
   if(args[0]=="--restraint-pack-test")return RestraintPackTests.Run(args.Length>1?args[1]:"restraint-pack-test");
   if(args[0]=="--exti-test")return ExtiTests.Run(args.Length>1?args[1]:"exti-test");
   if(args[0]=="--weight-scale-test")return WeightScaleTests.Run(args[1]);
   if(args[0]=="--simu-test")return SimuCompatibilityTests.Run(args[1]);
   if(args[0]=="--sadi-test")return SadiOverlapTests.Run(args[1]);
   if(args[0]=="--capacity-test")return CapacityTests.Run(args[1]);
   if(args[0]=="--afix-test")return AfixNegativePartTests.Run(args[1]);
   if(args[0]=="--disorder-test"){int status=DisorderTests.Run(args[1]);using(var gpu=new Gpu()){DisorderHydrogenTests.Run(args[1],gpu);AfixNegativePartTests.RunWithGpu(args[1],gpu);}return status;}
   if(args[0]=="--uncertainty-test")return UncertaintyTests.Run(args[1]);
   if(args[0]=="--merge-test")return MergingTests.Run(args[1]);
   if(args[0]=="--mu-test")return AbsorptionTests.Run(args[1]);
   if(args[0]=="--map-weight-test")return MapWeightTests.Run(args[1]);
   if(args[0]=="--fmap-test")return FmapTests.Run(args[1]);
   if(args[0]=="--matrix-test")return MatrixIntegrationTests.Run(args[1]);
   if(args[0]=="--higher-test")return HigherSymmetryTests.Run(args[1]);
   if(args[0]=="--reflection-test")return ReflectionTests.Run(args[1]);
   if(args[0]=="--adp-test")return AdpTests.Run(args[1]);
   if(args[0]=="--orthorhombic-test")return OrthorhombicTests.Run(args[1]);
   if(args[0]=="--constraint-test")return ConstraintTests.Run(args[1]);
   if(args[0]=="--absolute-test")return AbsoluteTests.Run(args.Length>1?args[1]:"absolute-test");
   if(args[0]=="--monoclinic-test")return MonoclinicTests.Run(args.Length>1?args[1]:"monoclinic-test");
   if(args[0]=="--self-test")return Tests.Run(args.Length>1?args[1]:"selftest");
StageWatch.Begin();
   Gpu oneShotGpu=null;
   int resultCode=ExecuteJob(args,ref oneShotGpu,true,out output);StageWatch.Emit();return resultCode;
 }catch(Exception e){Console.Error.WriteLine("ERROR: "+e.Message);if(output!=null){try{Directory.CreateDirectory(Path.GetDirectoryName(Path.GetFullPath(output)));File.WriteAllText(output+".error.txt",e.ToString());}catch{}}return 2;}}
}
}
