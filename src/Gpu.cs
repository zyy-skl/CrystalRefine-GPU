using System;
using System.IO;
using System.Reflection;
using System.Runtime.InteropServices;
using System.Text;
using System.Collections.Generic;

namespace XtalRefine {
public sealed class Gpu : IDisposable {
 const string Driver="nvcuda.dll", Nvrtc="nvrtc64_120_0.dll";
 static readonly int[] Targets={86,89,120};
 static string KernelName(int capability){return "KernelImage_sm"+capability;}
 public static bool IsEmbeddedTarget(int capability){
   return Array.IndexOf(Targets,capability)>=0 &&
     typeof(Gpu).Assembly.GetManifestResourceInfo(KernelName(capability))!=null;
 }
 public static string EmbeddedTargets {
   get{
    var names=new List<string>();
    foreach(int target in Targets)if(IsEmbeddedTarget(target))names.Add("sm_"+target);
    return string.Join(", ",names);
   }
 }
 sealed class DeviceBuffer {
  public ulong Ptr;
  public long Capacity;
  public bool Registered;
 }
 readonly List<DeviceBuffer> buffers=new List<DeviceBuffer>();
 long bufferBytes,requestPeak,lastPeak,freedBytes;
 const long MiB=1024L*1024L;
 long workerLimit=384L*MiB;
 public void ConfigureWorkerCache(){
   string setting=Environment.GetEnvironmentVariable("XTR_WORKER_CACHE_MB");
   if(String.IsNullOrWhiteSpace(setting))return;
   int n;
   if(!Int32.TryParse(setting,out n)||n<0||n>4096)
     throw new Exception("XTR_WORKER_CACHE_MB must be an integer in 0..4096");
   workerLimit=n*MiB;
 }
 // Reserving or trimming buffers can invalidate static references as
 // well as scratch space, including when the next request reuses m.
 void InvalidateModel(){
   phaseRows=0;cachedModel=null;cachedDepStarts=null;cachedPeakCoeffsMap=null;
   cachedScatteringRef=cachedFabRef=null;
   cachedSubScatteringRef=cachedSubFabRef=null;
 }
 // Called only between jobs, after output completion, also on a failed job.
 // Accounting follows storage identity through the bufH / bufCholH swap.
 public void EndWorkerJob(bool flush){
   Synchronize();
   InvalidateModel();
   lastPeak=requestPeak;
   long limit=flush?0:workerLimit;
   // Keep launch state for the lifetime of the loaded CUDA module.
   long pinned=bufCoopSync.Capacity+bufPreboost.Capacity;
   while(bufferBytes-pinned>limit){
     DeviceBuffer victim=null;
     foreach(var b in buffers){
       if(b==bufCoopSync||b==bufPreboost||b.Ptr==0)continue;
       if(victim==null||victim.Capacity<b.Capacity)victim=b;
     }
     if(victim==null)throw new Exception("Inconsistent device buffer accounting");
     long size=victim.Capacity;
     ReleaseBuffer(victim);
     freedBytes+=size;
   }
   requestPeak=bufferBytes;
 }
 public string WorkerMemory(){
   long pinned=bufCoopSync.Capacity+bufPreboost.Capacity;
   return String.Format(System.Globalization.CultureInfo.InvariantCulture,
    "{0},{1},{2},{3},{4}",bufferBytes-pinned,lastPeak,freedBytes,workerLimit,pinned);
 }
 void ReleaseBuffer(DeviceBuffer b){
   if(b.Ptr==0)return;
   Check(cuMemFree_v2(b.Ptr));
   bufferBytes-=b.Capacity;b.Ptr=0;b.Capacity=0;
 }
 IntPtr context,module,fnLegacy,fnEvalCol,fnEvalColHighSym,fnWindowCol,fnWindowHigh,fnWindowRestore,fnFinalizeJac,fnEvalNoDeriv,fnEvalInvTwinNoDeriv,fnEvalInvTwinCol,fnFinalizeCombineInvTwin,fnCombineTwin,fnCombineMultiJac,fnCombineMultiInt,fnTranspose;
 IntPtr fnZeroUntouchedCols,fnPrecompJacFactors,fnPrepOzakiRhsFused,fnPrepOzakiScalesFused,fnPackOzakiCoalFused;
 IntPtr fnPrecompSqrtW,fnPrepOzakiScalesJac,fnPackOzakiCoalJac;
 IntPtr fnWeightsStats,fnReduceStats8,fnDsyrkOzaki,fnDsyrkOzakiNarrow,fnNormalReduce;
 IntPtr fnCopyNormalRhs,fnAddSparseRestr,fnAddVecInplace,fnProjectExti;
 IntPtr fnCholPrep,fnCholPanel,fnCholTrsm,fnCholTrailing,fnCholSolveVec,fnCholCoop,fnCholPanel256Coop,fnCholPanel64,fnCholTrsm64,fnCholStrip64,fnCholSolveVecCoop,fnPrepOzakiSub,fnDsyrkOzakiAcc;
 IntPtr fnCovCols,fnTriInvDiag32,fnTriInvGemm32,fnScaleCov;
 IntPtr fnRefinePeaks,fnScatterFft,fnFftAxis,fnMapStatsCast,fnMapPeaks26,fnPreboost,paramBuf;
 int coopBlocks,coopPanelBlocks,coopSolveBlocks,l2CacheBytes,cachedNFold,cachedCentricPair,cachedScatRealOnly,cachedSubScatRealOnly,cachedUntouchedCount;
 double cachedLatWeight;
 DeviceBuffer bufRefs=new DeviceBuffer();
 DeviceBuffer bufObsSigUse=new DeviceBuffer();
 DeviceBuffer bufExtG=new DeviceBuffer();
 DeviceBuffer bufFab=new DeviceBuffer();
 DeviceBuffer bufScat=new DeviceBuffer();
 DeviceBuffer bufSym=new DeviceBuffer();
 DeviceBuffer bufRecip=new DeviceBuffer();
 DeviceBuffer bufIso=new DeviceBuffer();
 DeviceBuffer bufEle=new DeviceBuffer();
 DeviceBuffer bufAtoms=new DeviceBuffer();
 DeviceBuffer bufStarts=new DeviceBuffer();
 DeviceBuffer bufMap=new DeviceBuffer();
 DeviceBuffer bufCoef=new DeviceBuffer();
 DeviceBuffer bufUntouchedCols=new DeviceBuffer();
 DeviceBuffer bufResult=new DeviceBuffer();
 DeviceBuffer bufResultMinus=new DeviceBuffer();
 DeviceBuffer bufSingleInt=new DeviceBuffer();
 DeviceBuffer bufInvInt=new DeviceBuffer();
 DeviceBuffer bufJacCol=new DeviceBuffer();
 DeviceBuffer bufJacFiCol=new DeviceBuffer();
 DeviceBuffer bufJacMinusCol=new DeviceBuffer();
 DeviceBuffer bufJacMinusFiCol=new DeviceBuffer();
 DeviceBuffer bufJacRow=new DeviceBuffer();
 DeviceBuffer bufSubRefs=new DeviceBuffer();
 DeviceBuffer bufSubExtG=new DeviceBuffer();
 DeviceBuffer bufObsSubStarts=new DeviceBuffer();
 DeviceBuffer bufSubDomains=new DeviceBuffer();
 DeviceBuffer bufBasfParamIdx=new DeviceBuffer();
 DeviceBuffer bufDomWeights=new DeviceBuffer();
 DeviceBuffer bufSubScat=new DeviceBuffer();
 DeviceBuffer bufSubFab=new DeviceBuffer();
 DeviceBuffer bufSubResult=new DeviceBuffer();
 DeviceBuffer bufSubJacCol=new DeviceBuffer();
 DeviceBuffer bufSubJacFiCol=new DeviceBuffer();
 DeviceBuffer bufUnextF2=new DeviceBuffer();
 DeviceBuffer bufWeights=new DeviceBuffer();
 DeviceBuffer bufWeightedRes=new DeviceBuffer();
 DeviceBuffer bufJacFac4=new DeviceBuffer();
 DeviceBuffer bufSqrtW=new DeviceBuffer();
 DeviceBuffer bufColScale=new DeviceBuffer();
 DeviceBuffer bufColRefExp=new DeviceBuffer();
 // Transient alias of the existing Ozaki packing buffer, with no
 // retained allocation. Only a single, same-model, first window can read it.
 int phaseRows;
 DeviceBuffer bufOzakiS8=new DeviceBuffer();
 DeviceBuffer bufH=new DeviceBuffer();
 DeviceBuffer bufHPartial=new DeviceBuffer();
 DeviceBuffer bufRhs=new DeviceBuffer();
 DeviceBuffer bufRhsWin=new DeviceBuffer();
 DeviceBuffer bufBlockStats=new DeviceBuffer();
 DeviceBuffer bufStats8=new DeviceBuffer();
 DeviceBuffer bufRestrIdx=new DeviceBuffer();
 DeviceBuffer bufRestrVal=new DeviceBuffer();
 DeviceBuffer bufRestrRhs=new DeviceBuffer();
 DeviceBuffer bufPeakCoeffs=new DeviceBuffer();
 DeviceBuffer bufPeakStarts=new DeviceBuffer();
 DeviceBuffer bufPeakOut=new DeviceBuffer();
 DeviceBuffer bufCholH=new DeviceBuffer();
 DeviceBuffer bufCholB=new DeviceBuffer();
 DeviceBuffer bufCholHProj=new DeviceBuffer();
 DeviceBuffer bufCholBProj=new DeviceBuffer();
 DeviceBuffer bufCholA=new DeviceBuffer();
 DeviceBuffer bufCholD=new DeviceBuffer();
 DeviceBuffer bufCholWorkY=new DeviceBuffer();
 DeviceBuffer bufCholDelta=new DeviceBuffer();
 DeviceBuffer bufCholStatus=new DeviceBuffer();
 DeviceBuffer bufCoopSync=new DeviceBuffer();
 DeviceBuffer bufCholScale=new DeviceBuffer();
 DeviceBuffer bufCholOzakiS8=new DeviceBuffer();
 DeviceBuffer bufCovWork=new DeviceBuffer();
 DeviceBuffer bufCovOut=new DeviceBuffer();
 DeviceBuffer bufFftRe=new DeviceBuffer();
 DeviceBuffer bufFftIm=new DeviceBuffer();
 DeviceBuffer bufFftFloat=new DeviceBuffer();
 DeviceBuffer bufMapBlkSq=new DeviceBuffer();
 DeviceBuffer bufMapBlkMax=new DeviceBuffer();
 DeviceBuffer bufMapBlkMaxI=new DeviceBuffer();
 DeviceBuffer bufMapBlkMin=new DeviceBuffer();
 DeviceBuffer bufMapBlkMinI=new DeviceBuffer();
 DeviceBuffer bufMapCandCnt=new DeviceBuffer();
 DeviceBuffer bufMapCandOut=new DeviceBuffer();
 DeviceBuffer bufPreboost=new DeviceBuffer();
 FourierMap cachedPeakCoeffsMap;
 Model cachedModel;
 int[] cachedDepStarts;
 double[] cachedScatteringRef,cachedFabRef,cachedSubScatteringRef,cachedSubFabRef,hostResult,hostResultMinus,hostWeightedRes,hostSolveOut,hostStats8,reusableMatrix,reusableRhs;
 SparseRestraintBuffer sparseRestrBuf;
 public string Name; public int Capability;

 [DllImport("kernel32.dll",CharSet=CharSet.Unicode)] static extern bool SetDllDirectory(string s);
 [DllImport(Driver)] static extern int cuInit(uint f);
 [DllImport(Driver)] static extern int cuDeviceGetCount(out int count);
 [DllImport(Driver)] static extern int cuDeviceGet(out int d,int ordinal);
 [DllImport(Driver)] static extern int cuDeviceGetName(StringBuilder s,int n,int d);
 [DllImport(Driver)] static extern int cuDeviceComputeCapability(out int major,out int minor,int d);
 [DllImport(Driver)] static extern int cuDeviceGetAttribute(out int pi,int attrib,int dev);
 [DllImport(Driver)] static extern int cuFuncSetAttribute(IntPtr hfunc,int attrib,int value);
 [DllImport(Driver)] static extern int cuOccupancyMaxActiveBlocksPerMultiprocessor(out int numBlocks,IntPtr func,int blockSize,UIntPtr dynamicSMemSize);
 [DllImport(Driver)] static extern int cuCtxCreate_v2(out IntPtr c,uint flags,int d);
 [DllImport(Driver)] static extern int cuCtxDestroy_v2(IntPtr c);
 [DllImport(Driver)] static extern int cuCtxSetCurrent(IntPtr c);
 [DllImport(Driver)] static extern int cuModuleLoadData(out IntPtr m,IntPtr image);
 [DllImport(Driver)] static extern int cuModuleUnload(IntPtr m);
 [DllImport(Driver,CharSet=CharSet.Ansi)] static extern int cuModuleGetFunction(out IntPtr f,IntPtr m,string name);
 [DllImport(Driver)] static extern int cuMemAlloc_v2(out ulong p,UIntPtr n);
 [DllImport(Driver)] static extern int cuMemFree_v2(ulong p);
 [DllImport(Driver)] static extern int cuMemsetD8_v2(ulong dst,byte uc,UIntPtr n);
 [DllImport(Driver)] static extern int cuMemcpyHtoD_v2(ulong dst,IntPtr src,UIntPtr n);
 [DllImport(Driver)] static extern int cuMemcpyDtoH_v2(IntPtr dst,ulong src,UIntPtr n);
 [DllImport(Driver)] static extern int cuCtxSynchronize();
 [DllImport(Driver)] static extern int cuLaunchKernel(IntPtr f,uint gx,uint gy,uint gz,uint bx,uint by,uint bz,uint shared,IntPtr stream,IntPtr args,IntPtr extra);
 [DllImport(Driver)] static extern int cuLaunchCooperativeKernel(IntPtr f,uint gx,uint gy,uint gz,uint bx,uint by,uint bz,uint shared,IntPtr stream,IntPtr args);
 [DllImport(Driver)] static extern int cuGetErrorString(int code,out IntPtr s);
 [DllImport(Nvrtc,CallingConvention=CallingConvention.Cdecl)] static extern int nvrtcVersion(out int major,out int minor);
 [DllImport(Nvrtc,CallingConvention=CallingConvention.Cdecl,CharSet=CharSet.Ansi)] static extern int nvrtcCreateProgram(out IntPtr p,string src,string name,int n,IntPtr headers,IntPtr names);
 [DllImport(Nvrtc,CallingConvention=CallingConvention.Cdecl,CharSet=CharSet.Ansi)] static extern int nvrtcCompileProgram(IntPtr p,int n,[In] string[] options);
 [DllImport(Nvrtc,CallingConvention=CallingConvention.Cdecl)] static extern int nvrtcGetProgramLogSize(IntPtr p,out UIntPtr n);
 [DllImport(Nvrtc,CallingConvention=CallingConvention.Cdecl)] static extern int nvrtcGetProgramLog(IntPtr p,[Out] byte[] b);
 [DllImport(Nvrtc,CallingConvention=CallingConvention.Cdecl)] static extern int nvrtcGetCUBINSize(IntPtr p,out UIntPtr n);
 [DllImport(Nvrtc,CallingConvention=CallingConvention.Cdecl)] static extern int nvrtcGetCUBIN(IntPtr p,[Out] byte[] b);
 [DllImport(Nvrtc,CallingConvention=CallingConvention.Cdecl)] static extern int nvrtcDestroyProgram(ref IntPtr p);

 static void Check(int code) { if(code!=0) { IntPtr s; cuGetErrorString(code,out s); throw new Exception("CUDA "+code+": "+Marshal.PtrToStringAnsi(s)); } }
 public static byte[] Resource(string name) { using(Stream s=Assembly.GetExecutingAssembly().GetManifestResourceStream(name)) { if(s==null)return null; using(var b=new MemoryStream()){s.CopyTo(b);return b.ToArray();} } }
 public static void Compile(string path,string libraryDir,int capability) {
   if(Array.IndexOf(Targets,capability)<0)throw new ArgumentException("Expected SM target 86, 89 or 120.");
   libraryDir=Path.GetFullPath(libraryDir);
   if(!File.Exists(Path.Combine(libraryDir,Nvrtc))||!SetDllDirectory(libraryDir))
     throw new Exception("Supply a CUDA 12.8 or 12.9 bin directory with "+Nvrtc+" and its matching builtins.");
   int major,minor;
   if(nvrtcVersion(out major,out minor)!=0||major!=12||minor<8)
     throw new Exception("Build with CUDA 12.8 or 12.9 NVRTC for the multi-architecture package.");
   IntPtr p;
   int e=nvrtcCreateProgram(out p,Encoding.UTF8.GetString(Resource("KernelSource")).TrimStart('\uFEFF'),"xtalrefine.cu",0,IntPtr.Zero,IntPtr.Zero);
   if(e!=0)throw new Exception("NVRTC create error "+e);
   try { string[] opt={"--gpu-architecture=sm_"+capability,"-DXTR_TARGET_SM="+capability,"--std=c++11","--fmad=false"}; e=nvrtcCompileProgram(p,opt.Length,opt);
     UIntPtr n;
     if(e!=0){
       nvrtcGetProgramLogSize(p,out n);byte[] log=new byte[(int)n.ToUInt64()];nvrtcGetProgramLog(p,log);
       throw new Exception("NVRTC sm_"+capability+" compile error "+e+"\n"+Encoding.UTF8.GetString(log));
     }
     e=nvrtcGetCUBINSize(p,out n); if(e!=0)throw new Exception("NVRTC cubin error "+e);
     byte[] image=new byte[checked((int)n.ToUInt64())];
     if(image.Length==0||nvrtcGetCUBIN(p,image)!=0)throw new Exception("NVRTC did not return a kernel image.");
     File.WriteAllBytes(path,image);
     Console.WriteLine("NVRTC "+major+"."+minor+" compiled sm_"+capability+" FP64 kernel: "+path+" ("+image.Length+" bytes)");
   } finally { nvrtcDestroyProgram(ref p); }
 }
 int SelectDevice() {
   string available=EmbeddedTargets;
   if(available.Length==0)throw new NotSupportedException("This XtalRefine executable was built for CPU only.");
   Check(cuInit(0));
   int count;Check(cuDeviceGetCount(out count));
   var seen=new List<string>();
   for(int i=0;i<count;i++){
    int device,major,minor;
    Check(cuDeviceGet(out device,i));
    Check(cuDeviceComputeCapability(out major,out minor,device));
    int sm=major*10+minor;
    if(!IsEmbeddedTarget(sm)){seen.Add("sm_"+sm);continue;}
    var name=new StringBuilder(256);
    Check(cuDeviceGetName(name,256,device));
    Name=name.ToString();
    Capability=sm;
    return device;
   }
   throw new NotSupportedException("No compatible CUDA device. Included: "+available+". Detected: "+
       (count==0?"none":string.Join(", ",seen))+".");
 }
 public Gpu() {
   try {
     int d=SelectDevice(),optInShared;
     // CU_DEVICE_ATTRIBUTE_MAX_SHARED_MEMORY_PER_BLOCK_OPTIN, bytes.
     Check(cuDeviceGetAttribute(out optInShared,97,d));
     if(optInShared<86016)throw new NotSupportedException("The Ozaki-7 kernel requires 84 KiB opt-in shared memory per block.");
     Check(cuCtxCreate_v2(out context,0,d));byte[] image=Resource(KernelName(Capability));
     if(image==null||image.Length==0)throw new Exception("Missing embedded sm_"+Capability+" kernel.");
     var h=GCHandle.Alloc(image,GCHandleType.Pinned);try{Check(cuModuleLoadData(out module,h.AddrOfPinnedObject()));}finally{h.Free();}
     Check(cuModuleGetFunction(out fnLegacy,module,"evaluate_general_v10"));
     Check(cuModuleGetFunction(out fnEvalCol,module,"evaluate_colmajor_v15"));
     Check(cuModuleGetFunction(out fnWindowCol,module,"evaluate_weighted_v22"));
     Check(cuModuleGetFunction(out fnWindowHigh,module,"evaluate_weighted_highsym_v22"));
     Check(cuModuleGetFunction(out fnWindowRestore,module,"restore_window_f2_v22"));
     Check(cuModuleGetFunction(out fnEvalColHighSym,module,"evaluate_colmajor_highsym_v15"));
     Check(cuModuleGetFunction(out fnFinalizeJac,module,"finalize_jac_col_v13"));
     Check(cuModuleGetFunction(out fnEvalNoDeriv,module,"evaluate_noderiv_v15"));
     Check(cuModuleGetFunction(out fnEvalInvTwinNoDeriv,module,"evaluate_invtwin_noderiv_v15"));
     Check(cuModuleGetFunction(out fnEvalInvTwinCol,module,"evaluate_invtwin_colmajor_v15"));
     Check(cuModuleGetFunction(out fnFinalizeCombineInvTwin,module,"finalize_combine_invtwin_v15"));
     Check(cuModuleGetFunction(out fnCombineTwin,module,"combine_twin_v12"));
     Check(cuModuleGetFunction(out fnCombineMultiJac,module,"combine_multitwin_jac_v13"));
     Check(cuModuleGetFunction(out fnCombineMultiInt,module,"combine_multitwin_int_v13"));
     Check(cuModuleGetFunction(out fnTranspose,module,"transpose_col_to_row_v12"));
     Check(cuModuleGetFunction(out fnZeroUntouchedCols,module,"zero_untouched_cols_v14"));
     Check(cuModuleGetFunction(out fnPrecompJacFactors,module,"precompute_jac_factors_v14"));
     Check(cuModuleGetFunction(out fnPrepOzakiRhsFused,module,"prep_ozaki7_rhs_fused_v14"));
     Check(cuModuleGetFunction(out fnPrepOzakiScalesFused,module,"prep_ozaki7_scales_rhs_fused_v14"));
     Check(cuModuleGetFunction(out fnPackOzakiCoalFused,module,"pack_ozaki7_coalesced_fused_v14"));
     Check(cuModuleGetFunction(out fnPrecompSqrtW,module,"precompute_sqrtw_v15"));
     Check(cuModuleGetFunction(out fnPrepOzakiScalesJac,module,"prep_ozaki7_scales_jac_v15"));
     Check(cuModuleGetFunction(out fnPackOzakiCoalJac,module,"pack_ozaki7_coalesced_jac_v15"));
     Check(cuModuleGetFunction(out fnWeightsStats,module,"eval_weights_stats_v13"));
     Check(cuModuleGetFunction(out fnReduceStats8,module,"reduce_stats8_v13"));
     Check(cuModuleGetFunction(out fnDsyrkOzaki,module,"dsyrk_ozaki7_tc32_v22"));
     Check(cuModuleGetFunction(out fnDsyrkOzakiNarrow,module,"dsyrk_ozaki7_tc32_narrow_v25"));
     Check(cuModuleGetFunction(out fnNormalReduce,module,"normal_reduce_splitk_v12"));
     Check(cuModuleGetFunction(out fnCopyNormalRhs,module,"copy_normal_rhs_v13"));
     Check(cuModuleGetFunction(out fnAddSparseRestr,module,"add_sparse_restraints_v13"));
     Check(cuModuleGetFunction(out fnAddVecInplace,module,"add_vec_inplace_v16"));
     Check(cuModuleGetFunction(out fnProjectExti,module,"project_exti_v13"));
     Check(cuModuleGetFunction(out fnCholPrep,module,"cholesky_prepare_v12"));
     Check(cuModuleGetFunction(out fnCholPanel,module,"cholesky_panel_v12"));
     Check(cuModuleGetFunction(out fnCholTrsm,module,"cholesky_trsm_v12"));
     Check(cuModuleGetFunction(out fnCholTrailing,module,"cholesky_trailing_v12"));
     Check(cuModuleGetFunction(out fnCholSolveVec,module,"cholesky_solve_vec_v12"));
     Check(cuModuleGetFunction(out fnCholCoop,module,"cholesky_coop_solve_v15"));
     Check(cuModuleGetFunction(out fnCholPanel256Coop,module,"cholesky_panel256_trsm_coop_v14"));
     Check(cuModuleGetFunction(out fnCholPanel64,module,"cholesky_panel64_v14"));
     Check(cuModuleGetFunction(out fnCholTrsm64,module,"cholesky_trsm64_v14"));
     Check(cuModuleGetFunction(out fnCholStrip64,module,"cholesky_strip64_v14"));
     Check(cuModuleGetFunction(out fnCholSolveVecCoop,module,"cholesky_solve_vec_coop_v14"));
     Check(cuModuleGetFunction(out fnPrepOzakiSub,module,"prep_ozaki7_submatrix_v14"));
     Check(cuModuleGetFunction(out fnDsyrkOzakiAcc,module,"dsyrk_ozaki7_acc_tc32_v15"));
     Check(cuModuleGetFunction(out fnCovCols,module,"covariance_cols_v12"));
     Check(cuModuleGetFunction(out fnTriInvDiag32,module,"tri_inv_diag32_v14"));
     Check(cuModuleGetFunction(out fnTriInvGemm32,module,"tri_inv_gemm32_v14"));
     Check(cuModuleGetFunction(out fnScaleCov,module,"scale_covariance_v14"));
     Check(cuModuleGetFunction(out fnRefinePeaks,module,"refine_peaks_v12"));
     Check(cuModuleGetFunction(out fnScatterFft,module,"scatter_fft_coeffs_v12"));
     Check(cuModuleGetFunction(out fnFftAxis,module,"fft_axis_v19"));
     Check(cuModuleGetFunction(out fnMapStatsCast,module,"map_stats_cast_v13"));
     Check(cuModuleGetFunction(out fnMapPeaks26,module,"map_peaks26_v13"));
     Check(cuModuleGetFunction(out fnPreboost,module,"preboost_clock_v12"));
     // Main DSYRK has three 28 KiB stages. Small panel updates use two.
     Check(cuFuncSetAttribute(fnDsyrkOzaki,8,86016));
     Check(cuFuncSetAttribute(fnDsyrkOzakiNarrow,8,43008));
     Check(cuFuncSetAttribute(fnDsyrkOzakiAcc,8,57344));
     int coopSupported;
     Check(cuDeviceGetAttribute(out smCount,16,d));
     Check(cuDeviceGetAttribute(out l2CacheBytes,38,d));
     Check(cuDeviceGetAttribute(out coopSupported,95,d));
     int maxPerSm=0,maxPerSmPanel=0,maxPerSmSolve=0;
     if(coopSupported!=0){
      Check(cuOccupancyMaxActiveBlocksPerMultiprocessor(out maxPerSm,fnCholCoop,256,UIntPtr.Zero));
      Check(cuOccupancyMaxActiveBlocksPerMultiprocessor(out maxPerSmPanel,fnCholPanel256Coop,256,UIntPtr.Zero));
      Check(cuOccupancyMaxActiveBlocksPerMultiprocessor(out maxPerSmSolve,fnCholSolveVecCoop,256,UIntPtr.Zero));
     }
     coopBlocks=(coopSupported!=0&&maxPerSm>0)?Math.Min(48,smCount):0;
     coopPanelBlocks=(coopSupported!=0&&maxPerSmPanel>0)?Math.Min(48,smCount):0;
     coopSolveBlocks=(coopSupported!=0&&maxPerSmSolve>0)?Math.Min(48,smCount):0;
     Ensure(ref bufCoopSync,16L);
     Check(cuMemsetD8_v2(bufCoopSync.Ptr,0,(UIntPtr)16UL));
     paramBuf=Marshal.AllocHGlobal(1024);
     for(int i=0;i<32;i++)Marshal.WriteIntPtr(paramBuf,i*8,IntPtr.Add(paramBuf,256+i*8));
   } catch { Dispose();throw; }
 }
 public void PreboostAsync(){
   if(context==IntPtr.Zero)return;
   BindCurrentThread();
   Ensure(ref bufPreboost,48L*8L);
   ArgI(0,24000);ArgP(1,bufPreboost.Ptr);
   Check(cuLaunchKernel(fnPreboost,48,1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
 }
 public void Synchronize(){
   if(context!=IntPtr.Zero){BindCurrentThread();Check(cuCtxSynchronize());}
 }
 public void ReserveWorkerPool(){
   BindCurrentThread();
   InvalidateModel();
   Ensure(ref bufRefs,16384L*32L);
   Ensure(ref bufObsSigUse,16384L*24L);
   Ensure(ref bufExtG,16384L*8L);
   Ensure(ref bufScat,16384L*16L*8L);
   Ensure(ref bufJacCol,8L*1024L*1024L);
   Ensure(ref bufJacFiCol,8L*1024L*1024L);
   Ensure(ref bufOzakiS8,8L*1024L*1024L);
   Ensure(ref bufColScale,2048L*8L);
   Ensure(ref bufWeights,16384L*8L);
   Ensure(ref bufWeightedRes,16384L*8L);
   Ensure(ref bufResult,16384L*24L);
   Ensure(ref bufH,3L*1024L*1024L);
   Ensure(ref bufHPartial,12L*1024L*1024L);
   Ensure(ref bufCholH,3L*1024L*1024L);
   Ensure(ref bufCholA,3L*1024L*1024L);
   Ensure(ref bufCovWork,3L*1024L*1024L);
   Ensure(ref bufCovOut,3L*1024L*1024L);
   Ensure(ref bufFftRe,4L*1024L*1024L);
   Ensure(ref bufFftIm,4L*1024L*1024L);
   Ensure(ref bufFftFloat,2L*1024L*1024L);
 }
 public void BindCurrentThread(){if(context!=IntPtr.Zero)Check(cuCtxSetCurrent(context));}
 ulong Ensure(ref DeviceBuffer b,long bytes){
   long req=Math.Max(8L,bytes);
   if(b.Ptr!=0&&b.Capacity>=req)return b.Ptr;
   if(!b.Registered){buffers.Add(b);b.Registered=true;}
   ReleaseBuffer(b);
   ulong ptr;Check(cuMemAlloc_v2(out ptr,(UIntPtr)(ulong)req));
   b.Ptr=ptr;b.Capacity=req;
   bufferBytes+=req;
   if(bufferBytes>requestPeak)requestPeak=bufferBytes;
   return ptr;
 }

 static void CopyTo(ulong p,Array a,long bytes){if(bytes<=0)return;var h=GCHandle.Alloc(a,GCHandleType.Pinned);try{Check(cuMemcpyHtoD_v2(p,h.AddrOfPinnedObject(),(UIntPtr)(ulong)bytes));}finally{h.Free();}}
 static void Read(ulong p,Array a,long bytes){if(bytes<=0)return;var h=GCHandle.Alloc(a,GCHandleType.Pinned);try{Check(cuMemcpyDtoH_v2(h.AddrOfPinnedObject(),p,(UIntPtr)(ulong)bytes));}finally{h.Free();}}
 void ArgI(int slot,int v){Marshal.WriteInt32(paramBuf,256+slot*8,v);}
 void ArgD(int slot,double v){Marshal.WriteInt64(paramBuf,256+slot*8,BitConverter.DoubleToInt64Bits(v));}
 void ArgP(int slot,ulong v){Marshal.WriteInt64(paramBuf,256+slot*8,unchecked((long)v));}

 public void RefreshReflectionTargets(Model m){
   BindCurrentThread();
   int nr=m.Reflections.Count;
   if(nr==0)return;
   var osu=new double[nr*3];
   for(int r=0;r<nr;r++){
     Reflection q=m.Reflections[r];int o=r*3;
     osu[o]=q.Observed;osu[o+1]=q.Sigma;osu[o+2]=q.UseForRefinement?1.0:0.0;
   }
   CopyTo(Ensure(ref bufObsSigUse,(long)osu.Length*8L),osu,(long)osu.Length*8L);
 }

 // For folds 1..4 the no-derivative path uses direct phase products,
 // the Jacobian uses integer 24ths on small integral indices. For a
 // dyadic quarter translation and integral rotations they agree exactly.
 // |h,k,l|<400 implies |t24|<=28728, so no short overflow is possible.
 // Higher folds use the same geometry calculation in both kernels.
 bool canShareInvPhase;
 readonly IntPtr[] invWindowFns=new IntPtr[5];
 static bool SameInversionGeometry(double[] sym,int fold){
   if(fold>4)return true;
   for(int i=0;i<12*fold;i++){
     double c=sym[i];
     if(i%12<9){if(c!=Math.Round(c)||Math.Abs(c)>2.0)return false;}
     else if(c*4.0!=Math.Round(c*4.0)||Math.Abs(c)>1.0)return false;
   }
   return true;
 }
 IntPtr InversionWindowKernel(){
   int f=(cachedNFold==1||cachedNFold==2||cachedNFold==4)?cachedNFold:0;
   if(invWindowFns[f]==IntPtr.Zero)Check(cuModuleGetFunction(out invWindowFns[f],module,"win_inv_jac"+f+"_v25"));
   return invWindowFns[f];
 }
 void UploadStaticModel(Model m,bool needInverse,bool needMultiTwin){
   int nr=m.Reflections.Count,na=m.Atoms.Count;
   if(!object.ReferenceEquals(m,cachedModel)){
     // An interrupted upload must not leave the previous model eligible
     // for reuse after part of its device state has been replaced.
     InvalidateModel();
     var refs=new double[nr*4];var extG=new double[nr];var osu=new double[nr*3];
     for(int r=0;r<nr;r++){
       Reflection q=m.Reflections[r];int o=r*4;
       refs[o]=q.H;refs[o+1]=q.K;refs[o+2]=q.L;refs[o+3]=q.S2;
       extG[r]=q.ExtinctionG;
       int uo=r*3;osu[uo]=q.Observed;osu[uo+1]=q.Sigma;osu[uo+2]=q.UseForRefinement?1.0:0.0;
     }
     CopyTo(Ensure(ref bufRefs,(long)refs.Length*8L),refs,(long)refs.Length*8L);
     CopyTo(Ensure(ref bufObsSigUse,(long)osu.Length*8L),osu,(long)osu.Length*8L);
     CopyTo(Ensure(ref bufExtG,(long)nr*8L),extG,(long)nr*8L);
     double[] sym=m.FoldedSymmetryPacked(out cachedNFold,out cachedCentricPair,out cachedLatWeight);
     canShareInvPhase=SameInversionGeometry(sym,cachedNFold);
     CopyTo(Ensure(ref bufSym,(long)sym.Length*8L),sym,(long)sym.Length*8L);
     CopyTo(Ensure(ref bufRecip,24L),m.Reciprocal,24L);
     var iso=new int[na];var ele=new int[na];
     for(int i=0;i<na;i++){iso[i]=m.Atoms[i].Isotropic?1:0;ele[i]=m.Atoms[i].Element;}
     CopyTo(Ensure(ref bufIso,(long)na*4L),iso,(long)na*4L);
     CopyTo(Ensure(ref bufEle,(long)na*4L),ele,(long)na*4L);
     if(m.UseMultiTwinPath&&m.SubReflections!=null){
       int nSub=m.SubReflections.Length;
       var subRefs=new double[nSub*4];var subExtG=new double[nSub];var subDom=new int[nSub];
       for(int s=0;s<nSub;s++){
         TwinSubReflection sr=m.SubReflections[s];int o=s*4;
         subRefs[o]=sr.H;subRefs[o+1]=sr.K;subRefs[o+2]=sr.L;subRefs[o+3]=sr.S2;
         subExtG[s]=sr.ExtinctionG;subDom[s]=sr.Domain;
       }
       CopyTo(Ensure(ref bufSubRefs,(long)subRefs.Length*8L),subRefs,(long)subRefs.Length*8L);
       CopyTo(Ensure(ref bufSubExtG,(long)nSub*8L),subExtG,(long)nSub*8L);
       CopyTo(Ensure(ref bufSubDomains,(long)nSub*4L),subDom,(long)nSub*4L);
       CopyTo(Ensure(ref bufObsSubStarts,(long)m.ObsSubStarts.Length*4L),m.ObsSubStarts,(long)m.ObsSubStarts.Length*4L);
       if(m.BasfParameterIndices!=null&&m.BasfParameterIndices.Length>0)
         CopyTo(Ensure(ref bufBasfParamIdx,(long)m.BasfParameterIndices.Length*4L),m.BasfParameterIndices,(long)m.BasfParameterIndices.Length*4L);
       else Ensure(ref bufBasfParamIdx,8L);
     }
     cachedModel=m;cachedDepStarts=null;cachedScatteringRef=null;cachedFabRef=null;
     cachedSubScatteringRef=null;cachedSubFabRef=null;
   }
   if(m.FabContribution!=null){
     if(!object.ReferenceEquals(m.FabContribution,cachedFabRef)){
       long fb=(long)m.FabContribution.Length*8L;
       CopyTo(Ensure(ref bufFab,fb),m.FabContribution,fb);
       cachedFabRef=m.FabContribution;
     }
   }else{
     cachedFabRef=null;
   }
   if(!object.ReferenceEquals(m.Scattering,cachedScatteringRef)){
     long sb=(long)m.Scattering.Length*8L;
     CopyTo(Ensure(ref bufScat,sb),m.Scattering,sb);
     bool allZeroG=true;
     double[] sc=m.Scattering;
     for(int i=1;i<sc.Length;i+=2){if(sc[i]!=0.0){allZeroG=false;break;}}
     cachedScatRealOnly=(cachedCentricPair!=0&&allZeroG&&!m.FabHasNonZeroImag)?1:0;
     cachedScatteringRef=m.Scattering;
   }
   // Inversion-twin kernels evaluate both hands from bufScat in one pass.
   // No sign-inverted host clone or second device scattering table is needed.
   if(needMultiTwin){
     if(m.SubFabContribution!=null){
       if(!object.ReferenceEquals(m.SubFabContribution,cachedSubFabRef)){
         long fb=(long)m.SubFabContribution.Length*8L;
         CopyTo(Ensure(ref bufSubFab,fb),m.SubFabContribution,fb);
         cachedSubFabRef=m.SubFabContribution;
       }
     }else{
       cachedSubFabRef=null;
     }
     if(m.SubScattering!=null&&!object.ReferenceEquals(m.SubScattering,cachedSubScatteringRef)){
       long sb=(long)m.SubScattering.Length*8L;
       CopyTo(Ensure(ref bufSubScat,sb),m.SubScattering,sb);
       bool allZeroG=true;
       double[] sc=m.SubScattering;
       for(int i=1;i<sc.Length;i+=2){if(sc[i]!=0.0){allZeroG=false;break;}}
       cachedSubScatRealOnly=(cachedCentricPair!=0&&allZeroG&&!m.SubFabHasNonZeroImag)?1:0;
       cachedSubScatteringRef=m.SubScattering;
     }
   }
 }

 void UploadDependencies(Model m,DependencyMap deps){
   if(!object.ReferenceEquals(deps.Starts,cachedDepStarts)){
     int na=m.Atoms.Count,np=m.Parameters.Count;
     var touched=new bool[np];
     var packedMap=new int[deps.Indices.Length];
     for(int a=0;a<na;a++){
       int jMax=m.Atoms[a].Isotropic?5:10;
       for(int j=0;j<jMax;j++){
         int s0=deps.Starts[a*10+j],s1=deps.Starts[a*10+j+1];
         for(int v=s0;v<s1;v++){
           int p=deps.Indices[v];
           if(!touched[p]){
             packedMap[v]=p;
             touched[p]=true;
           }else{
             packedMap[v]=p|0x40000000;
           }
         }
       }
     }
     var untouched=new List<int>();
     for(int p=0;p<np;p++)if(!touched[p])untouched.Add(p);
     cachedUntouchedCount=untouched.Count;
     if(cachedUntouchedCount>0){
       int[] uArr=untouched.ToArray();
       CopyTo(Ensure(ref bufUntouchedCols,(long)uArr.Length*4L),uArr,(long)uArr.Length*4L);
     }else Ensure(ref bufUntouchedCols,8L);
     CopyTo(Ensure(ref bufStarts,(long)deps.Starts.Length*4L),deps.Starts,(long)deps.Starts.Length*4L);
     CopyTo(Ensure(ref bufMap,(long)packedMap.Length*4L),packedMap,(long)packedMap.Length*4L);
     cachedDepStarts=deps.Starts;
   }
   CopyTo(Ensure(ref bufCoef,(long)deps.Values.Length*8L),deps.Values,(long)deps.Values.Length*8L);
 }

 void ZeroUntouchedJacCols(int nr,int realOnly,ulong dJacCol,ulong dJacFiCol){
   if(cachedUntouchedCount<=0||nr<=0)return;
   ArgI(0,nr);ArgI(1,cachedUntouchedCount);ArgI(2,realOnly);
   ArgP(3,bufUntouchedCols.Ptr);ArgP(4,dJacCol);ArgP(5,dJacFiCol);
   Check(cuLaunchKernel(fnZeroUntouchedCols,(uint)((nr+255)/256),(uint)cachedUntouchedCount,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
 }

 // Fold-count specializations remove unused symmetry branches and
 // register arrays. CUDA module lifetime equals the lifetime of this table.
 int smCount;
 // A 128-thread block may leave almost half of the SMs idle on short
 // grids. Use single-warp blocks in the two measured reflection ranges.
 // Keep the wide path for unprofiled devices, larger models and twins.
 internal static bool UseWarpTrial(int sm,int nr,int na){
   if(sm!=48 || na>100 || nr<=0)return false;
   int rowsPerWarpGrid=32*sm;
   return nr<=3*rowsPerWarpGrid || (nr>4*rowsPerWarpGrid && nr<=6*rowsPerWarpGrid);
 }
 readonly IntPtr[] foldedKernels=new IntPtr[22];
 IntPtr FoldKernel(int kind,bool warpTrial=false){
   int key=(cachedNFold-1)*2+cachedCentricPair;
   int slot=cachedNFold==4?16+cachedCentricPair*3+kind:warpTrial?12+key:key*3+kind;
   if(foldedKernels[slot]==IntPtr.Zero){
     string stem=warpTrial?"trial32_":kind==0?"trial_":"jac_";
     string suffix=warpTrial?"_v24":(kind==0?"":kind==1?"0":"1")+"_v23";
     Check(cuModuleGetFunction(out foldedKernels[slot],module,stem+cachedNFold+cachedCentricPair+suffix));
   }
   return foldedKernels[slot];
 }
 // Sparse fixed-count kernels keep the same arguments as the original
 // inversion-twin routines. High-symmetry models retain the generic path.
 readonly IntPtr[] inversionFoldKernels=new IntPtr[10];
 IntPtr InvFoldKernel(bool jac){
   int n=cachedNFold;
   if(n!=1&&n!=2&&n!=4)return jac?fnEvalInvTwinCol:fnEvalInvTwinNoDeriv;
   int slot=2*n+(jac?1:0);
   if(inversionFoldKernels[slot]==IntPtr.Zero){
     string stem=jac?"inv_jac":"inv_fc";
     Check(cuModuleGetFunction(out inversionFoldKernels[slot],module,stem+n+"_v25"));
   }
   return inversionFoldKernels[slot];
 }
 void LaunchEvalCol(int nr,int na,int np,int ne,bool derivatives,bool skipFinalize,int realOnly,double scale,int extiIndex,double extiX,ulong dRefs,ulong dExtG,ulong dScat,ulong dFab,ulong dOut,ulong dJacCol,ulong dJacFiCol,bool windowWeights=false,int cachedRows=0,bool singleDomain=false){
   bool folded=(cachedNFold>=1&&cachedNFold<=2)||(derivatives&&cachedNFold==4);
   if(!derivatives){
     bool warpTrial=folded && cachedNFold<=2 && singleDomain && UseWarpTrial(smCount,nr,na);
     uint block=warpTrial?32U:folded?128U:64U;
     uint grid64=((uint)nr+block-1)/block;
     ArgI(0,nr);ArgI(1,na);ArgI(2,ne);ArgI(3,cachedNFold);ArgI(4,cachedCentricPair);ArgD(5,cachedLatWeight);
     ArgD(6,scale);ArgI(7,extiIndex);ArgD(8,extiX);
     ArgP(9,dRefs);ArgP(10,dExtG);ArgP(11,bufAtoms.Ptr);ArgP(12,bufIso.Ptr);ArgP(13,bufEle.Ptr);
     ArgP(14,dScat);ArgP(15,bufRecip.Ptr);ArgP(16,bufSym.Ptr);ArgP(17,dFab);ArgP(18,dOut);
     ArgI(19,cachedRows);ArgP(20,bufOzakiS8.Ptr);
     Check(cuLaunchKernel(folded?FoldKernel(0,warpTrial):fnEvalNoDeriv,grid64,1,1,block,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
     return;
   }
   uint grid128Col=(uint)((nr+127)/128);
   IntPtr fnCol=folded?FoldKernel(windowWeights?2:1):windowWeights?(cachedNFold<=4?fnWindowCol:fnWindowHigh):((cachedNFold<=4)?fnEvalCol:fnEvalColHighSym);
   ArgI(0,nr);ArgI(1,na);ArgI(2,np);ArgI(3,ne);
   ArgI(4,cachedNFold);ArgI(5,cachedCentricPair);ArgI(6,realOnly);ArgD(7,cachedLatWeight);
   ArgD(8,scale);ArgI(9,extiIndex);ArgD(10,extiX);
   ArgP(11,dRefs);ArgP(12,dExtG);ArgP(13,bufAtoms.Ptr);ArgP(14,bufIso.Ptr);ArgP(15,bufEle.Ptr);
   ArgP(16,bufStarts.Ptr);ArgP(17,bufMap.Ptr);ArgP(18,bufCoef.Ptr);
   ArgP(19,dScat);ArgP(20,bufRecip.Ptr);ArgP(21,bufSym.Ptr);ArgP(22,dFab);
   ArgP(23,dOut);ArgP(24,dJacCol);ArgP(25,dJacFiCol);
   if(cachedNFold<=4){ArgI(26,cachedRows);ArgP(27,bufOzakiS8.Ptr);}
   Check(cuLaunchKernel(fnCol,grid128Col,1,1,128,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));

   if(!skipFinalize){
     uint grid128=(uint)((nr+127)/128),gridP=(uint)((np+15)/16);
     ArgI(0,nr);ArgI(1,np);ArgI(2,realOnly);ArgD(3,scale);ArgI(4,extiIndex);ArgD(5,extiX);
     ArgP(6,dExtG);ArgP(7,dOut);ArgP(8,dJacCol);ArgP(9,dJacFiCol);
     Check(cuLaunchKernel(fnFinalizeJac,grid128,gridP,1,128,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
   }
 }

 void LaunchStructureFactorsDevice(Model m,bool derivatives,bool allowTwin,bool skipFinalize,out double[] packedAtoms,out DependencyMap outDeps,double[] prepared=null,bool trial=false){
   int nr=m.Reflections.Count,na=m.Atoms.Count,np=m.Parameters.Count,ne=m.Elements.Count;
   bool multiTwin=allowTwin&&m.UseMultiTwinPath;
   bool invTwin=allowTwin&&!multiTwin&&m.FlackIndex>=0;
   bool fuseFinalize=skipFinalize&&!multiTwin&&!invTwin;
   UploadStaticModel(m,invTwin,multiTwin);
   double[] atoms=prepared??m.Packed();
   packedAtoms=atoms;
   CopyTo(Ensure(ref bufAtoms,(long)atoms.Length*8L),atoms,(long)atoms.Length*8L);
   long jb=(long)np*nr*8L;
   if(derivatives){
     DependencyMap deps=m.Dependencies();
     outDeps=deps;
     UploadDependencies(m,deps);
     Ensure(ref bufJacCol,jb);
     if(!multiTwin){
       if(cachedScatRealOnly==0)Ensure(ref bufJacFiCol,jb);
       else Ensure(ref bufJacFiCol,8L);
       ZeroUntouchedJacCols(nr,cachedScatRealOnly,bufJacCol.Ptr,bufJacFiCol.Ptr);
     }else Ensure(ref bufJacFiCol,8L);
   }else{
     outDeps=null;
     Ensure(ref bufStarts,8L);Ensure(ref bufMap,8L);Ensure(ref bufCoef,8L);Ensure(ref bufJacCol,8L);Ensure(ref bufJacFiCol,8L);
   }
   Ensure(ref bufResult,(long)nr*3L*8L);
   int extIdx=m.ExtinctionIndex;double extX=extIdx>=0?m.Parameters[extIdx].Value:0.0;
StageWatch.G(derivatives?"jac":"fc");
   if(multiTwin){
     int nSub=m.SubReflections.Length;
     long subJb=(long)np*nSub*8L;
     Ensure(ref bufSubResult,(long)nSub*3L*8L);
     Ensure(ref bufUnextF2,(long)nr*8L);
     Ensure(ref bufResultMinus,8L);
     if(derivatives){
       Ensure(ref bufSubJacCol,subJb);
       if(cachedSubScatRealOnly==0)Ensure(ref bufSubJacFiCol,subJb);
       else Ensure(ref bufSubJacFiCol,8L);
       ZeroUntouchedJacCols(nSub,cachedSubScatRealOnly,bufSubJacCol.Ptr,bufSubJacFiCol.Ptr);
     }else{
       Ensure(ref bufSubJacCol,8L);Ensure(ref bufSubJacFiCol,8L);
     }
     ulong dSubFab=m.SubFabContribution!=null?bufSubFab.Ptr:0UL;
     double scale=m.Parameters[0].Value;
     if(nSub>0){
       LaunchEvalCol(nSub,na,np,ne,derivatives,false,cachedSubScatRealOnly,1.0,-1,0.0,
         bufSubRefs.Ptr,bufSubExtG.Ptr,bufSubScat.Ptr,dSubFab,bufSubResult.Ptr,bufSubJacCol.Ptr,bufSubJacFiCol.Ptr);
     }
     double[] domW=m.GetTwinDomainWeights();
     CopyTo(Ensure(ref bufDomWeights,(long)domW.Length*8L),domW,(long)domW.Length*8L);
     if(derivatives){
       ArgI(0,nr);ArgI(1,nSub);ArgI(2,np);ArgI(3,0);ArgD(4,scale);ArgI(5,extIdx);ArgD(6,extX);
       ArgP(7,bufObsSubStarts.Ptr);ArgP(8,bufSubDomains.Ptr);
       ArgP(9,bufSubRefs.Ptr);ArgP(10,bufExtG.Ptr);ArgP(11,bufDomWeights.Ptr);
       ArgP(12,bufSubResult.Ptr);ArgP(13,bufSubJacCol.Ptr);ArgP(14,bufJacCol.Ptr);
       Check(cuLaunchKernel(fnCombineMultiJac,(uint)((nr+127)/128),(uint)((np+15)/16),1,128,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
     }
     int nBasf=m.BasfParameterIndices!=null?m.BasfParameterIndices.Length:0;
     Ensure(ref bufBasfParamIdx,8L);
     ArgI(0,nr);ArgI(1,0);ArgI(2,m.IsHklf5?1:0);ArgI(3,nBasf);ArgI(4,derivatives?1:0);
     ArgD(5,scale);ArgI(6,extIdx);ArgD(7,extX);
     ArgP(8,bufObsSubStarts.Ptr);ArgP(9,bufSubDomains.Ptr);ArgP(10,bufBasfParamIdx.Ptr);
     ArgP(11,bufSubRefs.Ptr);ArgP(12,bufExtG.Ptr);ArgP(13,bufDomWeights.Ptr);
     ArgP(14,bufSubResult.Ptr);ArgP(15,bufResult.Ptr);ArgP(16,bufUnextF2.Ptr);ArgP(17,bufJacCol.Ptr);
     Check(cuLaunchKernel(fnCombineMultiInt,(uint)((nr+127)/128),1,1,128,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
   }else if(invTwin){
     ulong dFab=m.FabContribution!=null?bufFab.Ptr:0UL;
     double scale=m.Parameters[0].Value,xf=m.Parameters[m.FlackIndex].Value;
     Ensure(ref bufResultMinus,(long)nr*3L*8L);
     Ensure(ref bufSingleInt,(long)nr*8L);
     Ensure(ref bufInvInt,(long)nr*8L);
     if(!derivatives){
       Ensure(ref bufJacMinusCol,8L);Ensure(ref bufJacMinusFiCol,8L);
       uint grid64=(uint)((nr+63)/64);
       ArgI(0,nr);ArgI(1,na);ArgI(2,ne);ArgI(3,cachedNFold);ArgD(4,cachedLatWeight);
       ArgD(5,scale);ArgD(6,xf);ArgI(7,extIdx);ArgD(8,extX);
       ArgP(9,bufRefs.Ptr);ArgP(10,bufExtG.Ptr);ArgP(11,bufAtoms.Ptr);ArgP(12,bufIso.Ptr);ArgP(13,bufEle.Ptr);
       ArgP(14,bufScat.Ptr);ArgP(15,bufRecip.Ptr);ArgP(16,bufSym.Ptr);ArgP(17,dFab);
       ArgP(18,bufResult.Ptr);ArgP(19,bufResultMinus.Ptr);ArgP(20,bufSingleInt.Ptr);ArgP(21,bufInvInt.Ptr);
       Check(cuLaunchKernel(InvFoldKernel(false),grid64,1,1,64,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
     }else{
       Ensure(ref bufJacFiCol,jb);
       Ensure(ref bufJacMinusCol,jb);
       Ensure(ref bufJacMinusFiCol,jb);
       ZeroUntouchedJacCols(nr,0,bufJacCol.Ptr,bufJacFiCol.Ptr);
       ZeroUntouchedJacCols(nr,0,bufJacMinusCol.Ptr,bufJacMinusFiCol.Ptr);
       uint grid128=(uint)((nr+127)/128),gridP=(uint)((np+15)/16);
       ArgI(0,nr);ArgI(1,na);ArgI(2,np);ArgI(3,ne);ArgI(4,cachedNFold);ArgD(5,cachedLatWeight);
       ArgD(6,scale);ArgD(7,xf);ArgI(8,extIdx);ArgD(9,extX);
       ArgP(10,bufRefs.Ptr);ArgP(11,bufExtG.Ptr);ArgP(12,bufAtoms.Ptr);ArgP(13,bufIso.Ptr);ArgP(14,bufEle.Ptr);
       ArgP(15,bufStarts.Ptr);ArgP(16,bufMap.Ptr);ArgP(17,bufCoef.Ptr);
       ArgP(18,bufScat.Ptr);ArgP(19,bufRecip.Ptr);ArgP(20,bufSym.Ptr);ArgP(21,dFab);
       ArgP(22,bufResult.Ptr);ArgP(23,bufResultMinus.Ptr);ArgP(24,bufSingleInt.Ptr);ArgP(25,bufInvInt.Ptr);
       ArgP(26,bufJacCol.Ptr);ArgP(27,bufJacFiCol.Ptr);ArgP(28,bufJacMinusCol.Ptr);ArgP(29,bufJacMinusFiCol.Ptr);
       Check(cuLaunchKernel(InvFoldKernel(true),grid128,1,1,128,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));

       ArgI(0,nr);ArgI(1,np);ArgI(2,m.FlackIndex);ArgD(3,xf);ArgD(4,scale);ArgI(5,extIdx);ArgD(6,extX);
       ArgP(7,bufExtG.Ptr);ArgP(8,bufResult.Ptr);ArgP(9,bufResultMinus.Ptr);
       ArgP(10,bufSingleInt.Ptr);ArgP(11,bufInvInt.Ptr);
       ArgP(12,bufJacCol.Ptr);ArgP(13,bufJacFiCol.Ptr);ArgP(14,bufJacMinusCol.Ptr);ArgP(15,bufJacMinusFiCol.Ptr);
       Check(cuLaunchKernel(fnFinalizeCombineInvTwin,grid128,gridP,1,128,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
     }
   }else{
     int rows=derivatives?phaseRows:0;
     if(trial){
       phaseRows=0;
       if(cachedNFold>=1&&cachedNFold<=2&&na>=96&&nr>=4096){
         int window;
         if(!NeedsWindowedNormal(m,nr,np,out window))window=nr;
         long capacity=(bufOzakiS8.Capacity/8L-10L*na)/(3L*na*cachedNFold);
         if(capacity>=1024)rows=(int)Math.Min(window,capacity);
       }
     }
     if(derivatives&&rows>0)StageWatch.Count("phase");
     ulong dFab=m.FabContribution!=null?bufFab.Ptr:0UL;
     LaunchEvalCol(nr,na,np,ne,derivatives,fuseFinalize,cachedScatRealOnly,m.Parameters[0].Value,extIdx,extX,
       bufRefs.Ptr,bufExtG.Ptr,bufScat.Ptr,dFab,bufResult.Ptr,bufJacCol.Ptr,bufJacFiCol.Ptr,false,rows,!derivatives&&!m.UseMultiTwinPath&&m.FlackIndex<0);
     Ensure(ref bufResultMinus,8L);
     if(trial)phaseRows=rows; // Publish only after the kernel was successfully submitted.
   }
StageWatch.H();
 }

 void LaunchDsyrkFromOzakiBuffers(int kTiles,int np,long hb,bool accumulateInitial=false,bool writeUpperFinal=true,bool forceSingleSplit=false){
   int tiles=(np+63)/64;
   uint numTileBlocks=(uint)(tiles*(tiles+1)/2);
   long l2Target=l2CacheBytes>0?(((long)l2CacheBytes*3L)/4L):(24L*1024L*1024L);
   int kChunk=Math.Min(256,Math.Max(64,(int)(l2Target/Math.Max(1L,7L*(long)np*32L))));
   int firstWin=Math.Min(kTiles,kChunk);
   int splitK=(!forceSingleSplit&&!accumulateInitial&&writeUpperFinal&&firstWin>=32&&numTileBlocks<96)?Math.Min(4,Math.Max(2,(int)(96U/Math.Max(1U,numTileBlocks)))):1;
   if(splitK>1)Ensure(ref bufHPartial,(long)splitK*hb);
   else Ensure(ref bufHPartial,8L);
StageWatch.G("syrk");
   for(int kt0=0;kt0<kTiles;kt0+=kChunk){
     int kt1=Math.Min(kTiles,kt0+kChunk);
     int accFlags=((accumulateInitial||kt0>0)?1:0)|((writeUpperFinal&&kt1>=kTiles)?2:0);
     ArgI(0,kt0);ArgI(1,kt1);ArgI(2,np);ArgI(3,splitK);ArgI(4,accFlags);
     ArgP(5,bufOzakiS8.Ptr);ArgP(6,bufColScale.Ptr);ArgP(7,bufHPartial.Ptr);ArgP(8,bufH.Ptr);
     // Two 32x64 CTAs per SM. A short K span or a lightly populated
     // last wave favors the smaller CTAs on the 48-SM target. Keep
     // split count, per-split K intervals and reduction order fixed.
     int span=kt1-kt0;
     bool halfTail=(np&63)>0&&(np&63)<=32;
     bool useNarrow=splitK==1&&np>=833&&span>=32&&(np>=2593||halfTail);
     if(smCount==48){
       uint wave=(numTileBlocks*(uint)splitK)%48U;
       bool partialWave=wave>0&&wave<=24;
       useNarrow=splitK==1
         ? (span<=32||np>=1601||partialWave||(np>=833&&halfTail))
         : (span<=128||partialWave);
     }
     if(useNarrow){
       StageWatch.Count("oz32");
       if(splitK>1)StageWatch.Count("ozsplit");
       Check(cuLaunchKernel(fnDsyrkOzakiNarrow,numTileBlocks*2U,(uint)splitK,1,256,1,1,43008,IntPtr.Zero,paramBuf,IntPtr.Zero));
     }
     else
       Check(cuLaunchKernel(fnDsyrkOzaki,numTileBlocks,(uint)splitK,1,512,1,1,86016,IntPtr.Zero,paramBuf,IntPtr.Zero));
   }
   if(splitK>1){
     uint redBlocks=(uint)Math.Min(512,((long)np*np+255)/256);
     ArgI(0,np);ArgI(1,splitK);ArgP(2,bufHPartial.Ptr);ArgP(3,bufH.Ptr);
     Check(cuLaunchKernel(fnNormalReduce,redBlocks,1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
   }
StageWatch.H();
 }

 void LaunchOzakiNormalAndRhs(int nr,int np){
   LaunchOzakiNormalAndRhsWindow(nr,np,bufWeights.Ptr,bufWeightedRes.Ptr,true,true,false);
 }

 void LaunchOzakiNormalAndRhsWindow(int nr,int np,ulong dWeights,ulong dWeightedRes,bool isFirstWindow,bool isLastWindow,bool forceSingleSplit){
   long hb=(long)np*np*8L,rb=(long)np*8L;
   int kTiles=(nr+31)/32;
   Ensure(ref bufSqrtW,(long)nr*8L);
   Ensure(ref bufColScale,rb);
   Ensure(ref bufColRefExp,(long)np*4L);
   Ensure(ref bufRhs,rb);
   ulong dRhsOut=isFirstWindow?bufRhs.Ptr:Ensure(ref bufRhsWin,rb);
   phaseRows=0;
   Ensure(ref bufOzakiS8,(long)kTiles*7L*(long)np*32L);
   Ensure(ref bufH,hb);
   ArgI(0,nr);ArgP(1,dWeights);ArgP(2,bufSqrtW.Ptr);
StageWatch.G("rhs");
   Check(cuLaunchKernel(fnPrecompSqrtW,(uint)((nr+255)/256),1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
   ArgI(0,nr);ArgI(1,np);ArgP(2,bufJacCol.Ptr);ArgP(3,bufSqrtW.Ptr);ArgP(4,dWeightedRes);
   ArgP(5,bufColScale.Ptr);ArgP(6,bufColRefExp.Ptr);ArgP(7,dRhsOut);
   Check(cuLaunchKernel(fnPrepOzakiScalesJac,(uint)np,1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
   if(!isFirstWindow){
     ArgI(0,np);ArgP(1,dRhsOut);ArgP(2,bufRhs.Ptr);
     Check(cuLaunchKernel(fnAddVecInplace,(uint)((np+255)/256),1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
   }
StageWatch.H();
   ArgI(0,nr);ArgI(1,np);ArgI(2,kTiles);ArgP(3,bufJacCol.Ptr);ArgP(4,bufSqrtW.Ptr);ArgP(5,bufColRefExp.Ptr);ArgP(6,bufOzakiS8.Ptr);
StageWatch.G("pack");
   Check(cuLaunchKernel(fnPackOzakiCoalJac,(uint)((np+31)/32),(uint)kTiles,1,128,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
StageWatch.H();
   LaunchDsyrkFromOzakiBuffers(kTiles,np,hb,!isFirstWindow,isLastWindow,forceSingleSplit);
 }

 void LaunchOzakiNormalAndRhsFused(Model m,int nr,int np){
   LaunchOzakiNormalAndRhsFusedWindow(m,nr,np,bufExtG.Ptr,bufResult.Ptr,bufWeights.Ptr,bufWeightedRes.Ptr,true,true,false);
 }

 void LaunchOzakiNormalAndRhsFusedWindow(Model m,int nr,int np,ulong dExtG,ulong dResult,ulong dWeights,ulong dWeightedRes,bool isFirstWindow,bool isLastWindow,bool forceSingleSplit){
   long hb=(long)np*np*8L,rb=(long)np*8L;
   int kTiles=(nr+31)/32;
   Ensure(ref bufJacFac4,(long)nr*4L*8L);
   Ensure(ref bufSqrtW,(long)nr*8L);
   Ensure(ref bufColScale,rb);
   Ensure(ref bufColRefExp,(long)np*4L);
   Ensure(ref bufRhs,rb);
   ulong dRhsOut=isFirstWindow?bufRhs.Ptr:Ensure(ref bufRhsWin,rb);
   phaseRows=0;
   Ensure(ref bufOzakiS8,(long)kTiles*7L*(long)np*32L);
   Ensure(ref bufH,hb);
   int extIdx=m.ExtinctionIndex;
   double extX=extIdx>=0?m.Parameters[extIdx].Value:0.0;
   ArgI(0,nr);ArgD(1,m.Parameters[0].Value);ArgI(2,extIdx);ArgD(3,extX);
   ArgP(4,dExtG);ArgP(5,dResult);ArgP(6,dWeights);
   ArgP(7,bufJacFac4.Ptr);ArgP(8,bufSqrtW.Ptr);
StageWatch.G("rhs");
   Check(cuLaunchKernel(fnPrecompJacFactors,(uint)((nr+255)/256),1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));

   ArgI(0,nr);ArgI(1,np);ArgI(2,cachedScatRealOnly);ArgI(3,extIdx);
   ArgP(4,bufJacCol.Ptr);ArgP(5,bufJacFiCol.Ptr);ArgP(6,bufJacFac4.Ptr);
   ArgP(7,bufSqrtW.Ptr);ArgP(8,dWeightedRes);
   ArgP(9,bufColScale.Ptr);ArgP(10,bufColRefExp.Ptr);ArgP(11,dRhsOut);
   Check(cuLaunchKernel(fnPrepOzakiScalesFused,(uint)np,1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
   if(!isFirstWindow){
     ArgI(0,np);ArgP(1,dRhsOut);ArgP(2,bufRhs.Ptr);
     Check(cuLaunchKernel(fnAddVecInplace,(uint)((np+255)/256),1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
   }
StageWatch.H();

   ArgI(0,nr);ArgI(1,np);ArgI(2,kTiles);ArgI(3,cachedScatRealOnly);ArgI(4,extIdx);
   ArgP(5,bufJacCol.Ptr);ArgP(6,bufJacFiCol.Ptr);ArgP(7,bufJacFac4.Ptr);
   ArgP(8,bufSqrtW.Ptr);ArgP(9,bufColRefExp.Ptr);ArgP(10,bufOzakiS8.Ptr);
StageWatch.G("pack");
   Check(cuLaunchKernel(fnPackOzakiCoalFused,(uint)((np+31)/32),(uint)kTiles,1,128,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
StageWatch.H();

   LaunchDsyrkFromOzakiBuffers(kTiles,np,hb,!isFirstWindow,isLastWindow,forceSingleSplit);
 }

 static bool NeedsWindowedNormal(Model m,int nr,int np,out int rChunk){
   bool multiTwin=m.UseMultiTwinPath;
   bool invTwin=!multiTwin&&m.FlackIndex>=0;
   long entries=(long)nr*np;
   long limit=invTwin?60000000L:120000000L;
   bool over=entries>limit;
   if(multiTwin&&m.SubReflections!=null&&(long)m.SubReflections.Length*np>120000000L)over=true;
   if(!over){rChunk=nr;return false;}
   int baseChunk=16384;
   if(multiTwin&&m.SubReflections!=null&&nr>0){
     int avgMult=Math.Max(1,(m.SubReflections.Length+nr-1)/nr);
     baseChunk=Math.Max(2048,(16384/avgMult)&~255);
   }
   rChunk=Math.Min(nr,baseChunk);
   return rChunk<nr;
 }

 void LaunchWindowedDerivativesAndNormal(Model m,int rChunk,bool fuseFinalize,out DependencyMap outDeps,bool refreshPrefix=false){
   int nr=m.Reflections.Count,na=m.Atoms.Count,np=m.Parameters.Count,ne=m.Elements.Count;
   bool multiTwin=m.UseMultiTwinPath;
   bool invTwin=!multiTwin&&m.FlackIndex>=0;
   DependencyMap deps=m.Dependencies();
   outDeps=deps;
   UploadDependencies(m,deps);
   int extIdx=m.ExtinctionIndex;
   double extX=extIdx>=0?m.Parameters[extIdx].Value:0.0;
   double scale=m.Parameters[0].Value;
   if(multiTwin){
     double[] domW=m.GetTwinDomainWeights();
     CopyTo(Ensure(ref bufDomWeights,(long)domW.Length*8L),domW,(long)domW.Length*8L);
   }
   for(int r0=0;r0<nr;r0+=rChunk){
     int curNr=Math.Min(rChunk,nr-r0);
     bool isFirst=(r0==0),isLast=(r0+curNr>=nr);
     long jbWin=(long)np*curNr*8L;
     Ensure(ref bufJacCol,jbWin);
     ulong dRefsWin=bufRefs.Ptr+(ulong)r0*32UL;
     ulong dExtGWin=bufExtG.Ptr+(ulong)r0*8UL;
     ulong dScatWin=bufScat.Ptr+(ulong)r0*(ulong)(2*ne)*8UL;
     ulong dFabWin=m.FabContribution!=null?(bufFab.Ptr+(ulong)r0*16UL):0UL;
     ulong dResultWin=bufResult.Ptr+(ulong)r0*24UL;
     ulong dWeightsWin=bufWeights.Ptr+(ulong)r0*8UL;
     ulong dWResWin=bufWeightedRes.Ptr+(ulong)r0*8UL;
StageWatch.G("jac");
     if(multiTwin){
       Ensure(ref bufJacFiCol,8L);
       int sBase=m.ObsSubStarts[r0],sEnd=m.ObsSubStarts[r0+curNr],curSub=sEnd-sBase;
       if(curSub>0){
         long subJbWin=(long)np*curSub*8L;
         Ensure(ref bufSubResult,(long)curSub*3L*8L);
         Ensure(ref bufSubJacCol,subJbWin);
         if(cachedSubScatRealOnly==0)Ensure(ref bufSubJacFiCol,subJbWin);
         else Ensure(ref bufSubJacFiCol,8L);
         ZeroUntouchedJacCols(curSub,cachedSubScatRealOnly,bufSubJacCol.Ptr,bufSubJacFiCol.Ptr);
         ulong dSubRefsWin=bufSubRefs.Ptr+(ulong)sBase*32UL;
         ulong dSubExtGWin=bufSubExtG.Ptr+(ulong)sBase*8UL;
         ulong dSubScatWin=bufSubScat.Ptr+(ulong)sBase*(ulong)(2*ne)*8UL;
         ulong dSubFabWin=m.SubFabContribution!=null?(bufSubFab.Ptr+(ulong)sBase*16UL):0UL;
         LaunchEvalCol(curSub,na,np,ne,true,false,cachedSubScatRealOnly,1.0,-1,0.0,
           dSubRefsWin,dSubExtGWin,dSubScatWin,dSubFabWin,bufSubResult.Ptr,bufSubJacCol.Ptr,bufSubJacFiCol.Ptr);
       }else{
         Ensure(ref bufSubResult,8L);Ensure(ref bufSubJacCol,8L);Ensure(ref bufSubJacFiCol,8L);
       }
       ulong dObsStartsWin=bufObsSubStarts.Ptr+(ulong)r0*4UL;
       ulong dSubDomWin=bufSubDomains.Ptr+(ulong)sBase*4UL;
       ulong dSubRefsBase=bufSubRefs.Ptr+(ulong)sBase*32UL;
       ArgI(0,curNr);ArgI(1,curSub);ArgI(2,np);ArgI(3,sBase);ArgD(4,scale);ArgI(5,extIdx);ArgD(6,extX);
       ArgP(7,dObsStartsWin);ArgP(8,dSubDomWin);
       ArgP(9,dSubRefsBase);ArgP(10,dExtGWin);ArgP(11,bufDomWeights.Ptr);
       ArgP(12,bufSubResult.Ptr);ArgP(13,bufSubJacCol.Ptr);ArgP(14,bufJacCol.Ptr);
       Check(cuLaunchKernel(fnCombineMultiJac,(uint)((curNr+127)/128),(uint)((np+15)/16),1,128,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
       int nBasf=m.BasfParameterIndices!=null?m.BasfParameterIndices.Length:0;
       Ensure(ref bufBasfParamIdx,8L);
       ArgI(0,curNr);ArgI(1,sBase);ArgI(2,m.IsHklf5?1:0);ArgI(3,nBasf);ArgI(4,1);
       ArgD(5,scale);ArgI(6,extIdx);ArgD(7,extX);
       ArgP(8,dObsStartsWin);ArgP(9,dSubDomWin);ArgP(10,bufBasfParamIdx.Ptr);
       ArgP(11,dSubRefsBase);ArgP(12,dExtGWin);ArgP(13,bufDomWeights.Ptr);
       ArgP(14,bufSubResult.Ptr);ArgP(15,dResultWin);ArgP(16,bufUnextF2.Ptr+(ulong)r0*8UL);ArgP(17,bufJacCol.Ptr);
       Check(cuLaunchKernel(fnCombineMultiInt,(uint)((curNr+127)/128),1,1,128,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
     }else if(invTwin){
       double xf=m.Parameters[m.FlackIndex].Value;
       Ensure(ref bufJacFiCol,jbWin);
       Ensure(ref bufJacMinusCol,jbWin);
       Ensure(ref bufJacMinusFiCol,jbWin);
       ZeroUntouchedJacCols(curNr,0,bufJacCol.Ptr,bufJacFiCol.Ptr);
       ZeroUntouchedJacCols(curNr,0,bufJacMinusCol.Ptr,bufJacMinusFiCol.Ptr);
       ulong dResMinusWin=bufResultMinus.Ptr+(ulong)r0*24UL;
       ulong dSingleWin=bufSingleInt.Ptr+(ulong)r0*8UL;
       ulong dInvWin=bufInvInt.Ptr+(ulong)r0*8UL;
       uint grid128=(uint)((curNr+127)/128),gridP=(uint)((np+15)/16);
       ArgI(0,curNr);ArgI(1,na);ArgI(2,np);ArgI(3,ne);ArgI(4,cachedNFold);ArgD(5,cachedLatWeight);
       ArgD(6,scale);ArgD(7,xf);ArgI(8,extIdx);ArgD(9,extX);
       ArgP(10,dRefsWin);ArgP(11,dExtGWin);ArgP(12,bufAtoms.Ptr);ArgP(13,bufIso.Ptr);ArgP(14,bufEle.Ptr);
       ArgP(15,bufStarts.Ptr);ArgP(16,bufMap.Ptr);ArgP(17,bufCoef.Ptr);
       ArgP(18,dScatWin);ArgP(19,bufRecip.Ptr);ArgP(20,bufSym.Ptr);ArgP(21,dFabWin);
       ArgP(22,dResultWin);ArgP(23,dResMinusWin);ArgP(24,dSingleWin);ArgP(25,dInvWin);
       ArgP(26,bufJacCol.Ptr);ArgP(27,bufJacFiCol.Ptr);ArgP(28,bufJacMinusCol.Ptr);ArgP(29,bufJacMinusFiCol.Ptr);
       Check(cuLaunchKernel(refreshPrefix?InversionWindowKernel():(InvFoldKernel(true)),grid128,1,1,128,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));

       ArgI(0,curNr);ArgI(1,np);ArgI(2,m.FlackIndex);ArgD(3,xf);ArgD(4,scale);ArgI(5,extIdx);ArgD(6,extX);
       ArgP(7,dExtGWin);ArgP(8,dResultWin);ArgP(9,dResMinusWin);
       ArgP(10,dSingleWin);ArgP(11,dInvWin);
       ArgP(12,bufJacCol.Ptr);ArgP(13,bufJacFiCol.Ptr);ArgP(14,bufJacMinusCol.Ptr);ArgP(15,bufJacMinusFiCol.Ptr);
       Check(cuLaunchKernel(fnFinalizeCombineInvTwin,grid128,gridP,1,128,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
     }else{
       if(cachedScatRealOnly==0)Ensure(ref bufJacFiCol,jbWin);
       else Ensure(ref bufJacFiCol,8L);
       ZeroUntouchedJacCols(curNr,cachedScatRealOnly,bufJacCol.Ptr,bufJacFiCol.Ptr);
       // phaseRows is also the physical stride, even when a forced first
       // window is shorter. The kernel independently bounds r by curNr.
       LaunchEvalCol(curNr,na,np,ne,true,fuseFinalize,cachedScatRealOnly,scale,extIdx,extX,
         dRefsWin,dExtGWin,dScatWin,dFabWin,dResultWin,bufJacCol.Ptr,bufJacFiCol.Ptr,refreshPrefix,r0==0?phaseRows:0);
       if(r0==0&&phaseRows>0)StageWatch.Count("phase");
     }
StageWatch.H();
     // Only the initialized prefix is visible. Last pass preserves full
     // reduction order. Buffers are pre-sized to avoid invalidating window pointers.
     if(refreshPrefix){
       // Intermediate windows need only their own weights and weighted
       // residuals. The final reduction still processes the full range.
       LaunchWeightsAndStats(m,0,r0+curNr,isLast?0:r0,invTwin);
     }
     if(fuseFinalize)LaunchOzakiNormalAndRhsFusedWindow(m,curNr,np,dExtGWin,dResultWin,dWeightsWin,dWResWin,isFirst,isLast,true);
     else LaunchOzakiNormalAndRhsWindow(curNr,np,dWeightsWin,dWResWin,isFirst,isLast,true);
   }
 }

 void ReadEvalFromDevice(Model m,bool derivatives,bool allowTwin,bool allocateHostJacobian,Eval answer){
   int nr=m.Reflections.Count,np=m.Parameters.Count;
   bool multiTwin=allowTwin&&m.UseMultiTwinPath;
   bool invTwin=allowTwin&&!multiTwin&&m.FlackIndex>=0;
   int extIdx=m.ExtinctionIndex;
   if(hostResult==null||hostResult.Length<nr*3)hostResult=new double[nr*3];
   Read(bufResult.Ptr,hostResult,(long)nr*3L*8L);
   for(int r=0;r<nr;r++){int o=r*3;answer.Real[r]=hostResult[o];answer.Imag[r]=hostResult[o+1];answer.Intensity[r]=hostResult[o+2];}
   if(extIdx>=0){
     answer.UnextinguishedF2=new double[nr];
     if(multiTwin){
       Read(bufUnextF2.Ptr,answer.UnextinguishedF2,(long)nr*8L);
     }else if(invTwin){
       if(hostResultMinus==null||hostResultMinus.Length<nr*3)hostResultMinus=new double[nr*3];
       Read(bufResultMinus.Ptr,hostResultMinus,(long)nr*3L*8L);
       double xf=m.Parameters[m.FlackIndex].Value;
       for(int r=0;r<nr;r++){int o=r*3;double pr=hostResult[o],pi=hostResult[o+1],mr=hostResultMinus[o],mi=hostResultMinus[o+1];answer.UnextinguishedF2[r]=(1.0-xf)*(pr*pr+pi*pi)+xf*(mr*mr+mi*mi);}
     }else{
       for(int r=0;r<nr;r++){int o=r*3;double pr=hostResult[o],pi=hostResult[o+1];answer.UnextinguishedF2[r]=pr*pr+pi*pi;}
     }
   }
   if(invTwin){
     answer.SingleIntensity=new double[nr];answer.InverseIntensity=new double[nr];
     Read(bufSingleInt.Ptr,answer.SingleIntensity,(long)nr*8L);
     Read(bufInvInt.Ptr,answer.InverseIntensity,(long)nr*8L);
   }
   if(allocateHostJacobian&&derivatives){
     long jb=(long)nr*np*8L;
     Ensure(ref bufJacRow,jb);
     ArgI(0,nr);ArgI(1,np);ArgP(2,bufJacCol.Ptr);ArgP(3,bufJacRow.Ptr);
     Check(cuLaunchKernel(fnTranspose,(uint)((nr+31)/32),(uint)((np+31)/32),1,32,8,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
     Read(bufJacRow.Ptr,answer.Jacobian,jb);
   }
 }

 public Eval ReadCurrentResidentEval(Model m){
   BindCurrentThread();
   var answer=new Eval(m.Reflections.Count,m.Parameters.Count,false);
   if(m.Reflections.Count>0)ReadEvalFromDevice(m,false,true,false,answer);
   return answer;
 }

 Eval RunCore(Model m,bool derivatives,bool allowTwin,bool allocateHostJacobian){
   double[] unusedAtoms;DependencyMap unusedDeps;
   return RunCore(m,derivatives,allowTwin,allocateHostJacobian,out unusedAtoms,out unusedDeps);
 }

 Eval RunCore(Model m,bool derivatives,bool allowTwin,bool allocateHostJacobian,out double[] packedAtoms,out DependencyMap outDeps){
   BindCurrentThread();
   packedAtoms=null;outDeps=null;
   int nr=m.Reflections.Count,np=m.Parameters.Count;
   if(allocateHostJacobian)ModelLimits.Evaluation(nr,np,derivatives);
   else ModelLimits.DeviceEvaluation(nr,np,derivatives);
   if(allowTwin&&m.UseMultiTwinPath&&m.SubReflections!=null)ModelLimits.SubReflections(m.SubReflections.Length,np);
   var answer=new Eval(nr,np,allocateHostJacobian&&derivatives);
   if(nr==0)return answer;
   LaunchStructureFactorsDevice(m,derivatives,allowTwin,false,out packedAtoms,out outDeps);
   ReadEvalFromDevice(m,derivatives,allowTwin,allocateHostJacobian,answer);
   return answer;
 }

 public Eval EvaluateSingle(Model m,bool derivatives){return RunCore(m,derivatives,false,derivatives);}
 public Eval Evaluate(Model m,bool derivatives){return m.Swat(RunCore(m,derivatives,true,derivatives));}

 static Stats BuildStatsFrom8(double[] s8,double restraintObj,int nRef,int nRest,int np){
   double s=s8[0],allS=s8[1],denom=s8[2],numR=s8[3],denR=s8[4],numObs=s8[5],denObs=s8[6];
   return new Stats{
     R1=numR/Math.Max(denR,1e-300),
     R1Observed=numObs/Math.Max(denObs,1e-300),
     WR2=Math.Sqrt(allS/Math.Max(denom,1e-300)),
     GooF=Math.Sqrt(s/Math.Max(1,nRef-np)),
     RestrainedGooF=Math.Sqrt((s+restraintObj)/Math.Max(1,nRef+nRest-np)),
     Objective=s,
     RestraintObjective=restraintObj
   };
 }

 void LaunchWeightsAndStats(Model m,int mode,int prefix=0,int first=0,bool invWindow=false){
   int nr=(prefix==0?m.Reflections.Count:prefix)-first;
   int twinMode=m.UseMultiTwinPath?2:(m.FlackIndex>=0?1:0);
   double xf=twinMode==1?m.Parameters[m.FlackIndex].Value:0.0;
   ulong dMinus=twinMode==2?bufUnextF2.Ptr:bufResultMinus.Ptr;
   int extIdx=m.ExtinctionIndex;
   double extX=extIdx>=0?m.Parameters[extIdx].Value:0.0;
   int nblk=Math.Min(64,Math.Max(1,(nr+255)/256));
   Ensure(ref bufWeights,(long)nr*8L);
   Ensure(ref bufWeightedRes,(long)nr*8L);
   Ensure(ref bufBlockStats,(long)nblk*8L*8L);
   Ensure(ref bufStats8,8L*8L);
   ArgI(0,nr);ArgI(1,mode);ArgI(2,twinMode);ArgD(3,xf);ArgD(4,m.Parameters[0].Value);
   ArgI(5,extIdx);ArgD(6,extX);ArgD(7,m.WeightA);ArgD(8,m.WeightB);
   ulong skip=(ulong)first*8UL;
   ArgP(9,bufObsSigUse.Ptr+skip*3);ArgP(10,bufExtG.Ptr+skip);
   ArgP(11,(invWindow?bufResultMinus.Ptr:bufResult.Ptr)+skip*3);
   // When EXTI is absent the second input is unused. Do not alias it.
   ArgP(12,invWindow?bufResult.Ptr:dMinus);
   ArgP(13,bufWeights.Ptr+skip);ArgP(14,bufWeightedRes.Ptr+skip);ArgP(15,bufBlockStats.Ptr);
StageWatch.G("weights");
   Check(cuLaunchKernel(fnWeightsStats,(uint)nblk,1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
   ArgI(0,nblk);ArgP(1,bufBlockStats.Ptr);ArgP(2,bufStats8.Ptr);
   Check(cuLaunchKernel(fnReduceStats8,1,1,1,32,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
StageWatch.H();
 }

 public void EvaluateCycleNormalResident(Model m,int refinedCount,int restraintRank,out Stats beforeStats,bool forceFinalizeJac=false,double[] prepared=null){
   EvaluateCycleNormalCore(m,refinedCount,restraintRank,out beforeStats,forceFinalizeJac,prepared,false,0.0);
 }

 internal double[] EvaluateAndSolveResident(Model m,int refinedCount,int restraintRank,out Stats beforeStats,double[] prepared,double damping){
   return EvaluateCycleNormalCore(m,refinedCount,restraintRank,out beforeStats,false,prepared,true,damping);
 }
 double[] EvaluateCycleNormalCore(Model m,int refinedCount,int restraintRank,out Stats beforeStats,bool forceFinalizeJac,double[] prepared,bool solve,double damping){
StageWatch.Count("normals");
   BindCurrentThread();
   int nr=m.Reflections.Count,np=m.Parameters.Count;
   if(forceFinalizeJac)ModelLimits.Evaluation(nr,np,true);
   else ModelLimits.DeviceEvaluation(nr,np,true);
   if(m.UseMultiTwinPath&&m.SubReflections!=null)ModelLimits.SubReflections(m.SubReflections.Length,np);
   bool fuseFinalize=!forceFinalizeJac&&!m.UseMultiTwinPath&&m.FlackIndex<0;
   double[] packedAtoms;DependencyMap deps;
   int rChunk;
   if(!forceFinalizeJac&&NeedsWindowedNormal(m,nr,np,out rChunk)){
StageWatch.Count("windows");
     bool invWindow=!m.UseMultiTwinPath&&m.FlackIndex>=0&&m.ExtinctionIndex<0&&!m.SwatRequested&&!m.CustomWeightP;
     if(invWindow){
       UploadStaticModel(m,true,false);
       invWindow=canShareInvPhase;
     }
     if(invWindow){
       StageWatch.Count("inv_window");
       packedAtoms=prepared??m.Packed();
       CopyTo(Ensure(ref bufAtoms,(long)packedAtoms.Length*8L),packedAtoms,(long)packedAtoms.Length*8L);
       Ensure(ref bufResult,(long)nr*24L);
       Ensure(ref bufResultMinus,(long)nr*24L);
       Ensure(ref bufSingleInt,(long)nr*8L);
       Ensure(ref bufInvInt,(long)nr*8L);
       Ensure(ref bufWeights,(long)nr*8L);
       Ensure(ref bufWeightedRes,(long)nr*8L);
       Ensure(ref bufBlockStats,(long)Math.Min(64,Math.Max(1,(nr+255)/256))*64L);
       Ensure(ref bufStats8,64L);
       LaunchWindowedDerivativesAndNormal(m,rChunk,false,out deps,true);
     }else if(fuseFinalize && m.ExtinctionIndex<0 && !m.SwatRequested && !m.CustomWeightP){
       UploadStaticModel(m,false,false);
       StageWatch.Count("reuse");
       packedAtoms=prepared??m.Packed();
       CopyTo(Ensure(ref bufAtoms,(long)packedAtoms.Length*8L),packedAtoms,(long)packedAtoms.Length*8L);
       Ensure(ref bufResult,(long)nr*24L);
       Ensure(ref bufResultMinus,8L);
       Ensure(ref bufWeights,(long)nr*8L);
       Ensure(ref bufWeightedRes,(long)nr*8L);
       Ensure(ref bufBlockStats,(long)Math.Min(64,Math.Max(1,(nr+255)/256))*64L);
       Ensure(ref bufStats8,64L);
       LaunchWindowedDerivativesAndNormal(m,rChunk,true,out deps,true);
       // The prepass intensity was used only by weights. Restore the exact
       // Jacobian-path intensity before the first possible resident readback.
       ArgI(0,nr);ArgD(1,m.Parameters[0].Value);ArgP(2,bufResult.Ptr);
       Check(cuLaunchKernel(fnWindowRestore,(uint)((nr+255)/256),1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
     }else{
       DependencyMap unusedDeps;
       LaunchStructureFactorsDevice(m,false,true,false,out packedAtoms,out unusedDeps);
       LaunchWeightsAndStats(m,0);
       LaunchWindowedDerivativesAndNormal(m,rChunk,fuseFinalize,out deps);
     }
   }else{
     LaunchStructureFactorsDevice(m,true,true,fuseFinalize,out packedAtoms,out deps,prepared);
     LaunchWeightsAndStats(m,0);
     if(fuseFinalize)LaunchOzakiNormalAndRhsFused(m,nr,np);
     else LaunchOzakiNormalAndRhs(nr,np);
   }

   // The final normal window is complete in this stream. Transfer
   // ownership rather than copying n*n doubles on each cycle. LM and
   // EXTI projection keep the original combined normal system intact.
   DeviceBuffer temp=bufH;bufH=bufCholH;bufCholH=temp;
   temp=bufRhs;bufRhs=bufCholB;bufCholB=temp;
   bool readInitial=m.NeedInitialWeight;
   if(readInitial){
     if(hostStats8==null)hostStats8=new double[8];
     Read(bufStats8.Ptr,hostStats8,8L*8L);
     if(hostStats8[7]>0.0)throw new Exception("Invalid reflection weight");
     m.SetCycleWeight(hostStats8[0],refinedCount);
   }
   int nnz=0;
   double restrObj=0;
   if(m.Restraints.Count!=0||m.SimilarityRestraints.Count!=0||m.AdpRestraints.Count!=0||m.HasExtendedRestraints){
     if(sparseRestrBuf==null)sparseRestrBuf=new SparseRestraintBuffer();
     sparseRestrBuf.Reset(np);
long prof_restraint=StageWatch.Now();
     restrObj=m.AccumulateRestraintNormal(packedAtoms,deps,null,null,sparseRestrBuf);
     sparseRestrBuf.Pack();
StageWatch.ParallelCost("restraint",prof_restraint);
     nnz=sparseRestrBuf.TouchedCount;
     // Even when nnz == 0 an exact inverse update can have nonzero RHS.
     long vb=(long)np*8L;
     CopyTo(Ensure(ref bufRestrRhs,vb),sparseRestrBuf.Rhs,vb);
     ArgI(0,np);ArgP(1,bufRestrRhs.Ptr);ArgP(2,bufCholB.Ptr);
     Check(cuLaunchKernel(fnAddVecInplace,(uint)((np+255)/256),1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
   }
   if(nnz>0){
     CopyTo(Ensure(ref bufRestrIdx,(long)nnz*4L),sparseRestrBuf.FlatIndices,(long)nnz*4L);
     CopyTo(Ensure(ref bufRestrVal,(long)nnz*8L),sparseRestrBuf.FlatValues,(long)nnz*8L);
     ArgI(0,nnz);ArgP(1,bufRestrIdx.Ptr);ArgP(2,bufRestrVal.Ptr);ArgP(3,bufCholH.Ptr);
     Check(cuLaunchKernel(fnAddSparseRestr,(uint)((nnz+255)/256),1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
   }
   // Let the GPU start the first factorization immediately after the
   // normal equation kernels. No host rendezvous between them.
   if(solve)QueueCholeskyDevicePtrs(bufCholH.Ptr,bufCholB.Ptr,np,damping,true);
   if(hostStats8==null)hostStats8=new double[8];
   if(!readInitial)Read(bufStats8.Ptr,hostStats8,8L*8L);
   if(hostStats8[7]>0.0)throw new Exception("Invalid reflection weight");
   beforeStats=BuildStatsFrom8(hostStats8,restrObj,refinedCount,restraintRank,np+m.LsExtraParameters);
   double[] first;
   return solve&&ReadResidentStep(np,out first)?first:null;
 }

 internal double[] NormalRhs(int n){
   var b=new double[n];Read(bufCholB.Ptr,b,(long)n*8);return b;
 }
 // Project one equality at a time, ping-ponging with the pre-restraint
 // buffers. Preserve the original combined H and b for all LM retries.
 internal bool SolveRestricted(int n,double lambda,SortedDictionary<int,double> fixedSteps,out double[] step){
   BindCurrentThread();
   Ensure(ref bufCholHProj,(long)n*n*8);Ensure(ref bufCholBProj,(long)n*8);
   ulong h=bufCholH.Ptr,b=bufCholB.Ptr;
   int left=fixedSteps.Count;
   if(left>1){Ensure(ref bufH,(long)n*n*8);Ensure(ref bufRhs,(long)n*8);}
   foreach(var kv in fixedSteps){
    bool lastBuffer=(left--%2)==1;
    ulong destH=lastBuffer?bufCholHProj.Ptr:bufH.Ptr,destB=lastBuffer?bufCholBProj.Ptr:bufRhs.Ptr;
    ArgI(0,n);ArgI(1,kv.Key);ArgD(2,lambda);ArgD(3,kv.Value);
    ArgP(4,h);ArgP(5,b);ArgP(6,destH);ArgP(7,destB);
    Check(cuLaunchKernel(fnProjectExti,(uint)Math.Min(512,(n*n+255)/256),1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
    h=destH;b=destB;
   }
   return SolveResident(n,lambda,out step,true);
 }
 public void ProjectExtiResident(int n,int extIdx,double damping,double fixedExtStep){
   BindCurrentThread();
   long hb=(long)n*n*8L,vb=(long)n*8L;
   Ensure(ref bufCholHProj,hb);Ensure(ref bufCholBProj,vb);
   uint blks=(uint)Math.Min(512,(n*n+255)/256);
   ArgI(0,n);ArgI(1,extIdx);ArgD(2,damping);ArgD(3,fixedExtStep);
   ArgP(4,bufCholH.Ptr);ArgP(5,bufCholB.Ptr);ArgP(6,bufCholHProj.Ptr);ArgP(7,bufCholBProj.Ptr);
   Check(cuLaunchKernel(fnProjectExti,blks,1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
 }

 public bool SolveResident(int n,double damping,out double[] delta,bool useProjected=false){
   BindCurrentThread();
   ulong hPtr=useProjected?bufCholHProj.Ptr:bufCholH.Ptr;
   ulong bPtr=useProjected?bufCholBProj.Ptr:bufCholB.Ptr;
   QueueCholeskyDevicePtrs(hPtr,bPtr,n,damping,true);
   return ReadResidentStep(n,out delta);
 }
 bool ReadResidentStep(int n,out double[] delta){
   if(hostSolveOut==null||hostSolveOut.Length<n+1)hostSolveOut=new double[n+1];
   Read(bufCholDelta.Ptr,hostSolveOut,(long)(n+1)*8L);
   if(hostSolveOut[n]!=0.0){delta=null;return false;}
   delta=new double[n];
   Array.Copy(hostSolveOut,0,delta,0,n);
   return true;
 }

 public void EvaluateTrialStatsResident(Model m,int refinedCount,int restraintRank,out Stats afterStats,out bool validIntensities,double[] prepared=null){
StageWatch.Count("trials");
   BindCurrentThread();
   double[] packedAtoms;DependencyMap unusedDeps;
   LaunchStructureFactorsDevice(m,false,true,false,out packedAtoms,out unusedDeps,prepared,true);
   LaunchWeightsAndStats(m,1);
long prof_trial_restr=StageWatch.Now();
   double restrObj=m.AccumulateRestraintNormal(packedAtoms,null,null,null);
StageWatch.ParallelCost("trial_restr",prof_trial_restr);
   if(hostStats8==null)hostStats8=new double[8];
   Read(bufStats8.Ptr,hostStats8,8L*8L);
   validIntensities=(hostStats8[7]==0.0);
   afterStats=BuildStatsFrom8(hostStats8,restrObj,refinedCount,restraintRank,m.Parameters.Count+m.LsExtraParameters);
 }

 public Eval EvaluateNormal(Model m,out double[] weights,out double[] matrix,out double[] rhs,bool populateHostJacobian=false){
   double unusedRestr;
   return EvaluateNormal(m,out weights,out matrix,out rhs,out unusedRestr,populateHostJacobian);
 }
 public Eval EvaluateNormal(Model m,out double[] weights,out double[] matrix,out double[] rhs,out double restraintObjective,bool populateHostJacobian,bool reuseHostMatrix=false){
   double[] packedAtoms;DependencyMap deps;
   int nr=m.Reflections.Count,np=m.Parameters.Count;
   long hb=(long)np*np*8L,rb=(long)np*8L;
   int rChunk;
   Eval eval;
   if(m.SwatRequested){
     // A row multiplier m changes J into m*J, so use W*m^2 and W*m*res.
     // Only the two new derivative columns need transferring to the GPU.
     if(NeedsWindowedNormal(m,nr,np,out rChunk))throw new Exception("SWAT requires a non-windowed device Jacobian");
     eval=RunCore(m,true,true,populateHostJacobian,out packedAtoms,out deps);
     var factors=new double[nr];var columns=new double[2*nr];
     m.Swat(eval,factors,columns);weights=Calculation.Weights(m,eval);
     var ww=new double[nr];var wr=new double[nr];
     for(int r=0;r<nr;r++){double wm=weights[r]*factors[r];ww[r]=wm*factors[r];wr[r]=wm*(m.Reflections[r].Observed-eval.Intensity[r]);}
     CopyTo(bufJacCol.Ptr+(ulong)m.SwatIndex*(ulong)nr*8UL,columns,16L*nr);
     CopyTo(Ensure(ref bufWeights,nr*8L),ww,nr*8L);CopyTo(Ensure(ref bufWeightedRes,nr*8L),wr,nr*8L);
     LaunchOzakiNormalAndRhs(nr,np);
   }else if(!populateHostJacobian&&NeedsWindowedNormal(m,nr,np,out rChunk)){
     eval=RunCore(m,false,true,false,out packedAtoms,out deps);
     weights=Calculation.Weights(m,eval);
     if(hostWeightedRes==null||hostWeightedRes.Length<nr)hostWeightedRes=new double[nr];
     for(int r=0;r<nr;r++)hostWeightedRes[r]=weights[r]*(m.Reflections[r].Observed-eval.Intensity[r]);
     CopyTo(Ensure(ref bufWeights,(long)nr*8L),weights,(long)nr*8L);
     CopyTo(Ensure(ref bufWeightedRes,(long)nr*8L),hostWeightedRes,(long)nr*8L);
     bool fuseFinalize=!m.UseMultiTwinPath&&m.FlackIndex<0;
     LaunchWindowedDerivativesAndNormal(m,rChunk,fuseFinalize,out deps);
   }else{
     eval=RunCore(m,true,true,populateHostJacobian,out packedAtoms,out deps);
     weights=Calculation.Weights(m,eval);
     if(hostWeightedRes==null||hostWeightedRes.Length<nr)hostWeightedRes=new double[nr];
     for(int r=0;r<nr;r++)hostWeightedRes[r]=weights[r]*(m.Reflections[r].Observed-eval.Intensity[r]);
     CopyTo(Ensure(ref bufWeights,(long)nr*8L),weights,(long)nr*8L);
     CopyTo(Ensure(ref bufWeightedRes,(long)nr*8L),hostWeightedRes,(long)nr*8L);
     LaunchOzakiNormalAndRhs(nr,np);
   }
   if(reuseHostMatrix){
     if(reusableMatrix==null||reusableMatrix.Length!=np*np)reusableMatrix=new double[np*np];
     if(reusableRhs==null||reusableRhs.Length!=np)reusableRhs=new double[np];
     matrix=reusableMatrix;rhs=reusableRhs;
   }else{
     matrix=new double[np*np];rhs=new double[np];
   }
   Read(bufH.Ptr,matrix,hb);
   Read(bufRhs.Ptr,rhs,rb);
   m.InitializeCycleWeight(eval,weights);
   restraintObjective=Calculation.RestraintTerms(m,packedAtoms,deps,matrix,rhs);
   return eval;
 }

 internal void EvaluateWindowedNormalForTest(Model m,int forcedChunk,bool allowFused,out double[] matrix,out double[] rhs){
   BindCurrentThread();
   int nr=m.Reflections.Count,np=m.Parameters.Count;
   ModelLimits.DeviceEvaluation(nr,np,true);
   if(m.UseMultiTwinPath&&m.SubReflections!=null)ModelLimits.SubReflections(m.SubReflections.Length,np);
   double[] packedAtoms;DependencyMap unusedDeps,deps;
   LaunchStructureFactorsDevice(m,false,true,false,out packedAtoms,out unusedDeps);
   LaunchWeightsAndStats(m,0);
   bool fuseFinalize=allowFused&&!m.UseMultiTwinPath&&m.FlackIndex<0;
   LaunchWindowedDerivativesAndNormal(m,Math.Max(32,forcedChunk),fuseFinalize,out deps);
   long hb=(long)np*np*8L,rb=(long)np*8L;
   matrix=new double[np*np];rhs=new double[np];
   Read(bufH.Ptr,matrix,hb);
   Read(bufRhs.Ptr,rhs,rb);
   Calculation.RestraintTerms(m,packedAtoms,deps,matrix,rhs);
 }

 void QueueCholeskyDevicePtrs(ulong hPtr,ulong bPtr,int n,double damping,bool doSolve){
if(doSolve)StageWatch.Count("solves");
   long hb=(long)n*n*8L,vb=(long)n*8L;
   Ensure(ref bufCholA,hb);Ensure(ref bufCholD,vb);Ensure(ref bufCholStatus,8L);
   Ensure(ref bufCholDelta,(long)(n+1)*8L);
   if(coopBlocks>0&&n<960){
     Ensure(ref bufCholWorkY,(long)n*2L*8L);
     int tb0=(n+63)/64;
     int maxTiles=Math.Max(8,tb0*(tb0+1)/2);
     uint useCoop=(uint)Math.Min(coopBlocks,maxTiles);
     ArgI(0,n);ArgD(1,damping);ArgP(2,hPtr);ArgP(3,bufCholA.Ptr);ArgP(4,bufCholD.Ptr);
     ArgP(5,bPtr);ArgP(6,bufCholWorkY.Ptr);ArgP(7,bufCholDelta.Ptr);ArgP(8,bufCholStatus.Ptr);ArgP(9,bufCoopSync.Ptr);ArgI(10,doSolve?1:0);
StageWatch.G(doSolve?"chol":"chol_cov");
     Check(cuLaunchCooperativeKernel(fnCholCoop,useCoop,1,1,256,1,1,0,IntPtr.Zero,paramBuf));
StageWatch.H();
     return;
   }
   uint prepBlocks=(uint)Math.Min(1024,((long)n*n+255)/256);
   ArgI(0,n);ArgD(1,damping);ArgP(2,hPtr);ArgP(3,bufCholA.Ptr);ArgP(4,bufCholD.Ptr);ArgP(5,bufCholStatus.Ptr);
StageWatch.G(doSolve?"chol":"chol_cov");
   Check(cuLaunchKernel(fnCholPrep,prepBlocks,1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
   if(n>=512){
     for(int k0=0;k0<n;k0+=256){
       int jb=Math.Min(256,n-k0);
       if(coopPanelBlocks>0){
         uint usePanelCoop=(uint)Math.Min(coopPanelBlocks,Math.Max(4,(n-k0+31)/32));
         ArgI(0,n);ArgI(1,k0);ArgI(2,jb);ArgP(3,bufCholA.Ptr);ArgP(4,bufCholStatus.Ptr);ArgP(5,bufCoopSync.Ptr);
         Check(cuLaunchCooperativeKernel(fnCholPanel256Coop,usePanelCoop,1,1,256,1,1,0,IntPtr.Zero,paramBuf));
       }else{
         for(int sub=0;sub<jb;sub+=64){
           int sb=Math.Min(64,jb-sub);
           int sk0=k0+sub;
           ArgI(0,n);ArgI(1,sk0);ArgI(2,sb);ArgP(3,bufCholA.Ptr);ArgP(4,bufCholStatus.Ptr);
           Check(cuLaunchKernel(fnCholPanel64,1,1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
           int remAll=n-(sk0+sb);
           if(remAll>0){
             ArgI(0,n);ArgI(1,sk0);ArgI(2,sb);ArgP(3,bufCholA.Ptr);ArgP(4,bufCholStatus.Ptr);
             Check(cuLaunchKernel(fnCholTrsm64,(uint)((remAll+63)/64),1,1,64,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
             int remPanel=jb-(sub+sb);
             if(remPanel>0){
               uint colTiles=(uint)((remPanel+31)/32);
               uint rowTiles=(uint)((remAll+31)/32);
               ArgI(0,n);ArgI(1,sk0);ArgI(2,sb);ArgI(3,k0+jb);ArgP(4,bufCholA.Ptr);ArgP(5,bufCholStatus.Ptr);
               Check(cuLaunchKernel(fnCholStrip64,colTiles,rowTiles,1,16,16,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
             }
           }
         }
       }
       int rem=n-(k0+jb);
       if(rem>0){
         int kTiles=(jb+31)/32;
         Ensure(ref bufCholScale,(long)rem*8L);
         Ensure(ref bufCholOzakiS8,(long)kTiles*7L*(long)rem*32L);
         ArgI(0,rem);ArgI(1,jb);ArgI(2,kTiles);ArgI(3,n);ArgI(4,k0+jb);ArgI(5,k0);ArgI(6,0);
         ArgP(7,bufCholA.Ptr);ArgP(8,bufCholScale.Ptr);ArgP(9,bufCholOzakiS8.Ptr);ArgP(10,bufCholStatus.Ptr);
         Check(cuLaunchKernel(fnPrepOzakiSub,(uint)rem,1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
         int tb=(rem+63)/64;
         uint triBlocks=(uint)(tb*(tb+1)/2);
         ArgI(0,kTiles);ArgI(1,rem);ArgI(2,n);ArgI(3,k0+jb);ArgD(4,-1.0);
         ArgP(5,bufCholOzakiS8.Ptr);ArgP(6,bufCholScale.Ptr);ArgP(7,bufCholA.Ptr);ArgP(8,bufCholStatus.Ptr);
         Check(cuLaunchKernel(fnDsyrkOzakiAcc,triBlocks,1,1,256,1,1,57344,IntPtr.Zero,paramBuf,IntPtr.Zero));
       }
     }
   }else{
     for(int k0=0;k0<n;k0+=32){
       int jb=Math.Min(32,n-k0);
       ArgI(0,n);ArgI(1,k0);ArgI(2,jb);ArgP(3,bufCholA.Ptr);ArgP(4,bufCholStatus.Ptr);
       Check(cuLaunchKernel(fnCholPanel,1,1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
       int rem=n-(k0+jb);
       if(rem>0){
         uint trsmBlocks=(uint)((rem+31)/32);
         ArgI(0,n);ArgI(1,k0);ArgI(2,jb);ArgP(3,bufCholA.Ptr);ArgP(4,bufCholStatus.Ptr);
         Check(cuLaunchKernel(fnCholTrsm,trsmBlocks,1,1,32,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
         int tb=(rem+31)/32;
         uint triBlocks=(uint)(tb*(tb+1)/2);
         ArgI(0,n);ArgI(1,k0);ArgI(2,jb);ArgP(3,bufCholA.Ptr);ArgP(4,bufCholStatus.Ptr);
         Check(cuLaunchKernel(fnCholTrailing,triBlocks,1,1,16,16,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
       }
     }
   }
StageWatch.H();
   if(doSolve){
     Ensure(ref bufCholWorkY,(long)n*2L*8L);
     if(coopSolveBlocks>0&&n>=512){
       uint useCoop=(uint)Math.Min(coopSolveBlocks,Math.Max(4,(n+127)/128));
       ArgI(0,n);ArgP(1,bufCholA.Ptr);ArgP(2,bufCholD.Ptr);ArgP(3,bPtr);ArgP(4,bufCholWorkY.Ptr);
       ArgP(5,bufCholDelta.Ptr);ArgP(6,bufCholStatus.Ptr);ArgP(7,bufCoopSync.Ptr);
StageWatch.G("backsolve");
       Check(cuLaunchCooperativeKernel(fnCholSolveVecCoop,useCoop,1,1,256,1,1,0,IntPtr.Zero,paramBuf));
StageWatch.H();
     }else{
       ArgI(0,n);ArgP(1,bufCholA.Ptr);ArgP(2,bufCholD.Ptr);ArgP(3,bPtr);ArgP(4,bufCholWorkY.Ptr);ArgP(5,bufCholDelta.Ptr);ArgP(6,bufCholStatus.Ptr);
StageWatch.G("backsolve");
       Check(cuLaunchKernel(fnCholSolveVec,1,1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
StageWatch.H();
     }
   }
 }

 void QueueCholeskyOnGpu(double[] h,int n,double damping,bool uploadH,bool doSolve){
   BindCurrentThread();
   long hb=(long)n*n*8L,vb=(long)n*8L;
   Ensure(ref bufCholH,hb);Ensure(ref bufCholB,vb);
   if(uploadH)CopyTo(bufCholH.Ptr,h,hb);
   QueueCholeskyDevicePtrs(bufCholH.Ptr,bufCholB.Ptr,n,damping,doSolve);
 }

 bool FactorOnGpu(double[] h,int n,double damping,bool uploadH){
   QueueCholeskyOnGpu(h,n,damping,uploadH,false);
   var status=new int[1];
   Read(bufCholStatus.Ptr,status,4L);
   return status[0]==0;
 }

 public bool Solve(double[] h,double[] b,int n,double damping,out double[] delta,bool reuseUploadedH=false){
   if(n<96)return Calculation.Solve(h,b,n,damping,out delta);
   BindCurrentThread();
   long vb=(long)n*8L,outBytes=(long)(n+1)*8L;
   Ensure(ref bufCholB,vb);
   if(!reuseUploadedH){
     long hb=(long)n*n*8L;
     CopyTo(Ensure(ref bufCholH,hb),h,hb);
     CopyTo(bufCholB.Ptr,b,vb);
   }
   QueueCholeskyOnGpu(h,n,damping,false,true);
   if(hostSolveOut==null||hostSolveOut.Length<n+1)hostSolveOut=new double[n+1];
   Read(bufCholDelta.Ptr,hostSolveOut,outBytes);
   if(hostSolveOut[n]!=0.0){delta=null;return false;}
   delta=new double[n];
   Array.Copy(hostSolveOut,0,delta,0,n);
   return true;
 }

 public void EvaluateFinalResident(Model m,int refinedCount,int restraintRank,out Eval finalEval,out Stats finalStats,bool populateHostJacobian=false){
   EvaluateCycleNormalResident(m,refinedCount,restraintRank,out finalStats,populateHostJacobian);
   finalEval=new Eval(m.Reflections.Count,m.Parameters.Count,populateHostJacobian);
   if(m.Reflections.Count>0)ReadEvalFromDevice(m,populateHostJacobian,true,populateHostJacobian,finalEval);
 }

 double[] ComputeCovarianceFromFactoredOnGpu(int n,double variance){
   long hb=(long)n*n*8L;
   Ensure(ref bufCovWork,hb);Ensure(ref bufCovOut,hb);
StageWatch.G("inverse");
   if(n<256){
     ArgI(0,n);ArgD(1,variance);ArgP(2,bufCholA.Ptr);ArgP(3,bufCholD.Ptr);ArgP(4,bufCovWork.Ptr);ArgP(5,bufCovOut.Ptr);ArgP(6,bufCholStatus.Ptr);
     Check(cuLaunchKernel(fnCovCols,(uint)((n+7)/8),1,1,8,16,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
   }else{
     Check(cuMemsetD8_v2(bufCovWork.Ptr,0,(UIntPtr)(ulong)hb));
     ArgI(0,n);ArgP(1,bufCholA.Ptr);ArgP(2,bufCovWork.Ptr);ArgP(3,bufCholStatus.Ptr);
     Check(cuLaunchKernel(fnTriInvDiag32,(uint)((n+31)/32),1,1,32,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
     for(int step=32;step<n;step*=2){
       int numPairs=(n-step+2*step-1)/(2*step);
       uint tiles=(uint)((step+31)/32);
       ArgI(0,n);ArgI(1,step);ArgI(2,0);ArgP(3,bufCholA.Ptr);ArgP(4,bufCovWork.Ptr);ArgP(5,bufCovOut.Ptr);ArgP(6,bufCholStatus.Ptr);
       Check(cuLaunchKernel(fnTriInvGemm32,tiles,tiles,(uint)numPairs,16,16,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
       ArgI(0,n);ArgI(1,step);ArgI(2,1);ArgP(3,bufCholA.Ptr);ArgP(4,bufCovWork.Ptr);ArgP(5,bufCovOut.Ptr);ArgP(6,bufCholStatus.Ptr);
       Check(cuLaunchKernel(fnTriInvGemm32,tiles,tiles,(uint)numPairs,16,16,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
     }
     Check(cuMemsetD8_v2(bufCovOut.Ptr,0,(UIntPtr)(ulong)hb));
     for(int c0=0;c0<n;c0+=512){
       int jb=Math.Min(512,n-c0);
       int activeRows=Math.Min(n,c0+jb);
       int kTiles=(jb+31)/32;
       Ensure(ref bufCholScale,(long)activeRows*8L);
       Ensure(ref bufCholOzakiS8,(long)kTiles*7L*(long)activeRows*32L);
       ArgI(0,activeRows);ArgI(1,jb);ArgI(2,kTiles);ArgI(3,n);ArgI(4,0);ArgI(5,c0);ArgI(6,1);
       ArgP(7,bufCovWork.Ptr);ArgP(8,bufCholScale.Ptr);ArgP(9,bufCholOzakiS8.Ptr);ArgP(10,bufCholStatus.Ptr);
       Check(cuLaunchKernel(fnPrepOzakiSub,(uint)activeRows,1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
       int tb=(activeRows+63)/64;
       uint triBlocks=(uint)(tb*(tb+1)/2);
       ArgI(0,kTiles);ArgI(1,activeRows);ArgI(2,n);ArgI(3,0);ArgD(4,1.0);
       ArgP(5,bufCholOzakiS8.Ptr);ArgP(6,bufCholScale.Ptr);ArgP(7,bufCovOut.Ptr);ArgP(8,bufCholStatus.Ptr);
       Check(cuLaunchKernel(fnDsyrkOzakiAcc,triBlocks,1,1,256,1,1,57344,IntPtr.Zero,paramBuf,IntPtr.Zero));
     }
     uint scBlocks=(uint)Math.Min(1024,((long)n*n+255)/256);
     ArgI(0,n);ArgD(1,variance);ArgP(2,bufCholD.Ptr);ArgP(3,bufCovOut.Ptr);ArgP(4,bufCholStatus.Ptr);
     Check(cuLaunchKernel(fnScaleCov,scBlocks,1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
   }
StageWatch.H();
   var cov=new double[n*n];
long prof_covread=StageWatch.Now();
   Read(bufCovOut.Ptr,cov,hb);
StageWatch.ParallelCost("covread",prof_covread);
   return cov;
 }

 public double[] ParameterCovarianceResident(int n,double variance){
   BindCurrentThread();
   ModelLimits.Parameters(n,"Parameter covariance");
   if(variance<0||double.IsNaN(variance)||double.IsInfinity(variance))throw new Exception("Invalid covariance variance scale");
long prof_covfactor=StageWatch.Now();
   if(!FactorOnGpu(null,n,0.0,false))return null;
StageWatch.ParallelCost("covfactor",prof_covfactor);
   return ComputeCovarianceFromFactoredOnGpu(n,variance);
 }

 public double[] ParameterCovariance(Model m,double[] h,double variance){
   int n=m.Parameters.Count;
   ModelLimits.Parameters(n,"Parameter covariance");
   if(h.Length!=(long)n*n)throw new Exception("Normal-matrix dimensions do not match independent parameters");
   if(variance<0||double.IsNaN(variance)||double.IsInfinity(variance))throw new Exception("Invalid covariance variance scale");
   if(n<96)return Calculation.ParameterCovariance(m,h,variance);
   if(!FactorOnGpu(h,n,0.0,true))return null;
   return ComputeCovarianceFromFactoredOnGpu(n,variance);
 }

 void UploadMapCoeffs(FourierMap map){
   int nc=map.CoefficientCount;
   if(nc==0)return;
   if(!object.ReferenceEquals(map,cachedPeakCoeffsMap)){
     double[] packed=map.PackedGpuCoeffs;
     if(packed==null||packed.Length!=nc*5){
       packed=new double[nc*5];
       for(int i=0;i<nc;i++){double[] c=map.Coefficients[i];int o=i*5;packed[o]=c[0];packed[o+1]=c[1];packed[o+2]=c[2];packed[o+3]=c[3];packed[o+4]=c[4];}
     }
     CopyTo(Ensure(ref bufPeakCoeffs,(long)packed.Length*8L),packed,(long)packed.Length*8L);
     cachedPeakCoeffsMap=map;
   }
 }

 void RunFftAxesOnDevice(FourierMap map,double invVol){
   int nx=map.Nx,ny=map.Ny,nz=map.Nz,total=nx*ny*nz,nc=map.CoefficientCount;
   long bytes=(long)total*8L;
   Ensure(ref bufFftRe,bytes);Ensure(ref bufFftIm,bytes);
   Check(cuMemsetD8_v2(bufFftRe.Ptr,0,(UIntPtr)(ulong)bytes));
   Check(cuMemsetD8_v2(bufFftIm.Ptr,0,(UIntPtr)(ulong)bytes));
   if(nc==0)return;
   UploadMapCoeffs(map);
   ArgI(0,nc);ArgI(1,nx);ArgI(2,ny);ArgI(3,nz);
   ArgP(4,bufPeakCoeffs.Ptr);ArgP(5,bufFftRe.Ptr);ArgP(6,bufFftIm.Ptr);
   Check(cuLaunchKernel(fnScatterFft,(uint)((nc+127)/128),1,1,128,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
   for(int axis=0;axis<3;axis++){
     int n=axis==0?nx:(axis==1?ny:nz);
     uint lines=(uint)(total/n);
     // Batch only strided lines; never cross an X row boundary.
     int logBatch=axis==0?0:(n<=128&&nx%8==0?3:(n<=256&&nx%4==0?2:0));
     uint threads=(uint)Math.Min(256,Math.Max(32,(n<<logBatch)/2));
     uint scratch=(uint)(8*n*(1+(2<<logBatch)));
     ArgI(0,nx);ArgI(1,ny);ArgI(2,nz);ArgI(3,axis);ArgD(4,invVol);
     ArgP(5,bufFftRe.Ptr);ArgP(6,bufFftIm.Ptr);
     ArgI(7,logBatch);
     Check(cuLaunchKernel(fnFftAxis,lines>>logBatch,1,1,threads,1,1,scratch,IntPtr.Zero,paramBuf,IntPtr.Zero));
   }
 }

 public double[] ComputeDensityFft(FourierMap map,double invVol){
   BindCurrentThread();
   int total=map.Nx*map.Ny*map.Nz;
   var re=new double[total];
   if(map.CoefficientCount==0)return re;
   RunFftAxesOnDevice(map,invVol);
   Read(bufFftRe.Ptr,re,(long)total*8L);
   return re;
 }

 public double[] ReadLastFftDoubles(int total){
   BindCurrentThread();
   var re=new double[total];
   Read(bufFftRe.Ptr,re,(long)total*8L);
   return re;
 }

 public void ComputeDensityFftFast(
   FourierMap map,double invVol,bool extractPeaks,
   out float[] densityFloats,out double gridMin,out int minIdx,out double gridMax,out int maxIdx,out double rms,out List<DensityPeak> peakCandidates,
   bool skipFloatRead=false)
 {
   BindCurrentThread();
   int nx=map.Nx,ny=map.Ny,nz=map.Nz,total=nx*ny*nz;
   densityFloats=skipFloatRead?null:new float[total];
   peakCandidates=new List<DensityPeak>();
   if(map.CoefficientCount==0){
     if(densityFloats==null&&!skipFloatRead)densityFloats=new float[total];
     gridMin=0;minIdx=0;gridMax=0;maxIdx=0;rms=0;return;
   }
   RunFftAxesOnDevice(map,invVol);
   ulong floatPtr=0UL;
   if(!skipFloatRead){Ensure(ref bufFftFloat,(long)total*4L);floatPtr=bufFftFloat.Ptr;}
   int statBlks=Math.Min(256,Math.Max(1,(total+255)/256));
   Ensure(ref bufMapBlkSq,(long)statBlks*8L);
   Ensure(ref bufMapBlkMax,(long)statBlks*8L);
   Ensure(ref bufMapBlkMaxI,(long)statBlks*4L);
   Ensure(ref bufMapBlkMin,(long)statBlks*8L);
   Ensure(ref bufMapBlkMinI,(long)statBlks*4L);
   ArgI(0,total);ArgP(1,bufFftRe.Ptr);ArgP(2,floatPtr);
   ArgP(3,bufMapBlkSq.Ptr);ArgP(4,bufMapBlkMax.Ptr);ArgP(5,bufMapBlkMaxI.Ptr);
   ArgP(6,bufMapBlkMin.Ptr);ArgP(7,bufMapBlkMinI.Ptr);
   Check(cuLaunchKernel(fnMapStatsCast,(uint)statBlks,1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));

   const int maxCand=65536;
   if(extractPeaks){
     Ensure(ref bufMapCandCnt,4L);
     Ensure(ref bufMapCandOut,(long)maxCand*4L*8L);
     Check(cuMemsetD8_v2(bufMapCandCnt.Ptr,0,(UIntPtr)4UL));
     uint pkBlks=(uint)Math.Min(1024,Math.Max(1,(total+255)/256));
     ArgI(0,nx);ArgI(1,ny);ArgI(2,nz);ArgI(3,maxCand);
     ArgP(4,bufFftRe.Ptr);ArgP(5,bufMapCandCnt.Ptr);ArgP(6,bufMapCandOut.Ptr);
     Check(cuLaunchKernel(fnMapPeaks26,pkBlks,1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
   }

   var hSq=new double[statBlks];var hMax=new double[statBlks];var hMin=new double[statBlks];
   var hMaxI=new int[statBlks];var hMinI=new int[statBlks];
   Read(bufMapBlkSq.Ptr,hSq,(long)statBlks*8L);
   Read(bufMapBlkMax.Ptr,hMax,(long)statBlks*8L);
   Read(bufMapBlkMaxI.Ptr,hMaxI,(long)statBlks*4L);
   Read(bufMapBlkMin.Ptr,hMin,(long)statBlks*8L);
   Read(bufMapBlkMinI.Ptr,hMinI,(long)statBlks*4L);
   double sq=0.0;gridMax=double.NegativeInfinity;gridMin=double.PositiveInfinity;maxIdx=0;minIdx=0;
   for(int b=0;b<statBlks;b++){
     sq+=hSq[b];
     if(hMax[b]>gridMax||(hMax[b]==gridMax&&hMaxI[b]<maxIdx)){gridMax=hMax[b];maxIdx=hMaxI[b];}
     if(hMin[b]<gridMin||(hMin[b]==gridMin&&hMinI[b]<minIdx)){gridMin=hMin[b];minIdx=hMinI[b];}
   }
   rms=Math.Sqrt(sq/total);

   if(extractPeaks){
     var hCnt=new int[1];
     Read(bufMapCandCnt.Ptr,hCnt,4L);
     int cnt=hCnt[0];
     if(cnt>maxCand){
       // CUDA appends in execution order. A truncated append buffer could
       // omit the strongest extrema. Rescan the full FP64 grid, without
       // launching another transform or allocating a larger device buffer.
       peakCandidates=map.GridExtrema(ReadLastFftDoubles(total));
     }else if(cnt>0){
       var raw=new double[cnt*4];
       Read(bufMapCandOut.Ptr,raw,(long)cnt*4L*8L);
       peakCandidates.Capacity=cnt;
       for(int i=0;i<cnt;i++){
         int o=i*4;
         peakCandidates.Add(new DensityPeak{X=raw[o],Y=raw[o+1],Z=raw[o+2],Height=raw[o+3]});
       }
     }
   }
   if(!skipFloatRead)Read(bufFftFloat.Ptr,densityFloats,(long)total*4L);
 }

 public DensityPeak[] RefinePeaks(FourierMap map,IList<DensityPeak> starts){
   BindCurrentThread();
   int numPeaks=starts.Count,nc=map.CoefficientCount;
   var output=new DensityPeak[numPeaks];
   if(numPeaks==0)return output;
   if(nc==0){for(int i=0;i<numPeaks;i++)output[i]=new DensityPeak{X=starts[i].X,Y=starts[i].Y,Z=starts[i].Z,Height=0};return output;}
   UploadMapCoeffs(map);
   var packedStarts=new double[numPeaks*3];
   for(int i=0;i<numPeaks;i++){int o=i*3;packedStarts[o]=starts[i].X;packedStarts[o+1]=starts[i].Y;packedStarts[o+2]=starts[i].Z;}
   CopyTo(Ensure(ref bufPeakStarts,(long)packedStarts.Length*8L),packedStarts,(long)packedStarts.Length*8L);
   Ensure(ref bufPeakOut,(long)numPeaks*4L*8L);
   ArgI(0,numPeaks);ArgI(1,nc);ArgI(2,map.Nx);ArgI(3,map.Ny);ArgI(4,map.Nz);ArgD(5,map.Volume);
   ArgP(6,bufPeakCoeffs.Ptr);ArgP(7,bufPeakStarts.Ptr);ArgP(8,bufPeakOut.Ptr);
   Check(cuLaunchKernel(fnRefinePeaks,(uint)numPeaks,1,1,256,1,1,0,IntPtr.Zero,paramBuf,IntPtr.Zero));
   var raw=new double[numPeaks*4];
   Read(bufPeakOut.Ptr,raw,(long)raw.Length*8L);
   for(int i=0;i<numPeaks;i++){int o=i*4;output[i]=new DensityPeak{X=raw[o],Y=raw[o+1],Z=raw[o+2],Height=raw[o+3]};}
   return output;
 }

 public void Dispose(){
   if(context!=IntPtr.Zero)cuCtxSetCurrent(context);
   foreach(var item in buffers){
    if(item.Ptr!=0){cuMemFree_v2(item.Ptr);item.Ptr=0;item.Capacity=0;}
   }
   buffers.Clear();bufferBytes=0;
   if(paramBuf!=IntPtr.Zero){Marshal.FreeHGlobal(paramBuf);paramBuf=IntPtr.Zero;}
   if(module!=IntPtr.Zero){cuModuleUnload(module);module=IntPtr.Zero;}
   if(context!=IntPtr.Zero){cuCtxDestroy_v2(context);context=IntPtr.Zero;}
 }
}
}
