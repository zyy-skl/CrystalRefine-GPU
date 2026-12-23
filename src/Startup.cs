using System;
using System.Reflection;
using System.Runtime.CompilerServices;
using System.Threading;
using System.Threading.Tasks;
using System.Collections.Generic;
namespace XtalRefine {
internal static class Startup {
 // A schedule of hot, non-generic methods from startup profiles. Reflection
 // only resolves names in this assembly. No model or device calls are made.
 // It is safe to add or remove a method without regenerating the schedule.
 const string Hot=
   "Model.Read Model.MakeCovalentRadii Model.ArchivePunctuation Model.Table Model.NormalizeTableToken "+
   "Model.NormalizeArchiveToken Model.ReadSfac Model.InitializeSymmetry Model.ReadInput Model.QueueResidueInstruction "+
   "Model.Snapshot Model.Tokens Model.QualifyAtomLabel Model.ReadSelectionInstruction Model.ReadFmap Model.BuildMetric "+
   "Model.IsValidAtomLabel Model.ReadEqivTokens Model.ParseTwinInstruction SymOp.Parse Model.ParseHklfInstruction "+
   "Model.ExpandResidueInstructions Model.CoordinateHalfUnit FcfWriter.DescribeScaling Model.RebuildFlatSymmetry "+
   "AnomalousDispersion.TryLookup Model.InitializeConnectivity Model.GroupMetadataForOrder Model.PrepareTwinConfiguration "+
   "SymOp.Compose Model.ConstrainSites Model.ParseEquivalents Model.ResolveIsolatedWaters AnomalousDispersion.EnsureLoaded "+
   "Model.SiteAtInputPrecision Model.Signature Model.PreparePreParameterAfix Model.EnsureShelxBaseFlat "+
   "Model.SetOriginGauge Absorption.Symbol Model.InitializeSiteParameters Model.InitializeExactConstraints "+
   "AnomalousDispersion.CharacteristicRadiationType Model.BuildInverseSymmetryTable Model.BuildParameters "+
   "Model.ValidateHydrogens Model.ApplyAnisInstructions Model.AddRigidGroupParameters Model.ValidatePartUeq "+
   "Model.InitializeRigidFollowers Model.ValidateExactSites Model.Initial Model.AddLinearRow Gpu.Ensure Model.Neighbours "+
   "Gpu.PreboostAsync Model.InitializeHydrogens Model.ComputeLocalDirections Model.ResolveAfixReferences "+
   "Model.SiteEquations Model.ReadGeometryInstructions Model.ApplySharedMappings Model.ReadExtendedInstructions "+
   "Model.ReidealizeHydrogens Model.AddSwat Model.ApplyHydrogens Model.BuildBondGraph Model.ApplyRigidGroups "+
   "Model.AddMultiTwinBasfParameters Model.Packed Model.UeqCoefficients Model.Orthogonal Model.ApplySiteParameters "+
   "Model.NearestVector Model.ReadAdpInstructions Model.TempCelsius Model.PhysicalSiteRows "+
   "Model.ReadGeometryTableInstructions Model.CollapseSumpGauge Model.ReadReflections Model.DefaultXHLength "+
   "Model.RebaseRigidGroups Model.EnsureAtomRadiiCache Model.SelectRawReflections Model.SelectAtomsFlexible "+
   "Model.MergeSameDistances Model.IsBondFreed ReflectionMerging.Statistics Model.ResolveStaggerRefs "+
   "Model.MergeReflections Model.ParseSpanDouble Model.DistanceTokens Absorption.Calculate Model.Reference "+
   "SymOp.ApplyVector Model.AddAdp Refiner.Run Model.ParseSpanInt Model.IsPureSpanInt Model.HtabPartLabel Model.Valid "+
   "Model.BuildTwinSubReflections Model.Absent Model.EquivalentKey Model.AngleBoundS2 Model.AllDomainsAbsent "+
   "Model.FinishReflectionSelection CifReflectionStatistics.Calculate Model.ApplyMergedNegativeFloor Model.TwinIndex "+
   "Model.DistanceAccumulate ModelLimits.Reflections ModelLimits.Jacobian ModelLimits.SubReflections "+
   "Model.CheckInputGeometry Model.Dependencies Absorption.Table Model.BuildDependencyTemplate "+
   "Absorption.MassAttenuationAtEnergy Model.GetXlParameterInfos Model.AddAdpEquations Model.FreezeAdpFrame "+
   "Refiner.InspectTwinSupport Model.ExtendedRestraintEquationCount Model.ComputeRestraintRank AdpRestraint.Equations "+
   "Model.HklfCacheKey Gpu.LaunchStructureFactorsDevice Gpu.UploadStaticModel Model.AddExtendedEquations "+
   "Model.RestraintEquationsForRank Refiner.Print Refiner.FormatWghtToken CifReflectionStatistics.Canonical "+
   "Gpu.EvaluateCycleNormalCore Gpu.QueueCholeskyDevicePtrs Model.RefreshCachedNeighbours Model.AccumulateAdpNormal "+
   "Model.FoldedSymmetryPacked Model.FormatXlAtomName Gpu.RefreshReflectionTargets Gpu.LaunchEvalCol "+
   "Model.AccumulateRestraintNormal Gpu.LaunchOzakiNormalAndRhsWindow CifReflectionStatistics.IsCanonicalPoint "+
   "Gpu.LaunchWeightsAndStats Gpu.UploadDependencies Gpu.LaunchOzakiNormalAndRhsFusedWindow "+
   "Gpu.LaunchDsyrkFromOzakiBuffers Gpu.NeedsWindowedNormal Model.GetTwinDomainWeights SparseAccumulator.Add "+
   "SparseAccumulator.Extract Gpu.ZeroUntouchedJacCols Model.AccumulateExtendedNormal Refiner.SearchStep "+
   "SparseAccumulator.FlushToNormal ShiftDiagnostics.MeasureAcceptedCycle WeightFit.Fit SparseRestraintBuffer.Reset "+
   "Gpu.BuildStatsFrom8 Model.AnisoTensorBasis Gpu.ReadResidentStep Refiner.AcceptableTrial GeometryTables.Analyze "+
   "Gpu.ReadEvalFromDevice Gpu.EvaluateTrialStatsResident SparseRestraintBuffer.Pack ShiftDiagnostics.Analyze "+
   "Refiner.ConfirmRelaxation Model.SafeMove Refiner.ImproveStep Gpu.ComputeCovarianceFromFactoredOnGpu "+
   "GeometryTables.BuildGeometryNeighbours ShiftDiagnostics.FormatCycleInlineSummary Model.SetCycleWeight "+
   "LaueUncertaintyInfo.Create ReflectionReport.Create LaueUncertaintyInfo.CanonicalKey Refiner.RecordTermination "+
   "ShiftDiagnostics.DiagnoseParameterCause Calculation.ReflectionWeight Model.FillTensor GeometryTables.AddTorsionEntry "+
   "FourierMap.Compute Gpu.QueueCholeskyOnGpu AbsoluteStructure.Analyse GeometryTables.OrthogonalForCell "+
   "ShiftDiagnostics.FindTopCorrelations GeometryTables.ComputeAngleAndSu GeometryTables.InverseEdgeKey "+
   "Model.ComputePrincipalAdpValues GeometryTables.ComputeTorsionDeg ShiftDiagnostics.FormatCorrelationBlock "+
   "Gpu.ComputeDensityFftFast GeometryTables.ComposeEdgeSite Model.JacobiRotate3 GeometryTables.SiteFromSymOp "+
   "GeometryTables.IdentitySite GeometryTables.SiteFractional CellUncertainty.FromModel GeometryTables.BuildSummaries "+
   "GeometryTables.AddSiteCartesianGrad GeometryTables.ExtractCovarianceSu GeometryTables.FindAttachedHydrogens "+
   "GeometryTables.ResolveAtomRefSite GeometryTables.AddHbondEntry Gpu.RunCore OutputFiles.Write Gpu.RunFftAxesOnDevice "+
   "GeometryTables.ComputeDistanceAndSu FourierMap.NoiseWeight GeometryTables.CovalentRadius "+
   "GeometryTables.UnwrapHydrogenNearDonor Model.WriteResWithInfo Gpu.RefinePeaks Gpu.UploadMapCoeffs "+
   "Refiner.NearestAtomTag CellUncertainty.Variance FourierMap.Write Model.WriteRestraintDiagnostics SymOp.Apply "+
   "CifOutput.WithSu GeometryTables.FormatUnwrappedXyz GeometryTables.AddSiteFractionalGrad GeometryTables.MetricForCell "+
   "FourierMap.FromIndex GeometryTables.FormatSymOpWithShiftXyz FcfWriter.WriteList4 LaueUncertaintyInfo.Write "+
   "Refiner.Write FcfWriter.BuildCifFcfHeader FastFmt.AppendG15 Model.AppendDistanceDiagnostics FcfWriter.Write "+
   "Model.InstructionOperators FcfWriter.ComputeUnextinguishedScale FcfWriter.FinishCifRow CifOutput.ComputeCellF000 "+
   "ReflectionReport.Write FastFmt.AppendInt AbsoluteResult.Write CifOutput.Header Model.WrapInstructions "+
   "Model.FormatBasfInstructionLine Model.FvarLine Model.FormatTwinInstructionLine Model.WriteSumpComponents "+
   "CifOutput.Symbol Model.DecimalToken Model.FormatAfixRecord FourierMap.WriteFcf Model.FormatHklfInstructionLine "+
   "CifOutput.SanitizeBlockName CifOutput.Write FcfWriter.MultiplierText ReflectionReport.AppendRankedRow "+
   "CifOutput.ComputeMoietyFormula CifOutput.Neighbours FastFmt.AppendObs Model.ReflectionSelectionSummary "+
   "CifOutput.Statistics CifOutput.FormulaDetails CifOutput.Quote CifOutput.Ascii CifOutput.Record CifOutput.Atoms "+
   "CifOutput.Volume CifOutput.WrappedText CifOutput.Geometry CifOutput.FormatSpeciesFormula "+
   "CifOutput.TwinRefinementSummary CifOutput.CollectionStatistics CifOutput.SolventMaskMetadata "+
   "Model.HasPositionalRestraint CifOutput.SparseUncertainty CifOutput.UeqSu Model.ExactConstraintDescription Gpu.Dispose "+
   "CifOutput.Row CifOutput.InverseBondKey CifOutput.WriteShelxArchiveBlock CifOutput.FormatEmbeddedRes "+
   "CifOutput.MetricFor Model.ValidateSources InputLease.Dispose "+
   "Model.DecodeHklPart Model.ReadHklParts Model.ComputeFastComponentRank Model.RiguTerms "+
   "Model.HasSampleBijvoetContrast Model.SelectAtomReferencesFlexible Model.AddRigidGroupDependencies "+
   "Model.ResetCycleWeights Model.Swat Model.MapToShelxCanonical Model.MixedSimuTerms Model.WriteAdpReference "+
   "AbsoluteStructure.Parsons AbsoluteStructure.Hooft AbsoluteStructure.Pair AbsoluteStructure.PostFlack "+
   "Refiner.RecoverTrial Refiner.SecantProposal Gpu.LaunchWindowedDerivativesAndNormal "+
   "FcfWriter.WritePhasedLaueMergedList CifOutput.CleanHklForArchive";
 const string CpuHot=
   " Calculation.CpuSingle Calculation.CpuMultiTwin Calculation.Cpu Calculation.Normal Calculation.Solve "+
   "Calculation.Statistics Calculation.FactorCholesky Calculation.ParameterCovariance "+
   "FourierMap.Transform3 FourierMap.Fft FourierMap.Refine";
 const BindingFlags Methods=BindingFlags.Public|BindingFlags.NonPublic|BindingFlags.DeclaredOnly|BindingFlags.Static|BindingFlags.Instance;
 static void Compile(MethodBase method){
  if(method==null)return;
  try{RuntimeHelpers.PrepareMethod(method.MethodHandle);}
  catch(NotSupportedException){}catch(ArgumentException){}
 }
 // Start while the CLI is still setting up console encodings and parsing
 // options. These are scheduling hints only; validation and CUDA startup
 // remain in ExecuteJob. Never precompile the one-shot path for a worker.
 internal static void PrepareForCommandLine(string[] args){
  if(args.Length==0||(args[0]!="--worker"&&args[0].StartsWith("--",StringComparison.Ordinal))||Array.IndexOf(args,"--help")>=0)return;
  int n=Environment.ProcessorCount;
  if(n<6)return;
  bool map=Array.IndexOf(args,"--no-map")<0,gpu=true;
  for(int i=1;i+1<args.Length;i++)
   if(args[i]=="--backend")gpu=!String.Equals(args[i+1],"cpu",StringComparison.OrdinalIgnoreCase);
  Task.Run(()=>{
   // This large overload is needed before the rest of the schedule has
   // been resolved. It is safe for the foreground to win the JIT race.
   Task.Run(()=>Compile(typeof(Model).GetMethod("Read",new[]{typeof(string),typeof(string),typeof(int),typeof(bool),typeof(string),typeof(bool)})));
   if(gpu)Task.Run(()=>Compile(typeof(Gpu).GetConstructor(Type.EmptyTypes)));
   var types=new Dictionary<string,Dictionary<string,List<MethodInfo>>>();
   var todo=new List<MethodInfo>();
   foreach(string word in (gpu?Hot:Hot+CpuHot).Split(' ')){
    int dot=word.IndexOf('.');
    string typeName=word.Substring(0,dot),name=word.Substring(dot+1);
    if((!map&&typeName=="FourierMap")||(!gpu&&typeName=="Gpu"))continue;
    Dictionary<string,List<MethodInfo>> group;
    List<MethodInfo> methods;
    if(!types.TryGetValue(typeName,out group)){
     types[typeName]=group=new Dictionary<string,List<MethodInfo>>();
     var type=typeof(Startup).Assembly.GetType("XtalRefine."+typeName,false);
     if(type==null)continue;
     IndexMethods(type,group);
     // Preparing the caller does not JIT the body of a Parallel.For
     // or Task.Run callback. Match compiler-generated closures by the
     // enclosing method's name, independent of the generated suffix.
     foreach(var nested in type.GetNestedTypes(BindingFlags.NonPublic))
      if(nested.Name.StartsWith("<>",StringComparison.Ordinal))IndexMethods(nested,group);
    }
    if(group.TryGetValue(name,out methods))foreach(var method in methods)
     if(word!="Model.Read"||method.Name!="Read")todo.Add(method);
   }
   int pos=-1;
   Action compile=()=>{
    int i;
    while((i=Interlocked.Increment(ref pos))<todo.Count)Compile(todo[i]);
   };
   for(int k=1;k<Math.Min(9,n-3);k++)Task.Run(compile);
   compile();
  });
 }
 static void IndexMethods(Type type,Dictionary<string,List<MethodInfo>> group){
  foreach(var m in type.GetMethods(Methods)){
   if(m.IsSpecialName||m.ContainsGenericParameters||m.IsAbstract||(m.Attributes&MethodAttributes.PinvokeImpl)!=0)continue;
   string name=m.Name;
   int end=name.IndexOf(">b__",StringComparison.Ordinal);
   if(end>1&&name[0]=='<')name=name.Substring(1,end-1);
   List<MethodInfo> methods;
   if(!group.TryGetValue(name,out methods))group[name]=methods=new List<MethodInfo>();
   methods.Add(m);
  }
 }
}
}
