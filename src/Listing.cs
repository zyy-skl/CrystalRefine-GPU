using System;
using System.Text;
using System.Collections.Generic;

namespace XtalRefine {
public sealed partial class Refiner {
 readonly StringBuilder projectionLog=new StringBuilder();

 // Keep the live cycle stream available while solving. Only the final normal
 // matrix is inverted. Earlier ratios are retrospective, with explicit labels.
 void PrintCycle(CycleShiftRecord rec,Stats after,string inline,string extra){
  rec.ListStart=Log.Length;
  Print(string.Format(Model.CI,"Cycle {0,3}: wR2 = {1:F4}  R1 = {2:F4}  GooF = {3:F3}{4}{5}",
   rec.Cycle,after.WR2,after.R1Observed,after.GooF,inline,extra));
  rec.ListEnd=Log.Length;
  rec.ListTitle=string.Format(Model.CI,"Least-squares cycle {0,3}      wR2 = {1:F4}     R1 = {2:F4}     GooF = {3:F3}{4}",
   rec.Cycle,after.WR2,after.R1Observed,after.GooF,extra);
 }

 void CompleteCycleListing(List<CycleShiftRecord> records,XlParameterInfo[] labels){
  if(records.Count==0){
   Print(model.Cycles==0?"Shift/esd unavailable (zero cycles, evaluation only).":
                         "Shift/esd unavailable (no accepted least-squares step).");
   return;
  }
  string old=Log.ToString();
  Log.Length=0;
  int cursor=0;
  bool historyHeader=false;
  for(int c=0;c<records.Count;c++){
   CycleShiftRecord rec=records[c];
   Log.Append(old,cursor,rec.ListStart-cursor);
   cursor=rec.ListEnd;
   Log.AppendLine().AppendLine(rec.ListTitle);
   if(c<records.Count-1){
    double mean,largest;
    int index;
    if(ShiftDiagnostics.SummarizeStep(rec.Step,StandardUncertainties,out mean,out largest,out index)){
     if(!historyHeader){
      pendingConsole.AppendLine("Cycle shifts using final esds (retrospective):");
      Log.AppendLine("Earlier cycles use final esds for comparison. Only the final covariance is evaluated.");
      historyHeader=true;
     }
     string label=labels[index].CompactLabel;
     Log.AppendLine(ShiftDiagnostics.RatioLine(mean,largest,label,true));
     pendingConsole.AppendFormat(Model.CI,"  Cycle {0,3}  Mean = {1,10}   Maximum = {2,11} for {3}",
       rec.Cycle,ShiftDiagnostics.RatioText(mean),ShiftDiagnostics.RatioText(largest),label).AppendLine();
    }else Log.AppendLine("Shift/esd unavailable (no usable final esds).");
    Log.AppendLine(ShiftDiagnostics.SiteLine(model,rec));
   }
   if(rec.DampingAttempts>0&& !string.IsNullOrEmpty(rec.FirstRejectReason))
    Log.AppendFormat(Model.CI,"Damping = {0:G4}    First rejected trial: {1}",rec.UsedDamping,rec.FirstRejectReason).AppendLine();
   Log.AppendLine();
  }
  Log.Append(old,cursor,old.Length-cursor);
 }

 void ReportShiftCheck(List<CycleShiftRecord> records){
  if(records.Count==0)return;
  if(double.IsNaN(ShiftReport.MaxShiftOverSu)){
   Print("Shift/esd unavailable (no usable standard uncertainties).");
   return;
  }
  if(ShiftReport.AboveLimit>0){
   Print(string.Format(Model.CI,"Shift check: {0} of {1} parameters have |shift/esd| >= {2:F3}.",
     ShiftReport.AboveLimit,ShiftReport.ValidCount,ShiftDiagnostics.NonConvergedCutoff));
   string detail=ShiftReport.MaxDetail;
   if(string.IsNullOrEmpty(detail))detail="shift above threshold. No specific cause identified";
   Print("Shift diagnostics: "+ShiftReport.MaxShiftOverSuLabel+" - "+detail);
  }
 }
}
}
