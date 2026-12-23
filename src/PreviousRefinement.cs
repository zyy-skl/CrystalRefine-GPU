using System;

namespace XtalRefine {
public sealed partial class Model {
 // Input REM records are unverified history, never evidence of convergence.
 // A zero-cycle run can itself report NPD or singularity. Keep its requested
 // cycle count separate so repeated exports cannot replace the last fit.
 string inputStatus,inputPreviousStatus;
 bool inputWasEvaluation;

 static string MergeInputStatus(string seen,string value){
  switch(value){
   case "insufficient_degrees_of_freedom":
   case "rank_deficient_or_factorization_failed":
   case "npd_review":
   case "no_acceptable_step":
   case "evaluation_only":
   case "boundary_review":
   case "damping_review":
   case "stationarity_unavailable":
   case "cycle_limit":
   case "small_step_residual_gradient":
   case "shift_tests_passed":
   case "ambiguous":
    return seen==null||seen==value?value:"ambiguous";
   default:return seen;
  }
 }

 void ReadInputStatus(string[] fields){
  if(fields.Length!=4)return;
  if(!fields[1].Equals("XTR",StringComparison.OrdinalIgnoreCase)&&
     !fields[1].Equals("CRG",StringComparison.OrdinalIgnoreCase))return;
  string value=fields[3].ToLowerInvariant();
  switch(fields[2].ToLowerInvariant()){
   case "status":inputStatus=MergeInputStatus(inputStatus,value);break;
   case "requested_cycles":inputWasEvaluation|=value=="0";break;
   case "previous_status":inputPreviousStatus=MergeInputStatus(inputPreviousStatus,value);break;
  }
 }

 internal string PreviousStatusForEvaluation(){
  if(Cycles!=0)return null;
  if(inputWasEvaluation||inputStatus=="evaluation_only")
   return inputPreviousStatus=="evaluation_only"?null:inputPreviousStatus;
  return inputStatus;
 }
}
}
