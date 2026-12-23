using System;
namespace XtalRefine {
// Full-matrix host work and the FP64 device Jacobian have dynamic dimensions.
// GPU normal-equation accumulation windows reflection blocks automatically when
// nr * np exceeds single-pass device memory, while flat host double[] Jacobian
// evaluation enforces the .NET CLR single-array budget (MaxHostJacobianDoubles).
public static class ModelLimits {
 public const int MaxAtoms=3072,MaxIndependentParameters=8192,MaxReflections=300000,MaxSubReflections=900000;
 public const long MaxJacobianDoubles=1024000000L,MaxSubJacobianDoubles=1024000000L,MaxHostJacobianDoubles=160000000L;
 public static void Atoms(int count){if(count<1||count>MaxAtoms)throw new Exception("Atom capacity exceeded: "+count+" atoms; supported maximum is "+MaxAtoms);}
 public static void Parameters(int count,string context){if(count<1||count>MaxIndependentParameters)throw new Exception(context+": "+count+" independent parameters; supported full-matrix maximum is "+MaxIndependentParameters);}
 static void Jacobian(int count,int parameters){long entries=(long)count*parameters;if(entries>MaxJacobianDoubles)throw new Exception("Jacobian capacity exceeded: "+count+" reflections x "+parameters+" parameters = "+entries+" doubles ("+(entries*8/1048576.0).ToString("F1",Model.CI)+" MiB); supported maximum is "+MaxJacobianDoubles+" doubles. Reduce the supported model or reflection selection explicitly.");}
 static void HostJacobian(int count,int parameters){long entries=(long)count*parameters;if(entries>MaxHostJacobianDoubles)throw new Exception("Host Jacobian capacity exceeded: "+count+" reflections x "+parameters+" parameters = "+entries+" doubles ("+(entries*8/1048576.0).ToString("F1",Model.CI)+" MiB); supported host single-array maximum is "+MaxHostJacobianDoubles+" doubles (use GPU refinement without host Jacobian allocation).");}
 public static void SubReflections(int count,int parameters){if(count<1||count>MaxSubReflections)throw new Exception("Twin/HKLF 5 component reflection capacity exceeded: "+count+" sub-reflections; supported maximum is "+MaxSubReflections);long entries=(long)count*parameters;if(entries>MaxSubJacobianDoubles)throw new Exception("Twin/HKLF 5 Jacobian capacity exceeded: "+count+" component evaluations x "+parameters+" parameters = "+entries+" doubles; supported maximum is "+MaxSubJacobianDoubles);}
 public static void Reflections(int count,int parameters,int active){Parameters(parameters,"Refinement model");if(count<1||count>MaxReflections)throw new Exception("Reflection capacity exceeded: "+count+" reflections; supported maximum is "+MaxReflections);if(active<=parameters)throw new Exception("Need more active least-squares reflections ("+active+") than independent parameters ("+parameters+") after OMIT/SHEL");Jacobian(count,parameters);}
 public static void DeviceEvaluation(int count,int parameters,bool derivatives){Parameters(parameters,"Structure-factor evaluation");if(count<0||count>MaxReflections)throw new Exception("Structure-factor evaluation reflection count exceeds supported maximum "+MaxReflections);if(derivatives)Jacobian(count,parameters);}
 public static void Evaluation(int count,int parameters,bool derivatives){Parameters(parameters,"Structure-factor evaluation");if(count<0||count>MaxReflections)throw new Exception("Structure-factor evaluation reflection count exceeds supported maximum "+MaxReflections);if(derivatives)HostJacobian(count,parameters);}
}
}
