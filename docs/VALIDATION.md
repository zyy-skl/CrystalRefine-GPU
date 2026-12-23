# Validation and interpretation

[Home](../README.md) · [Build and test](BUILD.md) · [Limitations](KNOWN_ISSUES.md)

## XtalRefine 0.14.0-beta.1

Tests for this beta used Windows x64, the CPU path and one NVIDIA GeForce RTX 5070 with driver 621.40. Driver and hardware details describe the test machine. They do not specify a minimum driver or imply identical performance on other devices.

| Check | Observed result |
| --- | --- |
| Image packaging | Native 8.6, 8.9 and 12.0 images embedded. Each had 87 kernel entries. All kernel names requested by the host were present. |
| Synthetic twin, 20 cycles | Both CPU and RTX 5070 passed the shift tests with valid covariance. BASF1 was 0.35000038324161253 on CPU and 0.3500003832416127 on GPU. |
| 541 independent parameters | CPU versus GPU relative L2 errors of 2.09 × 10⁻¹⁵ for intensities and 3.18 × 10⁻¹⁵ for the Jacobian. |
| Ozaki-7 | On the same synthetic model, six 128-reflection windows versus a single pass gave relative L2 errors of 8.90 × 10⁻¹⁶ for the normal matrix and 1.96 × 10⁻¹⁶ for the right-hand side. Inversion and multi-domain twin checks also passed. |
| Engine regression | 35 test invocations passed, including matrix derivatives, symmetry, masks, disorder, restraints, negative displacement parameters and zero-cycle history. Some optional comparisons used a local SHELXL installation. |
| Backend selection | CLI and worker tests hid CUDA devices, checked the automatic warning and CPU fallback, then verified explicit GPU rejection and recovery for subsequent jobs. |
| Shift listing | Five CPU and five GPU runs covered zero cycles, a twin before and after convergence, an active bound and a rank-deficient model. An earlier four-cycle GPU comparison on a 461-parameter twin with an NPD site preserved the per-cycle and per-parameter CSV files, RES, FCF and CIF byte for byte. |
| Interactive refinement, earlier build | The native Refine macro ran four and thirty cycles on working copies. Nine four-cycle runs on two drives reproduced the earlier per-parameter CSV, per-cycle CSV, uncertainty summary and FCF byte for byte. This check used a single model. |
| Bridge | Nineteen bridge tests and four installer tests passed in the latest local check. The embedded Python environment includes cctbx. An earlier live Olex2 session migrated a legacy default, ran four GPU cycles on a working copy and displayed the NPD review. The listing opened as UTF-8 and the FCF reported LIST 4. External PLATON execution remains untested. |

A precompiled image can pass inspection even when a particular GPU or driver cannot execute it. Physical RTX 30 and 40 testing remains open. Run `verify-device.ps1 -RequireGpu` on each machine. The sample requires a BASF1 within 0.0001 of 0.35, a CPU/GPU absolute difference below 0.0000001, valid covariance and 20 accepted cycles. The script also checks the capacity report when a GPU is used. Retain `device-test.json` with the driver version when reporting device results.

## Direct comparisons on synthetic data

The [SHELXL comparison](SHELXL_COMPARISON.md) documents new runs on eight synthetic inputs using SHELXL 2025/1, XtalRefine CPU and XtalRefine CUDA. The LIST 6 index sets matched up to inversion on all eight. Five were zero-cycle evaluations and three used 12 cycles of refinement. The tests cover an iodine displacement, resolution cutoffs, RIGU settings and consistency between refined peaks and summary fields. The source archive contains the generator and regression script.

Eleven external checks passed across five built-in suites. Each success identifies its measured quantities and the version from a new listing. The combined-restraint check tests observed R1 and FVAR2 + FVAR3. An unset SHELXL_EXE produced SKIP. An invalid path, a failing executable, an empty result and an unrecognized listing each produced a nonzero exit and replaced any previous success report. See the [test commands](BUILD.md).

## Resolution selection in this build

The following comparisons used the final Windows CPU worker and SHELXL 2025/1 on synthetic P −1 inputs. A match requires the entire LIST 6 index set to agree up to inversion. These are boundary probes, with many variations of the same cell or reflection. They are unsuitable for estimating the fraction of experimental structures that will agree.

| Selection test | Matching input sets | Result |
| --- | ---: | --- |
| SHEL, cubic cells | 768 / 768 | 576 high-resolution and 192 low-resolution limits at varied wavelengths. |
| SHEL, other orthogonal and monoclinic cells | 480 / 480 | Includes 300 independently generated monoclinic cases. |
| SHEL, oblique and mixed-index tests | 1,440 / 1,440 | Includes an additional 360-case set with varied cell angles. |
| OMIT intensity threshold −2 and an explicit 2θ limit | 2,036 / 2,038 | Two cases each kept one additional reflection in XtalRefine. |
| OMIT angles selected for sensitivity to sine rounding | 139 / 160 | A deliberately enriched test. The 21 differing sets each contain one additional index in XtalRefine. |

The 2,688 SHEL runs account for 697,281 retained indices summed across tests. Two initial low-resolution inputs retained only 15 or 21 observations for 23 independent parameters. XtalRefine correctly declined to solve these models. Both programs were rerun on identical reduced models for those two selection checks. Their SHELXL index sets were unchanged.

The angular exceptions occur close to a binary32 rounding midpoint. The first two differences were at 26.5130445° and 26.9210438°. A separate 900-case series within the 2,038 tests agreed throughout. XtalRefine uses the platform sine function and applies a separate physical Bragg check. Do not assume identical inclusion of a reflection exactly on an angular cutoff. Inspect the selection list when migrating a model.

The public regression script includes a smaller deterministic set for the exact 1.20 Å cutoff, reversed and neighboring limits, HKLF 5, cubic and oblique cells, compact output and angular selection. It also checks the map reports, RESI input and output and differences between CPU and GPU execution on the same synthetic examples. See the [reproduction instructions](BUILD.md).

## Large-model regression and historical comparison

Before the listing and response-time updates, this beta reran 200 large structures for ten cycles on the RTX 5070 with a persistent GPU worker, compact output and CIF generation. For all 200 runs the per-parameter and per-cycle CSV files matched their CrystalRefine-GPU 0.13.25 counterparts byte for byte. The reported maximum shift ratios and termination states also matched. There were 106 passes, 77 cycle limits, nine damping reviews, four boundary reviews and four small steps with a residual gradient. This check measures continuity with the earlier engine. It leaves earlier discrepancies open.

The following comparison uses the archived SHELXL results and CrystalRefine-GPU 0.13.25 on these same 200 models. The original INS and HKL files and all 112 applicable FAB files matched by SHA-256. Both engines recorded ten cycles per model. The 200 experimental SHELXL jobs were not rerun for this release.

| Last reported maximum absolute shift/s.u. below 0.005 | Models |
| --- | ---: |
| Both engines | 102 |
| SHELXL only | 30 |
| CrystalRefine-GPU only | 9 |
| Neither | 59 |

SHELXL displayed three decimals. Five reports showed exactly 0.005 and were counted outside the strict threshold. CrystalRefine-GPU passed its additional termination checks in 106 cases. Of the other 94, SHELXL was below the displayed threshold in 34. Of 19 cases flagged for a separate accuracy review, nine had a SHELXL value below the threshold.

Only 15 cases shared the same reported counts for reflections, parameters and restraints. Counts can depend on convention. Damping, model parameterization, weighting and uncertainty scaling may differ even when the input matches. These figures show the effect of a fixed cycle budget and differing diagnostics. They do not establish a common mathematical objective, a converged ground truth or a speed ranking. The experimental projects and third-party outputs are excluded from the distribution.

## How to compare a new case

1. Preserve and hash the exact starting model, reflection and mask files. Record any edits and the refinement options.
2. Hold the cycle budget, weighting, reflection treatment and output requirements constant. Check retained observations and independent parameter counts.
3. Record accepted steps, applied and undamped shift ratios where available, covariance, damping and all validation warnings. Separate execution errors, convergence and structural agreement.
4. Compare R1 and wR2 on consistent subsets, occupancies, displacement tensors, difference peaks and non-hydrogen positions after matching symmetry and origin.
5. For timing, separate cold starts, warm worker runs and file export. Record hardware, driver, thread settings, failed cases and repetitions. Report the ratio of summed times on the same successful pairs with the denominator. Do not discard hard cases from the accuracy report.

