# Refinement guide

[Home](../README.md) · [Olex2](INSTALL.md) · [Known issues](KNOWN_ISSUES.md)

## Start from an input pair

Place `model.ins` and `model.hkl` together. Keep a separate copy of all original files. To rerun a result, supply its actual `.res` filename, the original reflections and a new result stem. An output stem has no extension. By default the program writes beside the input under its basename, so an existing set of output files can be replaced.

```powershell
.\XtalRefine.exe .\data\model.ins --backend auto --cycles 10 --output .\run01\model --cif
.\XtalRefine.exe .\run01\model.res --hkl .\data\model.hkl --cycles 10 --output .\run02\model --cif --require-convergence
$LASTEXITCODE
```

For a masked model keep the corresponding mask files with the reflections. Provide `--fab .\data\model.fab` explicitly when changing directories. Confirm the mask belongs to the current model and cell.

| Option | When to use it |
| --- | --- |
| `--cycles N` | Set the refinement budget explicitly. Zero evaluates the supplied model. |
| `--hkl file`, `--fab file` | Override the matching reflection or solvent contribution file. |
| `--cif` | Request a CIF even without ACTA. Check the output for completeness and warnings. |
| `--optimize-weights` | Enable weight optimization. Keep this setting fixed when comparing solvers. |
| `--peaks N`, `--no-map` | Set the number of reported peaks from 0 to 100 or skip the map. |
| `--fast-io` | Omit detailed selection and reflection tables and some auxiliary outputs. Leave this off when investigating discrepancies. |
| `--refine-flack` | Request a two-component inversion refinement when applicable. Inspect the absolute structure analysis and uncertainty. |
| `--require-convergence` | Return code 3 when the result is saved but the shift tests did not pass. |

For an existing ABIN model, prefer a matching `.fab` for reproducible comparisons. `--compute-mask olex2` calls the user's Olex2 installation, located through `OLEX2_DIR` or the search path. `--compute-mask platon` requires the user's PLATON program, located through `PLATON_EXE` or the search path. These optional workflows run external software locally. Use a trusted installation and review its mask diagnostics.

## Read the result

1. Read the banner to confirm the actual backend. Read `Review:` and `WARNING:` lines in the console or Olex2 output.
2. Open `.uncertainty-summary.json`. Check `termination_reason`, `accepted_cycles`, `covariance_valid`, `minimum_adp_eigenvalue_A2`, `last_damping` and `max_undamped_unconstrained_shift_over_su`.
3. Check changes in `.cycles.csv` and the final shifts and uncertainties in `.parameters.csv`. Inspect `.restraints.csv` and `.lst` for influential restraints and problematic sites.
4. Compare `.reflection-summary.json` with the intended selection. The detailed run adds `.reflection_selection.csv` and `.reflections.csv`. Check difference density, occupancies, atom assignments and the physical plausibility of the refined `.res`.
5. Review the `.cif`, `.fcf` and experimental metadata before using them elsewhere. Output files vary with the input instructions and flags.

### Reading shifts in the listing

Each accepted cycle shows the largest Cartesian displacement in angstroms (`Max. shift`) and the largest signed change of a displacement parameter in square angstroms (`Max. dU`). These can occur on different atoms. The final `Mean shift/esd` is the mean absolute ratio over parameters with usable standard uncertainties. `Maximum` retains the sign of the largest absolute ratio and names the parameter. Check its row in the parameter table. Use `MORE 3` in the input for the full table.

Only the final covariance is evaluated. Earlier cycles marked `shift/final esd` use that final denominator for comparison. Their ratios can be very large when final uncertainties are small. Use the final row for the convergence test. A zero-cycle evaluation or a missing covariance cannot establish convergence.

When the maximum reaches 0.005, `Shift check` counts affected parameters. `Shift diagnostics` reports evidence such as damping, rejected trials, correlations or oscillation. These clues may have different origins. The atom that caused a rejected trial can differ from the site responsible for the largest accepted shift. Review the separate undamped estimate and check the final model for non-positive definite displacement parameters.

### Exit codes

| Code | Interpretation |
| --- | --- |
| 0 | Job completed. By default this includes review states. |
| 2 | Failure, such as invalid input or unavailable requested GPU. Inspect the console and any `.error.txt`. Older files at the same basename can still exist. |
| 3 | Strict mode saved a result whose termination reason differs from `shift_tests_passed`. This includes a zero-cycle evaluation. |

### Termination states

| Reason | Interpretation and next check |
| --- | --- |
| `shift_tests_passed` | Both the largest absolute applied shift/s.u. and the estimated undamped unconstrained shift/s.u. are below 0.005 and the other termination guards passed. Review chemistry and independent warnings. |
| `cycle_limit` | The last applied ratio is at least 0.005. Inspect dominant parameters and the trajectory before extending the run. |
| `small_step_residual_gradient` | A small applied move hides a larger estimated undamped step. Check correlations and restraints. |
| `boundary_review`, `damping_review` | A bound or projected move affected refinement, or final damping was high. Unconstrained uncertainties near a bound need care. |
| `npd_review` | A displacement parameter or principal value is non-positive. Inspect the affected sites. |
| `no_acceptable_step` | The solver could not accept a trial. Recheck the model and restraints. |
| `rank_deficient_or_factorization_failed`, `insufficient_degrees_of_freedom`, `stationarity_unavailable` | Check independent observations, free variables, constraints and covariance before interpreting uncertainties. |
| `evaluation_only` | No refinement step was taken. This provides no new evidence of convergence. |

### Zero-cycle exports

```powershell
.\XtalRefine.exe .\run02\model.res --hkl .\data\model.hkl --cycles 0 --cif --output .\evaluation\model
```

CIF fields `_xtalrefine_requested_cycles`, `_xtalrefine_accepted_cycles` and `_xtalrefine_termination_reason` describe this job. A zero-cycle evaluation can still report NPD, inadequate degrees of freedom or singularity. When available, `_xtalrefine_previous_refinement_status` and the corresponding JSON field `previous_refinement_status` preserve the previous refinement status across repeated exports. The source is an unverified input REM record. It may be absent, ambiguous or outdated after editing. Retain the original run summary.

## Batch jobs

Start `.\XtalRefine.exe --worker --backend auto` once and wait for a line beginning with `__XTR_WORKER_READY__`. Send one UTF-8 line per job. Separate arguments with literal tab characters and use absolute paths without shell quotes. Read all lines through `__XTR_WORKER_DONE__` followed by a tab and the job's exit code. The worker processes one request at a time. Send `QUIT` on its own line to finish. The source test `tests/cli.py` shows the protocol and recovery from a failed job.

Send `--memory` to inspect retained bytes, peak bytes, cumulative freed bytes, cache limit and pinned allocations. `--trim` releases reusable device buffers between jobs. Set `XTR_WORKER_CACHE_MB` before startup to a value from 0 to 4096. The default is 384 MiB per worker. CUDA context, pinned launch state and live working memory are additional. A worker started on CPU rejects a GPU-only job. Restart it after changing drivers, device visibility or cache settings.

