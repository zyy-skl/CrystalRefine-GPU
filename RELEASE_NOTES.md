# XtalRefine 0.14.0-beta.1

Public beta for Windows x64. XtalRefine is the new name of CrystalRefine-GPU. This version focuses on GPU compatibility and on making the scientific status of a run visible in the CLI, CIF and Olex2.

## Before using a result

Read the [comparison with SHELXL](docs/SHELXL_COMPARISON.md). Check the selected reflections, residual density, uncertainties and convergence before using a result. Earlier local builds have the same version string. Use the release SHA-256 sums to identify the archives.

## What's changed

- Q peaks are sorted after local refinement and symmetry filtering keeps the stronger feature. The positive maximum and negative minimum are selected independently of the requested list length. A full grid rescan recovers candidates if the GPU buffer fills.
- Near a SHEL cutoff, the selector accounts for single-precision cell and wavelength rounding. The 1.20 Å iodine probe now gives the same 867 LIST 6 indices as SHELXL 2025/1. The calculation of structure factors and derivatives retains the double-precision cell metric.
- Five validation suites distinguish skipped, failed and completed external checks. Successful comparisons report the version read from a fresh SHELXL listing and identify the quantities tested.
- CLI help describes numbered, contiguous RESI blocks, the RESI 0 reset and the limited scope of PLAN and GRID. The source archive includes a runnable regression in `tests/release_checks.py`.

- A single Windows build carries CUDA images for compute capabilities 8.6, 8.9 and 12.0 and a CPU backend. Automatic selection warns and switches to CPU when CUDA initialization is unavailable. Explicit GPU requests fail if unsupported.
- On supported Olex2 Work pages, the Refine button updates the results area without rebuilding the entire page. Rapid consecutive refinements receive distinct history entries. Use `spy.xtr.fastui(off)` to restore the original refresh behavior.
- Interactive refinement avoids redundant repaints and hidden map updates. The worker compiles frequently used methods during startup and releases temporary GPU buffers before accepting requests.
- The listing and Olex2 show maximum coordinate and displacement changes, the signed maximum shift/esd and the affected parameter. Earlier ratios use final esds and carry a separate label. The report distinguishes rejected trials from the final model status.
- Olex2 forwards review messages including inversion BASF, AFIX orientation and termination warnings. A zero-cycle export records evaluation separately from an earlier refinement status.
- `--require-convergence` lets scripts retain results for review and distinguish them by exit code. `--list-targets`, `--device-info` and `verify-device.ps1` distinguish packaging from on-device numerical checks.
- A reversible Olex2 installer, English documentation, build scripts and synthetic regression data are included in the appropriate archives.

## Downloads

| Asset | Intended use |
| --- | --- |
| `XtalRefine-0.14.0-beta.1-windows-x64.zip` | Recommended portable program for CPU and supported NVIDIA devices |
| `XtalRefine-0.14.0-beta.1-windows-x64-cpu.zip` | Portable CPU-only program |
| `XtalRefine-0.14.0-beta.1-source.zip` | Source, build scripts, tests and documentation |
| `SHA256SUMS.txt` | SHA-256 of all three archives |

Extract the complete folder. Start with the example in the README. The GPU path was tested on an RTX 5070. RTX 30 and 40 images have been compiled and inspected, with physical testing still pending. Please run `powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\verify-device.ps1 -RequireGpu` to verify your device.

## Migrating from CRG

Keep the old folder and project history. Install to a new directory. The executable is `XtalRefine.exe` and Olex2 commands use `spy.xtr`. The worker readiness and completion prefixes now use `__XTR_`. Set `XTR_WORKER_CACHE_MB` to tune retained device memory. Restart Olex2 after switching hooks.

Some explicit OMIT 2θ limits can still differ by one reflection at a rounding boundary. See [validation details](docs/VALIDATION.md). The corrected peak search can add work, especially on dense grids and with short Q lists.

This is an evaluation release. Check model validity, convergence, uncertainties and experimental metadata independently. The program supports a subset of SHELX-style instructions. BLOC block refinement is unsupported. A saved result may require review.

