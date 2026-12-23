# XtalRefine

**0.14.0-beta.1** · Windows x64 · CPU and NVIDIA CUDA · [MIT](LICENSE.txt)

XtalRefine refines single-crystal structures by full-matrix least squares against squared structure factors. It reads SHELX-style instructions and reflection data, writes a refined model and diagnostics, and runs either as a command-line program or through an optional Olex2 bridge. The project was previously called CrystalRefine-GPU.

This public beta is for evaluation. Check the termination reason, uncertainties, restraints and difference map before interpreting a result. [Known limitations](docs/KNOWN_ISSUES.md) include unsupported instructions, non-positive definite displacement parameters and differences from other refinement programs.

**Comparing with SHELXL?** The [comparison guide](docs/SHELXL_COMPARISON.md) shows how to match reflection indices, check difference maps and interpret changes in restraint strength. This build ranks Q peaks after local refinement and uses the same refined extrema in the listing, RES, CSV and CIF.

## Run the first example

Download **XtalRefine-0.14.0-beta.1-windows-x64.zip** from Releases. Extract the whole folder and open PowerShell there. The package includes CPU support. A separate **windows-x64-cpu.zip** build omits CUDA images. For a source checkout, [build the executable](docs/BUILD.md) first.

```powershell
.\XtalRefine.exe --version
.\XtalRefine.exe --list-targets
.\XtalRefine.exe .\examples\twin.ins --cycles 20 --output .\demo\twin --cif --require-convergence
$LASTEXITCODE
Get-Content .\demo\twin.uncertainty-summary.json -Raw | ConvertFrom-Json |
    Select-Object termination_reason, accepted_cycles, covariance_valid
Import-Csv .\demo\twin.parameters.csv | Where-Object parameter -eq BASF1
```

The synthetic twin should finish with exit code `0`, `shift_tests_passed`, 20 accepted cycles, valid covariance and a twin fraction close to **0.35**. Open `demo\twin.res` for the refined model and `demo\twin.lst` for the listing. The example inputs stay in `examples`. Use a fresh output stem for each run.

To compare the CPU with a physical NVIDIA GPU, run the following check. It fails if CUDA cannot start. Omit `-RequireGpu` to exercise automatic selection on a CPU machine.

```powershell
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\verify-device.ps1 -RequireGpu
```

## Choose a backend

| Option | Behavior |
| --- | --- |
| `--backend auto` | Default. Tries a compatible CUDA device and warns before switching to CPU if initialization fails. |
| `--backend cpu` | Uses CPU FP64. No NVIDIA driver is required. |
| `--backend gpu` | Requires a compatible GPU. A CUDA error ends the request. |

The Windows GPU build contains native code for `sm_86`, `sm_89` and `sm_120`. GeForce RTX 30 and 40 targets have been compiled and inspected. Hardware testing for this release used a GeForce RTX 5070. See [device requirements](docs/INSTALL.md) and [validation evidence](docs/VALIDATION.md).

## What you can refine

- Conventional space-group settings, HKLF 4 and supported HKLF 5 data, multi-domain twinning and BASF fractions.
- Disorder through PART and free variables, riding and rigid groups, geometric and ADP restraints, special positions and solvent-mask contributions.
- CPU and CUDA paths with the same model parser. The GPU uses FP64 structure factors, Ozaki-7 sliced products for normal equations and FP64 Cholesky factorization.
- Per-cycle residuals, parameter shifts and uncertainties, reflection accounting, Fourier peaks, CIF and structure-factor output. A persistent worker can handle multiple jobs.

Use `.\XtalRefine.exe --help` for the detailed instruction subset. Keep an untouched copy of experimental data. **A completed run can require review.** Set `--require-convergence` in automated workflows and inspect all `Review:` and `WARNING:` lines.

## Documentation

| Guide | Contents |
| --- | --- |
| [Installation](docs/INSTALL.md) | Portable builds, hardware check, Olex2 setup and rollback |
| [Refinement guide](docs/USAGE.md) | Input, output, termination codes and batch operation |
| [Comparison with SHELXL](docs/SHELXL_COMPARISON.md) | Difference peaks, restraints, reflection cutoffs, convergence and synthetic test cases |
| [Known issues](docs/KNOWN_ISSUES.md) | Model support, scientific caveats and troubleshooting |
| [Validation](docs/VALIDATION.md) | Numerical checks, scope of hardware tests and comparison protocol |
| [Build and test](docs/BUILD.md) | Windows toolchain and regression commands |
| [Release notes](RELEASE_NOTES.md) | Changes in this beta and migration from CRG |

[Contributing](CONTRIBUTING.md)

## License and third-party data

XtalRefine is available under the [MIT License](LICENSE.txt). The scattering factors in `scattering.csv` were converted from the reference data in cctbx's `it1992.cpp`. See the [cctbx license](licenses/cctbx-LICENSE.txt) and [third-party notices](licenses/THIRD-PARTY.txt) for attribution and terms.

XtalRefine is independent of SHELXL and Olex2. Neither application is bundled. If you use this beta in research, record the exact version, backend, model, restraints, reflection selection and final diagnostics.

