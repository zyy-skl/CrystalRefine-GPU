# Build and test from source

[Home](../README.md) · [Installation](INSTALL.md) · [Validation](VALIDATION.md)

Build on 64-bit Windows from the source archive or a checkout. Use a writable working directory. The portable runtime archive has no compiler scripts. No package restore is needed for the executable.

## Prerequisites

- Windows PowerShell 5.1 and the .NET Framework 4.x x64 C# compiler at `%WINDIR%\Microsoft.NET\Framework64\v4.0.30319\csc.exe`. The intended runtime is .NET Framework 4.8.
- For a CUDA build, use a CUDA 12.9 NVRTC installation with `nvrtc64_120_0.dll` and its matching builtins. The script also accepts CUDA 12.8 with all three targets available. Only 12.9 was used for the published build. Supply a trusted local installation. No NVRTC redistribution is needed.
- For Python regression scripts use Python 3.10 or later with assertions enabled. The NPD tensor tests additionally require NumPy. Python is optional for building and running the CLI.

## Build one variant

Run commands from the root. Both variants produce `XtalRefine.exe` in that directory. Use two working copies to keep both executables.

**CPU only**

```powershell
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\build.ps1 -CpuOnly
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\tests\kernel_targets.ps1 -CpuOnly
.\XtalRefine.exe --list-targets
```

**CPU and CUDA**

```powershell
$nvrtc = 'C:\Program Files\NVIDIA GPU Computing Toolkit\CUDA\v12.9\bin'
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\build.ps1 -NvrtcDirectory $nvrtc
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\tests\kernel_targets.ps1
.\XtalRefine.exe --list-targets
```

With a matching `CUDA_PATH` you can omit `-NvrtcDirectory`. The build compiles the top-level C# files under `src`, embeds `src/kernels.cu`, creates fresh cubins for 86, 89 and 120 with NVRTC, then embeds each image as a named resource. Staging uses a unique local directory. A missing target stops the build. The CPU build embeds no native CUDA images.

`--version` and the Windows product version use `0.14.0-beta.1`. The four numeric assembly and file version components are `0.14.0.1`.

## Check the build

```powershell
python .\tests\cli.py
python .\tests\shift_listing.py
python .\tests\release_checks.py
python .\tests\smoke25.py
python .\tests\cif_history.py
python .\tests\afix18.py
python .\tests\archive18.py
python .\tests\sump_gauge18.py
python .\tests\bridge_install.py
python .\tests\bridge_smoke.py
```

The bridge tests use disposable mock installations and simulated host objects. One site-symmetry check skips when cctbx is unavailable. For the tensor tests install NumPy into your test environment and run `python .\tests\npd_recovery.py`.

On a real supported GPU also run the following checks. Use fresh output directories. The synthetic capacity test in `verify-device.ps1` checks a 541-parameter model including windowed normal equations.

```powershell
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\verify-device.ps1 -RequireGpu
python .\tests\cli.py --gpu
python .\tests\shift_listing.py --gpu
python .\tests\release_checks.py --gpu
python .\tests\smoke25.py --gpu
python .\tests\cif_history.py --gpu
.\XtalRefine.exe --matrix-test .\scratch\matrix
.\XtalRefine.exe --higher-test .\scratch\higher
```

The original numeric suffixes on some tests identify the regression family. Tests use the executable in this checkout. Additional built-in tests are listed in `--help` and several require a GPU. Optional comparisons in selected tests use a separately installed SHELXL executable when `SHELXL_EXE` is set to its full path. Never distribute third-party programs with test results.

## Repeating external checks

Use a separately installed SHELXL. In PowerShell, set `$env:SHELXL_EXE = (Get-Command shelxl.exe -ErrorAction Stop).Source` and rerun `python .\tests\release_checks.py`. Add `--gpu` for CUDA. The script creates synthetic data in a temporary directory. It checks the full LIST 6 index sets, numbered residues, map extrema and peak order. With no external executable configured, it runs internal checks and identifies the external comparison as skipped.

Five built-in suites support optional external checks. Run the following on a CUDA machine with a fresh directory for each suite.

```powershell
foreach ($suite in 'restraint-pack','exti','disp-cif','twin-geom','mask') {
    .\XtalRefine.exe "--${suite}-test" ".\checks\$suite"
    if ($LASTEXITCODE -ne 0) { throw "Failed $suite" }
}
```

A configured but invalid executable fails the test. The suites require fresh results and a version in the external listing. Their validation reports name the successful comparisons. Clear the variable with `Remove-Item Env:SHELXL_EXE` for internal checks alone.

## Reference data

The checked-in tables are required at runtime. Keep `spacegroups.dat`, `scattering.csv`, `anomalous_dispersion.csv` and `absorption_nist.csv` beside the program. See [third-party notices](../licenses/THIRD-PARTY.txt), [space groups](../licenses/space-group-data.txt) and [absorption](../licenses/absorption-data.txt).

The optional scripts under `scripts` document data provenance. Do not regenerate the tables during an ordinary build. The generators can overwrite tracked data. Use an isolated copy for this work. The symmetry generators use Gemmi 0.7.5, in the order `generate_spacegroups.py` then `generate_higher_spacegroups.py`. The absorption generator accepts a local source or fetches a hash-checked reference. The dispersion generator requires a separately supplied local program and the absorption grid.

