# Installation and device checks

[Home](../README.md) · [Run a refinement](USAGE.md) · [Build from source](BUILD.md)

## Portable program

Use 64-bit Windows with .NET Framework 4.8 and Windows PowerShell 5.1 for the helper scripts. The standalone executable does not require Python or Olex2. Use a writable folder for results. A local path containing spaces is supported.

1. Get `SHA256SUMS.txt` and the Windows archive from the same release. Compare the printed digest with the entry bearing the exact archive name. The checksums help detect a damaged download. These beta binaries are unsigned.
2. Extract the archive into its own directory. Keep the data tables, examples, scripts and bridge beside the executable. Avoid mixing versions.
3. Run the synthetic example in the [README](../README.md). You can move the complete directory before installing the optional Olex2 hook.

```powershell
Get-FileHash .\XtalRefine-0.14.0-beta.1-windows-x64.zip -Algorithm SHA256
Expand-Archive .\XtalRefine-0.14.0-beta.1-windows-x64.zip -DestinationPath .\apps
Set-Location .\apps\XtalRefine-0.14.0-beta.1-windows-x64
.\XtalRefine.exe --list-targets
```

## NVIDIA devices

A compatible NVIDIA driver is required for CUDA. Prebuilt releases contain the device images and need no separate CUDA Toolkit. Check the exact model in [NVIDIA's compute capability table](https://developer.nvidia.com/cuda/gpus).

| Compute capability | Examples | Evidence for this build |
| --- | --- | --- |
| 8.6 (`sm_86`) | GeForce RTX 30 series | Embedded image and kernel symbols checked. Physical test pending. |
| 8.9 (`sm_89`) | GeForce RTX 40 series | Embedded image and kernel symbols checked. Physical test pending. |
| 12.0 (`sm_120`) | GeForce RTX 50 series | Embedded image checked. GeForce RTX 5070 tested. |

`--list-targets` inspects the executable. `--device-info` requires a live CUDA device and checks that its image loads. The numerical comparison below writes a JSON report and two sets of test outputs into a new directory. Choose a fresh directory on every run.

```powershell
.\XtalRefine.exe --device-info
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\verify-device.ps1 -RequireGpu -OutputDirectory .\check-01
Get-Content .\check-01\device-test.json
```

On multi-GPU machines the engine chooses the first compatible visible device. To restrict selection, set `$env:CUDA_VISIBLE_DEVICES = '0'` in a new PowerShell session before starting the program. Restart an existing worker after changing device visibility. A CPU-only build always uses CPU for automatic selection. Select `--backend cpu` explicitly to skip the CUDA probe.

## Optional Olex2 integration

Use an Olex2 installation with embedded Python 3 and a writable UTF-8 `etc\scripts\customScripts.py`. The bridge updates the open project and saves history under `xtalrefine_history`. Try a disposable copy of a project first.

For frequent interactive refinements, keep the entire working project on a local SSD. Removable storage can pause during the many file operations needed to save the model and history. The bridge commits the result in the project directory before returning. It never redirects projects into an unsynchronized cache.

Some Olex2 builds execute scripts supplied to `py.run` without a filename. Use the installer below so the loader can locate the package by its absolute path.

Close Olex2. From a stable, extracted program directory, change the example path to your Olex2 installation directory. Preview and then install the hook.

```powershell
$olex = 'C:\Apps\Olex2'
.\install_olex2.ps1 -Olex2Directory $olex -WhatIf
.\install_olex2.ps1 -Olex2Directory $olex -Backend auto
```

If PowerShell blocks the script, inspect it before using a process-local invocation such as `powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\install_olex2.ps1 -Olex2Directory $olex`. The installer saves a timestamped backup beside the startup file and registers this package by absolute path. It preserves a recognized CrystalRefine-GPU startup block for restoration and refuses duplicate or malformed blocks. Avoid loading both bridges in one session.

Restart Olex2 and select **XtalRefine** under **Work → Refine**. Use these commands in the Olex2 console.

If the selected default or project preset is CrystalRefine-GPU, the bridge maps it to XtalRefine at load time. Projects with another program selected retain that choice. The legacy name is accepted when reading settings and does not add a second refinement engine.

| Command | Purpose |
| --- | --- |
| `edit lst` | Open the current listing in the configured text editor. Use a monospaced font to keep the columns aligned. |
| `spy.xtr.backend(auto)` | Select automatic dispatch. Use `gpu` or `cpu` to force a backend. |
| `spy.xtr.fastui(off)` / `spy.xtr.fastui(on)` | Switch between full and local panel updates for this Olex2 session. |
| `spy.xtr.refine(4)` | Run four refinement cycles on the current model. |
| `spy.xtr.output()` | Read the full output, including review warnings. |
| `spy.xtr.shifts()` | Show the parameter table, signed maximum shift/esd, diagnostics and correlations from the current listing. |
| `spy.xtr.audit(on)` | Request full reflection and selection tables. Pass `off` for compact output. The installer option `-FullAudit` makes full output the startup setting. |
| `spy.xtr.cif()` | Evaluate the current model with zero refinement cycles and write a CIF. |

On a supported Work toolbar, **Refine** reloads the complete result and updates the summary, diagnostic links and weights together. It keeps the rest of the panel in place on repeat runs of the same RES project. Open History, extra settings, a solvent mask or a changed layout can require a full refresh. The regular Olex2 `refine` macro retains its own full refresh. The toolbar changes live in the process virtual file system. Use `spy.xtr.fastui(off)` if a custom theme or another plug-in needs the stock layout.

### Uninstall or relocate

Before switching to a version that cannot read XtalRefine presets, select a program common to both versions in any affected projects and save their settings. Keep a backup of the project and user preferences. Close Olex2 and run the following command from the same package. Restart Olex2 after the change.

```powershell
.\install_olex2.ps1 -Olex2Directory $olex -Uninstall
```

The installer restores a recognized prior hook if one was preserved. For relocation, uninstall first, move the complete directory and reinstall. Uninstalling the hook leaves project files and history in place.

