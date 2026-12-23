# Known issues and scientific limits

[Home](../README.md) · [Interpreting results](USAGE.md) · [Validation](VALIDATION.md)

## Difference maps and resolution limits

The peak search refines a bounded set of grid candidates. A finite grid can miss a feature, and symmetry-equivalent positions or nearly equal peaks can exchange order. With unusually dense extrema, a GPU overflow triggers a complete grid rescan on the host. A 256³ grid alone needs 128 MiB of additional host memory for the FP64 data in that path. The peak search can take longer than earlier builds, particularly with short lists. See the [comparison and reproduction steps](SHELXL_COMPARISON.md).

At an exact resolution boundary, rounding can separate indices with the same ideal spacing. Check LIST 6 indices and reflection-selection diagnostics on sensitive models. The compatibility checks cover specific synthetic tests against SHELXL 2025/1. Some explicit OMIT 2θ cutoffs still differ by one reflection near the sine rounding boundary. See the [counts and test conditions](VALIDATION.md). Other program versions, geometries or numerical environments can differ.

## Scope of the beta

- Windows x64 only. GPU deployment targets compute capabilities 8.6, 8.9 and 12.0. Only the RTX 5070 was tested on physical hardware for this release. No benchmark claim applies to every model or device.
- Automatic CPU selection covers CUDA initialization failure. An error during refinement, including a later allocation failure, ends that job. Check the error, then rerun explicitly on CPU if appropriate. Very large jobs can also exceed host memory.
- The engine uses full matrices. BLOC block refinement is unsupported. Removing BLOC changes the calculation. Record any edits and compare identical inputs when testing another program.
- Supported settings include all space-group numbers in conventional settings, with hexagonal axes for rhombohedral groups. Primitive rhombohedral axes and arbitrary duplicate site labels are outside the supported subset. A positive RESI number must identify one contiguous block. Use `RESI 1 LIG` or `RESI LIG 1` and `RESI 0` to reset the scope. Only selected instructions support residue selectors. Check label resolution and generated equations on a copy. HKLF 5, NEUT, AFIX, MERG, WGHT and LIST have instruction-specific limits. Check `--help` before migrating.
- Nominal limits are 3,072 atoms, 8,192 final independent parameters, 300,000 retained reflections and 900,000 multi-twin sub-reflections. Memory requirements can impose smaller limits.
- A positive RIGU sigma below 0.001 uses a compatibility floor of 0.001 unless `--literal-rigu` is requested. Record that choice. Extreme-restraint guards should be investigated before any override.

## Cases that need inspection

**Non-positive definite displacement parameters.** A free negative Uiso or an indefinite tensor can be read in supported cases so the model remains editable. A negative hydrogen Uiso multiplier may represent a link to its parent. Check the atom type, occupancy, disorder, correlations and data quality before applying justified restraints or an explicit XNPD bound. Fixed contradictions and unsafe values can be rejected. A clipped tensor or a positive final eigenvalue alone does not establish a physically meaningful model.

**Twinning and absolute structure.** Check the twin law, domain indexing, anomalous signal, BASF values and standard uncertainties. An inversion estimate outside the physical interval or with a large uncertainty requires review even when the shift tests pass.

**Disorder and geometry.** Check PART boundaries, free variables, AFIX parentage, hydrogen positions and special-position occupancies. In particular, inspect a near-planar AFIX center if the program warns about orientation. When converting a difference peak to an atom in Olex2, verify its site occupancy and symmetry.

**Differences from another engine.** Inspect selected reflections, observation definitions, parameter counts, restraint equations, weights, variance scaling, damping and symmetry-equivalent coordinates. Two low residuals can hide a different disorder model. A failure to reach a threshold within a fixed cycle budget does not establish permanent failure.

**CIF publication.** Fill in missing experimental and bibliographic details and verify the structure independently. The `_xtalrefine_` fields are application-specific provenance. Zero-cycle evaluation cannot certify a previous refinement. Do not infer the absence of warnings from a single status field.

## Troubleshooting

| Symptom | First check |
| --- | --- |
| Auto mode reports CPU | Run `--list-targets`, `--device-info` and the [strict device check](INSTALL.md). Check driver, GPU visibility and archive type. |
| Olex2 reports a bridge conflict | Close all sessions. Uninstall the old startup hook or restore its backup, then install one package and restart. |
| Review text is missing from the short view | Use `spy.xtr.output()`, the job history and the JSON summary. Preserve UTF-8 when opening logs. |
| A job finishes with output but no convergence | Inspect [termination states](USAGE.md) and use `--require-convergence` in scripts. |
| A large model runs slowly | Separate startup, computation and writing time. Use a local scratch folder, record the backend, check GPU memory and measure a second worker job. |

See [contributing](../CONTRIBUTING.md) for a privacy-conscious issue report.

