# Comparing XtalRefine with SHELXL

**XtalRefine 0.14.0-beta.1** · Windows x64 · Independent full-matrix refinement against F²

Two refinements can agree on R1 and still disagree on a difference peak, an occupancy or an uncertainty. Compare the actual reflections, model and weights first. Then check the parameters that matter to the structural interpretation. The examples below use synthetic data and SHELXL 2025/1. They give reproducible cases, with no claim of general numerical equivalence.

This build corrects the earlier mismatch between the tallest refined Q peak and the reported maximum. The map and restraint examples below still show scientifically relevant differences between the programs.

## Difference density near heavy atoms

A Q peak is a local maximum found in a sampled map. Its label is local to one calculation. Compare real-space positions after applying space-group symmetry, lattice translations and any origin change. Inspect the surrounding positive **and** negative density. Match peaks by location and chemical environment, even when their ranks differ.

Finite resolution can produce conspicuous ripples around heavy atoms in an observed-density map. In a difference map, the observed and calculated terms share the same resolution limit and much of this effect can cancel. A substantial residual near a heavy atom warrants checks of absorption, data quality, atom type, position, occupancy, displacement parameters, disorder, twinning and symmetry. See [Spek, section 4.3](https://journals.iucr.org/e/issues/2020/01/00/su5533/) and [IUCr checkCIF PLAT971](https://journals.iucr.org/services/cif/checking/PLAT971.html).

In XtalRefine, map construction includes a reflection-dependent noise weight, a full-cell FFT, local peak refinement and symmetry-aware removal of duplicate peaks. The final 0.45 Å separation test acts between peaks and their symmetry equivalents. It does **not** mask a sphere around each heavy atom. Grid sampling, coefficient preparation, treatment of anomalous scattering and peak searching can all affect the result. A map drawn from an FCF by a viewer can also differ from the engine's map.

- Use `FMAP 2` for positive Q peaks or `FMAP -2` for signed extrema. Use `--peaks N` for 0–100 peaks, or select the number in Olex2. The CLI default is 20.
- The beta retains `PLAN` and `GRID` records in the instruction stream. Their full SHELXL behavior is not implemented. A matching instruction line alone cannot establish identical map sampling or peak selection.
- Compare the positive maximum, negative minimum, map RMS and local peak coordinates separately. For a detailed XtalRefine run, omit `--fast-io` and `--no-map`. Inspect the `.peaks.csv` and the density around the site in the `.ccp4` map.

### A controlled iodine displacement

The synthetic cell contains one iodine and two carbon sites in the asymmetric unit of P −1. The iodine position in the test model is displaced by **0.012 Å** along *a* relative to the model used to generate the data. Both engines evaluated the same displaced coordinates with `L.S. 0`, `WGHT 0 0`, `MERG 2`, explicit dispersion terms and `FMAP 2`. The zero-cycle runs measure a supplied model and carry no convergence claim.

The initial `offset` input used `FVAR 1`. SHELXL wrote an overall scale of 0.99321 and XtalRefine retained 1.00000. For the following comparison both inputs specify 0.99321. The reported output scales agree to that precision. The LIST 6 index sets were compared up to inversion.

| Input and resolution limit | Reflections in each | Observed R1, XtalRefine / SHELXL | XtalRefine max / min | SHELXL max / min | Q1 separation |
| --- | ---: | ---: | ---: | ---: | ---: |
| `matched`, 0.83 Å | 2,629 | 0.032755 / 0.0328 | +4.305 / −3.184 | +4.049 / −3.099 | 0.028 Å |
| `cutoff`, 1.20 Å | 867 | 0.025797 / 0.0258 | +1.598 / −1.071 | +1.409 / −1.019 | 0.038 Å |
| `coarse`, 1.21 Å | 849 | 0.025771 / 0.0258 | +1.578 / −1.047 | +1.407 / −0.983 | 0.035 Å |

Densities are reported in e Å⁻³. R1 is a fraction. An earlier SHELXL run gave −3.100 instead of −3.099 e Å⁻³ for the first minimum. Treat the last reported digit with care. In the first row, both engines locate the leading positive feature near iodine. The height differs by about **0.256 e Å⁻³**. Removing high-resolution terms changes the extrema substantially in both programs. The iodine displacement is identical in all three rows. A smaller peak or R1 after a cutoff change therefore cannot establish that the site was improved. The test does not isolate one internal algorithm as the cause of the inter-program difference.

### Resolution boundaries

The earlier selector accepted a narrow band on both sides of each SHEL limit. In the `cutoff` probe this kept 869 reflections. The revised selector and SHELXL 2025/1 both retain 867. For this particular cell, (4, 6, 0) and (0, 6, 5) are excluded, while (−4, 6, 0) and (0, −6, 5) survive. All four have an ideal spacing of 1.200 Å. Indices are given up to inversion.

XtalRefine uses the double-precision metric outside a small neighborhood of the limit. Within that region it uses an independently implemented, single-precision reciprocal metric for selection. The order of products and sums matters at a tie. This also applies to transformed indices and the individual components of HKLF 5 groups. The original metric remains in use for scattering, derivatives and map coefficients. A separate physical Bragg check stays in force. Compare actual reflection indices when the last digit matters. Keep the cutoff justified by the diffraction data.

### Peak reporting

In the 12-cycle `normal` test, the earlier build reported a maximum of 0.81054 e Å⁻³ and listed a taller Q2 at 0.82334 e Å⁻³. In the revised CPU and CUDA runs Q1 and the CIF maximum both round to **0.82334 e Å⁻³**. The deepest hole is −0.82525 e Å⁻³. The listing uses fewer decimal places. The zero-cycle `control` also reports a consistent 0.82334 e Å⁻³ maximum.

Both signs have a candidate budget of 128 grid extrema, growing to 256 per sign for crowded peaks. The search always checks the highest and lowest grid samples. It rejects local refinement steps that weaken the sampled extremum, then sorts by the refined absolute density before applying the final separation and list limit. The maximum and minimum come from the entire refined candidate pool. With FMAP −2 the first Q entry can be a hole. Setting the peak count to zero still evaluates both extrema when map calculation is enabled. The search cannot guarantee every stationary point of a continuous Fourier series.

## Restraints, constraints and apparent rigidity

A **constraint** reduces the number of independent parameters or defines a dependency. A **restraint** adds a weighted residual to the least-squares objective. In a simple single-term comparison, halving the effective standard deviation increases the weight fourfold, all else equal. A smaller input sigma can affect several other parameters through correlations.

| Instructions | What to check |
| --- | --- |
| `EXYZ`, `EADP`, `AFIX` | Shared parameters, parent assignment, pivot atom, methyl orientation and permitted group motion. An AFIX rigid group with n = 6 keeps its internal geometry, while n = 9 allows an overall scale. |
| `DFIX`, `DANG`, `SADI`, `SAME`, `FLAT`, `CHIV` | Targets, selected pairs or planes, atom ordering, symmetry images, effective sigmas and final deviations. A very tight distance restraint can make a fit ill-conditioned. |
| `DELU`, `RIGU` | These act on anisotropic displacement tensors. DELU targets the displacement difference along the bond. RIGU also treats transverse components in the bond frame. Neither fixes the bond length. Compare generated 1,2 and 1,3 pairs, connectivity and available components. |
| `SIMU`, `ISOR` | SIMU promotes similarity between nearby ADPs and can link different disorder components. ISOR favors approximate isotropy. Check the distance cutoff, terminal atoms and whether the ellipsoids still make physical sense. |

For the physical interpretation, see [Thorn, Dittrich & Sheldrick, Enhanced rigid-bond restraints](https://journals.iucr.org/a/issues/2012/04/00/pc5011/).

**XtalRefine-specific behavior**

- The default RIGU input sigma is 0.004 Å². Positive input sigmas below 0.001 Å² are raised to 0.001 Å² unless `--literal-rigu` is supplied. Zero disables the corresponding pair category. The floor applies to RIGU base sigmas only. It does not set the final uncertainty of every component.
- Bond length, equivalent displacement parameters, `PRIG`, the transverse frame and component selection affect the RIGU equations. In this beta some high-contrast element pairs receive only the transverse RIGU terms. An explicit DELU term remains separate. Check the generated equations for metal–ligand pairs.
- With empirical `WGHT` terms, XtalRefine can rescale restraint weights using the mean weighted data residual. The multiplier is held fixed during trial steps. A sigma-only `WGHT 0 0` run uses unit multiplier. Updating reflection weights during refinement is a separate option.
- The number of instructions, the number of generated scalar equations and the rank of their derivatives can differ. Inspect `.restraints.csv` for generated pairs, base sigmas and equation counts. ADP rows do not contain a full per-component breakdown. Use the listing and final tensors as well.

### A two-carbon RIGU test

The following 12-cycle tests use the undisplaced model with `RIGU s s C1 C2`. The quantity compared is the absolute difference in the two mean-square displacements along the refined bond, |nᵀ(U₁ − U₂)n|. Here n is the unit bond vector and U is the Cartesian ADP tensor. Values below were recomputed from the reported RES coordinates and tensors. Precision is limited by the output files.

| Input s (Å²) | XtalRefine default (Å²) | SHELXL 2025/1 (Å²) | XtalRefine with `--literal-rigu` (Å²) |
| ---: | ---: | ---: | ---: |
| 0.004 | 0.00648 | 0.00648 | — |
| 0.001 | 0.00562 | 0.00562 | — |
| 0.0001 | 0.00562 | 0.00562 | 0.00038 |

The default results agree to the precision shown for this projection. Honoring the literal 0.0001 input changed the ADPs substantially. The last column shows a separate sensitivity test repeated on CPU and CUDA. These results do not establish a universal SHELXL threshold or a systematic tendency for one program to produce stiffer models. Choose sigmas for a physical reason and record the actual settings.

## Other reasons for different results

| Area | How to compare |
| --- | --- |
| Data selection and merging | Check `HKLF`, `MERG`, Friedel treatment, `SHEL`, `OMIT`, weak and negative intensities. Compare indices, intensities and uncertainties. Check observed and all-data R1 separately. |
| Scale and weights | Compare the first FVAR and the active `WGHT` values. Separate the weights used from the next suggested values. For a controlled run, omit `--optimize-weights` and disable automatic weight updates in the interface. The beta accepts `WGHT a b 0 0 0 f` with a and b nonnegative and f between 0 and 1. |
| Disorder and special positions | Compare PART membership, free-variable links, connectivity, riding hydrogen parents, occupancies corrected for site multiplicity and ADP eigenvalues. Match symmetry equivalents and origins before comparing coordinates. |
| Twinning and absolute structure | Check domain order, twin laws, overlap groups, BASF and its uncertainty. Distinguish a jointly refined inversion fraction from a post-refinement quotient or Bayesian estimate. Record the treatment of anomalous scattering. |
| Solvent and scattering factors | Use the same reflection file and matched `.fab` for an ABIN comparison. Check wavelength, SFAC, DISP, extinction and any SWAT or mask contribution. Recomputing a solvent mask can change the inputs. |
| Steps and convergence | XtalRefine uses adaptive trial steps. `DAMP d` sets a diagonal damping floor of d/1000. A separate SHELXL `limse` argument is unsupported. A fixed cycle budget can end at different points. Inspect maximum shift/s.u., the undamped estimate, covariance, active bounds and non-positive definite ADPs. |
| Uncertainties | Check the independent parameter count, reflection multiplicities, restraint rank, degrees of freedom and variance scaling. Similar R factors can accompany different uncertainties and shift/s.u. values. |

See [Sheldrick, Crystal structure refinement with SHELXL](https://journals.iucr.org/c/issues/2015/01/00/fa3356/) for the reference program's scientific context. Read the [refinement guide](USAGE.md) for XtalRefine exit codes and [validation notes](VALIDATION.md) for the scope of the historical tests. The XtalRefine `--compare` diagnostic compares internal computational paths. An external comparison requires running SHELXL separately.

## Reproduce the examples

Use the source checkout with a built XtalRefine executable. The generator uses Python 3.8+ and the bundled scattering table. It creates synthetic data with a deterministic perturbation for illustration. The examples share a single synthetic model and reflection file. They do not measure performance on an experimental population.

Run the automated index and map checks in the [build guide](BUILD.md) or use the commands below. From the checkout root, use fresh output directories for each engine. The final command in the loop requires your own SHELXL installation on PATH. No SHELXL program or output is distributed with XtalRefine.

```powershell
python .\scripts\generate_comparison.py .\probe
New-Item -ItemType Directory -Path .\probe\xtr, .\probe\xl
$xl = (Get-Command shelxl.exe -ErrorAction Stop).Source
foreach ($name in 'control','offset','matched','coarse','cutoff','normal','floor','tight') {
    $stem = ".\probe\$name"
    .\XtalRefine.exe "$stem.ins" --backend cpu --peaks 20 --output ".\probe\xtr\$name"
    Copy-Item "$stem.ins","$stem.hkl" -Destination .\probe\xl
    Push-Location .\probe\xl
    try { & $xl $name } finally { Pop-Location }
}
.\XtalRefine.exe .\probe\tight.ins --backend cpu --peaks 20 --literal-rigu --output .\probe\xtr\literal
.\XtalRefine.exe .\probe\normal.ins --backend cpu --peaks 20 --cif --output .\probe\xtr\check
Import-Csv .\probe\xtr\check.peaks.csv | Select-Object -First 4
Select-String -Path .\probe\xtr\check.cif -Pattern '^_refine_diff_density_max'
```

Use `--backend gpu` and a fresh output stem to repeat the XtalRefine runs on a supported GPU. This comparison used Windows x64, the beta CPU backend and an NVIDIA GeForce RTX 5070. CPU and GPU agreed at the displayed precision for the tabulated XtalRefine default results. Symmetry-equivalent peak representatives may have different fractional coordinates.

For a discrepancy report, include both program versions, the backend, active options, effective weights, reflection counts, convergence diagnostics and the smallest shareable input pair. Review [contributing guidelines](../CONTRIBUTING.md) before posting experimental files.

