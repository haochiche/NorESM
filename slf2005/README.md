# NorESM2.3 paired SLF experiment for 2005

## Betzy checkout and case

The model is in `/cluster/home/cheh/NorESM_SLF_compare`.
The case is `/cluster/projects/nn9600k/haochi/cases/NFHIST_RaFSIP_SLF_2005_f09_f09_mtn14`.
Its independent `bld` and `run` directories are under
`/cluster/work/users/cheh/noresm/NFHIST_RaFSIP_SLF_2005_f09_f09_mtn14`,
and its archive root is `/cluster/work/users/cheh/archive/NFHIST_RaFSIP_SLF_2005_f09_f09_mtn14`.

The separate NorESM and CAM repositories are both on the local Betzy branch
`codex/slf-diagnostic-comparison`. The source baselines are
`haochiche/NorESM` branch `noresm2_3_haochi_slf` at `21678b0`,
CAM `d400bad8`, and OsloAero `9202d803`. This checkout excludes the earlier
cloud-feedback temperature perturbations. View the edits on Betzy from the root with

```sh
git -C components/cam diff d400bad8
git -C components/cam status --short
```

## Restoring the model from GitHub

CAM is a separately managed external. The four CAM changes are stored here in
[`CAM.patch`](CAM.patch). The independent Betzy copy already contains these
changes in CAM commit `841e2b8`. For a fresh checkout in an unused directory, use

```sh
git clone --branch codex/slf-diagnostic-comparison https://github.com/haochiche/NorESM.git NorESM_SLF_compare
cd NorESM_SLF_compare
./manage_externals/checkout_externals
./slf2005/apply_cam.sh
./slf2005/apply_cam.sh --check
```

The patch helper applies and stages the four files inside clean CAM at the pinned
baseline. It skips a matching tree and refuses conflicting local changes. Repeat
the check after any external update and before building. The case recipe
`prepare_case.sh` checks the patch and refuses to reuse an existing case, scratch
tree or archive. It requires the archived Meyer energy-fixer override, the ERA5
settings and input data on Betzy. It ends after setup and input checks.
No simulation data, binaries or build logs are distributed with this branch.

## What changes in the atmosphere

NFHIST at f09_f09_mtn14 uses a 512-rank Gregorian branch restart on 2005-01-01,
12 months, no resubmission. The restart comes from `NFHIST_Meyer_duat_f09_f09_mtn14`.
The monthly comparison files come from `NFHIST_Meyer_duat_2005_f09_f09_mtn14`.
ERA5 winds and surface pressure are nudged with a six-hour relaxation time.
Temperature nudging is off. Prescribed historical SST and sea ice, COSP and
`SourceMods/src.cam/check_energy.F90` match the archived 2005 configuration.

`use_hetfrz_classnuc=.true.` selects aerosol-dependent immersion, contact and
deposition through OsloAero. The old contact suppression file is absent.
`hetfrz_aer_scalfac=0.001`, RaFSIP with the same five forests, and CLUBB
thresholds of 268.15 K and 238.15 K are retained. The MG2 configuration uses one
step with prognostic cloud water and ice and subcolumns disabled.
Monthly h0 contains contact `MNUCCTO` and `NNUCCTO`, immersion `MNUCCCO`
and `NNUCCCO`, and total secondary ice number production `NSACWIO`.
Under RaFSIP the last field includes the combined SIP rate multiplied by liquid
cloud fraction. Its old description referred only to Hallett–Mossop.

## SLF definitions and sampling

At each eligible layer, the old expression gives droplet projected area per kg
of air. MG2 supplies the instantaneous air density in kg m⁻³. Multiplying
by four converts projected to full spherical area, multiplying by density
converts to area per volume, and multiplying by 0.01 converts m² m⁻³ to cm² cm⁻³.
The original ice area already uses the latter units. Only diagnostic quantities
are changed by this correction. The legacy formula is retained to measure its bias.

| Field stem | Instantaneous quantity before cloud weighting |
|---|---|
| `SLFOLDXCLD_ISOTM` | `Aold / (Aold + Ai)` using the original inconsistent units |
| `SLFXCLD_ISOTM` | `Al / (Al + Ai)` with `Al = 4 × rho × 0.01 × Aold` |
| `SLFMASSXCLD_ISOTM` | `ql / (ql + qi)` using nonnegative post-MG2 grid-box cloud liquid and ice mixing ratios, excluding rain and snow |
| `CLD_ISOTM` | One common cloud-fraction weight per sample |

Apply the same prefix or suffix to each of the four fields.

| Selection | Naming | Rule in top-down order |
|---|---|---|
| All | append `_NONSIM` | Every eligible layer |
| Screened | unchanged | Include the first eligible layer with τ > 3, then block layers below it |
| Legacy top | prepend `CT_` | First eligible layer with 0.3 < τ < 3, skipping opaque layers |
| Revised top | prepend `CTSTOP_` | Same window, but an eligible layer with τ ≥ 3 ends the search with no retrieved top |

The optical depth is per layer. Eligibility retains the original cloud fraction
above 0.01 and clipped in-cloud condensate sum above 10⁻⁷ kg kg⁻¹.
Top selection precedes temperature binning and ratio validity checks. Temperatures
are binned at 5 K intervals from 233.15 to 273.15 K using (center − 1 K, center + 1 K].
The old coordinate label said Celsius for values in kelvin. CAM and COSP now both
label this coordinate K. The SLF coordinate is dimensionless.

A sample with invalid areas or an empty denominator is omitted from all three
fractions and the corresponding weight. Divide each monthly numerator by its
matching cloud weight, masking zero weight. For regional or time means first sum
the numerators and weights separately using grid area and month duration.
A multilayer weight can exceed one. The mass diagnostic averages local fractions.
`MG_SADLIQ` and `SADLIQXCLD_ISOTM` also carry the corrected area.

`CLD_SLF` and `CLD_ISOTM_SLF` and their `_NONSIM` versions use corrected
area SLF and count each fraction once. The last bin includes exactly 1.
Both joint histograms use the same ±1 K window as the means. This removes
the old screened histogram's extra 2.5 K on each side and its overlapping windows.

## Pre-simulation checks

From the checkout root on Betzy, these tests perform no climate simulation.

```sh
slf2005/verify_case.sh
python3 -B slf2005/test_slf.py
python3 -B slf2005/test_legacy_columns.py
module load netcdf4-python/1.6.5-foss-2023b
python3 -B slf2005/test_compare_slf.py
```

CIME setup, namelist generation, input checks, shared libraries and model build passed
on 14 December 2026. CIME reported `BUILD_COMPLETE=TRUE` and `BUILD_STATUS=0`.
The linked `cesm.exe` contains all 16 paired history names and all five process names.
CAM compiler warnings concerned existing sources. The link reported an MKL flag
override from sequential to cluster. Build summaries are in `shared_build.log` and
`model_build.log`. Detailed compiler logs are in the new build directory.

The Fortran tests check the ratios, empty samples, threshold behavior and all 11
SLF bin edges. An isolated comparison compiles the baseline and new CAM accumulation
loops against 512 synthetic 32-level columns. The three legacy numerators and weights
matched exactly and the two corrected joint histograms closed. Synthetic NetCDF tests
exercise the analysis and reject duplicate counts. No simulation was submitted or
started during preparation. Restart ingestion, live process rates, written h0 records
and actual SLF differences therefore remain to be tested.

## Reading the results after a separately authorized experiment

From the model root, inspect the new monthly files and compare the completed year.
Both scripts are read-only and print their results to standard output.

```sh
module load netcdf4-python/1.6.5-foss-2023b
hist=/cluster/work/users/cheh/archive/NFHIST_RaFSIP_SLF_2005_f09_f09_mtn14/atm/hist
python3 -B slf2005/check_history.py "$hist"/*.cam.h0.2005-*.nc
python3 -B slf2005/compare_slf.py
python3 -B slf2005/compare_slf.py --lat -70 -45
```

`check_history.py` checks per-cell histogram closure and sample nesting. It reports
the peak rate in each file for each process. An all-zero field merits investigation.
The comparison CSV gives monthly values, February–December and the full year.
Fractions are percentages. Differences are percentage points.

| Difference | Interpretation |
|---|---|
| Corrected minus legacy | Liquid area conversion effect in the same clouds |
| Mass minus corrected | Definition effect in the same clouds |
| CTSTOP minus CT | Sensitivity to opaque-layer screening at each definition |
| New legacy minus archived Meyer legacy | Configuration response to restoring default freezing, including adjustment and atmospheric variability |

Only the first difference isolates the original coding error. Treat January
separately because the branch inherited the Meyer state. A single year does
not measure a long-term climate feedback. For a read-only check, the archived
2005 global legacy fractions at −10 °C from all 12 months were 42.0072% for all
layers, 35.1429% for screened layers and 77.4941% for the original cloud top.
These are historical reference values and do not estimate the correction.
