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

## Restoring the model from this version

CAM is a separately managed external. The four CAM changes are stored here in
[`CAM.patch`](CAM.patch). The independent Betzy copy already contains these
changes. After checking out this version of NorESM in an unused directory, run

```sh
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
The analysis reads only the new paired SLF history files.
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

The diagnostic computes full droplet surface area per volume directly from
the second moment of the MG2 gamma size distribution. For diameter $D$,
a spherical droplet has surface area $\pi D^2$. The liquid surface density is

$$
A_l = 10^{-2}\,\rho_{\mathrm{air}}\,\pi N_c
       \frac{(\mu_c+1)(\mu_c+2)}{\lambda_c^2}.
$$

MG2 supplies instantaneous air density in kg m⁻³, in-cloud droplet number
$N_c$ in kg⁻¹, shape $\mu_c$ and slope $\lambda_c$ in m⁻¹. The factor
$10^{-2}$ converts m² m⁻³ to cm² cm⁻³, matching the ice area density $A_i$.
The two diagnostics use the same cloud weights and do not alter model tendencies.

| Field stem | Quantity |
|---|---|
| `SLFXCLD_ISOTM` | Cloud fraction times $A_l/(A_l+A_i)$ |
| `SLFMASSXCLD_ISOTM` | Cloud fraction times $q_l/(q_l+q_i)$ using post-MG2 grid-box cloud liquid and ice mixing ratios, excluding rain and snow |
| `CLD_ISOTM` | Common cloud-fraction weight for both numerators |

Apply the same prefix or suffix to each of the three fields. This gives
eight SLF numerators and four weights on the monthly h0 tape.

| Selection | Naming | Rule in top-down order |
|---|---|---|
| All | append `_NONSIM` | Every eligible layer |
| Screened | unchanged | Include the first eligible layer with τ > 3, then block layers below it |
| Original top | prepend `CT_` | First eligible layer with 0.3 < τ < 3, skipping opaque layers |
| Revised top | prepend `CTSTOP_` | Same window, but an eligible layer with τ ≥ 3 ends the search with no retrieved top |

The optical depth is per layer. Eligibility retains the original cloud fraction
above 0.01 and clipped in-cloud condensate sum above 10⁻⁷ kg kg⁻¹.
Top selection precedes temperature binning and ratio validity checks. Temperatures
are binned at 5 K intervals from 233.15 to 273.15 K using (center − 1 K, center + 1 K].
The old coordinate label said Celsius for values in kelvin. CAM and COSP now both
label this coordinate K. The SLF coordinate is dimensionless.

A sample with invalid areas or an empty denominator is omitted from both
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
python3 -B slf2005/test_slf_columns.py
module load netcdf4-python/1.6.5-foss-2023b
python3 -B slf2005/test_compare_slf.py
```

The Fortran tests check the direct surface area against the analytic gamma
integral, the two ratios, empty samples, cloud-top thresholds and all 11 SLF
bin edges. A second test compares the CAM accumulation loop against independent
masks for 512 synthetic 32-level columns and checks that both joint histograms
sum to their respective cloud weights. Synthetic NetCDF tests check the analysis.
Live process rates, written h0 records and SLF differences require model output.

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
| Mass minus corrected area | Definition effect for the same cloud samples |
| CTSTOP minus CT | Sensitivity to opaque-layer screening at each definition |

The two-definition output cannot quantify the previous coding error directly.
The archived Meyer area fraction has different units in its liquid term and
cannot serve as a like-for-like comparison to the corrected diagnostic.
Treat January separately because the branch inherited the Meyer state.
