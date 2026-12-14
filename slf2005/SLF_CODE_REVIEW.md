# NorESM2.3 code review for the 2005 SLF case

This review traces the two supercooled liquid fraction (SLF) diagnostics in
`/cluster/home/cheh/NorESM_SLF_compare` on Betzy. The source revisions are
NorESM `0ddc9e2`, CAM `dd4cfe1` and OsloAero `9202d803`. The case is
`NFHIST_RaFSIP_SLF_2005_f09_f09_mtn14`. It uses MG2 version 2.0 with one
microphysics step per call, prognostic cloud liquid and ice, and subcolumns disabled.

## What changed

Compare CAM `d400bad8`, the starting version, with `dd4cfe1`. CAM is a separate
Git repository inside NorESM. The complete comparison is also saved in [CAM.patch](CAM.patch).

| Source | Change to review |
|---|---|
| [micro_mg2_0.F90](../components/cam/src/NorESM/micro_mg2_0.F90), line 3422 | `sadliq` now carries full droplet surface area per volume. The original expression gave projected area per kg of air. The MG2 cloud ice area formula is the reference for the units. |
| [slf_diagnostics.F90](../components/cam/src/NorESM/slf_diagnostics.F90), lines 17 and 29 | Calculates full droplet area and two layer SLFs. Handles eligibility, all four column selections and bin membership. |
| [micro_mg_cam.F90](../components/cam/src/NorESM/micro_mg_cam.F90), lines 622, 839, 3389 and 3546 | Passes post-MG2 cloud mass and both area densities to the diagnostic. Accumulates eight numerators and four weights, and writes them to monthly history. The original cloud-top selection is kept as `CT_` and the opaque-layer stop test is `CTSTOP_`. |
| [cospsimulator_intr.F90](../components/cam/src/physics/cam/cospsimulator_intr.F90), lines 76 and 678 | Uses `K` for the isotherm coordinate, matching CAM and the actual coordinate values. The stored bounds array has the `target` attribute. |

In the VS Code terminal on Betzy, from the NorESM root

```sh
git -C components/cam diff d400bad8 dd4cfe1
git -C components/cam show dd4cfe1
```

The first command shows the complete diagnostic change. The second isolates the
last revision, which removed the legacy projected-area arrays and the four
`SLFOLDXCLD` fields. The mass formula entered in `841e2b8` and appears as
unchanged context in the last revision.

## 1. Follow the state through MG2

```text
CAM physics state + cloud fractions in the physics buffer
  -> pack grid columns and call MG2
  -> MG2 returns area densities, effective radii and tendencies
  -> CAM applies the tendencies to the local state and unpacks MG2 outputs
  -> form the SLF and cloud weight for each selected layer
  -> sum by temperature bin and write monthly CAM history
```

The driver copies the CAM state to `state_loc` at line 2241 of
`micro_mg_cam.F90`. It packs the cloud constituents at lines 2488–2498,
calls `micro_mg_tend2_0` at line 2546 and applies the returned tendencies at
line 2656 with `physics_update(state_loc, ptend_loc, dtime/num_steps)`. The
SLF loop reads the updated local state. With subcolumns disabled, `sadliq_grid`
and `sadice_grid` point to the unpacked MG2 area fields at lines 2896–2897.

| Input | Source and calculation |
|---|---|
| `ql`, `qi` | Nonnegative `state_loc%q(i,k,ixcldliq)` and `state_loc%q(i,k,ixcldice)` at `micro_mg_cam.F90:3394`. These are grid-box cloud condensate mixing ratios in kg/kg after applying the MG2 tendencies. `RAINQM` and `SNOWQM` are separate constituents. |
| `temp` | Updated `state_loc%t(i,k)` in kelvin at line 3393. This is the binning temperature. |
| `cloud` | `cld(i,k)`, read from CAM's `CLD` physics-buffer field at line 2074. CLUBB writes `cloud_frac` to this field at `clubb_intr.F90:2642`. It supplies the common weight for both SLFs and must exceed 0.01 for the layer to qualify. |
| `ast` | Stratiform cloud fraction from the `AST` buffer at line 2078. Lines 2219–2220 pass it to MG2 as both phase cloud fractions. Lines 2752–2753 also use it for the diagnostic liquid and ice cloud fractions. `mincld` is 0.0001. |
| `in_cloud` | `icimrst + icwmrst`. At lines 2772–2773 each term is its post-MG2 mixing ratio divided by `max(AST,mincld)` and capped at 0.005 kg/kg. Their sum must exceed $10^{-7}$ kg/kg. The mass fraction uses the grid-box values in the first row. |
| `rho` | MG2 calculates air density from mid-layer pressure and its input temperature as `rho = p/(r*t)` at `micro_mg2_0.F90:991`. `r` is the dry-air gas constant. Both area densities use this same density. |
| `al`, `ai` | `sadliq_grid` and `sadice_grid` at line 3393, both in cm²/cm³. Their respective size-distribution moments are below. |

### Liquid area `sadliq`

MG2 estimates cloud liquid mass and number after its instantaneous tendencies.
With $f_l=\max(\mathrm{AST},\mathrm{mincld})$, their in-cloud values are
`dumc = max(qc + qctend*deltat, 0)/f_l` and
`dumnc = max(nc + nctend*deltat, 0)/f_l` at lines 3313–3316.
It caps `dumc` at 0.005 kg/kg for the size calculation. In
[micro_mg_utils.F90](../components/cam/src/physics/cam/micro_mg_utils.F90),
`size_dist_param_liq_line` at line 376 computes the shape `pgam` from
droplet concentration `dumnc*rho`. It calls `size_dist_param_basic_line`
at line 412 to obtain the slope `lamc`. In the droplet calculation, the
slope prior to applying size bounds is $(C_l N_c/q_{l,\mathrm{in}})^{1/3}$,
with $C_l = \pi \rho_w(\mu_c+1)(\mu_c+2)(\mu_c+3)/6$. MG2 limits the
number using the minimum mean mass and limits the slope to the range
defined by 2–50 μm mean diameter. A slope adjustment also changes the
number to keep the size distribution consistent with the in-cloud liquid
mass. MG2 then passes the resulting `dumnc`, `pgam`, `lamc` and `rho` to
`liquid_surface_density`.

For the gamma distribution in droplet diameter $D$, the mean of $D^2$ is
$\Gamma(\mu_c+3)/[\Gamma(\mu_c+1)\lambda_c^2] =
(\mu_c+1)(\mu_c+2)/\lambda_c^2$. The full surface of a spherical droplet is
$\pi D^2$. The code at `slf_diagnostics.F90:25` is

```fortran
liquid_surface_density = pi * nc * (mu+1._r8) * (mu+2._r8) * rho * 1.e-2_r8 / lambda**2
```

$$
A_l = 10^{-2}\rho_{\rm air}\,\pi N_c
      \frac{(\mu_c+1)(\mu_c+2)}{\lambda_c^2}.
$$

$N_c$ is the in-cloud droplet number per kg of air and $\lambda_c$ is in
m⁻¹. Multiplying by $\rho_{\rm air}$ gives m²/m³ and $10^{-2}$ converts
to cm²/cm³. For comparison with the original code, the old expression
used $\pi D^2/4$ per droplet and stopped at m²/kg. Its numerical value
therefore needed the factor $4\rho_{\rm air}10^{-2}$ before use alongside
ice area. The new calculation evaluates the full area directly and returns
zero for a nonpositive slope.

### Ice area `sadice`

MG2 constructs `dumi` and `dumni` from cloud ice mass and number plus their
tendencies, with the same in-cloud conversion and mass cap. In the case's
prognostic-ice branch, `size_dist_param_basic` returns the exponential ice
distribution slope `lami` and intercept `dumni0 = dumni*lami`.
MG2 uses the existing expression at `micro_mg2_0.F90:3365`

```fortran
sadice(i,k) = 2._r8*pi*(lami(i,k)**(-3))*dumni0*rho(i,k)*1.e-2_r8
```

Thus $A_i=10^{-2}\rho_{\rm air}\,2\pi N_{0i}/\lambda_i^3$ in cm²/cm³.
Ice and liquid area both come from in-cloud size distributions. The layer
mass ratio uses grid-box condensate masses. Particle size, number and the
liquid and ice mass–size relationships can make the two fractions differ
even for the same layer.

### Both SLF definitions

The calculation is at `slf_diagnostics.F90:58`. It requires finite,
nonnegative inputs and positive area and mass totals for both diagnostics
to share the same samples.

```fortran
if (min(al+ai,ql+qi) <= 0._r8) return
fraction(slf_area) = al/(al+ai)
fraction(slf_mass) = ql/(ql+qi)
fraction(slf_weight) = 1._r8
```

Each populated sampling column of `sample(3,4)` is the vector
`[area fraction, mass fraction, 1] * cloud`. With liquid alone, both
fractions are 1 when the sample is valid. With ice alone, both are 0.

For example, a layer with equal liquid and ice mixing ratios, $A_l=4A_i$,
and cloud fraction 0.3 has area SLF 0.8 and mass SLF 0.5. If selected,
its area numerator, mass numerator and weight receive 0.24, 0.15 and 0.3,
respectively.


## 2. Select cloudy layers and bin the samples

`cldtau` is a proxy for optical depth of one model layer. In
`micro_mg_cam.F90` at lines 2760 and 2780–2790, CAM initializes it to zero
and evaluates the following expression where `cld >= 0.01`

$$
\tau = 1000\left[
  (0.02817+1.305/r_l)\,\mathrm{LWP}_{\rm layer}
  + (0.003448+2.431/r_i)\,\mathrm{IWP}_{\rm layer}
  \right].
$$

`rel` and `rei` are the MG2 liquid and ice effective radii in μm.
The individual layer paths are
$\min(q_{\rm phase}/\max(\mathrm{AST},\mathrm{mincld}),0.005)\Delta p/g$
in kg/m². The factor 1000 converts to g/m² for the extinction coefficients.
Each comparison uses the optical depth of the current layer.

At `micro_mg_cam.F90:3389` each column starts with three true search flags
and traverses `top_lev:pver` downward. `slf_layer` applies the `CLD` and
in-cloud condensate eligibility tests first, then updates the flags.

| Sample index in `slf_sum` | Rule for eligible layers |
|---|---|
| 1 `slf_all` | Accept every eligible layer. |
| 2 `slf_screen` | Accept eligible layers through the first $\tau>3$ layer, including that layer. Block eligible layers below it. |
| 3 `slf_top` | Select the first eligible layer with $0.3<\tau<3$. The search can pass both thin and opaque layers. |
| 4 `slf_stop` | Select the first eligible layer with $0.3<\tau<3$, provided no eligible $\tau\geq3$ layer was encountered above it. Encountering such a layer terminates the search with no top selected. |

For a column with eligible layers of $\tau=4$ and then $\tau=1$,
`slf_all` uses both, `slf_screen` uses the upper layer, `slf_top` uses
the lower layer and `slf_stop` yields zero weight. With upper $\tau=3$
exactly, `slf_screen` still allows the lower layer while `slf_stop`
ends the search. Top selection happens before testing temperature bin
membership and before validating the area and mass totals. If the chosen
top contributes no valid sample, neither top search retries below it.

### Temperature and SLF bins

- `isotherms_mpc` has nine centers from 233.15 to 273.15 K at 5 K spacing.
  A layer goes into a bin only if $T_{\mathrm{center}}-1<T\leq T_{\mathrm{center}}+1$
  in kelvin. The bins have gaps. The 0 °C-centered bin extends up to 1 °C.
- `slfbins` has 11 bins for **area SLF**, with lower edges
  `0, 1e-30, 0.0001, 0.001, 0.01, 0.1, 0.9, 0.99, 0.999, 0.9999, 1-1e-30`.
  Each upper edge equals the next lower edge, with the final upper edge at 1.
  The code uses lower-inclusive, upper-exclusive bins and includes 1 in the
  last bin. In double precision, `1-1e-30` rounds to 1. Pure liquid is counted
  once. See `micro_mg_cam.F90:622` and `slf_diagnostics.F90:68`.
- `sbin=0` causes the caller to skip accumulation. With a valid `sbin`,
  `CLD_SLF` and `CLD_SLF_NONSIM` can receive weight at any temperature.
  The joint histograms and eight SLF numerators additionally require
  `tbin>0` and use the exact same temperature window. The old screened
  joint histogram extended each side by 2.5 K, which let windows overlap.

## 3. Read the monthly history fields

At each time step, `slf_sum(column, isotherm, quantity, selection)` starts
at zero. For the selected layers in an isotherm, CAM sums
$c f_A$, $c f_M$ and $c$ separately, where $c$ is `cld`.
History registration uses `'A'` and `add_default(...,1,...)`. The case uses
`nhtfrq=0`, so CAM averages those sums on the monthly `h0` tape.
The write calls begin at `micro_mg_cam.F90:3547`.

| Selection | Area numerator | Mass numerator | Shared weight |
|---|---|---|---|
| All layers | `SLFXCLD_ISOTM_NONSIM` | `SLFMASSXCLD_ISOTM_NONSIM` | `CLD_ISOTM_NONSIM` |
| Screened layers | `SLFXCLD_ISOTM` | `SLFMASSXCLD_ISOTM` | `CLD_ISOTM` |
| Original cloud top | `CT_SLFXCLD_ISOTM` | `CT_SLFMASSXCLD_ISOTM` | `CT_CLD_ISOTM` |
| Revised cloud top | `CTSTOP_SLFXCLD_ISOTM` | `CTSTOP_SLFMASSXCLD_ISOTM` | `CTSTOP_CLD_ISOTM` |

All 12 fields are dimensionless and use the `isotherms_mpc` dimension in
place of vertical level. For any one row, divide the corresponding monthly
numerator by its weight wherever the weight is positive. For example, the
screened monthly mass SLF is `SLFMASSXCLD_ISOTM / CLD_ISOTM`.

$$
\mathrm{SLF}_{\rm month}
 = \frac{\sum_{\rm step}\sum_{\rm selected\ layer} c\,f}
        {\sum_{\rm step}\sum_{\rm selected\ layer} c}.
$$

Zero weight means no valid sample. The weight for all or screened layers
can exceed one because the sums span layers. For a regional or annual
ratio, sum the numerator and weight separately with cell-area and calendar
month-duration weights, then divide. [compare_slf.py](compare_slf.py) uses
`gw` with evenly spaced longitudes and full Gregorian month durations.
It reports percentages for both SLFs and percentage-point differences.
The mass diagnostic averages local fractions. A ratio formed from monthly
mean liquid and ice mixing ratios estimates a different quantity.

### Supporting fields

| History fields | Calculation and interpretation |
|---|---|
| `MG_SADLIQ`, `MG_SADICE` | Monthly means of the unpacked `sadliq` and `sadice` by model level, in cm²/cm³. These are area densities without SLF cloud weighting. |
| `SADLIQXCLD_ISOTM`, `SADICEXCLD_ISOTM` | Sum $c A_l$ and $c A_i$ on the screened sample in the isotherm, then time-average. The `_NONSIM` versions use all layers. Divide by the matching cloud weight for conditional mean constituent areas. Taking a ratio of those mean areas gives a different statistic from averaging the instantaneous area SLF. |
| `BERGOXCLD_ISOTM`, `BERGSOXCLD_ISOTM` | Analogous cloud-weighted sums of grid-box MG2 rates `bergtot = berg` and `bergstot = bergs*lcldm` at `micro_mg2_0.F90:2434`. These are the WBF conversions from liquid to cloud ice and to snow, respectively. Their underlying rates are in kg/kg/s. The `_NONSIM` versions use all layers. |
| `CLDTAU` | Monthly mean of the per-layer $\tau$ proxy by model level. The masks use instantaneous $\tau$. |
| `CLD_SLF`, `CLD_SLF_NONSIM` | Monthly mean of the sum of cloud fractions by area-SLF bin, for screened and all layers respectively. |
| `CLD_ISOTM_SLF`, `CLD_ISOTM_SLF_NONSIM` | The same sums by area-SLF bin **and** temperature bin. Summing over `slfbins` recovers the corresponding `CLD_ISOTM` weight within output precision. |


## 4. Trace the freezing and secondary ice output for this case

The CAM changes above calculate diagnostic quantities. The 2005
[case recipe](prepare_case.sh) selects the aerosol-dependent OsloAero
freezing path with `use_hetfrz_classnuc=.true.` and `hetfrz_aer_scalfac=0.001D0`.
The case reads the previous five RaFSIP forests with `rafsip_on=.true.` and
uses CLUBB thresholds of 268.15 K and 238.15 K. The archived modification
to `check_energy.F90` supplies the nudging energy fix. These case choices
are distinct from the SLF equations.

1. [oslo_aero_hetfrz.F90](../components/cam/src/chemistry/oslo_aero/src/oslo_aero_hetfrz.F90)
   at lines 481 and 586 scales aerosol populations and fills `FRZIMM`,
   `FRZCNT` and `FRZDEP` with the respective black-carbon and dust rate sums.
   Their units are particles cm⁻³ s⁻¹.
2. `micro_mg_cam.F90:2479` packs these fields for MG2. In the enabled
   branch starting at `micro_mg2_0.F90:1643`, MG2 multiplies each rate by
   $10^6/\rho_{\rm air}$ to get particles kg⁻¹ s⁻¹. For immersion and
   contact it multiplies the number rate by a limited mean droplet mass
   `mi0l` to obtain the initial mass rate. The liquid-budget limiter can
   reduce these mass rates at lines 1997–2016. Deposition also enters MG2,
   using its own initial ice mass `mi0`.
3. In the RaFSIP block at `micro_mg2_0.F90:1758` the selected forest
   predicts secondary production using the local temperature, water
   contents, humidity and riming rates. The code sums collisional breakup
   (`BR_RATE`), droplet shattering (`DS_RATE`) and Hallett–Mossop
   (`HM_RATE`), then bounds the sum between 0 and 10 particles kg⁻¹ s⁻¹
   at line 1973. MG2 multiplies by its liquid cloud fraction `lcldm`
   for both the ice number tendency and the `NSACWIO` diagnostic. The
   forest also predicts separate mass-transfer terms in supported regimes.

All five case-selected process variables are monthly means on model levels.
MG2 produces the grid-box values at lines 2427–2459. CAM writes them at
`micro_mg_cam.F90:3587`, `:3599` and `:3693`.

| NetCDF field | Grid-box value output by MG2 | Units |
|---|---|---|
| `MNUCCTO` | `mnuccttot = mnucct*lcldm`, cloud water mass transferred by contact freezing | kg/kg/s |
| `NNUCCTO` | `nnuccttot = nnucct*lcldm`, contact freezing number rate | particles/kg/s |
| `MNUCCCO` | `mnuccctot = mnuccc*lcldm`, cloud water mass transferred by immersion freezing | kg/kg/s |
| `NNUCCCO` | `nnuccctot = nnuccc*lcldm`, immersion freezing number rate | particles/kg/s |
| `NSACWIO` | `nsacwitot = SIP_RATE*lcldm` with RaFSIP enabled, combined secondary ice number production | particles/kg/s |

## 5. Checks before interpreting the run

- The prepared case is a 512-rank Gregorian run for January–December 2005
  with ERA5 wind and surface-pressure nudging, temperature nudging disabled,
  historical prescribed SST and sea ice, COSP enabled and `RESUBMIT=0`.
  Its January restart comes from the Meyer configuration. Treat January
  separately when assessing adjustment after the freezing change.
- The Betzy build source list resolves `micro_mg2_0.F90` and `micro_mg_cam.F90`
  from `components/cam/src/NorESM`. The executable compiled successfully
  and CIME reports `BUILD_COMPLETE=TRUE` and `BUILD_STATUS=0`. The case audit
  passed on the settings, restart, prescribed SST and ice, ERA5 files and
  five forest inputs.
- [test_slf.py](test_slf.py) verifies the analytic liquid area, ratio guards,
  history field wiring, top selection and 11 SLF bin edges.
  [test_slf_columns.py](test_slf_columns.py) checks all eight numerators,
  four weights and histogram closure against independent calculations on
  512 synthetic 32-level columns. The three
  [analysis tests](test_compare_slf.py) also passed. The first true model
  time step and written NetCDF records remain unverified.
- An inherited MG2 edge case is visible at `micro_mg2_0.F90:3347` and
  `:3392`. At exactly `qsmall = 1e-18` kg/kg the effective-radius blocks
  enter while the size routines require a strictly larger mass and can
  return slope zero. The new liquid-area function guards its own division.
  The effective-radius calculation precedes it and still uses the slope.
- Both top rules operate on diagnosed **layer** optical depth with the
  same cloud eligibility and isotherm criteria. Compare the accompanying
  cloud weights when comparing `CT` and `CTSTOP`, because the opaque stop
  changes sample coverage. The two retained output definitions support
  comparisons within this run. A freezing comparison with the archived
  Meyer run requires a matched SLF definition, and the old uncorrected
  area field uses a different calculation.

For the first available `h0` file, [check_history.py](check_history.py)
checks field presence, per-cell histogram closure, sample limits, and
the five process magnitudes. For the completed year,
[compare_slf.py](compare_slf.py) reports both SLFs and contrasts by
sampling method, including January, February–December and the full year.
The [experiment guide](README.md) contains the Betzy analysis commands.
