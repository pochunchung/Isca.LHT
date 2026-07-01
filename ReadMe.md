# Isca — UCSC Feldl Group Fork

This is a fork of [Isca](https://github.com/ExeClim/Isca), the idealized global
atmospheric modelling framework built on GFDL's spectral dynamical core.  Two
features have been added on top of the upstream codebase:

1. **Prescribed moisture advection tendencies** — replace online moisture
   transport with tendencies read from a NetCDF file, enabling controlled
   latent-heat-transport perturbation experiments.
2. **Thermodynamic sea ice** — a Stefan-type prognostic ice layer coupled to
   the slab ocean mixed layer.

For general Isca installation, environment setup, and usage, see the
[upstream documentation](https://github.com/ExeClim/Isca).  This README
focuses on the two new features.

---

## 1. Prescribed Moisture Advection Tendencies

### Overview

In the standard configuration the spectral dynamical core computes horizontal
and vertical moisture advection online every timestep.  With this feature
enabled those tendencies are instead interpolated from a pre-computed NetCDF
file, effectively freezing the moisture transport at a reference state while
all other processes (radiation, convection, boundary layer) continue to evolve
freely.  This allows, for example, a perturbed-SST or elevated-CO2 run to be
compared against a run that shares the same moisture transport as the
reference climate.

### Namelist parameters

Add to `spectral_dynamics_nml`:

| Parameter | Type | Default | Description |
|---|---|---|---|
| `do_q_prescribed` | logical | `.false.` | Enable prescribed moisture advection |
| `prescribe_q_vert` | logical | `.true.` | Also prescribe the vertical tendency; `.false.` = horizontal-only (vertical advection left online) |
| `q_prescribed_additive` | logical | `.false.` | `.true.` = add the prescribed tendency on top of the model's online tendency; `.false.` = replace it |
| `q_prescribed_file` | string | `'q_prescribed'` | Forcing file name (no path, no `.nc`) |
| `q_prescribed_field_hori` | string | `'dt_q_adv_hori'` | Forcing-file variable name for the horizontal tendency |
| `q_prescribed_field_vert` | string | `'dt_q_adv_vert'` | Forcing-file variable name for the vertical tendency |

The forcing file must be placed in the run's `INPUT/` directory.  The Isca
`Experiment` framework handles this automatically when the file path is
included in `exp.inputfiles`.

> **Field names.** The default read-names `dt_q_adv_hori`/`dt_q_adv_vert` differ
> from the *diagnostic* output names `dt_q_hori`/`dt_q_vert` (see Diagnostics
> below). A forcing file built from the saved diagnostics therefore contains
> variables named `dt_q_hori`/`dt_q_vert`, so set `q_prescribed_field_hori` /
> `q_prescribed_field_vert` to match the variable names in your forcing file —
> the runscripts in this directory set them to `dt_q_hori`/`dt_q_vert`.

### Diagnostics

Two fields are available from the `dynamics` module regardless of whether
forcing is prescribed or online:

| Field | Units | Description |
|---|---|---|
| `dt_q_hori` | kg/kg/s | Horizontal moisture advection tendency |
| `dt_q_vert` | kg/kg/s | Vertical moisture advection tendency |

### Demo runscripts

These two no-sea-ice scripts illustrate the basic prescribe-then-read mechanism
without the climatology machinery; for multi-year perturbation experiments use
the climatological workflow described next.

**`demo_baseline.py`** — runs MiMA for 7 months from a cold start and writes
`dt_q_hori` and `dt_q_vert` as **daily means** to a diagnostic file called
`q_advection`.  This file is the forcing input for the prescribed run.

```python
# Key namelist entry
'spectral_dynamics_nml': {
    ...
    'do_q_prescribed': False,
}

# Key diagnostic (daily means, stamped at day midpoints)
diag.add_file('q_advection', 1, 'days', time_units='days')
diag.add_field('dynamics', 'dt_q_hori', time_avg=True, files=['q_advection'])
diag.add_field('dynamics', 'dt_q_vert', time_avg=True, files=['q_advection'])
```

**`demo_prescribed_lht.py`** — runs MiMA for 1 month (month 6) prescribing the
tendencies from `demo_baseline`'s `q_advection.nc` files.  Because daily means
sit at day midpoints (no record lands exactly on a month boundary), it
concatenates months 5–7 so the interpolator has bracketing records on both
sides of the prescribed window, and starts from the month-5 restart.

```python
# Key namelist entries
'spectral_dynamics_nml': {
    ...
    'do_q_prescribed'         : True,
    'q_prescribed_file'       : 'q_advection',
    'q_prescribed_field_hori' : 'dt_q_hori',
    'q_prescribed_field_vert' : 'dt_q_vert',
}
```

The prescribed run length must not exceed the time coverage of the forcing
file, and the forcing must bracket every timestep (hence the trailing buffer
month above).

### Production workflow: daily climatological forcing

> **Demo vs. production.** The scripts in this directory are a self-contained,
> public demonstration of the methodology. The full multi-decadal production
> runs used for the published experiments are maintained separately under
> `Isca/exp/exp_presLHT/`.

For multi-year prescribed-Q experiments — particularly perturbation studies
where the goal is the time-mean response to a change in moisture transport —
the recommended workflow uses a daily climatology of the moisture tendencies
rather than the synoptic time series from a specific baseline year. A
climatology cycles deterministically each year, so the prescribed run is forced
identically every year rather than chasing a specific baseline trajectory; the
magnitude and symmetry of the residual bias still depend on configuration (see
Limitations).

The pipeline (sea-ice configuration shown). Run from
`exp/test_cases/prescribed_q/`:

```bash
cd exp/test_cases/prescribed_q/

python baseline_clim_ice.py          # free MiMA baseline with sea ice;
                                     # saves daily-mean dt_q_hori, dt_q_vert
python build_climatology.py ice      # day-of-year climatology averaged over a
                                     # configurable window past spin-up
                                     # (--start-year/--end-year, default 30-40)
python test_clim_prescribed_ice.py   # prescribed run forced with the tiled
                                     # climatology, branched from a baseline
                                     # restart
```

Run the same pipeline for the perturbed climate (the `_2xco2` scripts), then
quantify the result with `analyze_symmetry.py` — see "Quantifying steady-state
bias: the symmetry test" below.

`baseline_clim_ice.py` writes daily-mean tendencies via `time_avg=True` rather
than instantaneous snapshots — the diurnal cycle is averaged into each daily
record, which is the right behavior for building a climatology. `build_climatology.py`
groups the daily output by day-of-year and averages across years, producing a
360-record forcing file. `tile_climatology()` (also in `build_climatology.py`)
repeats the single-year file across the prescribed run period with shifted
absolute time coordinates so the FMS interpolator can read it sequentially.

A 1-year buffer is tiled on each side of the prescribed run to ensure the
interpolator has bracketing records at the start and end of the run; without
it, the daily-mean midpoint timestamps cause the interpolator to fail at the
last day of the run.

### Limitations and intended use

**Intended use.**  This feature is designed for comparing the *time-mean* or
*statistical* properties of perturbation experiments (e.g. elevated CO₂ or
perturbed SSTs) against a control, where moisture transport is held fixed.  It
is not designed to reproduce individual trajectories of the baseline run.

**Climate drift in long prescribed runs.**  Prescribing moisture transport
freezes the divergence field computed from the reference climate.  As the
model state evolves in response to the perturbation, the prescribed transport
becomes increasingly inconsistent with the model's thermodynamic state.  This
mismatch can trigger systematic changes in convection, drying or moistening
trends, and eventually moisture depletion in parts of the troposphere.  For
this reason, prescribed-q runs are best interpreted in terms of their
time-mean response relative to the forcing period, not as long-term climate
simulations.  Whether the resulting bias *cancels* in a perturbation difference
(e.g. 2×CO₂ − 1×CO₂) is not guaranteed and depends on the surface
configuration: with interactive sea ice the ice-albedo feedback can amplify the
bias differently between climates and break the cancellation at multidecadal
timescales.  Nudging the ice toward a reference state (`do_nudge_ice`, with
`do_nudging_correction` for global energy conservation; see Section 2)
suppresses that feedback.  The symmetry test below quantifies the cancellation
for a given configuration.

**Negative specific humidity.**  When the prescribed divergence locally
exceeds moisture sources, the model's `sphum` field can go negative.  This
concentrates in the descending branch of the Hadley cell (the subtropical
free troposphere, roughly 500–800 hPa), where the climatological mean state
is naturally dry — there is little moisture margin between the prescribed
transport and the local thermodynamic state.  The model does not enforce a
non-negativity floor for grid tracers; this is not a code bug but a physical
consequence of prescribing transport that has become inconsistent with the
model state.  Local hole-filling schemes do not help with the deepest cases,
because the negatives sit in regions where surrounding cells are also too dry
to borrow from.

The magnitude of these negatives — and of the prescribed-q bias more generally
— is sensitive to the experimental configuration, so the degree to which the
bias cancels in a perturbation difference is not something to assume; use the
symmetry test below to assess it for a given setup.

**Implementation correctness.**  The prescribed tendencies are applied
faithfully: a roundtrip check (`check_prescribed_tendency.py`) confirms that
the monthly-mean diagnosed `dt_q_hori`/`dt_q_vert` fields in a prescribed run
match the forcing file to within ~5×10⁻¹⁰ kg kg⁻¹ s⁻¹, consistent with
float32 rounding in the stored tendency values.

### Quantifying steady-state bias: the symmetry test

The prescribed-q methodology introduces some bias relative to a free-running
model — the prescribed transport eventually conflicts with the model's
evolving state. For perturbation studies (e.g. 1×CO₂ vs. 2×CO₂) the practical
question is not whether this bias is zero but whether it *cancels in the
diagnosed response*:

```
true_response       = free_2x        − free_1x
diagnosed_response  = prescribed_2x  − prescribed_1x
contamination       = diagnosed − true = error_2x − error_1x
```

If the bias has similar magnitude and spatial pattern in 1×CO₂ and 2×CO₂
prescribed runs, the contamination is small and the diagnosed response
faithfully reflects the true climate response. `analyze_symmetry.py`
quantifies this for the four key fields (surface temperature, precipitation,
zonal-mean atmospheric temperature, zonal-mean specific humidity) by
computing pattern correlations and contamination/signal RMS ratios.

The full symmetry workflow (run from `exp/test_cases/prescribed_q/`):

```bash
cd exp/test_cases/prescribed_q/

python baseline_clim_ice.py            # 1×CO₂ baseline
python build_climatology.py ice
python test_clim_prescribed_ice.py     # 1×CO₂ prescribed

python baseline_clim_ice_2xco2.py      # 2×CO₂ baseline (co2ppmv = 600)
python build_climatology.py ice_2xco2
python test_clim_prescribed_ice_2xco2.py

python analyze_symmetry.py             # quantitative symmetry diagnostic
```

Interpretation guide (printed by `analyze_symmetry.py`): contamination/signal
< ~0.2 means symmetry holds well; pattern correlation between the two
errors > ~0.7 means the bias has the same shape in both runs; pattern
correlation between diagnosed and true response > ~0.9 means the diagnosed
response is faithful.

### Implementation notes

**`src/atmos_spectral/model/spectral_dynamics.F90`** — new namelist
parameters; interpolator initialisation for two `interpolate_type` objects
(horizontal and vertical tendency); prescribed forcing branch in
`update_tracers`; diagnostic registration for `dt_q_hori` / `dt_q_vert`.

**`src/atmos_shared/interpolator/interpolator.F90`** — two fixes required for
this use case:

- *Calendar string mismatch*: the FMS diag manager writes `360_day` but the
  interpolator only accepted `thirty_day_months`.  Both strings are now
  accepted.
- *Spurious vertical remapping*: a new `INTERP_NONE` option bypasses vertical
  remapping entirely.  Without it, passing spatially-varying `p_half` to the
  interpolator causes remapping from the file's 1-D reference pressures to the
  model's actual pressures, mixing adjacent sigma levels and producing large
  errors when surface pressure is non-uniform.

---

## 2. Thermodynamic Sea Ice

### Overview

A Stefan-type prognostic sea ice model is coupled to the slab ocean mixed
layer.  When surface temperature falls to the freezing point, ice grows
downward; the ice thickness evolves according to the conductive heat flux
through the ice layer and a prescribed basal ocean heat flux.  The ice albedo
is applied directly in the mixed-layer surface energy balance.

The ice thickness can optionally be **nudged** toward a target field
(`do_nudge_ice`), relaxing the model ice to a reference state on a timescale
`thermo_ice_nudge_timescale`.  Because the nudging flux is a non-conservative
source/sink, `do_nudging_correction` compensates its area-weighted global mean
with a uniform flux applied over the ice-free region, so the scheme conserves
global energy.  The applied nudging flux and the correction are written as the
`ice_nudge_flux` / `ice_nudge_correction` diagnostics (with `_avg` global-mean
scalars).  Note the correction is state-dependent — its global mean differs
between climates — so it does not fully cancel in a perturbation difference; the
`ice_nudge_correction_avg` diagnostic lets you quantify that residual.

### Namelist parameters

Add to `mixed_layer_nml`:

| Parameter | Type | Default | Description |
|---|---|---|---|
| `do_thermo_ice` | logical | `.false.` | Enable thermodynamic sea ice |
| `do_explicit` | logical | `.false.` | Explicit (vs. implicit) timestepping |
| `thermo_ice_albedo` | real | `0.4` | Albedo of ice-covered surface |
| `t_surf_freeze` | real | `TFREEZE` | Freezing temperature of surface water (K) |
| `t_thermo_ice_base` | real | `TFREEZE` | Temperature at base of ice (K) |
| `L_thermo_ice` | real | `3e8` | Latent heat of fusion (J m⁻³) |
| `k_thermo_ice` | real | `2.0` | Thermal conductivity of ice (W m⁻¹ K⁻¹) |
| `thermo_ice_basal_flux_const` | real | `120.0` | Ocean–ice basal heat flux coefficient (W m⁻² K⁻¹) |
| `do_var_thermo_ice_albedo` | logical | `.false.` | Variable albedo as a function of ice thickness |
| `do_nudge_ice` | logical | `.false.` | Nudge ice thickness toward a target file |
| `nudge_ice_file_name` | string | `'nudge_ice'` | Nudging target file name |
| `nudge_ice_field` | string | `'nudge_ice'` | Field name within nudging file |
| `thermo_ice_nudge_timescale` | real | `2592000.` | Nudging timescale (s); default 30 days |
| `time_varying_nudge_ice` | logical | `.true.` | Time-varying nudging target |
| `do_nudging_correction` | logical | `.false.` | Compensate the global mean of the ice-nudging flux with a uniform flux over the ice-free region (conserves global energy) |
| `correct_nh_only` | logical | `.false.` | Apply that correction only over the NH ice-free region |
| `read_const_correct` | logical | `.true.` | On restart, read `const_correct` from `mixed_layer.res` (else initialise to 0) |
| `read_nudge_out` | logical | `.true.` | On restart, read `nudge_out` from `mixed_layer.res` (else initialise to 0) |
| `do_prescribe_albedo` | logical | `.false.` | Prescribe surface albedo from file |
| `albedo_file_name` | string | `'albedo'` | Prescribed albedo file name |
| `albedo_field` | string | `'albedo'` | Field name within albedo file |
| `time_varying_albedo` | logical | `.true.` | Time-varying prescribed albedo |
| `thin_ice_melt` | logical | `.true.` | Allow thin ice to melt completely |

### Diagnostics

Use these **registered diag-field names** in your diag table (all in the
`mixed_layer` module). They differ from the internal Fortran variable names —
notably the ice thickness/flux are registered as `h_ice`/`flux_ice`, **not**
`h_thermo_ice`/`flux_thermo_ice`. The FMS diag manager silently ignores
unrecognized field names (writing only a note to the log), so a mistyped name
yields no output and no error — double-check against this table.

| Field | Module | Description |
|---|---|---|
| `ice_conc` | `mixed_layer` | Sea-ice concentration (fraction) |
| `h_ice` | `mixed_layer` | Sea-ice thickness (m) — internal var `h_thermo_ice` |
| `flux_ice` | `mixed_layer` | Conductive heat flux through ice (W m⁻²) — internal var `flux_thermo_ice` |
| `t_ml` | `mixed_layer` | Mixed-layer (ocean) temperature (K) |
| `albedo` | `mixed_layer` | Surface albedo |
| `ice_nudge_flux` | `mixed_layer` | Ice-nudging heat flux (W m⁻²) — internal var `nudge_out` |
| `ice_nudge_correction` | `mixed_layer` | Energy-conservation correction flux over the ice-free region (W m⁻²) — internal var `const_correct` |
| `ice_nudge_flux_avg` | `mixed_layer` | Area-weighted global mean of `ice_nudge_flux` (scalar, W m⁻²) |
| `ice_nudge_correction_avg` | `mixed_layer` | Area-weighted global mean of `ice_nudge_correction` (scalar, W m⁻²) |

### Usage notes

- Thermodynamic sea ice requires `mixed_layer_bc = .true.` in
  `idealized_moist_phys_nml`.
- The demo scripts (`demo_baseline.py`, `demo_prescribed_lht.py`) use
  `do_thermo_ice = .false.` and `do_explicit = .false.`.  The production
  prescribed-Q scripts (`baseline_clim_ice.py`, `test_clim_prescribed_ice.py`,
  and the `_2xco2` variants) demonstrate a working sea-ice configuration:
  `do_thermo_ice = .true.`, `do_explicit = .true.`, `thermo_ice_albedo = 0.45`.
- With `do_nudge_ice = .true.`, the nudging file must be placed in `INPUT/`
  (add it to `exp.inputfiles`).

### Implementation notes

**`src/atmos_spectral/driver/solo/mixed_layer.F90`** — ice thickness
prognostic (`h_thermo_ice`); Stefan conduction scheme; basal ocean heat flux
parameterisation; ice albedo; optional ice-nudging and prescribed-albedo
branches; global energy-conservation correction for the nudging flux.

**`src/atmos_spectral/driver/solo/idealized_moist_phys.F90`** — updated
interface to pass ice-related state to and from the mixed layer; updated
`mixed_layer` call signature.

---

## Modified files summary

| File | Feature |
|---|---|
| `src/atmos_spectral/model/spectral_dynamics.F90` | Prescribed moisture advection |
| `src/atmos_shared/interpolator/interpolator.F90` | Prescribed moisture advection (bug fixes) |
| `src/atmos_spectral/driver/solo/mixed_layer.F90` | Thermodynamic sea ice |
| `src/atmos_spectral/driver/solo/idealized_moist_phys.F90` | Thermodynamic sea ice |
