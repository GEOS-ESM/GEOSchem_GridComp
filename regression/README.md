# Chemistry regression tests

Standalone MAPL3 regression cases for the Chemistry components. One so far, `pchem-sa`, for PCHEM (`../GEOSpchem_GridComp/GEOS_PChemGridComp.F90`). The case runs PCHEM under a configurable `Root`, with its imports supplied from a restarted data gridcomp and `Q` from a stand-in for Moist, and compares the resulting checkpoints against a stored baseline. The plan is step 8 of `../GEOSpchem_GridComp/mapl3-porting-notes.md`.

| Case       | Component run | States compared by ctest                         | Status |
|------------|---------------|--------------------------------------------------|--------|
| `pchem-sa` | PCHEM         | PCHEM import, internal, export; DataMoist internal (`Q`) | matches the MAPL2 capture (cmpchk.py, zero diff, 2026-12-01); regression data in `~/regression-data` only (2026-12-01), not on /ford1 or in the CircleCI regression image; reproduced bit for bit by a ctest run (2026-12-01) |

The case is listed in `cases.txt` and registered by `CMakeLists.txt` through `esma_add_regression_tests` (`NAME pchem`; ctest label `REGRESSION`, test name = case name). `CMakeLists.txt` is added by `add_subdirectory(regression)` in `../CMakeLists.txt`.

## Setup (`pchem-sa`)

- **Geometry**: C12 cubed sphere, 181 levels (C12L181), model vertical grid defined by the `PLE` field (`root.yaml`).
- **Layout**: 6 MPI tasks (`mapl.yaml`, `run_case.cmake`).
- **Logging**: `mapl.yaml` loads `logging.yaml` (`pflogger:`), which sets the `MAPL` logger to ERROR and logs to the console only (as the GWD and Moist cases).
- **Clock**: one 20-minute step (`PT20M`) from `2000-04-14T21:20:00` (`cap_restart.yaml`); the final checkpoint is written at 21:40 (`checkpoints/last`). PCHEM runs on the cap's step (MAPL2: `PCHEM_DT: 1200`, equal to the heartbeat).
- **No ExtData**: `run_extdata: false`. **History only activates exports**: `run_history: true` with a `HIST` collection (`history.yaml`) whose start is after the cap stop, so it never writes a file.
- **Climatology**: `run_case.cmake` copies `species.data` from the regression-data directory into the run directory (`pchem_clim: species.data`, `pchem_clim_years: 48`).
- **Registry**: PCHEM's `SetServices` reads `Chem_Registry.rc` from the working directory to check `doing_PC`. The case holds a copy with only the PC entries of `../Shared/Chem_Base/Chem_Registry.rc`.

Gridcomp hierarchy and connections (`cap_gridcomp.yaml`, `root.yaml`):

```
CAP (libMAPL.cap; ExtData off, History activates exports only)
└── Root (libconfigurable_gridcomp; C12L181 geometry)
    ├── DataForPCHEM (libconfigurable_gridcomp)
    │     internal: PLE, TROPP, connected to PCHEM's imports
    ├── PCHEM (libGEOSpchem_GridComp)
    │     export: TRCHEM (service provider), imported by DataMoist
    │     import: TRADV, TRDIFF, MTR, TRANA (service subscriptions, unconnected)
    └── DataMoist (libconfigurable_gridcomp)
          internal: Q, subscribed to PCHEM's TRCHEM (items: [Q])
```

Children of `Root`:

- `PCHEM` (`pchem.yaml`): internal state (`OX`, `N2O`, `CFC11`, `CFC12`, `HCFC22`, `CH4`, `AOA`) restarted from `checkpoints/2000-04-14T21:20:00/PCHEM_internal.nc`; import, internal and export checkpoints.
- `DataForPCHEM` (`data-for-pchem.yaml`): PCHEM's two imports, `PLE` and `TROPP`. `O3AINC` is not registered with `ALLOW_PCHEM_AINC_UPDATE: 0`.
- `DataMoist` (`data-moist.yaml`): `Q` (`standard_name: specific_humidity`), subscribed to `TRCHEM` as Moist subscribes it. PCHEM finds it in the bundle by standard name (`get_chem_updated_q`) and updates it in place, so `DataMoist`'s internal checkpoint holds PCHEM's water update. In MAPL2, PCHEM changed its `Q` import, which Moist had made friendly to `CHEMISTRY`.
- The `TRADV`, `TRDIFF`, `MTR` and `TRANA` subscriptions from `<X>_SERVICES` have no provider in the case and are left unconnected, as Moist's in `moist-gfdl1m-gf-uw-sa`.

Settings (`pchem.yaml`), from the MAPL2 capture's `~/AGCM.rc`:

- `RATS_PROVIDER: PCHEM` and `ANALYSIS_OX_PROVIDER: PCHEM` (so `OX_SERVICES` must contain `TRANA`).
- `H2O_ProdLoss: 0`, `ALLOW_PCHEM_AINC_UPDATE: 0`.
- Every `<X>_RELAXTIME` (`OX`, `CH4`, `N2O`, `CFC11`, `CFC12`, `HCFC22`, `H2O`) `259200.`.
- `<X>_SERVICES`: MAPL2's `<X>_FRIENDLIES` converted (`../GEOSpchem_GridComp/mapl3-friendlies-to-services.md`): `OX` `[TRADV, TRDIFF, MTR, TRANA]`, the other five species `[TRADV, TRDIFF, MTR]`, none for `AOA`.
- Orbit: `EOT: true`, `ORBIT_ANAL2B: true`; the other orbit keys at the code defaults.
- Everything else at the code defaults: no `<X>_PCRIT`, `<X>_DELP`, `<X>_FIXED_VALUE` or `OX_TROPP_OFFSET`. With 181 levels, `H2O_DELP` and `OX_DELP` default to 2000 Pa.

Exports (`history.yaml`): the 21 PCHEM writes in this configuration, every export but `H2O_PCRIT`, which only `UPDATE_H2O_PL` fills. The list comes from reading the code and has not been checked with a sentinel run (a one-off run that sets every export's fill to a sentinel, as for Moist).

## Baselines

### MAPL2 reference capture (`~/input/pchem/C12L181`, made 2026-12-01)

- **Plan** (`../GEOSpchem_GridComp/mapl3-porting-notes.md`, step 0): GEOSgcm v11.11.0 (GEOSchem_GridComp v2.1.0), C12L181, `COMPONENT_TO_RECORD: PCHEM`, `TEST_FRAMEWORK: .true.`, `TARGET_TIME: '2000-04-14 21:20:00'`, run from 21:00. PCHEM's import, internal and export states before and after its Run, converted to the new cubed-sphere file layout with `GEOS_Restart_Utilities/convertOldCStoNewCS.py`.
- **Run configuration**: `~/AGCM.rc` and `~/HISTORY.rc` (2026-12-01), which must match `pchem.yaml`. `HISTORY.rc` requests every PCHEM export (MAPL2 allocates exports only when they are requested). Moist's `Q` must be friendly to `CHEMISTRY`, or MAPL2 skips the water update; in this capture it was (`Q` differs between the "before" and "after" import, `PLE` and `TROPP` do not), and the case's final `DataMoist` `Q` equals the "after" `Q`. `HEARTBEAT_DT` (1200) and the start time are set in the experiment's `CAP.rc`.
- **Used for**:
  - The restarts in `checkpoints/2000-04-14T21:20:00/`: `DataForPCHEM_internal.nc` and `DataMoist_internal.nc` are both copies of the "before" import (`PLE`, `TROPP`, `Q`); each data component reads only its own fields from it. `PCHEM_internal.nc` is the "before" internal.
  - The MAPL2-vs-MAPL3 check done by `cmpchk.py` against the "after" states (see below).
  - `species.data`: the experiment's climatology file (48 years, 1979–2026), copied as is.
- **Refresh alarm**: MAPL2 read the climatology at its first step (21:00) and not at 21:20, while the case reads it at its first step (21:20). The bracketing months are the same, so the stored climatology should be too.

### ctest baselines

- `checkpoints/last/*.nc` in the case's regression-data directory: output of the MAPL3 port itself, from the run (ifx Debug, 2026-12-01) that matched the MAPL2 capture.
- `run_case.cmake` compares every `*.nc` in the baseline's `checkpoints/last` with the run's (`compare_results`, NaNs equal), excluding `lons`, `lats`, `corner_lons`, `corner_lats`. The comparison must be exact, and runs only for IntelLLVM (ifx) builds.

## Regression data

`esma_add_regression_tests` sets the data directory at configure time to `$LOCAL_REGRESSION_DATA_DIR/GEOSagcm_GridComp/GEOSphysics_GridComp/GEOSchem_GridComp/GEOSpchem_GridComp`, or the same path under `<build>/regression-data/` (synced from S3) if `LOCAL_REGRESSION_DATA_DIR` is unset. Layout:

```
GEOSpchem_GridComp/
  species.data                  # climatology, copied into the run directory
  pchem-sa/checkpoints/
    2000-04-14T21:20:00/
      DataForPCHEM_internal.nc  # restarts, copied into the run directory
      DataMoist_internal.nc
      PCHEM_internal.nc
    last/
      PCHEM_import.nc           # ctest baseline
      PCHEM_internal.nc
      PCHEM_export.nc
      DataMoist_internal.nc
```

If the case's data directory is missing, `run_case.cmake` prints "Regression data not found ... skipping" and the test passes without running. If `species.data` is missing, `copy_file` stops the test with an error.

## Running

```
ctest -R pchem-sa
```

### Comparing against MAPL2 with `cmpchk.py`

After a run, `pchem-sa/cmpchk.py`, run from the run directory, compares `checkpoints/last/PCHEM_<state>.nc` with the MAPL2 "after" capture (`PCHEM_<state>_after_runPhase1.nc`), and `DataMoist_internal.nc`'s `Q` with the capture's `Q` "after" import. It prints, per variable, the min, max and L2 norm of the difference. Undefined points are left out: MAPL2's (`1.0e15`) are the capture's `_FillValue` and masked on read, MAPL3's (`-huge`) are masked explicitly. So `TTO3` where `TROPP` is undefined (MAPL2 `1.0e15`, MAPL3 `MAPL_UNDEF`) is not reported. `baseline_dir` points at `/home/pchakrab/input/pchem/C12L181/after/new-style`; edit it to point at your copy. The script needs `numpy` and `netCDF4` (e.g. after `module load ifx-stack`).

## What `pchem-sa` does not test

From the branches in `../GEOSpchem_GridComp/GEOS_PChemGridComp.F90` and the settings above.

Routines and options:

- `AINC_UPDATE` and the `O3AINC` import (`ALLOW_PCHEM_AINC_UPDATE: 0`).
- `UPDATE_H2O_PL` (`H2O_ProdLoss: 0`). This also skips reading `H2OprRate`/`H2OlsRate` in `read_clim_species` and allocating them in `Initialize`, and leaves `H2O_PCRIT` unwritten.
- PCHEM not being the RATs provider (no exports registered; `Run` only advances age of air).
- The "not ACTIVE" path in `SetServices` (`doing_PC` false).
- `#ifdef PRINT_STATES`, `#ifdef DEBUG` and the `#if 0` block.

Branches in `UPDATE`:

- Production and loss (`<X>_RELAXTIME <= 0`): every relaxation time is positive, and with `pchem_clim_years: 48` the mode is not allowed. So the single-year paths are untested too: reading and broadcasting `MNPL`, and `begClimYear = endClimYear = 1` in `read_clim_header`.
- `<X>_FIXED_VALUE`.
- The `LM == 72` defaults and, with them, the legacy `DELP == 5000` branches for H2O (`PCRIT` 20000) and OX (fixed `PCRIT` ramp). The case tests H2O's capped-`PCRIT` branch, OX's `TROPP_OFFSET` branch, and the "relaxed by TAU everywhere" branch for `CH4`, `N2O`, `CFC11`, `CFC12` and `HCFC22`.

Time handling in `Run`:

- The refresh alarm `REFRESH_PCHEM_SPECIES` rings at the first step, and later at mid-month. One step on 2000-04-14 reads once and never reaches the mid-month refresh.
- The clock-rewind check (`currTime < lastTimeHere`, the replay case).
- In April, none of the January/December wrap-around adjustments to `INDX1`/`INDX2`.
- Year clamping before `begClimYear` or after `endClimYear`: 2000 lies inside `species.data`'s 1979–2026.

Diagnostics that may not be exercised:

- `TTO3`'s `MAPL2_UNDEF` branch, only if `TROPP` has undefined points.
- The mesospheric ozone ramp (`PL < 100 Pa`), only if L181's top layers lie below 100 Pa (*Unverified*).

Failure paths: none of the error exits (root read failures and the broadcast status, `NSPECIES`/`climYears` mismatches, the `TRANA` check, unknown `<X>_SERVICES` entries).

Services: the `TRADV`, `TRDIFF`, `MTR` and `TRANA` subscriptions have no provider, so the species are never seen by transport or analysis. `TRCHEM` is tested with one subscriber and one field.
