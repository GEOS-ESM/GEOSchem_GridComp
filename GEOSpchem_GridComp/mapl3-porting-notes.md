# GEOS_PChemGridComp MAPL3 porting plan

Status (2026-11-30): steps 0 (code sync only; MAPL2 capture not done) and 1 to 7 done, on branch `feature/pchakrab/merge-develop-pchem` (off `release/MAPL-v3`). D1 to D5 decided; D6 open. `Chem_Base` and `GEOSpchem_GridComp` build (2026-11-30); not run yet.

Derived from the Moist notes (`GEOSgcm_GridComp`: `GEOSagcm_GridComp/GEOSphysics_GridComp/GEOSmoist_GridComp/mapl3-porting-notes.md`, `mapl3-friendlies-to-services.md`), the Radiation notes (`@GEOSradiation_GridComp/mapl3-porting-notes.md` and those of `GEOSirrad_GridComp`, `GEOSsolar_GridComp`, `GEOSsatsim_GridComp`), the GOCART2G notes (`SU2G_GridComp`, `CA2G_GridComp`, `NI2G_GridComp`), the "Porting to MAPL3" rules in the `GEOSgcm_GridComp` `AGENTS.md`, and this repository's `docs/ARCHITECTURE.md`. Their general lessons are not repeated here.

## Reference files
- Template component: `@GEOSradiation_GridComp/GEOSsolar_GridComp/GEOS_SolarGridComp.F90` (orbit, insolation, grid coordinates, private state), `GEOSmoist_GridComp/GEOS_MoistGridComp.F90` (`COND` rows on module logicals, service imports and a provided service).
- Service provider: `MTR` in `GEOS_MoistGridComp.F90` (SetServices, Run); `TRADV` in `@FVdycoreCubed_GridComp/DynCore_GridCompMod.F90`; field identity from `standard_name`: `get_short_name` in `@FVdycoreCubed_GridComp/fv_shared.F90`.
- Service subscriber in a data component: `@FVdycoreCubed_GridComp/regression/adv-dyn/data-moist.yaml`.
- Standalone case: `GEOSphysics_GridComp/regression/moist-gfdl1m-gf-uw-sa/` and its `README.md`; `GEOSgwd_GridComp/regression/` for a component-local `regression/` directory.

## Code overview (MAPL2)
- SetServices: loads the Chemistry registry and registers only generic services if `doing_PC` is false. Reads `ALLOW_PCHEM_AINC_UPDATE` (second run method `AINC_UPDATE`, import `O3AINC`), the seven `<X>_FRIENDLIES` keys, `ANALYSIS_OX_PROVIDER` (asserts `OX_FRIENDLIES` contains `ANALYSIS`) and `RATS_PROVIDER`. Imports `PLE`, `Q`, `TROPP`. Internals `OX`, `N2O`, `CFC11`, `CFC12`, `HCFC22`, `CH4` (only when `RATS_PROVIDER` is `PCHEM`) and `AOA`, all `FRIENDLYTO` a run-time list. Exports (only when `RATS_PROVIDER` is `PCHEM`): `OX_TEND`, `H2O_TEND`, `<X>_PROD`/`<X>_LOSS` for seven species, `O3`, `O3PPMV`, `TO3`, `TTO3`. Private state `T_Pchem_STATE` via `ESMF_UserCompSetInternalState`.
- Initialize: root reads the header of the netCDF climatology (`pchem_clim`, `pchem_clim_years`), broadcasts dimensions, latitudes and levels; creates the component alarm `REFRESH_PCHEM_SPECIES` ringing at once.
- Run: `DT` from the MAPL run alarm's interval; `MAPL_ClimInterpFac` time weights; on the refresh alarm (or a clock rewind) root reads the two bracketing months and `MPI_Bcast`s them, and the alarm is moved to the next mid-month. `UPDATE` per species (fixed value, production/loss, or relaxation to climatology), latitude then pressure interpolation (`INTERP_NO_EXTRAP`, around `MAPL_INTERP`). Water: only if `MAPL_VerifyFriendly(IMPORT,'Q','CHEMISTRY')`, updates the `Q` import in place (`UPDATE` or `UPDATE_H2O_PL`). Ozone diagnostics need `MAPL_SunGetInsolation` with the MAPL orbit. `AOA` ages every step.
- `AINC_UPDATE`: adds the `O3AINC` increment to `OX` (offline use only).

## PCHEM-specific MAPL3 issues
1. **The two MAPL2 versions differ.** The file on `release/MAPL-v3` stops at `638f24b` (2025-03-25). `develop`, which v11.11.0 (GEOSchem_GridComp v2.1.0) uses, has four later commits (`4d42722` .. `f9561ab`, 2026-09-13 to 09-21): exports `OX_PCRIT`, `H2O_PCRIT`; `LM == 72` branches with `_DELP`/`_PCRIT` defaults; an `OX_TROPP_OFFSET` relaxation; a smooth day/night ramp in the mesospheric ozone. A MAPL2 capture from v11.11.0 cannot match a port of the older file (D1).
2. **Chemistry registry.** `Chem_Base` was not built on this line (now a subset is, D2). PCHEM uses only `Chem_RegistryCreate`/`Destroy` and `doing_PC`; `Chem_RegistryMod.F90` uses only `m_inpak90`, `m_die`, `m_chars` (GMAO_mpeu, which the fixture builds) (D2).
3. **Friendliness becomes services.** `MAPL_VerifyFriendly` is not in MAPL3. The `<X>_FRIENDLIES` lists are run-time strings (`AGCM.rc.tmpl`: `OX` `ANALYSIS:DYNAMICS:TURBULENCE:MOIST`, the others `DYNAMICS:TURBULENCE:MOIST`, default the component's own name), so the service subscriptions must be built in SetServices (D4; `mapl3-friendlies-to-services.md`). MAPL2 also exported every `FRIENDLYTO` internal; Chemistry re-exports PCHEM's `OX`, `O3`, `TO3` and connects them to GOCART, ACHEM, RRG and GEOS-Chem.
4. **Water update.** Moist already subscribes `Q` to a `TRCHEM` service as a placeholder for PCHEM (Moist's `mapl3-friendlies-to-services.md`, "Chemistry: `TRCHEM`"). PCHEM becomes its provider (D3). Service-bundle fields carry MAPL-generated names, so `Q` must be found by `standard_name`.
5. **Orbit and coordinates.** `MAPL_Get(ORBIT=, LATS=, LONS=)` has no MAPL3 counterpart. Solar builds its orbit with `MAPL_SunOrbitCreate` from resources in Initialize and keeps it in its private state (Solar notes, step 10); coordinates come from `MAPL_GridGetCoordinates` (allocatable).
6. **Alarms and DT.** MAPL2 Run does not test the run alarm (the Chemistry parent gates it) and takes `DT` from its interval. MAPL3 calls Run only when PCHEM's own alarm rings, so `DT` comes from `MAPL_ClockGet(dt=)`. `REFRESH_PCHEM_SPECIES` is a component-created alarm, so it is kept as MAPL2 creates it (Moist step 7, `DBZ_RunAlarm`).
7. **Edge fields.** Run indexes `PLE` from 0 (`PLE(:,:,0:LM-1)`, `PLE(:,:,L-1)`): remap to `0:LM`. `AINC_UPDATE` indexes it from 1 (`ple(:,:,2:LM+1)`), which reads past the end of MAPL2's 0-based array; with MAPL3's 1-based pointer it is correct as written, so do not remap there (behaviour change from MAPL2; issue to file, D5).
8. **`MAPL_UNDEF`.** `TROPP == MAPL_UNDEF` in `UPDATE` and `UPDATE_H2O_PL` (and in the `develop` relaxation branches); `TTO3` is set to `MAPL_Undef` where `TROPP` is undefined. In a standalone case `TROPP` comes from a MAPL2 capture (`1.0e15`).
9. **Other APIs.** `MAPL_ClimInterpFac` is in MAPL3 (`mp_utils/TimeInterpolation.F90`) but not re-exported by `use MAPL`: `use mapl_TimeInterpolation_mod` (*Unverified:* not compiled). `MAPL_Interp` is exported (`utils/Interp/Interp.F90`, via `mapl_utils_api`). `MAPL_CommsBcast`, `MAPL_Am_I_Root`, `MAPL_SunOrbitCreate`, `MAPL_SunGetInsolation` are exported. `MAPL_cfio_r4` does not exist in MAPL3 and PCHEM uses no CFIO.

## Steps

### 0. Source baseline and MAPL2 capture
- Per D1, bring `GEOS_PChemGridComp.F90` to `develop`'s version on `release/MAPL-v3`, so the port and the capture run the same code. **Done (2026-11-30)** by merging `develop` (`29143e2`) into `release/MAPL-v3` (merge commit `3e840e0`): `GEOS_PChemGridComp.F90` is now identical to v11.11.0's, and `CHANGELOG.md` merged cleanly. The three agent documents (`AGENTS.md`, `docs/ARCHITECTURE.md`, `docs/decisions.md`), added on both lines, conflicted; the `release/MAPL-v3` versions were kept, since `develop`'s describe the MAPL2 line and differ only in that framing.
- MAPL2 capture with v11.11.0 (`~/workspace/code/GEOSgcm/v11.11.0`): C12L181, `COMPONENT_TO_RECORD: PCHEM`, `TEST_FRAMEWORK: .true.`, import/internal/export before and after Run, at a later step of the run (as Moist: start 21:00, capture 21:20). `RATS_PROVIDER: PCHEM`, `ANALYSIS_OX_PROVIDER: PCHEM`, PCHEM's interval equal to the heartbeat, `H2O_ProdLoss: 0`, `ALLOW_PCHEM_AINC_UPDATE: 0`, every PCHEM export requested in `HISTORY.rc`. Record the `pchem_clim` file, `pchem_clim_years`, every `<X>_RELAXTIME`/`_PCRIT`/`_DELP`/`_FIXED_VALUE` and the orbit keys. Can reuse the Moist L181 experiment with another `COMPONENT_TO_RECORD`.
- Capture the water update too: PCHEM's `Q` "after" holds it (Moist's `Q` is `FRIENDLYTO` `CHEMISTRY` in the production setup).

### 1. Formatting (no code change)
- `codee format --verbose --config ~/config/codee-format GEOS_PChemGridComp.F90`, in its own commit containing nothing else, as Moist did (Moist notes, step 2, commits `f9b25d72` and `48d19566`). Pass `--config` explicitly: without it codee uses the first `.codee-format` up the tree (`~/.codee-format`, which differs in `IgnoredPreprocessorDirectives`).
- The commit can then be reverted (`git revert <sha>`) or skipped in blame (`git blame --ignore-rev <sha>`); say so in the commit message. All later edits to the file follow codee's style.
- Check before committing: preprocessor lines (`#include "MAPL_Generic.h"`, `#include "mpif.h"`, `#ifdef PRINT_STATES`, `#ifdef DEBUG`, `#if 0`) are byte-identical, and the code tokens are identical after normalizing case, whitespace, continuations and codee's equivalent spellings (`endif` -> `end if`, `.eq.` -> `==`, ...); only comments may be re-wrapped. If codee refuses to parse the file, use `--on-error force` and put the preprocessor lines back verbatim (Moist notes, step 2, UW and Process_Library).
- Before step 2, so the macro pass and every later diff are in the final layout.

**Done (2026-11-30), commit `34dd546`.** codee 2025.4.8 refused the file ("preprocessor directive lines mismatching", also with `--on-error force`) because of the `#if 0` block around `ESMF_StatePrint(IMPORT)` in `AINC_UPDATE`. The 5-line block was replaced by a placeholder comment for the run, put back verbatim afterwards, and re-indented by hand to match the surrounding code (decided 2026-11-30, over removing the dead block or skipping the formatting). Checked: preprocessor lines byte-identical; 1150 normalized statements identical before and after. codee reported two lines it could not bring under the column limit: the one-line `if`s that convert `MNPL` to H2O mass fraction in Run (it split them with a continuation). It also recased identifiers to their declared spelling (for example `PCHEM_STATE` -> `PCHEM_state`). A later re-run needs the same placeholder trick.

### 2. Macro pass (no logic change)
`MAPL_Generic.h` -> `MAPL.h`; `VERIFY_`/`RETURN_`/`ASSERT_` -> `_RC`/`_RETURN(_SUCCESS)`/`_ASSERT(cond, msg)`; drop `Iam`/`COMP_NAME` where unused; `_STAT` on `allocate`. The netCDF `print*`/`stop` blocks become `_ASSERT(status == NF90_NOERR, ...)` (rule: convert error handling in routines touched).

**Done (2026-11-30), commit `9df57e7`.** By script, then by hand; the file is still MAPL2 code otherwise and does not build yet (step 7).
- `MAPL_Generic.h` -> `MAPL.h`.
- 134 `..., RC=STATUS)` + `VERIFY_(STATUS)` -> `_RC)`; one call that codee split as `RC=&`/`STATUS)` by hand. Three positional `ESMF_UserComp{Set,Get}InternalState(..., STATUS)` -> `_RC`. Five calls had `RC=STATUS` with no verify (`RATS_PROVIDER` in SetServices, Initialize and Run; the `OX_PCRIT`/`H2O_PCRIT` export specs) and now check `_RC`, as Moist did.
- Left as `_VERIFY(STATUS)`: `Chem_RegistryCreate(STATUS)` (function result), `NF90_CLOSE` in Run, and the two `MPI_Bcast` calls (`mpif.h` has no interface, so no `rc=` keyword).
- 23 `allocate(..., stat=STATUS)` + `VERIFY_` -> `_STAT`; `_STAT` added to the five unchecked allocates in `AINC_UPDATE`.
- 29 netCDF blocks (`if (STATUS /= NF90_NOERR)` / two `print`s / `stop`) -> `_ASSERT(STATUS == NF90_NOERR, '<old message>: ' // trim(NF90_STRERROR(STATUS)))`. Behaviour change in the failure path only: the root PE now returns an error instead of `stop`ping; the other PEs still wait in the following broadcast, as before.
- The three `STATUS = 1` + `VERIFY_` failures -> `_FAIL` with a message (the `print`s before them kept). `ASSERT_(associated(XX))` and the four `_ASSERT(..., 'needs informative message')` got real messages.
- `RETURN_(ESMF_SUCCESS)` -> `_RETURN(_SUCCESS)`; `_RETURN(_SUCCESS)` added at the end of `AINC_UPDATE`, which never set `RC` (MAPL2 bug, issues list).
- `Iam`/`COMP_NAME` kept: every routine still uses `Iam` in its `print`s, and SetServices used `COMP_NAME` for the `FRIENDLIES` default (until step 4; now only for `IAm`).
- Checked: after mapping the old macro forms to the new ones, the normalized statements are identical except for the include, the new assert messages and `AINC_UPDATE`'s `_RETURN`. No `_RC`/`_STAT` ends a one-line `if`. Five lines exceed 132 columns (long `_ASSERT` messages); the fixture builds with `-ffree-line-length-none` (gfortran) and ifx has no limit.

### 3. State specs
- `PChem_StateSpecs.rc` with imports `PLE`, `TROPP`, `O3AINC` (`COND: do_ainc`); no `Q` (D3); internals `OX` .. `CH4` (`COND: doing_rats`) and `AOA`, all `ADD2EXPORT: T`, `FILL: 0.0` (MAPL2 zero-filled; the module comment says species start at zero without a restart); exports per the `develop` file with `COND: doing_rats`. `doing_rats` and `do_ainc` are module logicals set in SetServices before the includes (Moist `COND` pattern). `O3AINC`'s `DEFAULT 0.0` -> `FILL: 0.0`.
- `mapl_acg(... IMPORT_SPECS EXPORT_SPECS INTERNAL_SPECS)`; pointers stay hand-written `MAPL_StateGetPointer` (Run fetches by run-time name in `UPDATE`).
- Service imports (D4) stay hand-written `MAPL_GridCompAddSpec` calls.

**Done (2026-11-30), committed together with the `TRCHEM` change ("PCHEM: provide the TRCHEM service and move the state specs to PChem_StateSpecs.rc"); the generator was not run and nothing was built.**
- `PChem_StateSpecs.rc`: 2 imports plus `O3AINC` (`FILL: 0.0`, `COND: IO3AINC /= 0`), 7 internals (`FILL: 0.0`, `ADD2EXPORT: T`; the six species `COND: Doing_RATs`, `AOA` unconditional), 22 exports (`COND: Doing_RATs`, including `OX_PCRIT`/`H2O_PCRIT` from `develop`). `COND` tests the SetServices locals `Doing_RATs` and `IO3AINC`, not module variables: the generated includes sit inside SetServices, and PCHEM does not use the pointer includes (`UPDATE` fetches by run-time name), so Moist's reason for module variables does not apply.
- `RESTART` left blank (decided 2026-11-30). MAPL3 has only `RESTART_REQUIRED` and `RESTART_SKIP` (`mapl_RestartModes_mod`); a blank column is `REQUIRED` (`make_characteristics.F90`), and ACG's `OPTIONAL` maps to a `MAPL_RESTART_OPTIONAL` that no longer exists (as the SU2G notes say). Same behaviour as MAPL2: there the internals had the default `MAPL_RestartOptional` (`MAPL_AddInternalSpec`), but a missing restart file was still an error unless `MAPL_ENABLE_BOOTSTRAP` (default `NO`) was set, and with it missing optional fields were bootstrapped too (`MAPL_ESMFStateReadFromFile`, `bootstrapable`). MAPL3's reader applies only `SKIP` per field and allows a missing file or variable only with the component's `bootstrap` restart control (default off; `RestartHandler.F90`, `parse_component_spec`). So MAPL2 `MAPL_ENABLE_BOOTSTRAP: YES` corresponds to `bootstrap: true` in PCHEM's restart controls; the module comment's "initialized to zero" holds only then. *Unverified:* that a bootstrapped field keeps its `FILL` value.
- `O3AINC` kept as a conditional row (D5, decided after this step); whether MAPL3 uses `FILL` on an unconnected import as MAPL2 used `DEFAULT` is not checked.
- SetServices: the 32 MAPL2 `MAPL_Add*Spec` calls replaced by `#include "PChem_Import___.h"`, `"PChem_Internal___.h"`, `"PChem_Export___.h"` where they were; the `<X>_FRIENDLIES` reads stay for step 4. `CMakeLists.txt`: `mapl_acg(${this} PChem_StateSpecs.rc IMPORT_SPECS EXPORT_SPECS INTERNAL_SPECS)` (the directory is not built on this line yet).
- Checked by script against the MAPL2 calls: same 32 names, units, dims, vertical location and long names, and `O3AINC`'s default; only the `Q` import is gone (D3). Long names with spaces (`OX relaxation critical pressure`) and parentheses (`CFC11_(CCl3F)_...`) are kept as in MAPL2; that ACG accepts them is not checked.

### 4. SetServices
- Signature per `I_SetServices`; Run with `phase_name="run"`; `AINC_UPDATE` per D5 as a second named phase.
- Registry check per D2, before anything else, as MAPL2 (without `doing_PC`, register nothing and return).
- Resources via `MAPL_GridCompGetResource` (no colon; strings `character(:), allocatable`); `RATS_PROVIDER` gets `_RC` (MAPL2 did not check it).
- Friendlies (D4): per-species `<X>_SERVICES` lists replace `<X>_FRIENDLIES`; push the species onto per-service `StringVector`s; one service import per non-empty list. Keep the `ANALYSIS_OX_PROVIDER` assert (`TRANA` in `OX_SERVICES`).
- `TRCHEM` service export (D3). **Done (2026-11-30), ahead of the rest of this step**, in the step 3 commit (see D3).
- Private state with `_SET_NAMED_PRIVATE_STATE`; drop `MAPL_TimerAdd` and `MAPL_GenericSetServices`.

**Done (2026-11-30); not built.**
- Signature per `I_SetServices`. Registry check first, as MAPL2; without `doing_PC` it destroys the registry and returns having registered nothing (MAPL2 called `MAPL_GenericSetServices` for the stubs).
- `Run` registered as phase `run`; `AINC_UPDATE` as phase `ainc_update` when `ALLOW_PCHEM_AINC_UPDATE /= 0` (D5). The argument declarations of `Run` and `AINC_UPDATE` now match `I_Run` too (no `intent` on the ESMF arguments, non-optional `rc`), since they are registered here; their bodies were ported in step 6.
- Resources via `MAPL_GridCompGetResource` without the colon (`ALLOW_PCHEM_AINC_UPDATE`, `ANALYSIS_OX_PROVIDER`, `RATS_PROVIDER`; strings allocatable).
- Private state: `_SET_NAMED_PRIVATE_STATE(gc, T_Pchem_STATE, PRIVATE_STATE)` with `PRIVATE_STATE = 'Pchem_state'`; `Pchem_WRAP` removed (default initialisation of the allocated state replaces MAPL2's `PCHEM_state = DUMMY`). `T_Pchem_STATE` gains the orbit (step 5).
- Friendlies (D4): per-species `<X>_SERVICES` lists (service names) replace `<X>_FRIENDLIES`, read with `MAPL_HConfigAsStringVector`, sorted into one service import each for `TRADV`, `TRDIFF`, `MTR` and `TRANA` after the internals; the `ANALYSIS_OX_PROVIDER` check is now "`OX_SERVICES` contains `TRANA`". Per-service lists are recommended instead and recorded as a `TODO`. All of it in `mapl3-friendlies-to-services.md`.
- `MAPL_TimerAdd` and `MAPL_GenericSetServices` dropped; the module header's resource list describes `<X>_SERVICES`.

### 5. Initialize
- No `MAPL_GetObjectFromGC`/`MAPL_GenericInitialize`; `_GET_NAMED_PRIVATE_STATE`; timers `MAPL_GridCompTimerStart/Stop`.
- Orbit: `MAPL_SunOrbitCreate` from the orbit resources as Solar, stored in the private state.
- Header read and broadcasts unchanged in substance (`MAPL_CommsBcast`); `NF90_CLOSE` only on root (MAPL2 closes an unset unit on the other ranks).
- `REFRESH_PCHEM_SPECIES` created on PCHEM's clock exactly as MAPL2 (ring time 1869, ringer on).

**Done (2026-11-30); not built.**
- Signature per `I_Run`; no `MAPL_GetObjectFromGC`, `MAPL_GenericInitialize` or `MAPL_Get` (Initialize used only the internal state from it, for `PRINT_STATES`, now `MAPL_GridCompGetInternalState`); private state via `_GET_NAMED_PRIVATE_STATE`; timers `INITIALIZE`, `TOTAL`, `-Read Header` via `MAPL_GridCompTimerStart`/`Stop`.
- Orbit: `MAPL_SunOrbitCreate` from the 17 orbit resources with Solar's labels and defaults (those of `MAPL_SunOrbitCreateFromConfig`) and `FIX_SUN=.false.`, into `PCHEM_state%orbit`, always (Run and `AINC_UPDATE` both use it). *Unverified:* that MAPL2's CAP orbit used exactly these values in the capture configuration; Solar's port matched its capture with them.
- Resources `pchem_clim`, `pchem_clim_years`, `H2O_ProdLoss`, `RATS_PROVIDER` without colons.
- Header read and `MAPL_CommsBcast` unchanged; `NF90_CLOSE` only on root, now checked (MAPL2 closed an unset unit on the other ranks and ignored the status; issue to file).
- `REFRESH_PCHEM_SPECIES` created as MAPL2.

### 6. Run
- `MAPL_GridCompGet(num_levels=, grid=)`, `MAPL_GridGet`, `MAPL_GridGetCoordinates`, `MAPL_GridCompGetInternalState`; `DT` from `MAPL_ClockGet(dt=)`.
- Edge remap of `PLE` to `0:LM` through a `contiguous` scratch pointer.
- Climatology read: keep root read + `MPI_Bcast` (or `MAPL_CommsBcast`); keep the mid-month alarm logic and the rewind check.
- `TROPP` comparisons against a module `MAPL2_UNDEF = 1.0e15` (as Moist's `SNOMAS`, SU2G); `TTO3` fill keeps `MAPL_UNDEF`. Confirm in the standalone case what the `TROPP` provider fills with.
- Water: per D3, replace `MAPL_VerifyFriendly` with "the `TRCHEM` bundle holds a field whose `standard_name` is `specific_humidity`", and update that field. **Done (2026-11-30)** (see D3).
- `O3`/`O3PPMV`/`TO3`/`TTO3` and `<X>_PROD`/`_LOSS`/`_TEND` already guarded by `associated()`; MAPL3 does not allocate unrequested exports, which matches.
- `AINC_UPDATE` per D5.

**Done (2026-11-30); not built.**
- Run: `MAPL_GetObjectFromGC`, `MAPL_Get` and the run alarm gone. `DT` from `MAPL_ClockGet(dt=)` (whole seconds, as MAPL2's `real(s_r8)` of the ring interval); `LM` and the grid from `MAPL_GridCompGet`, `IM`/`JM` from `MAPL_GridGet`, `LONS`/`LATS` (allocatable, radians) from `MAPL_GridGetCoordinates`, the internal state from `MAPL_GridCompGetInternalState`, the orbit from the private state (step 5). Timers `TOTAL`, `RUN`, `-Read Species` via `MAPL_GridCompTimerStart`/`Stop`, in MAPL2's order.
- Resources via `MAPL_GridCompGetResource` without colons, including the per-species `<X>_FIXED_VALUE`, `_RELAXTIME`, `_DELP`, `_PCRIT`, `_TROPP_OFFSET` in `UPDATE` and `UPDATE_H2O_PL`; `MAPL_GetPointer` -> `MAPL_StateGetPointer`.
- `PLE` remapped to `0:LM` through a `contiguous` scratch pointer (`p3d`, as Moist), since Run indexes it from 0.
- `MAPL_ClimInterpFac` from `mapl_TimeInterpolation_mod` (not re-exported by `use MAPL`).
- `TROPP` compared with a module `MAPL2_UNDEF = 1.0e15` (as Moist) in Run and both update routines (4 sites); `TTO3` is still filled with `MAPL_UNDEF` (MAPL3's value) where `TROPP` is undefined, so it differs from MAPL2 only at such points.
- `UPDATE` and `UPDATE_H2O_PL` got an `rc` argument, checked at each call, and `_RETURN(_SUCCESS)` in place of `return`. In MAPL2 their macros set the host's `RC` and returned from the contained routine only, so Run went on and its final `RETURN_` overwrote the error; behaviour changes only in the failure path.
- Climatology read, its `MPI_Bcast`s (`mpif.h`; `H2OprRate`/`H2OlsRate` still not broadcast, issues list), the mid-month alarm logic and the rewind check unchanged. `ESMF_TimePrint` under `DEBUG` gets `options=` and `_RC`.
- `AINC_UPDATE`: same API replacements; orbit from the private state; `PLE` left 1-based, so `PLE(:,:,1:LM)` and `PLE(:,:,2:LM+1)` are the layer's edges (MAPL2 read past the end of its 0-based array; `TODO` in the code, issue to file).
- `MAPL_GridGetCoordinates` is the call every ported component with coordinates uses (Solar, IRRAD, the Moist schemes GF, GFDL_1M, UW and BACM_1M, GWD, DynCore, SU2G, SS2G, CA2G); *Inferred* from their bit-for-bit regression cases (Solar's insolation uses latitude and longitude as PCHEM's ozone diagnostics do): it gives the same coordinates as MAPL2's `MAPL_Get(LATS=, LONS=)`. Values not compared directly.
- Not checked: compilation; `ESMF_TimePrint`'s `options` keyword.

### 7. Build
- `@GEOSchem_GridComp/CMakeLists.txt`: add `GEOSpchem_GridComp` to the directories built on this line (`Shared` already added for D2); the Chemistry parent block stays commented out.
- `GEOSpchem_GridComp/CMakeLists.txt`: `mapl_acg`, `TYPE SHARED`, dependencies `MAPL`, `Chem_Base`, `NetCDF::NetCDF_Fortran`; drop `MAPL_cfio_r4`. External `PChem_SetServices` wrapper with a unique name.

**Done (2026-11-30); `Chem_Base` (`libChem_Base.a`) and `GEOSpchem_GridComp` (`libGEOSpchem_GridComp.so`) build.** `@GEOSchem_GridComp/CMakeLists.txt`: `esma_add_subdirectories(Shared GOCART GEOSpchem_GridComp)`, the `alldirs` entry in the commented-out parent block marked as built on its own. `GEOSpchem_GridComp/CMakeLists.txt`: dependencies `MAPL Chem_Base ESMF::ESMF NetCDF::NetCDF_Fortran`, `TYPE SHARED`, `mapl_acg` unchanged. `GEOS_PChemGridComp.F90` ends with the external `PChem_SetServices` (as `GWD_SetServices`, `Moist_SetServices`, `Solar_SetServices`; no other `PChem_SetServices` in the tree). MPI for `mpif.h` comes through `MAPL`'s dependencies, as in MAPL2 (*Inferred:* the MAPL2 `CMakeLists.txt` listed no MPI target either). The library is `libGEOSpchem_GridComp`; a parent YAML adds PCHEM as a child with `dso: libGEOSpchem_GridComp.so` and `setservices: pchem_setservices_` (as `moist-gfdl1m-gf-uw-sa/root.yaml` does for Moist). `AGENTS.md` and `docs/ARCHITECTURE.md` here record that PCHEM is built.

### 8. Standalone regression `pchem-sa`
- `GEOSpchem_GridComp/regression/` (as GWD's), C12L181, one step at the capture time, 6 PETs, no ExtData, History only activates the written exports, `logging.yaml`.
- Children: `PCHEM` (`pchem.yaml`: the capture's settings, internal restart from "before"), `DataForPCHEM` (`PLE`, `TROPP`), `DataMoist` (internal `Q` from the capture's "before" import, `TRCHEM: {class: service, items: [Q]}`). `TRADV`/`TRDIFF`/`MTR`/`TRANA` subscriptions unconnected (Moist step 10 reasoning).
- The climatology file in the case's regression data (size not checked).
- `cmpchk.py` from `moist-gfdl1m-gf-uw-sa`; compare PCHEM's import/internal/export and `DataMoist`'s `Q` with the capture's `Q` "after". Bit-for-bit. Sentinel run to fix the History list.
- The refresh alarm: MAPL2 read the climatology at 21:00 and not at 21:20, the standalone case reads at 21:20; the bracketing months are the same, so the stored climatology should be too.

### 9. Documents
`docs/ARCHITECTURE.md` and `AGENTS.md` here (build status, PCHEM entry), `CHANGELOG.md` (required by `changelog-enforcer.yml`), Moist's `mapl3-friendlies-to-services.md` (`TRCHEM` provider), this file.

### 10. Wiring (blocked)
Chemistry parent, Physics and Agcm are MAPL2. Connecting `TRCHEM` to Moist, PCHEM's subscriptions to DynCore's `TRADV`, Turbulence's `TRDIFF`, Moist's `MTR` and the Agcm's `TRANA`, and the `RATS_PROVIDER`/`ANALYSIS_OX_PROVIDER` re-exports waits on those ports.

## Decisions
1. **D1 Source baseline. DECIDED (2026-11-30):** `develop` merged into `release/MAPL-v3` (step 0), so the port starts from v11.11.0's file.
2. **D2 Registry. DECIDED (2026-11-30): port a subset of `Chem_Base` first; PCHEM keeps `Chem_RegistryCreate` and uses `Chem_RegistryMod` instead of `Chem_Mod`.** `Shared/Chem_Base/CMakeLists.txt` builds `Chem_RegistryMod`, `Runtime_RegistryMod`, `Chem_ArrayMod`, `Species_ArrayMod`, `Chem_InitMod`, `Chem_MieTableMod` and `Chem_MieMod`, unchanged: they need only GMAO_mpeu, ESMF, NetCDF and the MAPL2 macros that MAPL3's `MAPL_ErrLog.h`/`MAPL_Exceptions.h` still define (`VERIFY_`, `ASSERT_`, `__Iam__`, `__RC__`, `__STAT__`). Left out: `Chem_BundleMod`, `Species_BundleMod` (GFIO; GMAO_gfio is not built on this line; `Chem_BundleScatter` also uses fvdycore's `mod_comm`), `Chem_SimpleBundleMod` (GFIO, `MAPL_SimpleBundleRead`/`Write`, absent in MAPL3), `Chem_AodMod`, `Chem_Mod` (uses `Chem_BundleMod` and `Chem_AodMod`), the executables, the f2py module and the installed scripts; `GMAO_gfio_r4` dropped from the dependencies. `Shared/CMakeLists.txt` adds only `Chem_Base`; `@GEOSchem_GridComp/CMakeLists.txt` adds `Shared`. Not built. The standalone case needs `Chem_Registry.rc` with `doing_PC: yes` in its run directory.
3. **D3 Water update. DECIDED (2026-11-30): PCHEM provides `TRCHEM`; the `Q` import is dropped.** Moist exports no `Q` on this line (its `Q` is an internal without `add_to_export`, `GFDL_1M_Setup`, `BACM_1M_Setup`; not in `Moist_StateSpecs.rc` or in the `moist-gfdl1m-gf-uw-sa` export checkpoint), so a plain `Q` import would have no provider; FV3 gets `Q` the same way through `TRADV`. Implemented in the step 3 commit (not built): SetServices registers the `TRCHEM` export (`MAPL_STATEITEM_SERVICE`, standard name `chemically_updated_quantities`, as Moist subscribes it) in place of the `Q` import; Run calls `get_chem_updated_q`, which asserts the import and export bundles share data (as Moist for `MTR`), finds the field whose standard name is `specific_humidity` (as FVdycoreCubed's `get_short_name`), and returns a pointer to it, or null if there is none, which replaces `MAPL_VerifyFriendly(IMPORT,'Q','CHEMISTRY')`; `UPDATE` and `UPDATE_H2O_PL` take that pointer instead of fetching the `Q` import. Not checked: a provided service with no subscriber; connecting Moist (a Physics child) to PCHEM (a Chemistry child) needs Chemistry to forward the service, untested (`MAPL_GridCompReexport` for a service not checked).
4. **D4 Friendlies. DECIDED (2026-11-30): per-species `<X>_SERVICES` lists of service names.** `DYNAMICS` -> `TRADV`, `TURBULENCE` -> `TRDIFF`, `MOIST` -> `MTR`, `ANALYSIS` -> `TRANA`; the component's own name -> nothing (all internals are `ADD2EXPORT`). First implemented as MAPL2's `<X>_FRIENDLIES` strings parsed at run time; replaced because ported code should not keep MAPL2's friendliness vocabulary, and MAPL3 configuration is rewritten anyway. Per-service lists (`TRADV_ITEMS: [...]`) were judged better (the MAPL3 idiom, no sorting code) but per-species lists were chosen, with a `TODO` describing the switch. `mapl3-friendlies-to-services.md`.
5. **D5 `AINC_UPDATE`. DECIDED (2026-11-30): port it as a second phase (`ainc_update`), untested** (offline only, default off), with the 1-based `PLE` and an issue for the MAPL2 out-of-bounds read.
6. **D6 Location of `pchem-sa`.** `GEOSpchem_GridComp/regression/` (recommended, as GWD) or a new `@GEOSchem_GridComp/regression/`.

## Issues to file (MAPL2 bugs, kept as they are)
- `H2OprRate`/`H2OlsRate` are read on root but never broadcast, so with `H2O_ProdLoss /= 0` the other ranks use the NaN fill (Run, read block).
- `AINC_UPDATE` reads `ple(:,:,2:LM+1)` of a 0-based array (past the end) and never sets `RC`.
- Initialize calls `NF90_CLOSE(UNIT)` on every rank; `UNIT` is set only on root.
- `H2O_FRIENDLIES` is set in `AGCM.rc.tmpl` but never read; the module comment gives `AOA_FRIENDLIES` a default of `DYNAMICS:TURBULENCE`, the code the component's name.
- `develop`: `DELP .eq. 5000.0` selects the "legacy" branch by a floating-point equality on a resource value.
