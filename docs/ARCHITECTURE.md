# GEOSchem_GridComp architecture

A map of the repository: what lives where, how the pieces fit, and what must not break. Paths are relative to the repository root. It names modules and routines rather than linking to lines; use them to search the code. It describes the component as designed and changes rarely; what is ported and built right now, rules for changes, known traps and to-dos are in [`AGENTS.md`](../AGENTS.md).

## Bird's-eye view

Chemistry and aerosols of the GEOS atmosphere. Physics adds the parent as child `CHEMISTRY` and runs it in two phases (`../GEOS_PhysicsGridComp.F90`, SetServices, Run). The parent has no chemistry of its own: it adds optional children selected at run time, wires them to each other, chooses which child provides the radiatively active gases and the aerosol state, and runs them. Most children are separate nested repositories.

**On the MAPL3 line only the nested `@GOCART` and `@ACHEM`, `GEOSpchem_GridComp` and a subset of `Shared/Chem_Base` are built;** the rest of this repository is MAPL2 code.

## Codemap

- `GEOS_ChemGridComp.F90` (module `GEOS_ChemGridCompMod`): the parent. `GEOS_ChemGridComp.rc`: its `ENABLE_<name>` child switches and `strict_child_timing`.
- `GEOS_ChemEnvGridComp.F90`: `CHEMENV`, the always-present child that computes the environment the siblings share: air density, `DELP`, precipitation, lightning (`ChemEnv.rc`, `ChemEnv_ExtData.yaml`), and the 10 a.m./2 p.m. overpass diagnostics.
- `GEOSpchem_GridComp/`: PCHEM, parameterized chemistry: species from tabled production and loss or relaxed to a zonal-mean climatology (a netCDF file read on the root PE), the default provider of the radiatively active gases and of `OX`.
- `HEMCO_GridComp/` (wraps HEMCO emissions), `DNA_GridComp/` (an `AERO` state filled from imported per-band optics), `GEOSCHEMchem_GridComp/` (builds GEOS-Chem from `@geos-chem`, using its `Interfaces/GCHP/Chem_GridCompMod.F90`).
- `Shared/`: `Chem_Base` (the chemistry registry `Chem_RegistryMod.F90`, which reads `Chem_Registry.rc`; Mie and AOD tools), `Chem_Shared` (helpers shared with Physics and Agcm, including the tracer increments `Bundle_IncrementMod.F90` and the chemical families `Chem_GroupMod.F90`), `HEMCO` (builds `@HEMCO`).
- Nested children: `@GOCART` (aerosols; its own `docs/ARCHITECTURE.md`), `@ACHEM`, `@GMI`, `@StratChem`, `@CARMA`, `@MAM`, `@MATRIX`, `@GAAS`, `@TR`, `@RRG`; `@QuickChem` is present but not added as a child.

## How the parent is put together

- **Children by run-time switch.** SetServices reads one `ENABLE_<name>` key per child (all default false in code) and adds only the enabled ones, `CHEMENV` first; the setup scripts in `GEOSgcm_App` edit `GEOS_ChemGridComp.rc` per configuration. *Inferred:* children run in the order they are added (`Run1`, `Run2` loop over the children by index).
- **Two run phases.** `Run1` runs phase 1 of the children with two phases (emissions, deposition: after Surface); `Run2` runs their phase 2 and the only phase of single-phase children (after Turbulence, before Radiation). Both act only while the parent's run alarm rings; `Run2` turns it off.
- **Sibling coupling in the parent.** All chemistry-to-chemistry exchanges are connections in the parent's SetServices, each guarded by the switches of both ends: `CHEMENV` fields to most children, ozone from PCHEM (or StratChem, GMI, GEOS-Chem) to GOCART, ACHEM and RRG, oxidants from GMI and StratChem, aerosol precursors from ACHEM, emissions from HEMCO.
- **Providers by name.** `RATS_PROVIDER`, `ANALYSIS_OX_PROVIDER`, `<SPECIES>_PROVIDER`, `CO2_PROVIDER` and `AERO_PROVIDER` (main configuration) name a child; `GetProvider_` maps the name to an enabled child, and the parent re-exports that child's field or state as its own.

## Contracts with the rest of GEOS

### Imports

The parent declares none of its own. Child imports that no sibling satisfies become the parent's imports, and Physics connects them by name from Moist, Turbulence, Surface and Radiation; which names exist therefore depends on the enabled children.

### Exports

- **Radiatively active gases** (`OX`, `O3`, `O3PPMV`, `CH4`, `N2O`, `CFC11`, `CFC12`, `HCFC22`) and the tendencies `H2O_TEND`, `OX_TEND`, re-exported from their providers (PCHEM by default); optionally `CO2`. Radiation reads the gases; Physics reads the tendencies.
- **`AERO` state and `AERO_DP` bundle** from the aerosol provider, or an empty `AERO` whose `implements_aerosol_optics_method` and `implements_aerosol_activation_properties_method` attributes are false. `AERO` carries callbacks run by label (`ESMF_MethodExecute`), not a field list: Radiation runs `run_aerosol_optics`, Moist reads it for aerosol activation, Surface reads `AERO_DP`.
- **Increment bundles** `CHEMTRI` and `CHEMTRIr1`, for the species listed in `CHEMTRI_increments::` (see Cross-cutting concerns).

### Services

The Chemistry parent provides no service and subscribes to none. Its children replace MAPL2's `FRIENDLYTO` with service subscriptions of their own transported tracers: `TRADV` (advection, provided by FV3) for `DYNAMICS`, `TRDIFF` (Turbulence) for `TURBULENCE`, `MTR` (Moist's convective transport) for `MOIST`, `TRANA` (the analysis increments applied by the Agcm) for `ANALYSIS`, as GOCART2G's instances do for `TRADV`. PCHEM's subscriptions are set per species at run time (`<X>_SERVICES`, `GEOSpchem_GridComp/mapl3-friendlies-to-services.md`). PCHEM provides `TRCHEM`, to which Moist subscribes `Q` so that PCHEM can update water vapour. The Chemistry-internal friendly targets (`STRATCHEM`, `GMICHEM`, `GEOSCHEMCHEM`, `TR`) have no MAPL3 counterpart yet.

## Invariants

- Children do not know about each other; every coupling is in the parent.
- The parent changes no tracer itself; `CHEM_TRACERS` holds references, so increments see the children's updates.
- A provider name must be an enabled child; `GetProvider_` stops otherwise.

## Cross-cutting concerns

- **Configuration:** `GEOS_ChemGridComp.rc` (or the file named by `GEOS_ChemGridComp_RC_File`), provider keys in the main configuration, per-child resource files, and `Chem_Registry.rc` read from the run directory. `construct_extdata_yaml_list.py` (`GEOSgcm_App`) reads the same `ENABLE_*` keys to choose the children's ExtData files.
- **MAPL2 tracer collection:** Init gathers the children's fields that are `FriendlyTo` one of eight targets (`ANALYSIS`, `TURBULENCE`, `DYNAMICS`, `MOIST`, `STRATCHEM`, `GMICHEM`, `GEOSCHEMCHEM`, `TR`) into the internal bundle `CHEM_TRACERS`, renamed `<child>::<name>` but referencing the same arrays. Physics collects Chemistry's `TURBULENCE`, `DYNAMICS`, `ANALYSIS` and `MOIST` friendlies into its own bundles (`../GEOS_PhysicsGridComp.F90`, Initialize; *Inferred:* through `CHEM_TRACERS`, since MAPL2 recurses into children only with `AddGCPrefix`). `Run1` and `Run2` difference `CHEM_TRACERS` around each phase to fill `CHEMTRIr1` and `CHEMTRI` (`Shared/Chem_Shared/Bundle_IncrementMod.F90`). The services above replace this on the MAPL3 line.
- **Resource prefixes:** child names given to `MAPL_AddChild` (`PCHEM`, `GOCART2G`, ...) prefix child keys (`PCHEM_DT`) and name restart files and History collections.
- **Build:** `CMakeLists.txt` uses the fixture's `@cmake` macros; a listed child whose directory is missing becomes a generated stub; HEMCO and GEOS-Chem are compiled from globbed upstream sources.
- **Testing:** no tests here; GOCART2G's regression cases are in `@GOCART`.

## Where to go next

- [`AGENTS.md`](../AGENTS.md): rules, status on this line, known traps, build and test.
- `@GOCART/AGENTS.md` and `@GOCART/docs/ARCHITECTURE.md`: GOCART2G.
- The Physics composite that runs Chemistry: `GEOSagcm_GridComp/AGENTS.md` and `docs/ARCHITECTURE.md` in `GEOSgcm_GridComp`.
