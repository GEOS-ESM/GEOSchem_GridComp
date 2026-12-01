# GEOSchem_GridComp: guide for agents

**Describes:** the MAPL3 line, branch `release/MAPL-v3`; verified against `GEOSchem_GridComp` @ `56b828d` (2026-11-30).
**Placement:** `src/Components/@GEOSgcm_GridComp/GEOSagcm_GridComp/GEOSphysics_GridComp/@GEOSchem_GridComp` in the GEOSgcm fixture (`components.yaml`); other fixtures may place it elsewhere. Paths below are relative to this repository.

> **Only `@GOCART`, `@ACHEM`, `GEOSpchem_GridComp` and part of `Shared/Chem_Base` are built on this line.** `CMakeLists.txt` calls `esma_add_subdirectories(Shared GOCART GEOSpchem_GridComp ACHEM)` (ACHEM uses GOCART's `Process_Library`, so GOCART comes first; ACHEM runs only in its standalone regression case, its record is `@ACHEM/mapl3-porting-notes.md`); `Shared/CMakeLists.txt` adds only `Chem_Base`, and `Shared/Chem_Base/CMakeLists.txt` builds only the registry, init, array and Mie modules (no GFIO or SimpleBundle I/O, no `Chem_Mod`, no executables). The Chemistry parent (`GEOS_ChemGridComp.F90`), `CHEMENV` (`GEOS_ChemEnvGridComp.F90`), the other in-repository children (`HEMCO_GridComp`, `DNA_GridComp`, `GEOSCHEMchem_GridComp`), the rest of `Shared` (`Chem_Shared`, `HEMCO`) and the other nested child repositories are MAPL2 code, commented out of `CMakeLists.txt` and kept for a later port. Do not port or fix that code unless asked. The Physics library that would add `CHEMISTRY` (`../GEOS_PhysicsGridComp.F90`) is not compiled on this line either.

## Rules for agents

- Read [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md) (what Chemistry is and how it is put together: children, run phases, providers, contracts, invariants) before changing children, connections, providers or configuration. Update it when the structure, a contract or an invariant changes; it describes only what changes rarely, so keep status and to-dos out of it.
- Nested child repositories (`@GOCART`, `@ACHEM`, `@GMI`, ...) are separate Git repositories and are gitignored here (`.gitignore`), so `git status` does not show their changes. Find the owner with `git -C <dir> rev-parse --show-toplevel` before editing or committing.
- Note bugs and oddities; do not fix them unless asked. Record a bug or an open question as a GitHub issue, not in a document; a document may link to the issue.
- When porting code to MAPL3, follow "Porting to MAPL3" in the `GEOSgcm_GridComp` `AGENTS.md` (`../../../AGENTS.md` in the fixture). A component under port keeps `mapl3-porting-notes.md` beside its code.
- Keep this file current: update it when status, a rule or a trap changes, and update its "verified against" commit.
- Cite files and routines, never line numbers. Label unchecked statements *Inferred:* or *Unverified:*.
- Error handling in code you write or touch uses the MAPL3 macros (`@MAPL/include/MAPL_ErrLog.h`): `_RC` on calls, `_STAT` on `allocate`, `_ASSERT(cond, msg)` with a message, and `_RETURN(_SUCCESS)` at every successful exit. Convert `RC=STATUS`/`VERIFY_`/`ASSERT_`/`RETURN_` in any routine you change. `_RC` expands to two statements, so it cannot end a one-line `if`; use a block `if`. Do not add decorative `!----` separator lines.

## Status and to-dos

- PCHEM (`GEOSpchem_GridComp`) is ported to MAPL3 and matches a MAPL2 capture bit for bit in its standalone case `pchem-sa` (`regression/README.md`, which also lists the code the case does not test); its record is `GEOSpchem_GridComp/mapl3-porting-notes.md`, and its service subscriptions are described in `GEOSpchem_GridComp/mapl3-friendlies-to-services.md`. Nothing else in this repository is ported; GOCART2G (in `@GOCART`) and ACHEM (`@ACHEM`, case `achem-voc-sa`) run only in their own regression cases.
- When a child is ported, add its directory back to `CMakeLists.txt` on its own; the parent's library block stays commented out until the parent is ported ("Restore the block below when all SUBCOMPONENTS are ported to MAPL3").

## Known traps

These describe the MAPL2 code as it is, which a port has to keep or replace.

- **A new child touches several places:** the `use` line, the `enable_` flag and `ENABLE_` key, the `MAPL_AddChild` call, `GetProvider_`, the sibling connections (`GEOS_ChemGridComp.F90`, SetServices), `CMakeLists.txt`, `GEOS_ChemGridComp.rc`, and the `GEOSgcm_App` child lists and setup scripts.
- **A single-phase child runs only in the parent's `Run2`;** a two-phase child runs phase 1 in `Run1` and phase 2 in `Run2`. PCHEM with `ALLOW_PCHEM_AINC_UPDATE` /= 0 registers a second run method and so becomes a two-phase child.
- **`Run1` returns before any child runs when the `TH` import sums to zero,** but `Run2` still runs.
- **The `ENABLE_*` set changes the import list.** Child imports that no sibling satisfies become the parent's imports, which Physics connects by name.
- **`providerName` is reused** in SetServices: after the `AERO_PROVIDER` block it holds the aerosol provider, and later tests on it select the GMI, CARMA and GOCART couplings.
- **SetServices writes to the shared config** (`SULFURIC_ACID_SOURCE` with `ENABLE_CARMA`) and **reads child resource files** (`HEMCO_GridComp.rc`, `GMI_GridComp.rc` with `ENABLE_HEMCO`), and stops if HEMCO and GMI disagree.
- **Friendly names are exact strings.** Init collects only the eight `FriendlyTo...` names it lists into `CHEM_TRACERS`; the increments in `CHEMTRI`/`CHEMTRIr1` are right only because those entries reference the children's arrays.
- **PCHEM as `ANALYSIS_OX_PROVIDER` needs `ANALYSIS` in `OX_FRIENDLIES`,** or its SetServices stops. The MAPL3 port keeps the check as "`OX_SERVICES` contains `TRANA`".
- **A missing child directory builds as a stub** (`esma_add_library` `SUBCOMPONENTS`), as `H2O_GridComp` does on the MAPL2 line.

## Build and test

- Builds only inside the GEOSgcm fixture (it calls the fixture's `@cmake` macros `esma_set_this`, `esma_add_library`). Regression tests (label `REGRESSION`): `pchem-sa` in `regression/` (`NAME pchem`; data under `GEOSagcm_GridComp/GEOSphysics_GridComp/GEOSchem_GridComp/GEOSpchem_GridComp` in the regression data); GOCART's cases are in `@GOCART`.
- CI builds the GEOSgcm fixture on `release/MAPL-v3`: GitHub Actions with ifort and gfortran (`.github/workflows/workflow.yml`), CircleCI with gfortran and ifx, which also runs `ctest -L REGRESSION` (`.circleci/config.yml`); YAML files are linted (`.github/workflows/validate_yaml_files.yml`, `.yamllint.yml`).
- Pull requests for this line target `release/MAPL-v3`, not `develop` (the MAPL2 line). They need a `CHANGELOG.md` entry unless a skip label is set (`.github/workflows/changelog-enforcer.yml`) and a 0-diff label (`.github/workflows/enforce-labels.yml`). Code owners: chemistry gatekeepers (`.github/CODEOWNERS`).
