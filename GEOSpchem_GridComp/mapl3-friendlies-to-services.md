# PCHEM MAPL3 port: from `<X>_FRIENDLIES` to services

How PCHEM's MAPL2 "friendly" internals map onto MAPL3 services (2026-11-30, decision D4 in `mapl3-porting-notes.md`). Code: `GEOS_PChemGridComp.F90`, routines `SetServices`, `get_string_list`, `sort_by_service`, `contains_item`. Moist's counterpart, which this follows, is `GEOSmoist_GridComp/mapl3-friendlies-to-services.md` in `GEOSgcm_GridComp`. Builds (2026-11-30); not run yet.

## MAPL2

### PCHEM fields modified by others

SetServices reads seven run-time strings, `OX_FRIENDLIES`, `N2O_FRIENDLIES`, `CFC11_FRIENDLIES`, `CFC12_FRIENDLIES`, `HCFC22_FRIENDLIES`, `CH4_FRIENDLIES`, `AOA_FRIENDLIES`, each defaulting to the component's own name, and passed each as `FRIENDLYTO` of the matching internal. Production settings (`GEOSgcm_App`: `AGCM.rc.tmpl`, `IDFUPD.rc.tmpl`):

```
    OX_FRIENDLIES: ANALYSIS:DYNAMICS:TURBULENCE:MOIST
   CH4_FRIENDLIES: DYNAMICS:TURBULENCE:MOIST
   N2O_FRIENDLIES: DYNAMICS:TURBULENCE:MOIST
 CFC11_FRIENDLIES: DYNAMICS:TURBULENCE:MOIST
 CFC12_FRIENDLIES: DYNAMICS:TURBULENCE:MOIST
   H2O_FRIENDLIES: DYNAMICS:TURBULENCE:MOIST
HCFC22_FRIENDLIES: DYNAMICS:TURBULENCE:MOIST
  #AOA_FRIENDLIES: DYNAMICS:TURBULENCE:MOIST
```

`AOA_FRIENDLIES` is commented out, so in production `AOA` is friendly to no other component and is not transported. `H2O_FRIENDLIES` is set but PCHEM never reads it (water is Moist's `Q`; issues list in `mapl3-porting-notes.md`).

In production, the Physics parent (`GEOS_PhysicsGridComp.F90`, Initialize, `MAPL_GridCompGetFriendlies`) hands `OX` to be advected, diffused, convected and analyzed, the other five species to be advected, diffused and convected, and `AOA` to none of them.

### Fields modified by PCHEM

PCHEM imported Moist's `Q`, which was `FRIENDLYTO` `CHEMISTRY`. Run updated it in place with the water production and loss only if `MAPL_VerifyFriendly(IMPORT, 'Q', 'CHEMISTRY')` was true.

## MAPL3

### Subscribe

MAPL3 has no friendliness. A component that lets another act on its internals subscribes them to the other's service: an import with `itemtype=MAPL_STATEITEM_SERVICE` and `service_items` naming the internals. The provider gets the subscriber's own fields in its bundle.

| MAPL2 friendly name | MAPL3 service | Provider | Standard name |
|---|---|---|---|
| `DYNAMICS` | `TRADV` | DynCore (FVdycoreCubed) | `advected_quantities` |
| `TURBULENCE` | `TRDIFF` | Turbulence (port on `GEOSgcm_GridComp` `feature/bmauer/port-turbulence-to-mapl3`, not merged) | `turbulently_diffused_quantities` |
| `MOIST` | `MTR` | Moist | `tracers_for_moist` |
| `ANALYSIS` | `TRANA` | AGCM (not ported; MAPL2 bundle name, as Moist) | `analyzed_quantities` |
| PCHEM's own name, anything else | none | | |

The service names and standard names are the ones Moist uses (GOCART2G subscribes to `TRADV` with the same standard name).

#### Resources: `<X>_SERVICES`

Each `<X>_FRIENDLIES` becomes `<X>_SERVICES`, a YAML list of service names, for `X` in `OX`, `N2O`, `CFC11`, `CFC12`, `HCFC22`, `CH4`, `AOA`:

```yaml
OX_SERVICES: [TRADV, TRDIFF, MTR, TRANA]
CH4_SERVICES: [TRADV, TRDIFF, MTR]
N2O_SERVICES: [TRADV, TRDIFF, MTR]
CFC11_SERVICES: [TRADV, TRDIFF, MTR]
CFC12_SERVICES: [TRADV, TRDIFF, MTR]
HCFC22_SERVICES: [TRADV, TRDIFF, MTR]
```

This is the production setting above, converted. `H2O_FRIENDLIES` has no counterpart (it was unused), and `AOA_SERVICES` is left out, as `AOA_FRIENDLIES` was.

**With these lists PCHEM subscribes to all four services: `OX` to `TRADV`, `TRDIFF`, `MTR` and `TRANA`, the other five species to the first three, and `AOA` to none.**

What SetServices does:

1. `get_string_list` reads each list with `MAPL_HConfigAsStringVector` from PCHEM's hconfig. A missing key gives an empty list, which matches MAPL2's default (the own name, no subscription). The keys can be set in a parent's configuration, since a child inherits its parent's keys.
2. The `ANALYSIS_OX_PROVIDER` check becomes "`OX_SERVICES` contains `TRANA`", with the same failure.
3. After `PChem_Internal___.h`, `sort_by_service` puts each species on the list of each service it names: `ADVECTED` (`TRADV`), `DIFFUSED` (`TRDIFF`), `CONVECTED` (`MTR`), `ANALYZED` (`TRANA`). The six species are used only if `RATS_PROVIDER` is `PCHEM`, as MAPL2 effectively did, and `AOA` always. A service named twice for a species subscribes it once.
4. SetServices then adds one service import per non-empty list (as Moist), each an explicit `MAPL_GridCompAddSpec`, so with no lists PCHEM has no subscriptions.

Differences from MAPL2, all in the configuration rather than the results:

- The values are service names, not component names, so the code needs no table from components to services.
- An unknown name fails (`sort_by_service`). MAPL2 ignored unknown friendly names, but a misspelt service name in MAPL3 would silently drop a subscription.
- The species are no longer exported because of a friendliness: all seven internals are `ADD2EXPORT` (`PChem_StateSpecs.rc`), as MAPL2 exported every `FRIENDLYTO` internal.

#### Recommended alternative: per-service lists

Not implemented (2026-11-30); a `TODO` in SetServices records it. One list per service, naming the internals:

```yaml
TRADV_ITEMS: [OX, N2O, CFC11, CFC12, HCFC22, CH4]
TRDIFF_ITEMS: [OX, N2O, CFC11, CFC12, HCFC22, CH4]
MTR_ITEMS: [OX, N2O, CFC11, CFC12, HCFC22, CH4]
TRANA_ITEMS: [OX]
```

Why it is recommended: behaviour is the same, but each list is the `service_items` of its import as read, so `sort_by_service` and its per-species sorting go away. It is also the form MAPL3 configurable components use (`TRADV: {class: service, items: [...]}`, e.g. `@FVdycoreCubed_GridComp/regression/adv-dyn/data-moist.yaml`).

How to switch: read the four `*_ITEMS` lists with `get_string_list`, use each as the `service_items` of its import, check "`TRANA_ITEMS` contains `OX`" for `ANALYSIS_OX_PROVIDER`, and fail on a listed species that is not an internal (any of the six when `RATS_PROVIDER` is not `PCHEM`). A MAPL2 configuration converts by transposing the seven `<X>_FRIENDLIES` lines.

### Provide: `TRCHEM`

PCHEM now provides the `TRCHEM` service, Moist subscribes `Q`, and Run finds `Q` in the bundle by `standard_name` (`get_chem_updated_q`). Details in D3 of `mapl3-porting-notes.md`.

## Not checked

- Nothing here is run yet.
- That the parent's configuration for PCHEM can hold the `<X>_SERVICES` lists as YAML sequences (`MAPL_HConfigAsStringVector` expects a sequence).
- Unconnected service imports: accepted for `TRADV` (GOCART2G, Moist cases); assumed the same for `TRDIFF`, `MTR` and `TRANA`. In `pchem-sa` all four stay unconnected.
- Several subscriptions from one component: Moist has four and runs with them unconnected; connected ones are untested.
- The `TRANA` member order the AGCM relies on (`Q`, then `OX`) depends on connection order, not on PCHEM; to check when the AGCM is ported.
