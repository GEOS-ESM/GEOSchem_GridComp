#!/usr/bin/env python

import numpy as np
import netCDF4 as nc4

# The MAPL2 capture's "after" files, converted to new-style restarts (README.md)
baseline_dir = "/home/pchakrab/input/pchem/C12L181/after/new-style"
# Undefined points are left out: MAPL2's (1e15) is the baseline's _FillValue, masked on read
MAPL3_UNDEF = -np.finfo(np.float32).max


def compare(baseline, current, names=None):
    with nc4.Dataset(baseline) as bas, nc4.Dataset(current) as cur:
        for var in bas.variables:
            if names is not None and var not in names:
                continue
            if var in cur.variables and var not in bas.dimensions:
                bas_var = bas[var][:]
                cur_var = np.ma.masked_equal(cur[var][0], MAPL3_UNDEF)
                diff = (bas_var - cur_var).filled(0.0)
                diffnorm = np.linalg.norm(diff)
                print(f" {var:<20} diff (min, max, norm): {np.min(diff)}, {np.max(diff)}, {diffnorm}")


for state in ["import", "internal", "export"]:
    print("\nSTATE:", state)
    compare(f"{baseline_dir}/PCHEM_{state}_after_runPhase1.nc", f"checkpoints/last/PCHEM_{state}.nc")

# PCHEM's water update: in MAPL2 it changed its Q import in place; here it changes
# DataMoist's Q, subscribed to TRCHEM
print("\nQ (DataMoist internal vs MAPL2 PCHEM import):")
compare(f"{baseline_dir}/PCHEM_import_after_runPhase1.nc", "checkpoints/last/DataMoist_internal.nc", names=["Q"])
