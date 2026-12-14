"""Audit a new monthly h0 file before interpreting SLF. Read-only, no model invocation.

    python3 slf2005/check_history.py /path/to/*.cam.h0.2005-*.nc

The reported maxima indicate activity. They are neither global means nor budgets.
"""
import argparse
from pathlib import Path
import netCDF4 as nc
import numpy as np

from compare_slf import FIELDS, SAMPLES, grid, values

TENDENCIES = ("MNUCCTO","NNUCCTO","MNUCCCO","NNUCCCO","NSACWIO")


def audit(ds):
    grid(ds)
    if ds["isotherms_mpc"].units != "K" or ds["slfbins"].units != "1":
        raise ValueError("Check CAM coordinate units")
    for suffix in ("", "_NONSIM"):
        var = ds["CLD_ISOTM_SLF" + suffix]
        if var.dimensions != ("time","slfbins","isotherms_mpc","lat","lon") or var.shape[1] != 11:
            raise ValueError(f"Unexpected axes in {var.name}")
        hist = values(var)
        if np.any(hist < 0) or not np.allclose(hist.sum(axis=1), values(ds["CLD_ISOTM"+suffix]),
                                              atol=1e-10, rtol=5e-6):
            raise ValueError(f"Histogram weights do not close in {var.name}")
        del hist
    for field in FIELDS:
        for subset, larger in (("CTSTOP","CT"),("screened","all"),("CT","all")):
            sub, full = [values(ds[SAMPLES[k].format(field)]) for k in (subset,larger)]
            if np.any(sub < 0) or np.any(sub > full * (1 + 5e-6)):
                raise ValueError(f"{field} fails the {subset} subset check against {larger}")
    for template in SAMPLES.values():
        # 0.04*rho < 1 over the terrestrial atmosphere.
        if np.any(values(ds[template.format(FIELDS[2])]) >
                  (1 + 5e-6)*values(ds[template.format(FIELDS[1])])):
            raise ValueError(f"Corrected SLF exceeds legacy SLF for {template}")
    maxima = {}
    for key in TENDENCIES:
        var = ds[key]
        if var.dimensions != ("time","lev","lat","lon") or "time: mean" not in var.cell_methods:
            raise ValueError(f"Unexpected monthly tendency {key}")
        data = values(var)
        if np.any(data < 0):
            raise ValueError(f"Negative process magnitude in {key}")
        maxima[key] = data.max()
    return maxima


def main():
    parser = argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("files",type=Path,nargs="+")
    peaks = []
    for path in parser.parse_args().files:
        with nc.Dataset(path) as ds:
            maxima = audit(ds)
            peaks.append(maxima)
            print(path.name, "histograms and sample checks passed")
            for key, peak in maxima.items():
                print(f"  {key} max {peak:.6g} {ds[key].units}")
    inactive = [k for k in TENDENCIES if all(x[k] == 0 for x in peaks)]
    if inactive:
        raise SystemExit("Check processes with no activity across supplied files " + ", ".join(inactive))


if __name__ == "__main__":
    main()
