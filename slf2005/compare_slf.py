#!/usr/bin/env python3
"""Compare 2005 CAM monthly SLF diagnostics. Run on Betzy after archiving.

    module load netcdf4-python/1.6.5-foss-2023b
    python3 slf2005/compare_slf.py
    python3 slf2005/compare_slf.py --lat -70 -45

CSV goes to stdout. Latitude limits select inclusive cell centers over all
longitudes. The default uses the globe. Each percent is a ratio of sums of
CAM numerator and corresponding cloud weight over area and time. The mass
diagnostic averages instantaneous fractions, not the ratio of integrated
masses. Mean cloud weights can exceed one for multiple layers. Zero cloud
weight gives a blank SLF. Differences are in percentage points.

The CTSTOP row includes differences from CT at fixed definition. Compare
the two simulations only on legacy diagnostics. Interpret this as a change
of configuration, including initial adjustment from the Meyer restart.
Inspect 2005-01 separately from February to December.
"""
import argparse
import calendar
import csv
import sys
from pathlib import Path

import netCDF4 as nc
import numpy as np

ARCHIVE = Path("/cluster/work/users/cheh/archive")
NEW = ARCHIVE / "NFHIST_RaFSIP_SLF_2005_f09_f09_mtn14/atm/hist"
MEYER = ARCHIVE / "NFHIST_Meyer_duat_2005_f09_f09_mtn14/atm/hist"
SAMPLES = {"all": "{}_NONSIM", "screened": "{}", "CT": "CT_{}", "CTSTOP": "CTSTOP_{}"}
FIELDS = ("CLD_ISOTM", "SLFOLDXCLD_ISOTM", "SLFXCLD_ISOTM", "SLFMASSXCLD_ISOTM")
TEMP_C = np.arange(-40, 1, 5)


def values(var):
    a = var[:]
    if np.ma.is_masked(a) or not np.isfinite(a).all():
        raise ValueError(f"{var.name} has missing or non-finite data")
    return np.asarray(a, dtype=np.float64)


def grid(ds):
    # The historical units attribute says C but the actual coordinates are K.
    temp = values(ds["isotherms_mpc"])
    bounds = values(ds["isotherms_mpc_bounds"])
    if not (np.allclose(temp, TEMP_C + 273.15, rtol=0, atol=1e-4)
            and np.allclose(bounds, temp[:, None] + [-1, 1], rtol=0, atol=1e-4)):
        raise ValueError("Expected NorESM 2005 isotherms in kelvin with ±1 K bins")
    lat, lon, gw = (values(ds[name]) for name in ("lat", "lon", "gw"))
    if (np.any(gw <= 0) or not np.all(np.diff(lat) > 0)
            or not np.allclose(np.diff(lon), 360. / len(lon))):
        raise ValueError("Expected positive gw and regular global CAM longitude spacing")
    return lat, lon, gw


def duration(ds, month):
    t = ds["time"]
    bounds = values(ds[t.bounds])
    if t.calendar.lower() not in ("gregorian", "standard") or bounds.shape != (1, 2):
        raise ValueError("Expected one Gregorian monthly mean per history file")
    dates = nc.num2date(bounds[0], t.units, t.calendar)
    start, end = f"2005-{month:02}-01", f"{2005 + month // 12}-{month % 12 + 1:02}-01"
    if [v.isoformat() for v in dates] != [start + "T00:00:00", end + "T00:00:00"]:
        raise ValueError(f"Expected full month beginning {start}, got {dates}")
    return calendar.monthrange(2005, month)[1]


def monthly(ds, month, limits, historical):
    """Read one field at a time. Return cloud weights and numerators in days."""
    days = duration(ds, month)
    lat, lon, gw = grid(ds)
    weights = gw * ((lat >= limits[0]) & (lat <= limits[1]))
    if not weights.any():
        raise ValueError("Empty latitude band")
    weights *= days / (weights.sum() * len(lon))
    if historical == ("SLFOLDXCLD_ISOTM" in ds.variables):
        raise ValueError("Expected distinct new and legacy CAM histories")
    result = {}
    for sample, template in SAMPLES.items():
        if historical and sample == "CTSTOP":
            continue
        fields = (FIELDS[0], FIELDS[2]) if historical else FIELDS
        totals = []
        for field in fields:
            var = ds[template.format(field)]
            if (var.dimensions != ("time", "isotherms_mpc", "lat", "lon")
                    or "time: mean" not in getattr(var, "cell_methods", "")):
                raise ValueError(f"{var.name} is not a monthly isotherm field")
            data = values(var)[0]
            if field == FIELDS[0]:
                cloud = data
            if np.any(data < 0) or np.any(data > cloud * (1 + 1e-5)):
                raise ValueError(f"Invalid cloud weight or fraction in {var.name}")
            totals.append(np.einsum("ijk,j->i", data, weights))
        result[sample] = np.array(totals)
    return result, days, (lat, lon, gw)


def read_year(folder, limits, historical, expected_grid=None):
    records, durations = [], []
    case = None
    for month in range(1, 13):
        files = list(folder.glob(f"*.cam.h0.2005-{month:02}.nc"))
        if len(files) != 1:
            raise ValueError(f"{folder} needs exactly one h0 file for 2005-{month:02}")
        with nc.Dataset(files[0]) as ds:
            if case is not None and case != ds.case:
                raise ValueError(f"Mixed case names in {folder}")
            case = ds.case
            data, days, coords = monthly(ds, month, limits, historical)
            if expected_grid is None:
                expected_grid = coords
            if any(not np.array_equal(a, b) for a, b in zip(expected_grid, coords)):
                raise ValueError(f"Different model grids in {files[0]}")
        records.append(data)
        durations.append(days)
    return {s: np.stack([r[s] for r in records]) for s in records[0]}, np.array(durations), expected_grid


def means(records, months, days):
    result = {}
    for sample, series in records.items():
        totals = series[months].sum(axis=0)
        cloud, numerators = totals[0], totals[1:]
        pct = np.divide(100. * numerators, cloud, where=cloud > 0,
                        out=np.full_like(numerators, np.nan))
        result[sample] = np.vstack((cloud / days[months].sum(), pct))
    return result


def report(new, meyer, days, limits, stream):
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(("south", "north", "period", "temp_C", "sample", "cloud_weight",
                     "legacy_pct", "corrected_pct", "mass_pct", "corrected_minus_legacy_pp",
                     "mass_minus_corrected_pp", "CTSTOP_minus_CT_legacy_pp",
                     "CTSTOP_minus_CT_corrected_pp", "CTSTOP_minus_CT_mass_pp",
                     "Meyer_cloud_weight", "Meyer_legacy_pct", "legacy_minus_Meyer_pp"))
    periods = [(f"2005-{m+1:02}", slice(m, m+1)) for m in range(12)]
    periods.extend([("2005-Feb-Dec", slice(1, 12)), ("2005", slice(12))])
    for period, months in periods:
        current = means(new, months, days)
        previous = means(meyer, months, days)
        for sample, stats in current.items():
            for i, t in enumerate(TEMP_C):
                weight, legacy, area, mass = stats[:, i]
                shift = [np.nan] * 3
                old_weight = old = np.nan
                if sample == "CTSTOP":
                    shift = stats[1:, i] - current["CT"][1:, i]
                else:
                    old_weight, old = previous[sample][:, i]
                numbers = [weight, legacy, area, mass, area - legacy, mass - area,
                           *shift, old_weight, old, legacy - old]
                writer.writerow([*limits, period, t, sample] +
                                ["" if np.isnan(v) else f"{v:.10g}" for v in numbers])


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--new", type=Path, default=NEW, help="New atm/hist directory")
    parser.add_argument("--meyer", type=Path, default=MEYER, help="Historical atm/hist directory")
    parser.add_argument("--lat", nargs=2, type=float, default=(-90, 90), metavar=("SOUTH", "NORTH"))
    args = parser.parse_args()
    if not -90 <= args.lat[0] <= args.lat[1] <= 90:
        parser.error("Use -90 <= SOUTH <= NORTH <= 90")
    try:
        new, days, coords = read_year(args.new, args.lat, False)
        meyer, _, _ = read_year(args.meyer, args.lat, True, coords)
        report(new, meyer, days, args.lat, sys.stdout)
    except (ValueError, KeyError, IndexError, OSError, AttributeError) as err:
        parser.error(str(err))


if __name__ == "__main__":
    main()
