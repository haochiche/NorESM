"""Small in-memory checks. Run with python3 -B slf2005/test_compare_slf.py."""
import csv
import io
import unittest

import netCDF4 as nc
import numpy as np

import compare_slf as slf
import check_history


def synthetic(ds):
    for dim, n in {"time": 1, "lat": 2, "lon": 2, "isotherms_mpc": 9, "nbnd": 2}.items():
        ds.createDimension(dim, n)
    for dim, v in {"lat": [-60., 25.], "lon": [0., 180.],
                   "isotherms_mpc": slf.TEMP_C + 273.15}.items():
        ds.createVariable(dim, "f8", (dim,))[:] = v
    ds["isotherms_mpc"].units = "K"
    ds.createVariable("gw", "f8", ("lat",))[:] = [.5, 1.5]
    ds.createVariable("isotherms_mpc_bounds", "f8", ("isotherms_mpc", "nbnd"))[:] = (
        slf.TEMP_C[:, None] + [272.15, 274.15])
    time = ds.createVariable("time", "f8", ("time",))
    time.units, time.calendar, time.bounds = "days since 2005-01-01", "gregorian", "time_bnds"
    ds.createVariable("time_bnds", "f8", ("time", "nbnd"))[:] = [[0, 31]]
    for sample, template in slf.SAMPLES.items():
        cloud = np.array([1., 0. if sample == "CTSTOP" else .5])
        for name, frac in zip(slf.FIELDS, (1., [.6, .35], [.4, .65])):
            var = ds.createVariable(template.format(name), "f8", ("time", "isotherms_mpc", "lat", "lon"))
            var.cell_methods = "time: mean"
            var[:] = np.broadcast_to((cloud * frac)[:, None], var.shape)
            var[:, 0] = 0


class TestSLF(unittest.TestCase):
    def test_history(self):
        with nc.Dataset("synthetic", "w", diskless=True, persist=False) as ds:
            synthetic(ds)
            ds.createDimension("slfbins", 11)
            ds.createVariable("slfbins","f8",("slfbins",)).units = "1"
            for suffix in ("", "_NONSIM"):
                var = ds.createVariable("CLD_ISOTM_SLF"+suffix,"f8",
                                        ("time","slfbins","isotherms_mpc","lat","lon"))
                var[:] = 0
                var[:,5] = ds["CLD_ISOTM"+suffix][:]
            ds.createDimension("lev", 3)
            for key in check_history.TENDENCIES:
                var = ds.createVariable(key,"f8",("time","lev","lat","lon"))
                var.cell_methods = "time: mean"
                var[:] = 0.1
            self.assertEqual(check_history.audit(ds)["NSACWIO"], 0.1)
            ds["SLFMASSXCLD_ISOTM_NONSIM"][0,2,0,0] = 2.
            with self.assertRaisesRegex(ValueError, "Numerator exceeds"):
                check_history.audit(ds)
            ds["SLFMASSXCLD_ISOTM_NONSIM"][0,2,0,0] = 0.4
            ds["CLD_ISOTM_SLF"][:,10] = ds["CLD_ISOTM"][:]
            with self.assertRaisesRegex(ValueError, "Histogram"):
                check_history.audit(ds)

    def test_require_paired_fields(self):
        with nc.Dataset("synthetic", "w", diskless=True, persist=False) as ds:
            synthetic(ds)
            ds["isotherms_mpc"].units = "C"
            with self.assertRaisesRegex(ValueError, "kelvin"):
                slf.monthly(ds, 1, (-90, 90))
            ds["isotherms_mpc"].units = "K"
            ds.renameVariable("SLFMASSXCLD_ISOTM", "unavailable")
            with self.assertRaisesRegex(ValueError, "Missing paired SLF fields"):
                slf.monthly(ds, 1, (-90, 90))

    def test_compare(self):
        with nc.Dataset("synthetic", "w", diskless=True, persist=False) as ds:
            synthetic(ds)
            band = (-90, 90)
            jan, days, _ = slf.monthly(ds, 1, band)
            self.assertEqual(days, 31)
            south, _, _ = slf.monthly(ds, 1, (-90, 0))
            np.testing.assert_allclose(south["CT"][:, 2] / days, [1., .6, .4])
            with self.assertRaises(ValueError):
                slf.monthly(ds, 2, band)
            ds["SLFXCLD_ISOTM"][0, 2, 0, 0] = 1.5
            with self.assertRaises(ValueError):
                slf.monthly(ds, 1, band)
        days = np.array([slf.calendar.monthrange(2005, m)[1] for m in range(1, 13)])
        new = {s: arr[None] * days[:, None, None] / 31 for s, arr in jan.items()}
        # February onwards has half as much cloud and zero liquid.
        for arr in new.values():
            arr[1:, 0] *= .5
            arr[1:, 1:] = 0
        stream = io.StringIO()
        slf.report(new, days, band, stream)
        rows = {(r["period"], r["sample"], r["temp_C"]): r
                for r in csv.DictReader(io.StringIO(stream.getvalue()))}
        self.assertEqual(len(rows), 14 * 4 * 9)
        ct = rows["2005-01", "CT", "-10"]
        self.assertEqual(len(ct), 11)
        for key, expected in {"cloud_weight": .625, "corrected_pct": 45.,
                              "mass_pct": 55., "mass_minus_corrected_pp": 10.}.items():
            self.assertAlmostEqual(float(ct[key]), expected)
        self.assertEqual(ct["CTSTOP_minus_CT_mass_pp"], "")
        stop = rows["2005-01", "CTSTOP", "-10"]
        self.assertAlmostEqual(float(stop["CTSTOP_minus_CT_corrected_pp"]), 15.)
        self.assertAlmostEqual(float(stop["CTSTOP_minus_CT_mass_pp"]), -15.)
        self.assertEqual(rows["2005", "all", "-40"]["corrected_pct"], "")
        self.assertEqual(float(rows["2005-Feb-Dec", "all", "-10"]["corrected_pct"]), 0.)
        self.assertAlmostEqual(float(rows["2005", "all", "-10"]["corrected_pct"]), 45 * 31 / (31 + 334 / 2))


if __name__ == "__main__":
    unittest.main()
