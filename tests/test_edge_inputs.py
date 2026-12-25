"""Zero, scalar and user supplied inputs (issue #112)."""

import unittest

import numpy as np
import pandas as pd
import xarray as xr

import pyet

index = pd.date_range("2020-06-01", periods=2)


def series(first, second=None):
    second = first if second is None else second
    return pd.Series([float(first), float(second)], index=index)


class TestEdgeInputs(unittest.TestCase):
    def test_surface_resistance_zero_and_series(self):
        kwargs = dict(rn=series(15), rh=series(50), pressure=101.3)
        for method in (pyet.pm, pyet.thom_oliver):
            zero = method(series(20), series(2), r_s=0, **kwargs)
            default = method(series(20), series(2), **kwargs)
            self.assertFalse(np.allclose(zero, default))
            pd.testing.assert_series_equal(
                method(series(20), series(2), r_s=series(70), **kwargs),
                method(series(20), series(2), r_s=70, **kwargs),
            )

    def test_float_lai(self):
        for lai_eff in (0, 1, 2, 3):
            for lai in (1.0, 3.0, 6.0):
                self.assertAlmostEqual(
                    pyet.calc_laieff(lai, lai_eff),
                    pyet.calc_laieff(pd.Series([lai]), lai_eff).iloc[0],
                )

    def test_zero_degrees(self):
        tmean = series(0, 10)
        array = xr.DataArray(
            tmean.values.reshape(2, 1, 1),
            coords=[("time", index), ("y", [0]), ("x", [0])],
        )
        for rh in (40, 60):
            self.assertFalse(pyet.turc(tmean, series(15), series(rh)).isna().any())
        np.testing.assert_allclose(
            pyet.haude(array, array * 0 + 60).values.ravel(),
            pyet.haude(tmean, series(60)).values,
        )
        lat = xr.DataArray([[0.9]], coords=[("y", [0]), ("x", [0])])
        np.testing.assert_allclose(
            pyet.hamon(array, lat).values.ravel(), pyet.hamon(tmean, 0.9).values
        )

    def test_blaney_criddle_method_2_uses_py(self):
        kwargs = dict(
            method=2,
            wind=series(2),
            rhmin=series(40),
            n=series(8),
            nn=series(12),
        )
        low = pyet.blaney_criddle(series(20), 0.8, py=0.1, **kwargs)
        high = pyet.blaney_criddle(series(20), 0.8, py=0.3, **kwargs)
        self.assertTrue((high > low).all())


if __name__ == "__main__":
    unittest.main()
