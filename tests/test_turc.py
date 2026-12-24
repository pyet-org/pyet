"""Regression tests for Turc PET at non-positive temperatures."""

import numpy as np
import pandas as pd
import pytest
import xarray as xr

import pyet as et


@pytest.mark.parametrize("humidity", [48.0, 76.9])
@pytest.mark.parametrize("clip_zero", [True, False])
@pytest.mark.parametrize("gridded", [False, True])
def test_turc_cold_temperatures(humidity, clip_zero, gridded):
    index = pd.date_range("2000-01-01", periods=12)
    tmean = pd.Series(
        [-20, -15.1, -15, -14.9, -1, 0, 11.5, np.nan, -20, -20, 11.5, 11.5],
        index=index,
    )
    rs = pd.Series(5.0976, index=index)
    rh = pd.Series(humidity, index=index)
    rs.iloc[[8, 10]] = np.nan
    rh.iloc[[9, 11]] = np.nan
    warm_factor = 1 if humidity >= 50 else 1 + (50 - humidity) / 70
    warm_pet = 0.013 * warm_factor * 11.5 / 26.5 * (5.0976 * 23.88 + 50)
    expected = pd.Series(
        [0.0] * 6 + [warm_pet] + [np.nan] * 5, index=index, name="Turc"
    )

    if gridded:

        def as_grid(series):
            return xr.DataArray(
                np.repeat(series.to_numpy()[:, None, None], 2, axis=2),
                coords={"time": index, "y": [0], "x": [0, 1]},
                dims=["time", "y", "x"],
                name=series.name,
            )

        tmean, rs, rh, expected = map(as_grid, (tmean, rs, rh, expected))
        assert_equal = xr.testing.assert_identical
    else:
        assert_equal = pd.testing.assert_series_equal

    before = tmean.copy(deep=True)
    result = et.turc(tmean, rs, rh, clip_zero=clip_zero)
    if gridded:
        xr.testing.assert_allclose(result, expected)
        assert result.name == expected.name
    else:
        assert_equal(result, expected)
    assert_equal(tmean, before)
