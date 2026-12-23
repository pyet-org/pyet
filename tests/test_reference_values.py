import unittest

from pandas import DatetimeIndex, Series

import pyet as et


class TestReferenceValues(unittest.TestCase):
    def test_penman_default_wind_function(self):
        # Default wind function is that of Penman (1948). The aerodynamic term is
        # 1.4711 mm/d in McMahon et al. (2013), supplement, Eqs. S19.59-S19.60
        index = DatetimeIndex(["1980-07-20"])
        tmax, tmin = Series([21.0], index=index), Series([2.0], index=index)
        rhmax, rhmin = Series([71.0], index=index), Series([25.0], index=index)
        wind = Series([0.5903], index=index)
        rn = Series([0.0], index=index)
        pet = et.penman(
            (tmax + tmin) / 2,
            wind,
            rn=rn,
            tmax=tmax,
            tmin=tmin,
            rhmax=rhmax,
            rhmin=rhmin,
            elevation=546,
        )
        self.assertAlmostEqual(float(pet.iloc[0]), 1.4711, 2)
