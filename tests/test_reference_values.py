import unittest

from numpy import exp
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

    def test_kimberly_penman_wind_function(self):
        # Wind function of the 1982 Kimberly Penman equation as implemented by the
        # U.S. Bureau of Reclamation (AgriMet, subroutine ETPCOMP), with the wind
        # speed in km/d. The aerodynamic term is isolated by setting rn=0.
        index = DatetimeIndex(["2001-01-15", "2001-06-22", "2001-08-31", "2001-11-15"])
        tmax, tmin = Series(26.0, index=index), Series(14.0, index=index)
        tmean = (tmax + tmin) / 2
        ea = Series(1.2, index=index)
        rn = Series(0.0, index=index)
        pressure = 101.3
        gamma, dlt = et.calc_psy(pressure), et.calc_vpc(tmean)
        lambd = et.calc_lambda(tmean)
        vpd = et.calc_es(tmax=tmax, tmin=tmin) - ea
        j = Series([15, 173, 243, 319], index=index)
        aw = 0.4 + 1.4 * exp(-(((j - 173) / 58) ** 2))
        bw = 0.007 + 0.004 * exp(-(((j - 243) / 80) ** 2))
        for u2 in [0.0, 1.0, 4.0]:
            wind = Series(u2, index=index)
            pet = et.kimberly_penman(
                tmean, wind, rn=rn, tmax=tmax, tmin=tmin, ea=ea, pressure=pressure
            )
            wf = aw + bw * u2 * 86.4
            expected = gamma / (dlt + gamma) * 6.43 * wf * vpd / lambd
            for i in range(4):
                # 0.007 and 0.004 per km/d are rounded 0.605 and 0.345 per m/s
                ratio = float(pet.iloc[i]) / float(expected.iloc[i])
                self.assertAlmostEqual(ratio, 1.0, 2)

    def test_fao_24(self):
        # Worked example of the radiation method in Doorenbos and Pruitt (1977), FAO
        # Irrigation and Drainage Paper 24, pp. 9-11: Cairo, July, Rs = 11.2 mm/d,
        # ETo = 8.4 mm/d (read from a graph). RHmean for the same case is on p. 19 and
        # daytime wind in the boxed example on p. 20.
        index = DatetimeIndex(["1977-07-15"])
        tmean = Series([28.5], index=index)
        wind = Series([3.2], index=index)
        rh = Series([55.0], index=index)
        rs = Series([11.2 * 2.45], index=index)
        pet = et.fao_24(tmean, wind, rs, rh, elevation=95)
        self.assertAlmostEqual(float(pet.iloc[0]), 8.4, 1)
