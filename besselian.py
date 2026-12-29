#!/usr/bin/env python

# Copyright 2026 Martin Junius
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

# ChangeLog
# Version 0.1 / 2026-12-29
#       New module for Besselian Elements of TSEs, added TSE12Aug2026, TSE02Aug2027

# Usage:
#       from besselian import elements
#       elements.get("TSEDDMonYYYY")

# References:
# [ESAA]    Explanatory Supplement to the Astronomical Almanac, 3rd Edtion
#           Chapter 11 - Eclipses of the Sun and Moon
# [MEEUS]   Jean Meeus, Elements of Solar Eclipses, 1951-2200

VERSION     = "0.1 / 2026-12-29"
AUTHOR      = "Martin Junius"
NAME        = "besselian"
DESCRIPTION = "Solar Eclipse Besselian Elements"



from astropy.time import Time
from numpy.polynomial import Polynomial
from dataclasses import dataclass


# Besselian Elements
#
# x, y   - Cartesian coordinates of the lunar shadow axis in the Fundamental Plane 
#          (in units of Earth's equatorial radius)
# l1, l2 - Radii of the Moon's penumbral and umbral/antumbral shadows in the Fundamental Plane 
#          (in units of Earth's equatorial radius)
# d      - Declination of the Moon's shadow axis on the celestial sphere
# µ      - Hour angle of the Moon's shadow axis on the celestial sphere
# f1, f2 - Angles of the penumbral and umbral/antumbral shadow cones with respect to the axis of the lunar shadow

@dataclass
class BesselianElements:
    name:    str
    short:   str
    T0:      float
    time_T0: Time
    x:       Polynomial
    y:       Polynomial
    d:       Polynomial
    l1:      Polynomial
    l2:      Polynomial
    mu:      Polynomial
    tanf1:   float
    tanf2:   float
    # Derivatives
    x_p:     Polynomial | None = None
    y_p:     Polynomial | None = None
    d_p:     Polynomial | None = None
    mu_p:    Polynomial | None = None

    def deriv(self) -> None:
        self.x_p   = self.x.deriv()
        self.y_p   = self.y.deriv()
        self.d_p   = self.d.deriv()
        self.mu_p  = self.mu.deriv()



class BesselianDict(dict):
    def __init__(self):
        super().__init__()

    def add(self, besselian: BesselianElements) -> None:
        if not isinstance(besselian, BesselianElements):
            raise ValueError("Not a BesselianElements object")
        self[besselian.short] = besselian

    def keys(self) -> list[str]:
        return sorted(super().keys())

    def get(self, name: str) -> BesselianElements | None:
        ele: BesselianElements = super().get(name, None)
        if ele:
            ele.deriv()
        return ele



elements = BesselianDict()



# Total Solar Eclipse 12 Aug 2026
# https://eclipse.gsfc.nasa.gov/SEsearch/SEdata.php?Ecl=20260812
# https://eclipsewise.com/solar/SEprime/2001-2100/SE2026Aug12Tprime.html (defunct?)
# https://ytliu.epizy.com/eclipse/one_solar_eclipse_general.html?ybeg=2001&ind=55&DE=441

elements.add(
    BesselianElements(
        name    = "Total Solar Eclipse 12 Aug 2026",
        short   = "TSE2026Aug12",
        T0      = 18,
        time_T0 = Time("2026-08-12 18:00:00", scale="tt"),
        x       = Polynomial([  0.4755140,  0.5189249, -0.0000773, -0.0000080 ]),
        y       = Polynomial([  0.7711830, -0.2301680, -0.0001246,  0.0000038 ]),
        d       = Polynomial([ 14.7966700, -0.0120650, -0.0000030,  0.0       ]),
        l1      = Polynomial([  0.5379550,  0.0000939, -0.0000121,  0.0       ]),
        l2      = Polynomial([ -0.0081420,  0.0000935, -0.0000121,  0.0       ]),
        mu      = Polynomial([ 88.7477900, 15.0030900,  0.0000000,  0.0       ]),
        tanf1   = 0.0046141,
        tanf2   = 0.0045911,
    )
)


# Total Solar Eclipse 02 Aug 2027
# https://eclipsewise.com/solar/SEprime/2001-2100/SE2027Aug02Tprime.html
# https://ytliu.epizy.com/eclipse/one_solar_eclipse_general.html?ybeg=2001&ind=57&DE=441

elements.add(
    BesselianElements(
        name = "Total Solar Eclipse 02 Aug 2027",
        short = "TSE2027Aug02",
        T0 = 10,
        time_T0 = Time("2027-08-02 10:00:00", scale="tt"),
        # n                     0	         1            2            3
        x  = Polynomial([  -0.01977018,  0.54471261, -0.00004464, -0.00000922 ]),
        y  = Polynomial([   0.16006533, -0.21115830, -0.00012173,  0.00000376 ]),
        mu = Polynomial([ 328.42253444, 15.00209652,  0.00000201, -0.00000002 ]),
        d  = Polynomial([  17.76248251, -0.01018104, -0.00000388, -0.00000001 ]),
        l1 = Polynomial([   0.53062010,  0.00001242, -0.00001280,  0.00000000 ]),
        l2 = Polynomial([  -0.01545967,  0.00001236, -0.00001274,  0.00000000 ]),
        tanf1 = 0.0046064,
        tanf2 = 0.0045835,
    )
)
