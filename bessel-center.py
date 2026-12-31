#!/usr/bin/env python

# Copyright 2026 Martin Junius, Uwe Pilz (VdS)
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
# Version 0.0 / 2025-10-18
#       Included Uwe Pilz' code mostly verbatim
# Version 0.1 / 2025-10-19
#       Major overhaul to fit into the astropy-workbench environment,
#       using astropy and numpy, a lot of renaming for better understanding
# Version 0.2 / 2025-10-21
#       Further rework, output clean-up, new option -0 --positive-mag-only
# Version 0.3 / 2025-10-23
#       Further rework and clean-up, variables renamed in accordance with [ESAA]
# Version 0.4 / 2025-10-23
#       Added sun altitude using astropy get_sun(),
#       new option -T --totality for listing
# Version 0.5 / 2025-10-27
#       Started to include calculation for central line
# Version 0.6 / 2025-10-30
#       Added duration and width for central line, new options -C --central-line,
#       -P --plot, changed -0 --positive-mag-only to -p
# Version 0.7 / 2025-11-05
#       Added output of greatest eclipse (for -C --central-line)
# Version 0.8 / 2026-12-28
#       Migrated from Basemap to CartoPy, added annotation/time for MAX eclipse
# Version 0.9 / 2026-12-29
#       Split scripts, bessel-center.py computes/plots the center line only
#
# References:
# [ESAA]    Explanatory Supplement to the Astronomical Almanac, 3rd Edtion
#           Chapter 11 - Eclipses of the Sun and Moon
# [MEEUS]   Jean Meeus, Elements of Solar Eclipses, 1951-2200

VERSION     = "0.9 / 2026-12-29"
AUTHOR      = "Martin Junius"
NAME        = "bessel-center"
DESCRIPTION = "Solar eclipse central line"

import sys
import argparse

# The following libs must be installed with pip
from icecream import ic
# Disable debugging
ic.disable()

# AstroPy
from astropy.coordinates import EarthLocation
from astropy.time        import Time
from astropy.units       import Quantity
import astropy.units as unit

import numpy as np

import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import cartopy.feature as cfeature

# SciPy
from scipy.optimize import minimize, root_scalar, brentq

# Local modules
from verbose import verbose, warning, error, message
from astroutils import location_to_string, get_location
from besselian import elements, BesselianElements

DEFAULT_LOCATION = "36.1311725 -5.4473991 0" # Algeciras, Spain



# Earth equatorial and polar radius
# IERS (2003) values (Wikipedia)
# https://en.wikipedia.org/wiki/Earth
# https://en.wikipedia.org/wiki/Earth_ellipsoid
R_earth = 6378136.6 * unit.m                    # a
R_earth_pol = 6356751.9 * unit.m                # b
f_earth = (R_earth - R_earth_pol) / R_earth     # flattening
e2_earth = 1 -  R_earth_pol**2 / R_earth**2     # ellipticity squared
# Moon equatorial radius
R_moon = 1738100.0 * unit.m
R_moon = 0.2725076 * R_earth        # IAU 1982
R_moon = 0.272274  * R_earth        # Meeus Elements, §2, k
R_moon = 0.272281  * R_earth        # Value from https://eclipse.gsfc.nasa.gov/SEpubs/20080801/TP214149b.pdf



# Command line options
ORTHO = 1
MOLLWEIDE = 2
ROBINSON = 3
GEO = 4

class Options:
    loc: EarthLocation = None       # -l --location
    projection: int = ORTHO         # --ortho / --mollweide / --robinson

# Part of the following code ist originally by Uwe Pilz
# https://fg-astrophysik.vdsastro.de/prg95
# (No license provided)
#
# Heavily modified using numpy, astropy


# Trigonometry using degree, as in Meeus
def sin(w):         return np.sin( np.deg2rad(w) )
def cos(w):         return np.cos( np.deg2rad(w) )
def tan(w):         return np.tan( np.deg2rad(w) )
def atan2(y, x):    return np.rad2deg( np.atan2(y, x) )
def asin(x):        return np.rad2deg( np.asin(x) )
def acos(x):        return np.rad2deg( np.acos(x) )
def atan(x):        return np.rad2deg( np.atan(x) )
def sqrt(x):        return np.sqrt(x)
def sq(x):          return x*x



def dist_xy(bessel: BesselianElements, t: float) -> float:
    """
    Compute distance of (x, y) from earth center

    Parameters
    ----------
    bessel : BesselianElements
        Besselian Elements of eclipse
    t : float
        Time in hours relative to T0

    Returns
    -------
    float
        Distance of (x, y)
    """
    x = bessel.x(t)
    y = bessel.y(t)

    return sqrt(sq(x) + sq(y))



def find_greatest_eclipse(bessel: BesselianElements) -> float:
    """
    Compute time of greatest eclipse

    Parameters
    ----------
    bessel : BesselianElements
        Besselian Elements of eclipse

    Returns
    -------
    float
        Time of greatest eclipse relative to T0 in hours
    """
    # Find mininum of (x, y) distance, which is greatest eclipse
    func = lambda x: dist_xy(bessel, x[0])
    # +/- 1 hour around T0
    sol_max = minimize(func, x0=(0), bounds=[(-1, 1)])
    t_max  = sol_max.x[0]
    ic(sol_max, t_max)

    return t_max



def find_extremes(bessel: BesselianElements) -> tuple[float, float]:
    # Find roots of func = extreme C1, C2 of central line
    func = lambda x: fundamental_plane_zeta_1_sq(bessel, x)

    # -2 .. 0
    sol = root_scalar(func, bracket=[-2, 0], method="brentq")
    ic(sol)
    if not sol.converged:
        raise AssertionError("no solution for root")
    t_c1 = sol.root
    while func(t_c1) < 0:               # Nudge towards >= 0
        t_c2 += 1e-13
    # 0 .. +2
    sol = root_scalar(func, bracket=[0, +2], method="brentq")
    ic(sol)
    if not sol.converged:
        raise AssertionError("no solution for root")
    t_c2 = sol.root
    while func(t_c2) < 0:               # Nudge towards >= 0
        t_c2 -= 1e-13

    return t_c1, t_c2



def solve_quadrant(sin_theta: float, cos_theta: float) -> float:
    """
    Find angle in one of the four quadrants

    Parameters
    ----------
    sin_theta : float
        sin value
    cos_theta : float
        cos value

    Returns
    -------
    float
        Angle in degrees
    """
    if (sin_theta>=0 and cos_theta>=0): return  asin(sin_theta)
    if (sin_theta <0 and cos_theta>=0): return  asin(sin_theta)
    if (sin_theta <0 and cos_theta <0): return -acos(cos_theta)
    if (sin_theta>=0 and cos_theta <0): return  acos(cos_theta)
    # not reached



def fundamental_plane_zeta_1_sq(bessel: BesselianElements, t: float) -> float:
    """
    Calculation for central line on fundamental plane

    Parameters
    ----------
    bessel : BesselianElements
        Besselian Elements of eclipse
    t : float
        Time relative to T0 in TT
    delta_t : float
        Delta T in s

    Returns
    -------
    float
        zeta_1 squared, negative for cone not touching earth, 
        roots are extreme ends of central line
    """
    x    = bessel.x(t)
    y    = bessel.y(t)
    d    = bessel.d(t)

    # Auxiliary Besselians [ESAA] (11.61)
    rho_1 = sqrt( 1 - e2_earth * sq(cos(d)) )

    # Convert point(xi, eta, 0) on fundamental plane [ESAA] 11.3.3.3
    # For central line
    xi   = x
    eta  = y
    eta_1 = eta / rho_1                                         # (11.55)
    zeta_1_sq = 1 - sq(xi) - sq(eta_1)                          # zeta_1 squared
    ic(t, zeta_1_sq)
    return zeta_1_sq



def fundamental_plane_central_line(bessel: BesselianElements, t: float, delta_t: float) -> tuple[Quantity, Quantity, Quantity, Quantity, Quantity]:
    """
    Calculation for central line on fundamental plane

    Parameters
    ----------
    bessel : BesselianElements
        Besselian Elements of eclipse
    t : float
        Time relative to T0 in TT
    delta_t : float
        Delta T in s

    Returns
    -------
    tuple[float, float, float, float, float]
        longitude : longitude coord of central eclipse at T in degrees
        latitude : latitude coord of central eclipse at T in degrees
        M_2 : moon/sun size ration at T
        duration : duration of total/annular eclipse at T in s
        width : width of umbra at T in km
    """
    x    = bessel.x(t)
    y    = bessel.y(t)
    d    = bessel.d(t)
    mu   = bessel.mu(t)
    l1   = bessel.l1(t)
    l2   = bessel.l2(t)
    ic(t, x, y, d, mu, l1, l2)

    # Derivatives
    x_p  = bessel.x_p(t)
    y_p  = bessel.y_p(t)
    d_p  = bessel.d_p(t)
    mu_p = bessel.mu_p(t)

    # Auxiliary Besselians [ESAA] (11.61)
    rho_1 = sqrt( 1 - e2_earth * sq(cos(d)) )
    rho_2 = sqrt( 1 - e2_earth * sq(sin(d)) )
    sin_d_1 = sin(d) / rho_1
    cos_d_1 = sqrt(1 - e2_earth) * cos(d) / rho_1
    sin_d_1_d_2 = e2_earth * sin(d) * cos(d) / rho_1
    cos_d_1_d_2 = sqrt(1 - e2_earth) / rho_1 / rho_2
    ic(rho_1, rho_2, sin_d_1, cos_d_1, sin_d_1_d_2, cos_d_1_d_2)

    # Convert point(xi, eta, 0) on fundamental plane [ESAA] 11.3.3.3
    # For central line
    xi   = x
    eta  = y
    ic(xi, eta)

    eta_1 = eta / rho_1                                         # (11.55)
    if 1 - sq(xi) - sq(eta_1) < 0:                              # no result
        return None, None, None, None, None
    zeta_1 = sqrt(1 - sq(xi) - sq(eta_1))                       # (11.56)
    ic(eta_1, zeta_1)

    phi_1 = asin(eta_1 * cos_d_1 + zeta_1*sin_d_1)              # (11.59) 2nd row
    sin_theta = xi / cos(phi_1)                                 #         1st row
    cos_theta = (-eta_1*sin_d_1 + zeta_1*cos_d_1) / cos(phi_1)  #         3rd row
    ic(phi_1, sin_theta, cos_theta)

    # Geodesic coordinates
    theta = solve_quadrant(sin_theta, cos_theta)
    # longitude = lambda
    # theta = local hourangle corrected for TT
    sday  = unit.sday.to(unit.s)
    ic(sday, theta, mu, delta_t)
    longitude = theta - mu * unit.deg + 360 / sday * delta_t * unit.deg
    if longitude > 180 * unit.deg:
        longitude -= 360 * unit.deg
    if longitude < -180 * unit.deg:
        longitude += 360 * unit.deg
    # latitude = phi
    latitude = atan( 1 / sqrt(1 - e2_earth) * tan(phi_1) )      # (11.52) divide eqs
    zeta = rho_2 * (zeta_1*cos_d_1_d_2 - eta_1*sin_d_1_d_2)     # (11.60)
    ic(longitude, latitude, zeta)

    L1  = l1  - zeta * bessel.tanf1  # penumbra size at zeta
    L2  = l2  - zeta * bessel.tanf2  # umbra size at zeta
    M_2 = (L1 - L2) / (L1 + L2)      # magnitude at central line = moon/sun size ratio
    ic(L1, L2, M_2)

    # [ESAA] 11.3.5.5
    # Central line, duration of central eclipse, and width of path
    # Duration
    x_dot    = x_p
    y_dot    = y_p
    d_dot    = np.deg2rad(d_p)                                  # d, mu are in degree
    mu_dot   = np.deg2rad(mu_p)
    xi_dot   = mu_dot * ( -y*sin(d) + zeta*cos(d) )             # (11.99)
    eta_dot  = mu_dot * x * sin(d) - d_dot * zeta
    n2       = sq(x_dot - xi_dot) + sq(y_dot - eta_dot)
    n        = sqrt(n2)
    L2       = abs(L2)                                          # < 0 for TSE, > 0 for ASE
    duration = 2 * L2 / n * unit.hour                           # (11.100)
    ic(n2, n, duration.to(unit.s))

    # Width
    width = 2 * L2 / sqrt(sq(zeta) +                            # (11.101)
                          sq(xi  / n * (x_dot - xi_dot ) +
                             eta / n * (y_dot - eta_dot)  ) ) * R_earth.to(unit.km)
    ic(width)

    return longitude, latitude, M_2, duration.to(unit.s), width



def mag_and_pos_angle(u: float, v: float, L1: float, L2: float, xi: float, eta: float) -> tuple[float, float, float, float]:
    """
    Compute magnitude, moon/sun size ration, position angles

    Parameters
    ----------
    u : float
        Position relative to shadow axis x
    v : float
        Position relative to shadow axis y
    L1 : float
        Size of penumbra
    L2 : float
        Size of umbra
    xi : float
        Observer position on fundamental plane x
    eta : float
        Observer position on fundamental plane y

    Returns
    -------
    tuple[float, float, float, float]
        M_1 : magnitude
        M_2 : moon/sun size ratio = magnitude on center line
        Q : position angle from celestial north in degrees
        V : position angle from vertex ("up") in degrees
    """
    # Magnitude
    m   = sqrt(sq(u) + sq(v))
    M_1 = (L1 - m) / (L1 + L2)

    # Moon/sun size ration
    M_2 = (L1 - L2) / (L1 + L2)

    # [ESAA] (11.120)
    # Position angle on fundamental plane, in relation to celestial north
    # m = [L*sin(Q), L*cos(Q), 0]
    Q = atan2(u, v)
    if Q < 0: Q += 360

    # [ESAA] (11.121)
    # Position angle in relation to vertex, "up"
    # Parallatic angle tan(C) = xi/eta
    C = atan2(xi, eta)
    V = Q - C
    if V < 0: V += 360

    ic(M_1, M_2, C, V, Q)
    return M_1, M_2, V, Q



def central_line(bessel: BesselianElements, delta_t: float, plot: bool=False) -> None:
    """
    List and plot coordinates of central line

    Parameters
    ----------
    bessel : BesselianElements
        Besselian Elements of eclipse
    delta_t : float
        Delta T in s
    """
    message("===================================================================================")
    message("Time (UT1)               longitude      latitude      magnitude  duration  width   ")
    message("-----------------------  -------------  ------------  ---------  --------  --------")

    lons = list()
    lats = list()
    times = list()

    ##TEST##
    # t_range = [0]

    # T0 +/- 2h, 1 min intervals
    time_T0 = bessel.time_T0
    t_range = np.linspace(-2, 2, 4*60+1)
    for t in t_range:
        time_tt  = time_T0 + t * unit.hour
        time_ut1 = time_tt.ut1
        lon, lat, M_2, duration, width = fundamental_plane_central_line(bessel, t, delta_t)
        if lon is not None:
            message(f"{time_ut1}  {lon:9.4f}  {lat:8.4f}  {M_2:.5f}    {duration:5.1f}   {width:5.1f}")
            times.append(time_ut1)
            lons.append(lon)
            lats.append(lat)

    # Extreme ends
    t_c1, t_c2 = find_extremes(bessel)
    message("----- extreme ends of central line ------------------------------------------------")

    lon, lat, M_2, duration, width = fundamental_plane_central_line(bessel, t_c1, delta_t)
    time_tt  = time_T0 + t_c1 * unit.hour
    time_ut1 = time_tt.ut1
    message(f"{time_ut1}  {lon:9.4f}  {lat:8.4f}  {M_2:.5f}    {duration:5.1f}   {width:5.1f}")
    times.insert(0, time_ut1)
    lons.insert(0, lon)
    lats.insert(0, lat)

    lon, lat, M_2, duration, width = fundamental_plane_central_line(bessel, t_c2, delta_t)
    time_tt  = time_T0 + t_c2 * unit.hour
    time_ut1 = time_tt.ut1
    message(f"{time_ut1}  {lon:9.4f}  {lat:8.4f}  {M_2:.5f}    {duration:5.1f}   {width:5.1f}")
    times.append(time_ut1)
    lons.append(lon)
    lats.append(lat)

    # Greatest eclipse
    t_max = find_greatest_eclipse(bessel)
    lon, lat, M_2, duration, width = fundamental_plane_central_line(bessel, t_max, delta_t)
    time_tt  = time_T0 + t_max * unit.hour
    time_ut1 = time_tt.ut1
    message("----- greatest eclipse ------------------------------------------------------------")
    message(f"{time_ut1}  {lon:9.4f}  {lat:8.4f}  {M_2:.5f}    {duration:5.1f}   {width:5.1f}")

    if plot:
        plot_path(bessel, times, lons, lats, time_ut1, lon, lat)



def plot_path(bessel: BesselianElements, times: list[Time], lons: list[Quantity], lats: list[Quantity], max_time: Time, max_lon: Quantity, max_lat: Quantity) -> None:
    """
    Plot eclipse path on the Earth

    Parameters
    ----------
    bessel : BesselianElements
        Besselian Elements of eclipse
    times : list[Time]
        Time labels
    lons : list[Quantity]
        Longitude coordinates
    lats : list[Quantity]
        Latitude coordinates
    """
    verbose("plotting eclipse central line")
    fig = plt.figure(figsize=(10, 10), dpi=300)
    if Options.projection is ORTHO:
        ax = fig.add_subplot(projection=ccrs.Orthographic(central_longitude=max_lon.value, central_latitude=max_lat.value))
    if Options.projection is MOLLWEIDE:
        ax = fig.add_subplot(projection=ccrs.Mollweide(central_longitude=max_lon.value))
    if Options.projection is ROBINSON:
        ax = fig.add_subplot(projection=ccrs.Robinson(central_longitude=max_lon.value))
    if Options.projection is GEO:
        ax = fig.add_subplot(projection=ccrs.Geostationary(central_longitude=max_lon.value))
    ax.set_global()

    ax.add_feature(cfeature.OCEAN, facecolor="lightblue", zorder=0)
    ax.add_feature(cfeature.LAND, facecolor="wheat", edgecolor="none", zorder=1)
    ax.add_feature(cfeature.LAKES, facecolor="lightblue", edgecolor="none", zorder=2)
    ax.add_feature(cfeature.BORDERS, linewidth=0.6, edgecolor="black", zorder=3)

    ax.gridlines(
        xlocs=np.linspace(-180, 150, 12),
        ylocs=np.linspace(-60, 60, 5),
        linewidth=0.5,
        color="black",
        linestyle=":",
        transform=ccrs.Geodetic(),
        zorder=4,
    )

    ax.set_title(bessel.name, fontsize=14)

    # Plot eclipse path
    ax.plot(
        [ lon.value for lon in lons ],
        [ lat.value for lat in lats ],
        color="red",
        linewidth=5,
        transform=ccrs.Geodetic(),
        zorder=5,
    )

    # Add time annotations
    format = "%H:%M UT1"
    # Track end points
    for idx in (0, -1):
        ic(lons[idx], lats[idx], times[idx])
        ax.text(lons[idx].value, lats[idx].value, times[idx].strftime(format), 
                transform=ccrs.Geodetic(), 
                ha="center", va="center", color="black", fontsize=10, zorder=6)
    # Max eclipse
    ax.text(max_lon.value, max_lat.value, "+",
            transform=ccrs.Geodetic(),
            ha="center", va="center", color="black", fontsize=20, zorder=7)
    ax.text(max_lon.value, max_lat.value, "MAX    ",
            transform=ccrs.Geodetic(),
            ha="right", va="center", color="black", fontsize=10, zorder=7)
    ax.text(max_lon.value, max_lat.value, "    " + max_time.strftime(format),
            transform=ccrs.Geodetic(), 
            ha="left", va="center", color="black", fontsize=10, zorder=7)

    plt.savefig(f"tmp/plot-{bessel.short}.png", bbox_inches="tight")
    plt.close()



def main():
    """
    Main function of script
    """
    arg = argparse.ArgumentParser(
        prog        = NAME,
        description = DESCRIPTION,
        epilog      = "Version " + VERSION + " / " + AUTHOR)
    arg.add_argument("-v", "--verbose", action="store_true", help="verbose messages")
    arg.add_argument("-d", "--debug", action="store_true", help="more debug messages")

    arg.add_argument("-P", "--plot", action="store_true", help="plot central line")
    arg.add_argument("-l", "--location", help=f"coordinates, named location or MPC station code, default {DEFAULT_LOCATION}")
    arg.add_argument("-e", "--eclipse", help=f"select eclipse: {', '.join(elements.keys())}")

    arg.add_argument("--ortho", action="store_true", help="Orthographic projection (default)")
    arg.add_argument("--mollweide", action="store_true", help="Mollwide projection")
    arg.add_argument("--robinson", action="store_true", help="Robinson projection")
    arg.add_argument("--geo", action="store_true", help="Geostationary projection")

    args = arg.parse_args()

    if args.debug:
        ic.enable()
        ic(sys.version_info, sys.path, args)
    if args.verbose:
        verbose.set_prog(NAME)
        verbose.enable()

    # Projection
    if args.ortho:
        Options.projection = ORTHO
    if args.mollweide:
        Options.projection = MOLLWEIDE
    if args.robinson:
        Options.projection = ROBINSON
    if args.geo:
        Options.projection = GEO

    # Debug some constants
    ic(R_earth, R_earth_pol, f_earth, e2_earth, R_moon)
    ic(1 - f_earth)
    ic(sqrt(1-e2_earth))

    # Location
    loc = get_location(args.location if args.location else DEFAULT_LOCATION)
    if loc is None:
        error("no location specified")
    ic(loc, loc.to_geodetic())
    Options.loc = loc
    verbose(f"location {location_to_string(loc)}")

    # Besselian Elements
    bessel = elements.get(args.eclipse)
    if not bessel:
        error(f"no or wrong eclipse specified, select one of {', '.join(elements.keys())}")
    time = bessel.time_T0
    time_T0 = bessel.time_T0

    # Delta T = TT - UT1
    # https://de.wikipedia.org/wiki/Delta_T
    # https://en.wikipedia.org/wiki/%CE%94T_(timekeeping)
    # https://en.wikipedia.org/wiki/Leap_second
    # https://www.iers.org/IERS/EN/DataProducts/tools/timescales/timescales.html
    # (slight difference in UT1, UTC - UT1 ~ 0.1 s)
    delta_t = ((time.tt.jd - time.ut1.jd) * unit.day).to(unit.s)
    # alternate calculation (37 = leap seconds in 2025)
    delta_t2 = ((time.utc.jd - time.ut1.jd) * unit.day).to(unit.s) + (37 + 32.184) * unit.s
    ic(time, delta_t, delta_t2)

    verbose(f"time {time} (UT1), {time.tt} (TT), Delta T={delta_t:.2f}")
    verbose(f"time T0 {time_T0} (TT), {time_T0.ut1} (UT1)")

    # List/plot coordinates for central line
    central_line(bessel, delta_t.value, args.plot)



if __name__ == "__main__":
    main()
