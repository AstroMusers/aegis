"""Forward model for exoplanet cyclotron-maser radio emission.

Every function accepts scalars or NumPy arrays and never modifies its inputs, so
the Monte Carlo can evaluate all draws for a planet at once. Unit conventions
follow Kaya & Daylan (2025); the rounded constants are those of the paper.
"""

from __future__ import annotations

import numpy as np
from tdpy.astro import (
    isotropic_flux_from_luminosity,
    plasma_frequency_coefficient_hz_cm_3_2,
    rounded_astronomical_unit_m,
    seconds_per_day,
    spherical_wind_number_density,
)
from tdpy.dynamics import angular_frequency_from_period
from tdpy.exoplanet import keplerian_orbital_speed as keplerian
from tdpy.numerics import quadrature_pair

# Jupiter references used by the scaling relations.
JUPITER_FIELD_GAUSS = 14.0  # [G]
JUPITER_MAX_FREQUENCY_HZ = 40e6  # [Hz]
JUPITER_ORBIT_AU = 5.204  # [AU]
JUPITER_CONVECTIVE_RADIUS = 0.830  # [R_J], Sharan (2022)
JUPITER_DENSITY = 1.326  # [g cm^-3]
TIDAL_LOCKING_DISTANCE_AU = 0.1  # [AU]

# Rounded constants of the radio-power model.
RADIO_PROTON_MASS_KG = 1.67e-27  # [kg]
WIND_PROTON_MASS_KG = 1.76e-27  # [kg], as adopted for the wind density
BOLTZMANN_J_K = 1.38e-23  # [J K^-1]
SOLAR_RADII_PER_AU = 215  # [R_sun AU^-1], rounded
MAGNETOPAUSE_SCALE_M = 7e8  # [m per R_J], rounded Jupiter radius
LIGHT_YEAR_M = 9.46e15  # [m]
LIGHT_YEARS_PER_PARSEC = 3.261561
EPSILON_MAGNETIC = 6.37e-5  # radio efficiency for magnetic input power
EPSILON_KINETIC = 1.48e-6  # radio efficiency for kinetic input power
PROJECTED_MASS_CORRECTION = 1.15


# --------------------------------------------------------------------------
# Unit conversions
# --------------------------------------------------------------------------

def parsecs_to_light_years(distance):
    return distance * LIGHT_YEARS_PER_PARSEC


def light_years_to_meters(distance):
    return distance * LIGHT_YEAR_M


def magnetopause_to_meters(distance):
    """Convert a magnetopause distance in Jupiter radii to metres."""
    return distance * MAGNETOPAUSE_SCALE_M


def catalog_planet_mass(mass, provenance):
    """Apply the 1.15 sin(i) correction to masses that are not true masses."""
    if provenance in ("Mass", "Msin(i)/sin(i)"):
        return mass
    return mass * PROJECTED_MASS_CORRECTION


# --------------------------------------------------------------------------
# Planetary magnetic field
# --------------------------------------------------------------------------

def max_freq(B):
    """Maximum CMI emission frequency [Hz] for a surface field ``B`` [G].

    Scaled from Jupiter (Ashtari et al. 2022; Lynch et al. 2018).
    """
    return JUPITER_MAX_FREQUENCY_HZ * B / JUPITER_FIELD_GAUSS


def field_from_max_freq(frequency_hz):
    """Invert :func:`max_freq`: surface field [G] for a cutoff frequency [Hz]."""
    return frequency_hz * JUPITER_FIELD_GAUSS / JUPITER_MAX_FREQUENCY_HZ


def density(p):
    """Planet density [g cm^-3] in units of Jupiter's density."""
    return p / JUPITER_DENSITY


def rotation(T, a, L, M, R):
    """Rotation rate in Jupiter units.

    Planets within 0.1 AU are tidally locked (rotation period equals the orbital
    period ``T`` [d]); otherwise the rate follows from the spin angular momentum
    ``L`` [L_J], mass ``M`` [M_J], and radius ``R`` [R_J].
    """
    T, a, L, M, R = np.broadcast_arrays(*map(np.asarray, (T, a, L, M, R)))
    locked = 0.414 / T
    free = 5 * L / (2 * M * R ** 2)
    result = np.where(a <= TIDAL_LOCKING_DISTANCE_AU, locked, free)
    return result[()] if result.ndim == 0 else result


def convective_radius(M, p, r):
    """Convective-core radius in Jupiter's core radius, capped at the planet radius.

    Curtis & Ness (1986) for dense, light planets; Griessmeier (2004) otherwise.
    ``M`` [M_J], ``p`` [Jupiter densities], ``r`` [R_J].
    """
    M, p, r = np.broadcast_arrays(*map(np.asarray, (M, p, r)))
    dense_and_light = (p > 1.6) & (M < 0.4)
    with np.errstate(divide="ignore", invalid="ignore"):
        core = np.where(
            dense_and_light,
            JUPITER_CONVECTIVE_RADIUS * M ** 0.44,
            JUPITER_CONVECTIVE_RADIUS * M ** 0.75 * r ** (-0.96),
        )
    result = np.minimum(core, r) / JUPITER_CONVECTIVE_RADIUS
    return result[()] if result.ndim == 0 else result


def magnetic_moment(p_c, w_p, r_c, sigma):
    """Magnetic moment in Jupiter units from core density, rotation, radius, conductivity."""
    return p_c ** 0.5 * w_p ** 0.5 * r_c ** 3 * sigma ** -0.5


def magnetic_field(mu, R):
    """Surface field [G] from magnetic moment [Jupiter units] and radius [R_J]."""
    return mu / R ** 3 * JUPITER_FIELD_GAUSS


# --------------------------------------------------------------------------
# Stellar wind and interplanetary magnetic field
# --------------------------------------------------------------------------

def mass_loss(age, flux_exponent, loss_exponent):
    """Stellar mass-loss rate [10^-14 M_sun yr^-1] at ``age`` [Gyr], solar-normalized."""
    exponent = flux_exponent * loss_exponent
    return age ** exponent / 4.603 ** exponent


def star_surface_b(age, exponent):
    """Stellar surface field [G] at ``age`` [Gyr] (Vidotto et al. 2014 scaling)."""
    return 1.89 / 4.6 ** (-0.655) * age ** exponent


def star_period(age):
    """Stellar rotation period [d] at ``age`` [Gyr]."""
    return 0.67 * (1 + age / 2.56e-2) ** 0.7


def v_eff(v_wind, v_kepler):
    """Planet speed relative to the wind, in the units of the inputs."""
    return quadrature_pair(v_wind, v_kepler)


def B_r(B0, R0, r):
    """Radial IMF from surface field ``B0``, stellar radius ``R0`` [R_sun], distance ``r`` [AU]."""
    return B0 * (R0 / SOLAR_RADII_PER_AU / r) ** 2


def B_phi(B_r, P, r, v_eff):
    """Azimuthal IMF for rotation period ``P`` [d], distance ``r`` [AU], speed ``v_eff`` [km/s]."""
    omega = angular_frequency_from_period(P * seconds_per_day())  # [s^-1]
    r_km = r * rounded_astronomical_unit_m() / 1000
    return B_r * omega * r_km / v_eff


def imf(B_r, B_phi):
    return quadrature_pair(B_r, B_phi)


def _imf_components(M, r, v_wind, age, R, b0_exponent):
    v_k = keplerian(M, r)
    Br = B_r(star_surface_b(age, b0_exponent), R, r)
    Bphi = B_phi(Br, star_period(age), r, v_eff(v_wind, v_k))
    return Br, Bphi, v_k


def imf_complete(M, r, v_wind, age, R, b0_exponent):
    """IMF magnitude at distance ``r`` [AU] of a star of mass ``M`` and radius ``R``."""
    Br, Bphi, _ = _imf_components(M, r, v_wind, age, R, b0_exponent)
    return imf(Br, Bphi)


def imf_perp(B_r, B_phi, v_k, v):
    """IMF component perpendicular to the planet's velocity relative to the wind."""
    return imf(B_r, B_phi) * np.abs(np.sin(np.arctan(B_phi / B_r) - np.arctan(v_k / v)))


def imf_perp_complete(M, r, R, age, v_wind, b0_exponent):
    """Perpendicular IMF at the planet's orbit."""
    Br, Bphi, v_k = _imf_components(M, r, v_wind, age, R, b0_exponent)
    return imf_perp(Br, Bphi, v_k, v_wind)


def number_density(Mdot, v_eff, r):
    """Wind number density [m^-3] for ``Mdot`` [10^-14 M_sun/yr], ``v_eff`` [km/s], ``r`` [AU]."""
    mdot_kg_s = Mdot * 2e16 / 3.15e7
    return spherical_wind_number_density(mdot_kg_s, WIND_PROTON_MASS_KG, v_eff * 1e3, r * 1.49e11)


def plasma_frequency_mhz(density_cm3):
    """Plasma frequency [MHz] for electron density [cm^-3]."""
    return plasma_frequency_coefficient_hz_cm_3_2() * np.sqrt(density_cm3) * 1e-6


def freq_condition(nu, n):
    """Whether emission at ``nu`` [MHz] escapes a wind of density ``n`` [m^-3]."""
    return nu > plasma_frequency_mhz(n / 1e6)


# --------------------------------------------------------------------------
# Magnetosphere and radio power
# --------------------------------------------------------------------------

def Rm(B, R, n, T, v_eff, B_star):
    """Magnetopause distance [R_J], at least the planet radius ``R``.

    ``B`` [G], ``n`` [m^-3], wind temperature ``T`` [K], speed ``v_eff`` [km/s],
    stellar field at the planet ``B_star`` [G].
    """
    pressure = (2 * n * BOLTZMANN_J_K * T + RADIO_PROTON_MASS_KG * n * 1e6 * v_eff ** 2
                + B_star ** 2 / (80 * np.pi))
    standoff = 2.44 ** (1 / 3) * (B ** 2 / (80 * np.pi * pressure)) ** (1 / 6) * R
    return np.maximum(standoff, R)


def P_input_mag(imf_perp, v_eff, R_m, n):
    """Magnetic power [W] incident on the magnetosphere; ``v_eff`` [m/s], ``R_m`` [m]."""
    return imf_perp ** 2 / (80 * np.pi) * v_eff * R_m ** 2


def P_input_kin(imf_perp, v_eff, R_m, n):
    """Kinetic power [W] incident on the magnetosphere; ``v_eff`` [m/s], ``R_m`` [m]."""
    return RADIO_PROTON_MASS_KG * n * v_eff ** 3 * np.pi * R_m ** 2


def radio_power(P_input_mag, P_input_kin, nu, d, both=False):
    """Observed flux density [Jy] for input powers [W], bandwidth ``nu`` [Hz], distance ``d`` [m].

    With ``both``, the magnetic and kinetic contributions are averaged.
    """
    divisor = 2 if both else 1
    emitted = EPSILON_MAGNETIC * P_input_mag + EPSILON_KINETIC * P_input_kin
    return emitted / (divisor * 1.6 * nu * d ** 2) * 1e26


# --------------------------------------------------------------------------
# Ashtari et al. (2022) radiometric Bode law (kept for comparison)
# --------------------------------------------------------------------------

def magnetopause(B, a):
    """Magnetopause distance [R_J] from field ``B`` [G] and semi-major axis ``a`` [AU]."""
    return 56 * ((B / 4.17) / (JUPITER_ORBIT_AU / a)) ** (1 / 3)


def radio_lum(Rmp, a, M, Mdot):
    """Total CMI power [W] (Ashtari et al. 2022)."""
    return (Rmp / 60) ** 2 * (JUPITER_ORBIT_AU / a) ** 2 * M * (Mdot / 68) * 2.1e11


def radio_brightness(L, nu, D):
    """Beamed flux density [Jy] for power ``L`` [W] at distance ``D`` [m]."""
    return isotropic_flux_from_luminosity(10.5 * L, D) * 1e26


def complete(B, a, M, Mdot, D):
    """Ashtari et al. (2022) flux density [Jy] directly from system parameters."""
    return radio_brightness(radio_lum(magnetopause(B, a), a, M, Mdot), max_freq(B), D)
