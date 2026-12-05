import numpy as np
from tdpy.exoplanet import keplerian_orbital_speed as keplerian

from tdpy.astro import isotropic_flux_from_luminosity, plasma_frequency_coefficient_hz_cm_3_2, rounded_astronomical_unit_m, seconds_per_day, spherical_wind_number_density
from tdpy.dynamics import angular_frequency_from_period
from tdpy.numerics import quadrature_pair
from tdpy.statistics import all_adjacent_increasing, mean_signed_uncertainty
from tdpy.util import retr_factconv


def catalog_planet_mass(mass, provenance):
    """Apply the Aegis projected-mass correction to catalog masses."""
    if provenance == "Mass" or provenance == "Msin(i)/sin(i)":
        return mass
    return mass * 1.15


def catalog_uncertainty(value, upper_error, lower_error):
    """Average signed catalog errors, using one fifth of the value when missing."""
    uncertainty = mean_signed_uncertainty(upper_error, lower_error)
    return value / 5 if np.isnan(uncertainty) else uncertainty


def parsecs_to_light_years(distance):
    """Convert parsecs to light-years using the Aegis approximation."""
    return distance * 3.261561


def light_years_to_meters(distance):
    """Convert light-years to metres using the Aegis approximation."""
    return distance * 9.46 * 10 ** 15


def magnetopause_to_meters(distance):
    """Apply the Aegis magnetopause distance scale of 7e8 metres."""
    return distance * 7 * 10 ** 8


def load_lofar_sensitivities(path):
    """Read LOFAR sensitivities and convert the noise columns to 5-sigma Jy."""
    import pandas as pd
    from coordinate_formatting import convert_numeric_column
    from tdpy.verbosity import print

    print(f"Reading from {path}...")
    lofar = pd.read_csv(path)
    lofar.columns = lofar.iloc[0]
    lofar = lofar[1:]
    lofar = lofar.drop([1, 2, 3, 11, 12, 13])
    lofar = lofar.reset_index(drop=True)
    lofar = lofar.apply(convert_numeric_column)
    lofar["NL Core"] = lofar["NL Core"].multiply(10 ** (-3)) * 5
    lofar["Full EU"] = lofar["Full EU"].multiply(10 ** (-3)) * 5
    return lofar


def load_nenufar_sensitivities(path):
    """Read NenuFAR frequencies and 5-sigma noise, retaining the loaded archive."""
    from tdpy.verbosity import print

    print(f"Reading from {path}...")
    archive = np.load(path)
    return archive, archive["nenu_freqs"], archive["nenu_noise"] * 5


def build_radio_sensitivity_tables():
    """Build the uGMRT and MWA five-sigma sensitivity tables."""
    import pandas as pd

    d = {"Bands": ["Band 1", "Band 2", "Band 3", "Band 4"],
            "Frequencies": [[120, 250], [250, 500], [550, 850], [1050, 1450]],  # [MHz]
         "RMS Noise": [np.array([190, 190]), np.array([50, 50]), np.array([40, 40]), np.array([45, 45])]}
        # RMS noise is in microJy for 10 min integration and 100 MHz bandwidth.
    uGMRT = pd.DataFrame(data=d)
    integration_time = 8 * 60  # [min]
    bandwidth = 100  # [MHz]
    uGMRT["RMS Noise"] = uGMRT["RMS Noise"] * (np.sqrt((100 * 10) / (bandwidth * integration_time))) * 10 ** (
        -6) * 5  # [Jy], 5 sigma

    d_mwa = {"Frequencies": [[72.30, 103.04], [103.04, 133.76], [138.88, 169.60], [169.60, 200.32], [200.32, 231.04]],
             "RMS Noise": [np.array([24, 24]), np.array([14, 14]), np.array([7, 7]), np.array([5, 5]),
                           np.array([5, 5])]}
    # RMS noise is in mJy for 2 min integration and 40 kHz bandwidth.
    MWA = pd.DataFrame(data=d_mwa)
    integration_time = 8 * 60  # [min]
    MWA["RMS Noise"] *= np.sqrt((2 / integration_time)) * 10 ** (-3) * 5  # [Jy], 5 sigma
    return d, uGMRT, integration_time, bandwidth, d_mwa, MWA


class Exoplanet:
    def __init__(self, name, semi_major_axis, radius, mass, density, magnetic_field, star_mass, star_mass_loss,
                 distance, freq=0, intensity_mag=0, intensity_kin=0, intensity_both=0):
        self.name = name
        self.semi_major_axis = semi_major_axis
        self.radius = radius
        self.mass = mass
        self.density = density
        self.magnetic_field = magnetic_field
        self.star_mass = star_mass
        self.star_mass_loss = star_mass_loss
        self.distance = distance
        self.freq = freq
        self.intensity_mag = intensity_mag
        self.intensity_kin = intensity_kin
        self.intensity_both = intensity_both

    def __repr__(self):
        return f"Exoplanet {self.name} with: a={self.semi_major_axis}, Bs={self.magnetic_field}, M={self.star_mass}," \
               f" Mdot={self.star_mass_loss}, D={self.distance} \n"

    def __eq__(self, other):
        if isinstance(other, Exoplanet):
            return self.name == other.name
        return False

    def __hash__(self):
        return hash(self.name)


def jupiter_reference_field_gauss():
    """Return the Jupiter reference field used by these radio scalings [G]."""
    return 14


def jupiter_reference_orbit_au():
    """Return the Jupiter orbital distance used by the radio scalings [AU]."""
    return 5.204


def jupiter_reference_convective_radius():
    """Return the adopted Jupiter convective-core radius [Jupiter radii]."""
    return 0.830


def radio_proton_mass_kg():
    """Return the rounded proton mass used by the radio power model [kg]."""
    return 1.67 * 10 ** (-27)


def max_freq(B):
    """
    Finds the maximum CMI emission frequency based on Jupiter's emission, as given in Ashtari et al. 2022. or Lynch et al. 2018
    :param B: Magnetic Field Strength at the surface of the exoplanet, must be given in Gauss.
    :return: Maximum CMI emission frequency of the exoplanet, given in Hz
    """
    Bj = jupiter_reference_field_gauss()  # [G]
    nuJ = 40 * 10 ** 6  # Hz
    return nuJ * B / Bj
    # return 2.8 * 10**6 * B


def density(p):
    """
    Returns the density of a planet in Jovian density
    :param p: density in g/cm^3
    :return: Density in p_j
    """
    return p / 1.326


def rotation(T, a, L, M, R):
    """
    Returns the planetary rotation rate in Jovian rotation rate. Assume tidally locked if orbit semi major axis is less
    than 0.1 AU.
    :param T: Planet orbital period in days
    :param a: Semi major axis in AU
    :return: Planetary rotation rate in Jovian rotation rate.
    """
    if a <= 0.1:
        return 1 / (T / 0.414)
    else:
        return 5 * L / (2 * M * R ** 2)


def convective_radius(M, p, r):
    """
    Calculates the radius of the convective core of the exoplanet with the scaling provided in Curtis & Ness 1986.
    If the calculation exceeds planetary radius, planetary radius is returned. Jovain convective radius of 0.830 R_j
    is taken from Sharan 2022.
    :param M: Mass of the planet in Mj
    :param p: Density of the planet in g/cm3
    :param r: Radius of the planet in Rj

    :return: Radius of the convective core
    """
    # M = exo.mass
    # p = exo.density
    # r = exo.radius
    reference_radius = jupiter_reference_convective_radius()
    if p > 1.6 and M < 0.4:
        R = reference_radius * M ** 0.44  # Curtis & Ness (1986)
    else:
        R = reference_radius * M ** 0.75 * r ** (-0.96)  # Grießmeier (2004)
    return min(R, r) / reference_radius


def mass_loss(age, flux_exponent, loss_exponent):
    coeff = 1 / (4.603 ** (flux_exponent * loss_exponent))
    return coeff * age ** (flux_exponent * loss_exponent)


def magnetic_moment(p_c, w_p, r_c, sigma):
    """
    Finds the magnetic moment of the exoplanet using the density of its convective core, rotation rate, radius of its
    convective core, and the conductivity of its convective core. Results is in Jovian magnetic moments when all parameter
    values are given with respect to Jupiter.
    :param p_c: Density of the convective core.
    :param w_p: Planetary rotation rate.
    :param r_c: Radius of the convective core
    :param sigma: Conductivity of the convective core
    :return: Magnetic moment of the exoplanet.
    """
    return p_c ** (1 / 2) * w_p ** (1 / 2) * r_c ** 3 * sigma ** (-1 / 2)


def magnetic_field(mu, R):
    """
    Calculates the magnetic field strength at the surface of an exopplanet from its magnetic moment and radius. Given
    in Ashtari2022
    :param mu: Magnetic moment in A m^2
    :param R:Radius in Jupiter radii.
    :return: Magnetic field strength at the surface.
    """
    # B_j = 4.17  # Gauss
    B_j = jupiter_reference_field_gauss()  # [G]
    return mu / R ** 3 * B_j


def plasma_frequency_mhz(density_cm3):
    """Return the plasma frequency [MHz] for electron density [cm^-3]."""
    return (plasma_frequency_coefficient_hz_cm_3_2() / 1000) * np.sqrt(density_cm3) * 10 ** (-3)


def freq_condition(nu, n):
    n /= 10 ** 6
    nu_p = plasma_frequency_mhz(n)
    return nu > nu_p


def v_eff(v_wind, v_kepler):
    """

    :param v_wind: Stellar wind speed
    :param v_kepler: Keplerian speed of the planet
    :return: effective speed of the planet in stellar wind, in units of the provided speeds.
    """
    return quadrature_pair(v_wind, v_kepler)


def star_surface_b(age, exponent):
    """

    :param age: Age of the star in Gyr
    :return: Surface magentic field of the star in Gauss
    """
    # 5.14
    coeff = 1.89 / (4.6 ** (-0.655))
    return coeff * age ** exponent


def star_period(age):
    """

    :param age: Age of the STar in Gyr
    :return: Rotational period of the star in days.
    """
    tau = 2.56 * 10 ** (-2)
    return 0.67 * (1 + age / tau) ** 0.7


def B_r(B0, R0, r):
    """

    :param B0: Surface magentic field of the Star
    :param R0: Radius of the Star in solar radii
    :param r: distance from the star in AU
    :return: Radial component of the interplanetary magnetic field of the star.
    """
    R0 /= int(retr_factconv()['aurs'])  # Conversion from solar radii to AU
    return B0 * (R0 / r) ** 2


def B_phi(B_r, P, r, v_eff):
    """

    :param B_r: Radial component of IMF
    :param P: Stellar rotation period in days
    :param r: Distance from star (sma) in AU
    :param v_eff: Effective speed of the planet in stellar wind.
    :return: Phi component of the IMF.
    """
    P *= seconds_per_day()  # Converted from days to seconds
    r *= rounded_astronomical_unit_m() / 1000  # Converted from AU to km
    Omega = angular_frequency_from_period(P)
    return B_r * Omega * r / v_eff


def imf(B_r, B_phi):
    return quadrature_pair(B_r, B_phi)


def _imf_components(M, r, v_wind, age, R, b0_exponent):
    v_k = keplerian(M, r)
    veff = v_eff(v_wind, v_k)
    B0 = star_surface_b(age, b0_exponent)
    P = star_period(age)
    Br = B_r(B0, R, r)
    Bphi = B_phi(Br, P, r, veff)
    return Br, Bphi, v_k


def imf_complete(M, r, v_wind, age, R, b0_exponent):
    Br, Bphi, _ = _imf_components(M, r, v_wind, age, R, b0_exponent)
    return imf(Br, Bphi)


def imf_perp(B_r, B_phi, v_k, v):
    """

    :param B_r: Radial component of IMF
    :param B_phi: Phi component of IMF
    :param v_k: Keplerian velocity of the planet
    :param v: Stellar wind velocity at planet distance
    :return:
    """
    return imf(B_r, B_phi) * abs(np.sin(np.arctan(B_phi / B_r) - np.arctan(v_k / v)))


def imf_perp_complete(M, r, R, age, v_wind, b0_exponent):
    """

    :param M: Mass of the Star
    :param r: Distance from the star
    :param R: Radius of the star
    :param age: Age of the star
    :param v_wind: Wind velocity of the star at planet distance
    :return: Perpendicular component of the Inteplanetary Magnetic Field at the distance of the planet
    """
    Br, Bphi, v_k = _imf_components(M, r, v_wind, age, R, b0_exponent)
    B_perp = imf_perp(Br, Bphi, v_k, v_wind)
    return B_perp


def number_density(Mdot, v_eff, r):
    """

    :param Mdot: Mass loss rate of the star in 10^-14 Msun/yr
    :param v_eff: stellar wind speed in km/s
    :param r: distance in AU
    :return: number density in m^-3
    """
    Mdot *= 2 * 10 ** 16 / (3.15 * 10 ** 7)  # Conversion to kg/s
    v_eff *= 10 ** 3
    r *= 1.49 * 10 ** 11
    m_p = 1.76 * 10 ** (-27)  # Mass of proton
    return spherical_wind_number_density(Mdot, m_p, v_eff, r)


# def number_density(age):
#     n0 = 1.04 * 10**11
#     tau = 2.56 * 10**(-2)
#     return n0 * (1 + age/tau)**(-1.86)


def Rm(B, R, n, T, v_eff, B_star):
    """

    :param B: Planetary surface magnetic flux ddensity in G
    :param R: Radius of the planet in
    :param n: Number density of the stellar wind in m^-3
    :param T: Temperature of the stellar wind in K
    :param v_eff: Speed of the stellar wind in km/s
    :param B_star: Magnetic field flux density of the star in G
    :return: Magnetopause distance of the planet.
    """
    k_b = 1.38 * 10 ** (-23)  # Boltzmann constant in J/K
    m_p = radio_proton_mass_kg()  # [kg]
    R_magnet = 2.44 ** (1 / 3) * ((B ** 2 / (
                80 * np.pi * (2 * n * k_b * T + m_p * n * 10 ** 6 * v_eff ** 2 + B_star ** 2 / (80 * np.pi)))) ** (
                                              1 / 6)) * R
    if R_magnet > R:
        return R_magnet
    else:
        return R


def P_input_mag(imf_perp, v_eff, R_m, n):
    """
    I'm actually not sure about the units.
    :param imf_perp: Perpendicular component of IMF flux density in G
    :param v_eff: EFfective speed near the exoplanet in m/s
    :param R_m: Radius of planet Magnetosphere in m
    :param n: Number density of the wind in m^-3
    :return: Input Radio Power in Watts
    """
    mu_0 = 4 * np.pi * 10 ** (-7)
    # return imf_perp**2 / (2*mu_0) * v_eff * R_m**2
    return imf_perp ** 2 / (80 * np.pi) * v_eff * R_m ** 2


def P_input_kin(imf_perp, v_eff, R_m, n):
    """
    I'm actually not sure about the units.
    :param imf_perp: Perpendicular component of IMF flux density in G
    :param v_eff: EFfective speed near the exoplanet in m/s
    :param R_m: Radius of planet Magnetosphere in m
    :param n: Number density of the wind in m^-3
    :return: Input Radio Power in Watts
    """
    m_p = radio_proton_mass_kg()  # [kg]
    mu_0 = 4 * np.pi * 10 ** (-7)
    # return imf_perp**2 / (2*mu_0) * v_eff * R_m**2
    return m_p * n * v_eff ** 3 * np.pi * R_m ** 2


def radio_power(P_input_mag, P_input_kin, nu, d, both=False):
    """

    :param P_input: Input power in Watts
    :param nu: Bandwidth of observation (Assumed to be maximum emission frequency)
    :param d: Distance from Earth to the Source.
    :return: Expected observed radio flux density in Jy.
    """
    a = 1 + int(both)
    epsilon_mag = 6.37 * 10 ** (-5)  # for magnetic power R_mpJ = 65 Rj
    # epsilon_mag = 1.37 * 10**(-4)  # R_mpJ = 43 RJ
    epsilon_kin = 1.48 * 10 ** (-6)  # Only if you combine incident kinetic and magnetic power R_mpJ = 65 Rj
    # epsilon_kin = 3.26 * 10**(-6)  # R_mpJ = 43 Rj
    return (epsilon_mag * P_input_mag + epsilon_kin * P_input_kin) / (a * 1.6 * nu * d ** 2) * 10 ** 26


def magnetopause(B, a):
    """
    Finds the magnetopause standoff distance of an exoplanet using its magnetic field strength
    and semi-major axis. The scaling equation in Ashtari et al. 2022 is used
    :param B: Magnetic field strength given in Gauss.
    :param a: Semi-major axis given in AU.
    :return: The magnetopause standoff distance of the exoplanet given in Jupiter radii.
    """
    Bj = 4.17  # gauss
    aj = jupiter_reference_orbit_au()  # [AU]
    Rj = 1  # Rj
    return 56 * Rj * ((B / Bj) / (aj / a)) ** (1 / 3)


def radio_lum(Rmp, a, M, Mdot):
    """
    Calculates the total output power of CMI emission of an exoplanet using its semi-major axis,
    The host star's mass and mass loss rate. The equation is given in Ashtari et al. 2022
    :param Rmp: Magnetopause standoff distance given in Jupiter Radii.
    :param a: Semi-major axis given in AU
    :param M: Host star's mass in solar masses.
    :param Mdot: Host star's mass loss rate in 10^-15 solar masses per year.
    :return: The total output power of the CMI emission, or the radio brightness of the exoplanet
            given in Watts.
    """
    Rmpj = 60  # Rj
    M_sun = 1  # M_sun
    M_sun_loss = 68  # e-15 solar masses
    Lj = 2.1 * 10 ** 11
    aj = jupiter_reference_orbit_au()  # [AU]
    return (Rmp / Rmpj) ** 2 * (aj / a) ** 2 * (M / M_sun) * (Mdot / M_sun_loss) * Lj


def radio_brightness(L, nu, D):
    """
    Calculates the beamed radio brightness of an exoplanet using its radio output power,
    emission frequency and observation distance.
    :param L: Total radio output power given in Watts.
    :param nu: Emission frequency of the exoplanet given in Hz.
    :param D: Distance to exoplanet given in meters.
    :return: Spectral Radio Flux density or Radio Brightness of the exoplanet in Janskies(Jy).
    """
    delta = 10.5
    return isotropic_flux_from_luminosity(delta * L, D) * 10 ** 26


def complete(B, a, M, Mdot, D):
    """
    Finds the CMI radio brightness of the exoplanet directly using initial parameters.
    :param B: Magnetic field strength given in Gauss.
    :param a: Semi-major axis given in AU
    :param M: Host star's mass in solar masses.
    :param Mdot: Host star's mass loss rate in 10^-15 solar masses per year.
    :param D: Distance to exoplanet given in meters.
    :return: Spectral Radio Flux density or Radio Brightness of the exoplanet in Janskies(Jy).
    """
    nu = max_freq(B)
    Rmp = magnetopause(B, a)
    L = radio_lum(Rmp, a, M, Mdot)
    I = radio_brightness(L, nu, D)
    return I


def _style_noir_axis(ax, major_length, major_width, minor_length, minor_width):
    ax.grid(False)
    ax.tick_params(
        direction="in", which="major", length=major_length, right=True, top=True,
        width=major_width,
    )
    ax.tick_params(
        direction="in", which="minor", length=minor_length, right=True, top=True,
        width=minor_width,
    )
    for side in ('top', 'bottom', 'left', 'right'):
        ax.spines[side].set_linewidth(major_width)


def retro_noir(ax):
    _style_noir_axis(ax, major_length=7, major_width=1.25, minor_length=4, minor_width=1.25)


def hist_noir(ax):
    _style_noir_axis(ax, major_length=5, major_width=1.5, minor_length=2, minor_width=1.1)


k_b = 1.380649 * 10 ** (-29)  # Boltzmann Constant in kg km2 / s2 K
m_p = 1.67262192 * 10 ** (-27)  # Proton mass in kg
G = 8.87129 * 10**2  # Gravitational constant in AU (M_sun)-1 (km/s)2

def non_decreasing(x):
    return all_adjacent_increasing(x)


def v_at_1_au(t):
    """
    Taken from Lynch2018, citing Newkirk1980
    :param t: Age of the star in Gyr
    :return: 1 AU speed of the stellar wind in km/s
    """
    v0 = 3.971 * 10**3  # [km / s]
    tau = (2.56 * 10 ** (-2))  # [Gyr]
    return v0 * (1 + t / tau) ** (-0.43)


def sound_speed(T):
    """
    Parker Model
    :param T: Coronal Temperature in K
    :return: sound speed in km/s
    """
    return np.sqrt(k_b * T / m_p)


def critical_radius(M, T):
    """
    Parker Model
    :param M: Stellar mss in M_sun
    :param T: Coronal Temperature in K
    :return: critical radius in AU
    """
    return m_p * G * M / (4 * k_b * T)
