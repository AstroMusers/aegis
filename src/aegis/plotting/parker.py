"""Figure 4: perpendicular interplanetary magnetic field around tau Boo b."""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch
from scipy.interpolate import griddata
from tdpy.verbosity import print

from aegis.physics import (
    B_r as radial_magnetic_field,
    SOLAR_RADII_PER_AU,
    imf as magnetic_field_magnitude,
    imf_perp as perpendicular_magnetic_field,
    keplerian,
    star_surface_b,
    v_eff as effective_wind_speed,
)

# tau Boo system parameters adopted for the figure.
STAR_MASS = 1.4  # [M_sun]
STAR_RADIUS = 1.44  # [R_sun]
STAR_AGE = 2  # [Gyr]
STAR_ROTATION_PERIOD = 4  # [d]
PLANET_ORBIT = 0.049  # [AU]
# 2 pi times the AU in km divided by a day in s, so that B_phi = B_r * C r / (P v).
CONVERSIONS_CONSTANT = 2 * np.pi * 1731


def plot_parker_spiral(ranges, speeds, output_path=None, show=False):
    """Map ``B_perp`` [nT] from the tau Boo wind profile ``speeds`` [km/s] at ``ranges`` [AU]."""
    colormap = "viridis"

    M, R, a, P_rot = STAR_MASS, STAR_RADIUS, PLANET_ORBIT, STAR_ROTATION_PERIOD
    solar_radii_per_au = SOLAR_RADII_PER_AU
    B0 = star_surface_b(STAR_AGE, -0.655)  # [G]
    conversions_constant = CONVERSIONS_CONSTANT

    ranges = np.asarray(ranges)
    speeds = np.asarray(speeds)

    kepler = keplerian(M, ranges)
    v_eff = effective_wind_speed(speeds, kepler)

    theta = np.linspace(0, 2 * np.pi, 101)
    r, theta = np.meshgrid(ranges, theta)

    B_r = radial_magnetic_field(B0, R, r)

    B_phi = B_r * conversions_constant * r / P_rot / speeds

    B = magnetic_field_magnitude(B_r, B_phi)

    B_perp = perpendicular_magnetic_field(B_r, B_phi, kepler, speeds) * 1e5  # nT

    B_perp = np.log10(B_perp)
    B = np.log10(B) + 5  # nT

    fig, ax = plt.subplots(subplot_kw={'projection': 'polar'}, constrained_layout=True)
    ax.grid(False)

    r = np.log10(r)

    masked_values = np.ma.masked_where(r < np.log10(R/solar_radii_per_au), B_perp)

    c = ax.pcolormesh(theta, r, masked_values, shading='gouraud', cmap=colormap)

    fig.colorbar(c, orientation="vertical", pad=0.09, extend="both", fraction=0.03, aspect=30, label=r"log$_{10}$($B_\perp$ [nT])")

    ax.set_xlabel(r'$\phi$', loc="right", labelpad=-180, color="white")
    ax.set_rlabel_position(-90)

    ax.tick_params(axis='y', colors='pink')
    ax.set_rticks([-1, -0.5, 0])

    ax.text(- 95 * np.pi / 180, (np.min(r)+np.max(r))/2 + 0.8, r'log$_{10}$($r$ [AU])', ha='center', va='center', fontsize=13, rotation=90, color="pink")

    circle_radius = -r[0][0] + np.log10(a)
    circle = Circle((0, 0), circle_radius, transform=ax.transData._b, color='w', fill=False, linestyle='-.', linewidth=2)
    ax.add_patch(circle)

    circle2_radius = -r[0][0] + np.log10(R/solar_radii_per_au)
    circle2 = Circle((0, 0), circle2_radius, transform=ax.transData._b, color='red', fill=False, linestyle='-', linewidth=2)
    ax.add_patch(circle2)

    dot_radius = np.log10(a)
    dot_angle = 120 * np.pi / 180
    ax.scatter(dot_angle, dot_radius, color="red", edgecolor="k")
    ax.text(dot_angle, dot_radius+0.2, r"$\tau$ Boo b", ha="center", va="center", color="yellow", rotation=dot_angle * 180 / np.pi - 90)

    line1 = Line2D([], [], color="w", linestyle='-.', linewidth=2)
    line2 = Line2D([], [], color="red", linestyle='-', linewidth=2)

    add_curved_arrow(ax, 0.1, 0, 15 * np.pi / 180)

    points = np.array([r.flatten(), theta.flatten()]).T
    values_flat = masked_values.flatten()
    point_of_interest = np.array([[dot_radius, dot_angle]])

    interpolated_value = griddata(points, values_flat, point_of_interest, method='linear')

    norm = Normalize(vmin=masked_values.min(), vmax=masked_values.max())
    cmap = plt.get_cmap(colormap)
    mappable = ScalarMappable(norm=norm, cmap=cmap)
    dot_color = mappable.to_rgba(interpolated_value[0])

    fig.legend((line1,), ("Orbit",), frameon=True, shadow=True, facecolor=dot_color, labelcolor="w", ncol=1)
    fig.legend((line2,), ("Stellar Surface",), frameon=True, shadow=True, labelcolor="k", ncol=1, loc=2)

    if output_path is not None:
        print(f"Writing to {output_path}...")
        fig.savefig(output_path, dpi=300)

    if show:
        plt.show()
    else:
        plt.close(fig)
    return fig


def add_curved_arrow(ax, radius, start_angle, end_angle):
    arrow = FancyArrowPatch((start_angle, radius), (end_angle, radius),
                            transform=ax.transData, color='white', connectionstyle="arc3,rad=0.12",
                            arrowstyle='->', mutation_scale=15)
    ax.add_patch(arrow)

