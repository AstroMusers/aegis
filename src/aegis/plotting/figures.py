"""Figures 2, 3, 5, 6 and 9 of Kaya & Daylan (2025)."""

from __future__ import annotations

import matplotlib.patheffects as path_effects
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from tdpy.numerics import find_nearest_index

from aegis.montecarlo import PlanetDraws
from aegis.plotting.style import retro_noir
from aegis.telescopes import LATITUDES_DEG
from aegis.visibility import TELESCOPE_ORDER, hours_above_elevation, max_elevation, sexagesimal_to_float
from aegis.wind import WindProfiles

try:
    from adjustText import adjust_text
except ImportError:
    adjust_text = None

SPECTRAL_COLORS = {"M": "xkcd:dark red", "K": "xkcd:tomato red", "G": "xkcd:mango", "F": "xkcd:sunflower yellow"}
IONOSPHERE_CUTOFF_MHZ = 10.0


def plot_wind_profiles(profiles: WindProfiles):
    """Figure 2: Parker wind speed against distance, one panel per spectral type (one planet per star)."""
    frame = pd.DataFrame({"names": profiles.names, "rs": profiles.radii, "ws": profiles.speeds,
                          "specs": profiles.spectral_types})
    frame["star_names"] = frame["names"].str[:-1]
    frame = frame.drop_duplicates(subset=["star_names"])
    frame = frame[~frame["specs"].isin(["N", "A"])]
    groups = {category: group.reset_index(drop=True) for category, group in frame.groupby("specs")}

    fig, axs = plt.subplots(2, 2, figsize=(6, 6), sharex=True, sharey=True)
    for k, (spectral_type, group) in enumerate(groups.items()):
        ax = axs[k // 2, k % 2]
        color = SPECTRAL_COLORS.get(spectral_type, "black")
        for i in range(len(group)):
            radii, speeds = group.rs[i], group.ws[i]
            critical = find_nearest_index(radii, radii[0] * 10)  # grid starts at 0.1 r_c
            ax.plot(radii[critical], speeds[critical], "k*", markersize=3, alpha=0.5)
            if i == 0 and k == 0:
                ax.plot([], [], "k*", label="$r_c$", markersize=10)
            ax.plot(radii, speeds, color=color, alpha=0.1)
        ax.plot([], [], label=spectral_type, color=color)
        ax.set(yscale="log", xscale="log", ylim=(10, 5000), xlim=(3e-5, 50))
        retro_noir(ax)

    fig.supylabel(r"Parker Wind Speed [km s$^{-1}$]")
    fig.supxlabel("Distance From Host Star [AU]")
    fig.suptitle("\n")
    handles, labels = [sum(items, []) for items in zip(*(ax.get_legend_handles_labels() for ax in fig.axes))]
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 1), ncol=5, frameon=True, shadow=True)
    fig.subplots_adjust(top=0.85)
    fig.tight_layout()
    return fig


def plot_imf_geometry():
    """Figure 3: schematic of wind, orbital velocity and perpendicular field (illustrative lengths)."""
    wind = np.array([1.0, 0.0])
    orbital = np.array([0.0, -0.65])
    effective = wind - orbital
    field = np.array([0.65, 1.0])
    perpendicular = field - np.dot(field, effective) / np.dot(effective, effective) * effective
    figure, axis = plt.subplots(figsize=(5, 4), layout="constrained")
    for vector, label, color in ((wind, r"$\vec v$", "black"),
                                 (orbital, r"$\vec v_k$", "#b12b35"),
                                 (effective, r"$\vec v_{\rm eff}$", "#18764c"),
                                 (field, r"$\vec B$", "#185aa5"),
                                 (perpendicular, r"$\vec B_\perp$", "#805119")):
        axis.annotate("", vector, (0, 0), arrowprops={"arrowstyle": "->", "color": color, "lw": 2})
        axis.text(*(vector * 1.12), label, color=color, ha="center", va="center")
    axis.plot(0, 0, "ko")
    axis.set(xlim=(-0.7, 1.4), ylim=(-1, 1.4), aspect="equal")
    axis.axis("off")
    return figure


def plot_sample(catalog: pd.DataFrame):
    """Figure 5: distributions of six catalog parameters."""
    columns = ("pl_orbper", "pl_orbsmax", "pl_bmassj", "st_mass", "st_age", "sy_dist")
    labels = ("Orbital period [d]", "Semi-major axis [AU]", r"Planet mass [$M_J$]",
              r"Star mass [$M_\odot$]", "Star age [Gyr]", "Distance [pc]")
    bins = ((-1, 5, 13), (-2.5, 1.5, 13), (-3, 1.5, 9), (-1, 1, 9), (-2, 1.5, 15), (0.5, 2.5, 10))
    figure, axes = plt.subplots(2, 3, figsize=(10, 5), layout="constrained")
    for axis, column, label, edges in zip(axes.flat, columns, labels, bins):
        axis.hist(catalog[column], bins=np.logspace(*edges), color="black", histtype="step")
        axis.set(xlabel=label, xscale="log", yscale="log", ylabel="Number of planets")
        axis.grid(False)
    return figure


def plot_target_distribution(name: str, draws: PlanetDraws):
    """Figure 6: Monte Carlo flux-density and maximum-frequency distributions of one planet."""
    flux = draws.flux_jy["both"]
    flux_p16, flux_median, flux_p84 = np.percentile(flux, [16, 50, 84])
    frequency = draws.frequency_mhz
    freq_p16, freq_median, freq_p84 = np.percentile(frequency, [16, 50, 84])
    plasma = float(np.median(draws.plasma_frequency_mhz))

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(4, 6.4))
    ax1.hist(np.log10(flux), edgecolor="black")
    ax1.axvline(np.log10(flux_median), linestyle="--", color="crimson", label="Median")
    ax1.axvline(np.log10(flux_p16), color="xkcd:deep green", linestyle="--", label="16th & 84th\npercentiles")
    ax1.axvline(np.log10(flux_p84), color="xkcd:deep green", linestyle="--")
    ax1.set_xlabel("log$_{10}$(Flux Density [Jy])")
    ax1.set_ylabel("Bin Count")

    ax2.hist(np.log10(frequency), histtype="step")
    if plasma > frequency.min():
        ax2.axvline(np.log10(plasma), linestyle="dotted", label="Local Plasma\nFrequency")
    ax2.axvline(np.log10(freq_median), linestyle="--", color="firebrick")
    if frequency.min() < IONOSPHERE_CUTOFF_MHZ:
        ax2.axvline(np.log10(IONOSPHERE_CUTOFF_MHZ), linestyle="--", label="Ionosphere\ncutoff")
    ax2.axvline(np.log10(freq_p16), color="xkcd:deep green", linestyle="--")
    ax2.axvline(np.log10(freq_p84), color="xkcd:deep green", linestyle="--")
    ax2.set_xlabel("log$_{10}$(Frequency [MHz])")
    ax2.set_ylabel("Bin Count")

    fig.suptitle(name)
    handles_labels = [ax.get_legend_handles_labels() for ax in fig.axes]
    handles, labels = [sum(items, []) for items in zip(*handles_labels)]
    fig.legend(handles, labels, loc="upper right", bbox_to_anchor=(1, 1), ncol=1, frameon=True, shadow=True)
    return fig


def plot_sky_coverage(candidates: pd.DataFrame, observers: dict[str, list[str]], *, grid: int = 200):
    """Figure 9: maximum elevation and hours above 20 degrees, with the candidates each telescope detects."""
    ras, decs = np.meshgrid(np.linspace(0, 24, grid), np.linspace(-90, 90, grid))
    positions = pd.DataFrame({
        "Name": candidates["Name"],
        "ra": candidates["RA (J2000)"].map(sexagesimal_to_float),
        "dec": candidates["DEC (J2000)"].map(sexagesimal_to_float),
    })
    extent = [ras.min(), ras.max(), decs.min(), decs.max()]
    with plt.rc_context({"font.size": 7}):
        fig, axs = plt.subplots(len(TELESCOPE_ORDER), 2, figsize=(7, 9))
        for row, telescope in enumerate(TELESCOPE_ORDER):
            latitude = LATITUDES_DEG[telescope]
            ax, ax1 = axs[row]
            image = ax.imshow(max_elevation(decs, latitude), cmap=plt.cm.jet, origin="lower", extent=extent,
                              aspect="auto")
            fig.colorbar(image, label=r"Max. Elevation Angle ($\degree$)", ax=ax, extend="both")
            image = ax1.imshow(hours_above_elevation(ras, decs, latitude), cmap=plt.cm.turbo, origin="lower",
                               extent=extent, aspect="auto")
            fig.colorbar(image, label=r"Time above $20\degree$ (Hours/day)", ax=ax1, extend="both")

            detected = positions[positions["Name"].isin(observers.get(telescope, []))].reset_index(drop=True)
            for axis in (ax, ax1):
                axis.set_title(telescope)
                axis.set_xlabel("R.A. (h)")
                axis.set_ylabel(r"DEC ($\degree$)")
                axis.plot(detected.ra, detected.dec, "o", color="white", markersize=7, markeredgewidth=1,
                          markeredgecolor="black", linestyle="None")
                texts = [axis.text(r, d, n, ha="center", va="center", color="white",
                                   path_effects=[path_effects.Stroke(linewidth=0.5, foreground="black"),
                                                 path_effects.Normal()])
                         for n, r, d in zip(detected.Name, detected.ra, detected.dec)]
                retro_noir(axis)
                if adjust_text is not None and texts:
                    adjust_text(texts, ax=axis)
        fig.subplots_adjust(hspace=0.6)
    return fig
