"""Figure 10: planet radius against predicted surface field, split by irradiation."""

from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.legend_handler import HandlerTuple
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.text import Text
import pandas as pd
from tdpy.verbosity import print

from aegis.physics import field_from_max_freq
MAIN_TEXT_FONT_SIZE = 10  # [pt]
PAPER_COLUMN_WIDTH_INCHES = 3.39375  # [in]


def plot_radius_valleys(df, df2, output_directory=None, show=False, typefileplot="png"):
    """Return the three-panel and single-panel radius-valley figures.

    ``df`` is the NASA catalog and ``df2`` the table of escaping planets
    (``tables/all.csv``). With ``output_directory``, the figures are saved there as
    ``valleys`` and ``single_valley``.
    """
    if typefileplot not in {"png", "pdf"}:
        raise ValueError("typefileplot must be 'png' or 'pdf'")
    save = output_directory is not None

    reachers = df[df["pl_name"].isin(df2["Name"])]
    enough_data = reachers[["pl_name", "pl_bmassj", "pl_radj", "pl_orbsmax", "sy_dist", "st_age", "pl_orbper"]].copy()
    enough_data = enough_data.rename(columns={"pl_name": "Name"})
    merged = pd.merge(enough_data, df2, on="Name")

    orbital_distance_limit = 0.1  # [AU]
    jupiter_to_earth_radius = 11.2089  # [R_earth / R_Jupiter]
    planet_radius_limit = 7  # [R_earth]
    solar_age = 4.6  # [Gyr]
    merged_close = merged[
        (merged["pl_orbsmax"] < orbital_distance_limit)
        & (merged["pl_radj"] * jupiter_to_earth_radius < planet_radius_limit)
    ]

    radii = np.array(merged_close["pl_radj"]) * jupiter_to_earth_radius  # [R_earth]
    bFields = np.array(field_from_max_freq(merged_close["Max. Frequency [MHz]"] * 1e6))  # [G]
    pers = np.array(merged_close["pl_orbper"])  # [days]

    irradiance = np.array(7.02e-2 * (merged_close["st_age"] / solar_age) ** (-1.74) / merged_close["pl_orbsmax"]**2)

    x = bFields
    y = radii

    group_masker = irradiance
    masks = [np.where(group_masker < 10), np.where((group_masker > 10) & (group_masker < 100)), np.where(group_masker > 100)]
    bins = np.linspace(0, planet_radius_limit, 25)

    color1 = "xkcd:deep red"
    color2 = "xkcd:indigo"
    legend_labels = [r"Longer $T_\mathrm{orb}$", r"Shorter $T_\mathrm{orb}$"]
    legend_handles = [
        (
            Line2D([], [], marker="o", linestyle="None", markerfacecolor="none", markeredgecolor=color),
            Patch(facecolor="none", edgecolor=color, hatch=hatch),
        )
        for color, hatch in ((color1, "//////"), (color2, "\\\\\\\\\\\\"))
    ]
    legend_handler = {tuple: HandlerTuple(ndivide=2, pad=0.2)}

    fig, axs = plt.subplots(
        len(masks), 2,
        figsize=(PAPER_COLUMN_WIDTH_INCHES, PAPER_COLUMN_WIDTH_INCHES * 10 / 7),
        gridspec_kw={'width_ratios': [1, 1]}, sharey=True, sharex="col",
    )
    groups = [r"$R/R_\oplus$(Low $F_X$)", r"$R/R_\oplus$(Moderate $F_x$)", r"$R/R_\oplus$(High $F_X$)"]

    for i, mask in enumerate(masks):
        masker = pers[mask]
        median_masker = np.median(masker)
        colors_masked = np.where(masker > median_masker, color1, color2)

        ax1, ax2 = axs[i][0], axs[i][1]
        x_masked = x[mask]
        y_masked = y[mask]

        for color in [color1, color2]:
            idx = np.where(colors_masked == color)
            ax1.scatter(x_masked[idx], y_masked[idx], marker="o", linewidth=0.7, facecolors="none", edgecolors=color)

        ax1.set_xscale('log')
        ax1.set_ylabel(groups[i])
        ax1.tick_params(which="major", length=12)
        ax1.tick_params(which="minor", length=6)
        ax1.grid(False)
        ax2.grid(False)

        label_long = r"Longer $T_\mathrm{orb}$"
        label_short = r"Shorter $T_\mathrm{orb}$"
        ax2.hist(y_masked[colors_masked == color1], bins=bins, orientation='horizontal', color=color1, alpha=0.8, edgecolor=color1, linewidth=1, histtype="step", hatch="//////", label=label_long)
        ax2.hist(y_masked[colors_masked == color2], bins=bins, orientation='horizontal', color=color2, alpha=0.8, edgecolor=color2, linewidth=1, histtype="step", hatch="\\\\\\\\\\\\", label=label_short)
        ax2.hist(y_masked, bins=bins, orientation='horizontal', color='k', edgecolor='black', linewidth=2, histtype="step")
        ax2.tick_params(which="major", length=15)
        ax2.tick_params(which="minor", length=8)

        if i == len(masks)-1:
            ax1.set_xlabel(r'$B_\mathrm{surf}$ [G]')
            ax2.set_xlabel('N(R)')
        ax2.yaxis.tick_right()

        plt.tight_layout()
        plt.subplots_adjust(hspace=0.05, wspace=0.05)

    fig.legend(
        legend_handles, legend_labels, loc="upper center", bbox_to_anchor=(0.5, 1),
        ncol=2, framealpha=1, fancybox=True, handler_map=legend_handler,
    )

    for text in fig.findobj(match=Text):
        text.set_fontsize(MAIN_TEXT_FONT_SIZE)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    plt.subplots_adjust(hspace=0.05, wspace=0.05)

    if save:
        output_path = Path(output_directory) / f"valleys.{typefileplot}"
        print(f"Writing to {output_path}...")
        fig.savefig(output_path, dpi=300 if typefileplot == "png" else None)
    if show:
        plt.show()

    # Begin single valley plot
    colors = np.where(pers > np.median(pers), color1, color2)

    fig2, (ax1, ax2) = plt.subplots(1, 2, figsize=(7, 5), gridspec_kw={'width_ratios': [1, 1]}, sharey=True)
    for color in [color1, color2]:
        idx = np.where(colors == color)
        ax1.scatter(x[idx], radii[idx], marker="o", linewidth=0.7, facecolors="none", edgecolors=color)

    ax1.set_xscale('log')
    ax1.set_xlabel(r'$B_\mathrm{surf}$ [G]')
    ax1.set_ylabel(r'Radius $[R_\oplus]$')
    ax1.tick_params(which="major", length=12)
    ax1.tick_params(which="minor", length=6)
    ax1.grid(False)
    ax2.grid(False)

    ax2.hist(radii[colors == color1], bins=bins, orientation='horizontal', color=color1, alpha=0.8, edgecolor=color1, linewidth=1, histtype="step", hatch="//////", label=r"Longer $T_\mathrm{orb}$")
    ax2.hist(radii[colors == color2], bins=bins, orientation='horizontal', color=color2, alpha=0.8, edgecolor=color2, linewidth=1, histtype="step", hatch="\\\\\\\\\\\\", label=r"Shorter $T_\mathrm{orb}$")
    ax2.hist(radii, bins=bins, orientation='horizontal', color='k', edgecolor='black', linewidth=2, histtype="step")
    ax2.tick_params(which="major", length=15)
    ax2.tick_params(which="minor", length=8)

    ax2.set_xlabel('N(R)')
    ax2.yaxis.tick_right()

    plt.tight_layout()
    ax2.legend(
        legend_handles, legend_labels, fontsize=12, framealpha=1, fancybox=True,
        handler_map=legend_handler,
    )
    for text in fig2.findobj(match=Text):
        text.set_fontsize(MAIN_TEXT_FONT_SIZE)
    fig2.tight_layout()
    if save:
        output_path = Path(output_directory) / f"single_valley.{typefileplot}"
        print(f"Writing to {output_path}...")
        fig2.savefig(output_path, dpi=300 if typefileplot == "png" else None)
    if show:
        plt.show()
    return fig, fig2

