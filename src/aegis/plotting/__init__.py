"""Figures of Kaya & Daylan (2025). Importing this package does not draw anything."""

from aegis.plotting.figures import (
    plot_imf_geometry,
    plot_sample,
    plot_sky_coverage,
    plot_target_distribution,
    plot_wind_profiles,
)
from aegis.plotting.parker import plot_parker_spiral
from aegis.plotting.population import outcome_dist_hists, scatter_plot, scatter_plot_bokeh
from aegis.plotting.radius_valley import plot_radius_valleys
from aegis.plotting.sketch import draw_magnetosphere_sketch

__all__ = [
    "draw_magnetosphere_sketch", "outcome_dist_hists", "plot_imf_geometry", "plot_parker_spiral",
    "plot_radius_valleys", "plot_sample", "plot_sky_coverage", "plot_target_distribution",
    "plot_wind_profiles", "scatter_plot", "scatter_plot_bokeh",
]
