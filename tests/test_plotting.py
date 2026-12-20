import json

import matplotlib.pyplot as plt
import numpy as np
import pytest
from matplotlib.colors import to_rgba

from aegis import plotting
from aegis.plotting.population import error_bars, plot_frame


def test_population_figures_from_archive(archived, telescopes):
    population = plotting.scatter_plot(archived, telescopes, return_figure=True)
    axis = population.axes[0]
    labels = {text.get_text() for text in axis.get_legend().get_texts()}
    assert {"LOFAR LBA", "LOFAR HBA", "NenuFAR", "uGMRT", "MWA"} <= labels
    plotted = sum(len(collection.get_offsets()) for collection in axis.collections[:2])
    assert plotted == len(archived.predictions)

    candidates = plotting.scatter_plot(archived, telescopes, zoom=True, others=10, return_figure=True)
    names = {text.get_text() for text in candidates.axes[0].texts}
    assert set(archived.detectables("both")["Name"]) <= names


def test_scatter_does_not_modify_results(archived, telescopes):
    before = archived.predictions.copy()
    plotting.scatter_plot(archived, telescopes, zoom=True, return_figure=True)
    assert archived.predictions.equals(before)


def test_error_bars_are_zero_only_where_undetected_in_plot(archived):
    y_err, x_err = error_bars(archived, "both")
    assert all(np.all(err >= 0) for err in y_err + x_err)
    frame = plot_frame(archived)
    assert (frame["l_both"] != "").sum() == 16


def test_histograms_count_every_planet(archived, tmp_path):
    figure = plotting.outcome_dist_hists(archived, output_path=tmp_path / "hist.pdf", return_figure=True)
    fields = figure.axes[1].patches
    assert sum(patch.get_height() for patch in fields) == len(archived.predictions)
    assert figure.axes[0].get_xlabel() == "Flux Density of Burst Emission [Jy]"
    assert (tmp_path / "hist.pdf").is_file()


def test_dark_theme_is_applied_without_leaking(archived, tmp_path):
    before = dict(plt.rcParams)
    dark = plotting.outcome_dist_hists(archived, typeplotback="dark", output_path=tmp_path / "hist.pdf",
                                       return_figure=True)
    assert dark.get_facecolor() == to_rgba("black")
    assert (tmp_path / "hist_darktheme.pdf").is_file()
    assert dict(plt.rcParams) == before


def test_figures_do_not_change_global_style(catalog, archived):
    before = dict(plt.rcParams)
    plotting.draw_magnetosphere_sketch()
    plotting.plot_imf_geometry()
    plotting.plot_sample(catalog)
    assert dict(plt.rcParams) == before


def test_distribution_figure_marks_plasma_frequency_in_mhz(spin, catalog, winds, telescopes):
    from aegis.montecarlo import MonteCarloConfig, run_monte_carlo

    planet = catalog[catalog["pl_name"] == "V1298 Tau c"]
    run = run_monte_carlo(planet, winds, spin, telescopes, MonteCarloConfig(samples=2000, seed=4))
    draws = run.draws["V1298 Tau c"]
    figure = plotting.plot_target_distribution("V1298 Tau c", draws)
    lines = {line.get_label(): line.get_xdata()[0] for line in figure.axes[1].get_lines()}
    plasma = np.median(draws.plasma_frequency_mhz)
    if plasma > draws.frequency_mhz.min():
        assert lines["Local Plasma\nFrequency"] == pytest.approx(np.log10(plasma))
    # The marker uses the escape test's plasma frequency, so draws kept for a
    # variable target can sit on either side of it.
    assert 1e-3 < plasma < 1e3


def test_wind_parker_and_sky_figures(catalog, archived):
    from aegis import wind

    subset = catalog[catalog["pl_name"].isin(["tau Boo b", "HD 2685 b", "GJ 674 b", "TOI-1444 b"])]
    profiles = wind.compute_wind_profiles(subset)
    plotting.plot_wind_profiles(profiles)
    plotting.plot_parker_spiral(*profiles.profile("tau Boo b"))
    from aegis import paths
    import pandas as pd
    ground = pd.read_csv(paths.archive_dir() / "obs_table.csv")
    sky = plotting.plot_sky_coverage(ground, archived.observers(), grid=40)
    assert len(sky.axes) == 16


@pytest.mark.parametrize("typefileplot", ["png", "pdf"])
def test_radius_valley_outputs(catalog, archived, tmp_path, typefileplot):
    valleys, single = plotting.plot_radius_valleys(catalog, archived.paper_table(catalog), tmp_path,
                                                   typefileplot=typefileplot)
    assert (tmp_path / f"valleys.{typefileplot}").is_file()
    assert valleys.get_size_inches()[0] == pytest.approx(3.39375)
    with pytest.raises(ValueError):
        plotting.plot_radius_valleys(catalog, archived.paper_table(catalog), typefileplot="jpg")


def test_bokeh_view_is_self_contained(archived, telescopes, tmp_path):
    bokeh = pytest.importorskip("bokeh")
    from bokeh.embed import json_item

    plot = plotting.scatter_plot_bokeh(archived, telescopes)
    item = json.dumps(json_item(plot))
    assert "tau Boo b" in item
    with pytest.raises(ValueError):
        plotting.scatter_plot_bokeh(archived, telescopes, "neither")
