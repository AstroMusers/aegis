import ast
from copy import deepcopy
import math
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize, to_rgba
from matplotlib.lines import Line2D
import matplotlib.ticker as ticker
import numpy as np
import pandas as pd
import pytest
from unittest.mock import Mock, call
from tdpy.verbosity import print

from tdpy.plotting import apply_plot_theme, configure_plot_style, plot_background_colors, plot_style, themed_plot, visual_theme_path
from tdpy.numerics import has_masked_or_complex_values


@pytest.mark.parametrize(
    "styler,major_length,major_width,minor_length,minor_width",
    [
        ("retro_noir", 7, 1.25, 4, 1.25),
        ("hist_noir", 5, 1.5, 2, 1.1),
    ],
)
def test_noir_axis_styles_preserve_tick_and_spine_settings(
    styler, major_length, major_width, minor_length, minor_width
):
    from radio_module import hist_noir, retro_noir

    axis = Mock()
    axis.spines = {side: Mock() for side in ("top", "bottom", "left", "right")}

    {"retro_noir": retro_noir, "hist_noir": hist_noir}[styler](axis)

    axis.grid.assert_called_once_with(False)
    assert axis.tick_params.call_args_list == [
        call(
            direction="in", which="major", length=major_length,
            right=True, top=True, width=major_width,
        ),
        call(
            direction="in", which="minor", length=minor_length,
            right=True, top=True, width=minor_width,
        ),
    ]
    for spine in axis.spines.values():
        spine.set_linewidth.assert_called_once_with(major_width)

def test_native_histogram_dark_theme_preserves_white_file(tmp_path, monkeypatch):
    import plotter

    monkeypatch.chdir(tmp_path)
    intensities = [[0.1, 1.0, 10.0]] * 3
    fields = [1.0, 10.0, 100.0]
    white = plotter.outcome_dist_hists(intensities, 'both', fields, save=True, return_figure=True)
    plt.close(white)
    original = (tmp_path / 'hist.pdf').read_bytes()
    dark = plotter.outcome_dist_hists(intensities, 'both', fields, save=True,
                                      typevisuback='dark', return_figure=True)
    try:
        assert dark.get_facecolor() == to_rgba('black')
        assert (tmp_path / 'hist_darktheme.pdf').is_file()
        assert (tmp_path / 'hist.pdf').read_bytes() == original
    finally:
        plt.close(dark)


@pytest.fixture
def plot_functions(tmp_path):
    path = Path(__file__).with_name('plotter.py')
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    names = {'minor_tick_format', 'outcome_dist_hists', 'is_within_limits', 'scatter_plot', 'scatter_plot_bokeh'}
    functions = [node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name in names]

    def late_style(axis):
        axis.set_facecolor('gray')
        axis.figure.set_facecolor('gray')

    namespace = {
        'np': np, 'pd': pd, 'math': math, 'plt': plt, 'Path': Path, 'deepcopy': deepcopy,
        'Normalize': Normalize, 'ScalarMappable': ScalarMappable, 'Line2D': Line2D, 'ticker': ticker,
        'plot_style': plot_style, 'configure_plot_style': configure_plot_style, 'apply_plot_theme': apply_plot_theme,
        'themed_plot': themed_plot, 'visual_theme_path': visual_theme_path,
        'print': print, 'has_masked_or_complex_values': has_masked_or_complex_values,
        'IsBurst': True, 'DATA_DIR': tmp_path, 'real_outliers': set(), 'adjust_text': None,
        'smplotlib': None, 'retro_noir': late_style,
        'Freq_1': pd.Series([20.0, 30.0]), 'L_EU_1': pd.Series([0.001, 0.002]),
        'Freq_2': pd.Series([120.0, 150.0], index=[2, 3]), 'L_EU_2': pd.Series([0.001, 0.002], index=[2, 3]),
        'NenuFreq': np.array([15.0, 85.0]), 'NenuNoise': np.array([0.001, 0.002]),
        'uGMRT': pd.DataFrame({'Frequencies': [[100.0, 200.0]] * 4, 'RMS Noise': [[0.001, 0.002]] * 4}),
        'MWA': pd.DataFrame({'Frequencies': [[70.0, 100.0]] * 5, 'RMS Noise': [[0.001, 0.002]] * 5}),
        'y_both_minerr': np.array([0.0001, 0.0001]), 'y_both_maxerr': np.array([0.0001, 0.0001]),
    }
    exec(compile(ast.Module(body=functions, type_ignores=[]), str(path), 'exec'), namespace)
    return namespace


@pytest.mark.parametrize('magnetic_fields,expected_bins', [
    ([1.0, 7.0, 30.0], np.logspace(0, 2, 5)),
    ([1.0, 3.0, 7.0], np.logspace(0, 1, 3)),
    ([1.0, 10.0, 100.0], np.logspace(0, 2, 5)),
    ([10.0, 10.0], np.logspace(1, 2, 3)),
    ([1.0, np.nextafter(100.0, np.inf)],
     np.array([1.0, np.sqrt(10.0), 10.0, np.sqrt(1000.0), np.nextafter(100.0, np.inf)])),
    ([np.nextafter(100.0, -np.inf), 100.0],
     np.array([np.nextafter(100.0, -np.inf), np.sqrt(100000.0), 1000.0])),
])
@pytest.mark.parametrize('burst', [True, False])
def test_native_magnetic_histogram_counts_every_planet(magnetic_fields, expected_bins, burst, monkeypatch):
    import plotter

    monkeypatch.setattr(plotter, 'IsBurst', burst)
    original = list(magnetic_fields)
    figure = plotter.outcome_dist_hists([[0.1, 1.0, 10.0]] * 3, 'both', magnetic_fields, return_figure=True)
    try:
        patches = figure.axes[1].patches
        np.testing.assert_array_equal([patch.get_height() for patch in patches],
                                      np.histogram(magnetic_fields, bins=expected_bins)[0])
        np.testing.assert_allclose([patch.get_x() for patch in patches], expected_bins[:-1])
        assert sum(patch.get_height() for patch in patches) == len(magnetic_fields)
        assert magnetic_fields == original
        emission = 'Burst' if burst else 'Quiescent'
        assert figure.axes[0].get_xlabel() == f'Flux Density of {emission} Emission [Jy]'
        assert figure.axes[1].get_xlabel() == 'Magnetic Field Strength at the Surface [G]'
    finally:
        plt.close(figure)


@pytest.mark.parametrize('which,error_index', [('mag', 0), ('kin', 1), ('both', 2)])
@pytest.mark.parametrize('index', [[0, 1], [10, 20]])
@pytest.mark.parametrize('zoom', [False, True])
def test_native_scatter_uses_supplied_errors_without_mutating_inputs(which, error_index, index, zoom):
    from plotter import scatter_plot

    data = pd.DataFrame({'Names': ['A', 'B'], 'l_mag': ['A', ''], 'l_kin': ['A', ''],
                         'l_both': ['A', ''], 'x': [20.0, 40.0], 'y_mag': [0.01, 0.02],
                         'y_kin': [0.03, 0.04], 'y_both': [0.05, 0.06],
                         'd': [20.0, 30.0], 's': [-2.0, -1.0]}, index=index)
    before_data = data.copy(deep=True)
    y_errors = [[np.array([0.001 * (index + 1), 0.002]),
                 np.array([0.004 * (index + 1), 0.005])] for index in range(3)]
    x_errors = [np.array([1.0, 2.0]), np.array([3.0, 4.0])]
    before_y, before_x = deepcopy(y_errors), deepcopy(x_errors)
    detections = pd.DataFrame({'Name': ['A', 'B'], 'Freq': [20.0, 40.0], 'Flux': [0.05, 0.06]})
    figure = scatter_plot(data, which, y_errors, x_errors, detections, [1.0] * 4,
                          zoom=zoom, return_figure=True)
    try:
        errorbar = figure.axes[0].containers[-1]
        horizontal, vertical = errorbar.lines[2]
        y_values = data[f'y_{which}'].to_numpy()
        np.testing.assert_allclose(horizontal.get_segments()[0], [[19.0, y_values[0]], [23.0, y_values[0]]])
        np.testing.assert_allclose(vertical.get_segments()[0],
                                   [[20.0, y_values[0] - before_y[error_index][0][0]],
                                    [20.0, y_values[0] + before_y[error_index][1][0]]])
        if zoom:
            assert len(horizontal.get_segments()) == len(vertical.get_segments()) == 1
        else:
            np.testing.assert_allclose(horizontal.get_segments()[1], [[40.0, y_values[1]], [40.0, y_values[1]]])
            np.testing.assert_allclose(vertical.get_segments()[1], [[40.0, y_values[1]], [40.0, y_values[1]]])
        for actual, expected in zip(y_errors, before_y):
            for actual_bound, expected_bound in zip(actual, expected):
                np.testing.assert_array_equal(actual_bound, expected_bound)
        for actual, expected in zip(x_errors, before_x):
            np.testing.assert_array_equal(actual, expected)
        pd.testing.assert_frame_equal(data, before_data)
    finally:
        plt.close(figure)


@pytest.mark.parametrize('kind', ['histogram', 'scatter'])
@pytest.mark.parametrize('typeplotback', ['white', 'dark'])
@pytest.mark.parametrize('save', [False, True])
@pytest.mark.parametrize('inherit', [False, True])
def test_plot_functions_honor_requested_theme(plot_functions, monkeypatch, tmp_path, capsys, kind, typeplotback, save, inherit):
    background, foreground = plot_background_colors(typeplotback)
    displayed = []

    def inspect_display():
        figure = plt.gcf()
        displayed.append(figure)
        assert figure.get_facecolor() == to_rgba(background)
        for axis in figure.axes:
            assert axis.get_facecolor() == to_rgba(background)
            assert axis.xaxis.label.get_color() == foreground
            assert axis.yaxis.label.get_color() == foreground
            assert all(spine.get_edgecolor() == to_rgba(foreground) for spine in axis.spines.values())
            assert not any(line.get_visible() for line in axis.get_xgridlines())
            assert not any(line.get_visible() for line in axis.get_ygridlines())
        FigureCanvasAgg(figure).draw()
        np.testing.assert_array_equal(np.asarray(figure.canvas.buffer_rgba())[0, 0],
                                      np.array(to_rgba(background)) * 255)

    monkeypatch.setattr(plt, 'show', inspect_display)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv('TDPY_VERBOSITY', '1')
    capsys.readouterr()
    plot_functions['plot_background_colors'] = plot_background_colors
    options = {} if inherit else {'typeplotback': typeplotback}
    outer_theme = typeplotback if inherit else ('dark' if typeplotback == 'white' else 'white')
    with plot_style(outer_theme):
        original = dict(plt.rcParams)
        try:
            if kind == 'histogram':
                assert plot_functions['outcome_dist_hists'](
                    [[0.1, 1.0, 10.0]] * 3, 'both', [1.0, 10.0, 100.0],
                    save=save, **options,
                ) is None
            else:
                data = pd.DataFrame({'Names': ['A', 'B'], 'l_mag': ['A', 'B'], 'l_kin': ['A', 'B'],
                                     'l_both': ['A', 'B'], 'x': [20.0, 40.0], 'y_both': [0.001, 0.01],
                                     'd': [20.0, 40.0], 's': [-2.0, -1.0]})
                before = data.copy(deep=True)
                errors = [[np.full(2, 0.0001), np.full(2, 0.0001)] for _ in range(3)]
                detections = pd.DataFrame({'Name': ['A', 'B'], 'Freq': [20.0, 40.0], 'Flux': [0.001, 0.01]})
                assert plot_functions['scatter_plot'](
                    data, 'both', errors, [np.ones(2), np.ones(2)], detections,
                    [1.0] * 4, zoom=True, save=save, **options,
                ) is None
                pd.testing.assert_frame_equal(data, before)
                np.testing.assert_array_equal(displayed[0].axes[0].collections[0].get_offsets(), data[['x', 'y_both']])
            assert dict(plt.rcParams) == original
            assert len(displayed) == 1
            if save:
                stem = 'hist' if kind == 'histogram' else 'zoom'
                theme_tag = '_darktheme' if typeplotback == 'dark' else ''
                filename = tmp_path / f'{stem}{theme_tag}.pdf'
                print(f'Reading from {filename}...')
                assert filename.read_bytes().startswith(b'%PDF-')
                write_path = filename.name if kind == 'histogram' else filename
                assert capsys.readouterr().out.splitlines() == [
                    f'Writing to {write_path}...',
                    f'Reading from {filename}...',
                ]
            else:
                assert capsys.readouterr().out == ''
        finally:
            plt.close('all')


def test_radio_population_plot_shows_brighter_bands_and_dsa_coverage(plot_functions):
    plot_functions['plot_background_colors'] = plot_background_colors
    plot_functions['y_both_minerr'] = np.full(3, 0.0001)
    plot_functions['y_both_maxerr'] = np.full(3, 0.0001)
    data = pd.DataFrame({
        'Names': ['Planet A', 'Planet B', 'Planet C'],
        'l_mag': ['', '', ''], 'l_kin': ['', '', ''], 'l_both': ['', '', ''],
        'x': [15.0, 40.0, 180.0], 'y_mag': [0.001, 0.01, 0.1],
        'y_kin': [0.001, 0.01, 0.1], 'y_both': [0.001, 0.01, 0.1],
        'd': [24.0, 36.0, 48.0], 's': [-2.0, -1.0, 0.0],
    })
    errors = [[np.full(3, 0.0001), np.full(3, 0.0001)] for _ in range(3)]
    detections = pd.DataFrame({'Name': data['Names'], 'Freq': data['x'], 'Flux': data['y_both']})
    figure = plot_functions['scatter_plot'](
        data, 'both', errors, [np.ones(3), np.ones(3)], detections,
        [1.0, 1.0, 1.0, 1.0], fix_lim=True,
        typeplotback='dark', return_figure=True,
    )
    try:
        axis = figure.axes[0]
        dsa_band = next(
                     (patch for patch in axis.patches
                      if patch.get_label() == 'DSA-2000 · Hallinan et al. 2019'),
            None,
        )
        assert dsa_band is not None
        assert dsa_band.get_x() == 700
        assert dsa_band.get_width() == 1300
        assert dsa_band.get_alpha() == pytest.approx(0.12)
        expected_ymin = (np.log10(1e-5) - np.log10(axis.get_ylim()[0])) / (
            np.log10(axis.get_ylim()[1]) - np.log10(axis.get_ylim()[0])
        )
        assert dsa_band.get_y() == pytest.approx(expected_ymin)
        assert dsa_band.get_height() == pytest.approx(1 - expected_ymin)
        assert "Hallinan et al. 2019" in dsa_band.get_label()
        assert any(text.get_text() == "10 μJy (5σ)" for text in axis.texts)
        dsa_limit = next(
            line for line in axis.lines
            if np.array_equal(line.get_xdata(), [700, 2000])
            and np.allclose(line.get_ydata(), 1e-5)
        )
        assert dsa_limit.get_linestyle() == "--"

        observatory_bands = {
            collection.get_label(): collection
            for collection in axis.collections
            if collection.get_label() in {'LOFAR LBA', 'LOFAR HBA', 'NenuFAR', 'uGMRT', 'MWA'}
        }
        assert set(observatory_bands) == {'LOFAR LBA', 'LOFAR HBA', 'NenuFAR', 'uGMRT', 'MWA'}
        expected_colors = {
            'LOFAR LBA': '#FF5B6E', 'LOFAR HBA': '#D77BFF',
            'NenuFAR': '#5BFF8F', 'uGMRT': '#38CFFF', 'MWA': '#E6F1F1',
        }
        for label, collection in observatory_bands.items():
            assert collection.get_alpha() == pytest.approx(0.22)
            np.testing.assert_allclose(collection.get_facecolor()[0], to_rgba(expected_colors[label], 0.22))
        legend_labels = {text.get_text() for text in axis.get_legend().get_texts()}
        assert dsa_band.get_label() in legend_labels
    finally:
        plt.close(figure)


@pytest.mark.parametrize('bad_errors', [
    [np.ma.array([0.1, 0.2], mask=[True, False]), np.ones(2)],
    [np.array([0.1 + 0.2j, 0.2]), np.ones(2)],
    [np.ones(2)], [np.ones(2), np.ones(2), np.ones(2)],
])
def test_bokeh_plot_rejects_ambiguous_uncertainties(plot_functions, bad_errors):
    pytest.importorskip('bokeh')
    data = pd.DataFrame({'Names': ['A', 'B'], 'x': [20., 40.],
                         'y_both': [0.001, 0.01], 's': [-2., -1.]})
    errors = [[np.ones(2), np.ones(2)] for _ in range(3)]
    with pytest.raises(ValueError, match='Plot uncertainties'):
        plot_functions['scatter_plot_bokeh'](data, 'both', errors, bad_errors)
    with pytest.raises(ValueError, match='Plot uncertainties'):
        plot_functions['scatter_plot_bokeh'](data, 'both', [errors[0], errors[1], bad_errors],
                                              [np.ones(2), np.ones(2)])


@pytest.mark.parametrize('position', [0, 1, 2, 3])
@pytest.mark.parametrize('invalid_kind', ['masked', 'complex'])
def test_native_bokeh_uncertainties_use_shared_validation(position, invalid_kind, monkeypatch):
    pytest.importorskip('bokeh')
    import plotter

    data = pd.DataFrame({'Names': ['A', 'B'], 'x': [20., 40.],
                         'y_both': [0.001, 0.01], 's': [-2., -1.]})
    vectors = [np.full(2, 0.1) for _ in range(4)]
    vectors[position] = (np.ma.array(vectors[position], mask=[False, True]) if invalid_kind == 'masked'
                         else vectors[position].astype(complex))
    y_errors = [[np.ones(2), np.ones(2)] for _ in range(2)] + [vectors[:2]]
    shared = Mock(wraps=has_masked_or_complex_values)
    monkeypatch.setattr(plotter, 'has_masked_or_complex_values', shared)
    with pytest.raises(ValueError, match='complete real vectors'):
        plotter.scatter_plot_bokeh(data, 'both', y_errors, vectors[2:])
    assert len(shared.call_args_list) == position + 1
    assert all(call.args[0] is vector for call, vector in zip(shared.call_args_list, vectors))


def test_native_bokeh_uncertainties_preserve_plotted_data(monkeypatch):
    pytest.importorskip('bokeh')
    import plotter

    data = pd.DataFrame({'Names': ['A', 'B'], 'l_both': ['A', 'B'], 'x': [20., 40.],
                         'y_both': [0.001, 0.01], 's': [-2., -1.]})
    before = data.copy(deep=True)
    y_errors = [[np.full(2, 0.0001), np.full(2, 0.0002)] for _ in range(3)]
    x_errors = [np.full(2, 1.), np.full(2, 2.)]
    originals = [value.copy() for value in y_errors[2] + x_errors]
    monkeypatch.setattr(plotter, 'has_masked_or_complex_values',
                        lambda value: np.ma.is_masked(value) or np.iscomplexobj(value))
    expected = plotter.scatter_plot_bokeh(data, 'both', y_errors, x_errors)
    shared = Mock(wraps=has_masked_or_complex_values)
    monkeypatch.setattr(plotter, 'has_masked_or_complex_values', shared)
    actual = plotter.scatter_plot_bokeh(data, 'both', y_errors, x_errors)
    expected_data = expected.renderers[0].data_source.data
    actual_data = actual.renderers[0].data_source.data
    assert actual_data.keys() == expected_data.keys()
    for key in actual_data:
        np.testing.assert_array_equal(actual_data[key], expected_data[key])
    assert len(shared.call_args_list) == 4
    assert all(call.args[0] is value for call, value in zip(shared.call_args_list, y_errors[2] + x_errors))
    pd.testing.assert_frame_equal(data, before)
    for value, original in zip(y_errors[2] + x_errors, originals):
        np.testing.assert_array_equal(value, original)


def test_bokeh_radio_plot_is_hoverable_and_serializes_without_mutating_inputs(plot_functions):
    pytest.importorskip('bokeh')
    from bokeh.embed import file_html
    from bokeh.models import HoverTool
    from bokeh.resources import INLINE

    data = pd.DataFrame({'Names': ['A', 'B'], 'l_both': ['A', 'B'], 'x': [20.0, 40.0],
                         'y_both': [0.001, 0.01], 's': [-2.0, -1.0]})
    before = data.copy(deep=True)
    errors = [[np.full(2, 0.0001), np.full(2, 0.0001)] for _ in range(3)]
    x_errors = [np.full(2, 1.0), np.full(2, 1.0)]

    figure = plot_functions['scatter_plot_bokeh'](data, 'both', errors, x_errors)

    pd.testing.assert_frame_equal(data, before)
    assert len(figure.select({'type': HoverTool})) == 1
    assert all(grid.grid_line_color is None for grid in figure.grid)
    assert figure.legend.click_policy == 'hide'
    source_data = figure.renderers[0].data_source.data
    np.testing.assert_array_equal(source_data['x'], data['x'])
    np.testing.assert_array_equal(source_data['y'], data['y_both'])
    np.testing.assert_allclose(source_data['x_low'], data['x'] - x_errors[0])
    np.testing.assert_allclose(source_data['x_high'], data['x'] + x_errors[1])
    np.testing.assert_allclose(source_data['y_low'], data['y_both'] - errors[2][0])
    np.testing.assert_allclose(source_data['y_high'], data['y_both'] + errors[2][1])
    scatter_renderers = [renderer for renderer in figure.renderers
                         if getattr(renderer, 'glyph', None) is not None
                         and renderer.glyph.__class__.__name__ == 'Scatter']
    assert sum(len(renderer.data_source.data['name']) for renderer in scatter_renderers) == 2
    html = file_html(figure, INLINE, 'Aegis radio predictions')
    assert 'Maximum Emission Frequency [MHz]' in html
    assert 'LOFAR LBA' in html