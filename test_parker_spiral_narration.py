import numpy as np
import pytest
from tdpy.verbosity import print

import parker_spiral


def test_parker_spiral_prunes_unused_cartesian_coordinates(monkeypatch):
    import ast
    import inspect
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    monkeypatch.setattr(parker_spiral.np, 'load', lambda path: {
        'ranges': np.geomspace(0.001, 1., 50),
        'speeds': np.full(50, 100.),
    })
    tree = ast.parse(inspect.getsource(parker_spiral.plot_parker_spiral))
    function = tree.body[0]
    figure_index = next(index for index, node in enumerate(function.body)
                        if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Tuple)
                        and [item.id for item in node.targets[0].elts] == ['fig', 'ax'])
    function.body[figure_index:figure_index] = ast.parse(
        'x = r * np.cos(theta)\ny = r * np.sin(theta)'
    ).body
    angle_index = next(index for index, node in enumerate(function.body)
                       if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name)
                       and node.targets[0].id == 'dot_angle')
    function.body[angle_index + 1:angle_index + 1] = ast.parse(
        'dot_x = dot_radius * np.cos(dot_angle)\ndot_y = dot_radius * np.sin(dot_angle)'
    ).body
    namespace = dict(parker_spiral.__dict__)
    exec(compile(ast.fix_missing_locations(tree), '<previous parker plot>', 'exec'), namespace)
    reference = namespace['plot_parker_spiral'](save=False, show=False)
    actual = parker_spiral.plot_parker_spiral(save=False, show=False)
    reference_canvas = FigureCanvasAgg(reference)
    actual_canvas = FigureCanvasAgg(actual)
    reference_canvas.draw()
    actual_canvas.draw()
    np.testing.assert_array_equal(actual_canvas.buffer_rgba(), reference_canvas.buffer_rgba())


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_parker_spiral_reuses_field_formulas_without_changing_map(dtype, monkeypatch):
    from unittest.mock import Mock
    from tdpy.util import retr_factconv

    ranges = np.geomspace(0.001, 1., 50).astype(dtype)  # [AU]
    speeds = np.full(50, 100., dtype=dtype)  # [km s^-1]
    monkeypatch.setattr(parker_spiral.np, 'load', lambda path: {'ranges': ranges, 'speeds': speeds})
    radial = Mock(wraps=parker_spiral.radial_magnetic_field)
    perpendicular = Mock(wraps=parker_spiral.perpendicular_magnetic_field)
    surface = Mock(wraps=parker_spiral.star_surface_b)
    magnitude_function = Mock(wraps=parker_spiral.magnetic_field_magnitude)
    effective_speed = Mock(wraps=parker_spiral.effective_wind_speed)
    conversion = Mock(wraps=retr_factconv)
    monkeypatch.setattr(parker_spiral, 'radial_magnetic_field', radial)
    monkeypatch.setattr(parker_spiral, 'perpendicular_magnetic_field', perpendicular)
    monkeypatch.setattr(parker_spiral, 'star_surface_b', surface)
    monkeypatch.setattr(parker_spiral, 'magnetic_field_magnitude', magnitude_function)
    monkeypatch.setattr(parker_spiral, 'effective_wind_speed', effective_speed)
    assert parker_spiral.retr_factconv is retr_factconv
    monkeypatch.setattr(parker_spiral, 'retr_factconv', conversion)

    figure = parker_spiral.plot_parker_spiral(save=False, show=False)

    radius, _ = np.meshgrid(ranges, np.linspace(0, 2 * np.pi, 101))
    kepler = parker_spiral.keplerian(1.4, ranges)
    field_zero = (1.89 / (4.6**(-0.655))) * 2**(-0.655)
    radial_field = field_zero * ((1.44 / 215) / radius)**2
    azimuthal_field = radial_field * (2 * np.pi * 1731) * radius / 4 / speeds
    magnitude = np.sqrt(radial_field**2 + azimuthal_field**2)
    expected = magnitude * abs(np.sin(np.arctan(azimuthal_field / radial_field)
                                      - np.arctan(kepler / speeds))) * 1e5
    expected = np.ma.masked_where(np.log10(radius) < np.log10(1.44 / 215), np.log10(expected))
    actual = figure.axes[0].collections[0].get_array()
    np.testing.assert_array_equal(np.ma.getdata(actual), np.ma.getdata(expected))
    np.testing.assert_array_equal(np.ma.getmaskarray(actual), np.ma.getmaskarray(expected))
    surface.assert_called_once_with(2, -0.655)
    radial.assert_called_once()
    perpendicular.assert_called_once()
    magnitude_function.assert_called_once()
    np.testing.assert_array_equal(magnitude_function.call_args.args[0], radial_field)
    np.testing.assert_array_equal(magnitude_function.call_args.args[1], azimuthal_field)
    effective_speed.assert_called_once()
    conversion.assert_called_once_with()
    np.testing.assert_array_equal(effective_speed.call_args.args[0], speeds)
    np.testing.assert_array_equal(effective_speed.call_args.args[1], kepler)


@pytest.mark.parametrize("verbosity", ["0", "1"])
def test_parker_spiral_file_narration_respects_verbosity(
    tmp_path, monkeypatch, capsys, verbosity
):
    monkeypatch.setenv("TDPY_VERBOSITY", verbosity)
    monkeypatch.setattr(parker_spiral, "DATA_DIR", tmp_path)
    monkeypatch.setattr(
        parker_spiral.np,
        "load",
        lambda path: {
            "ranges": np.logspace(-3, 0, 50),
            "speeds": np.full(50, 100.0),
        },
    )

    parker_spiral.plot_parker_spiral(save=True)

    input_path = tmp_path / "taub_wind.npz"
    output_path = tmp_path / "parker_spiral.pdf"
    assert output_path.is_file()
    print(f"Reading from {output_path}...")
    assert output_path.read_bytes().startswith(b"%PDF-")
    if verbosity == "0":
        assert capsys.readouterr().out == ""
    else:
        assert capsys.readouterr().out.splitlines() == [
            f"Reading from {input_path}...",
            f"Writing to {output_path}...",
            f"Reading from {output_path}...",
        ]