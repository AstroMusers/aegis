import numpy as np
import pandas as pd
import pytest

from aegis import wind
from aegis.catalog import WIND_SPEED, WIND_TEMPERATURE


@pytest.fixture(scope="module")
def profiles(catalog):
    return wind.compute_wind_profiles(catalog)


def test_recomputed_winds_match_the_archive_except_known_solver_fixes(profiles, winds):
    """The archived table predates the branch-selection fixes described in the README.

    Those fixes changed the orbital speed of 33 planets (including AF Lep b and
    PDS 70 b); coronal temperatures are unchanged.
    """
    table = profiles.table().set_index("Name")
    archived = winds.set_index("Name").loc[table.index]
    np.testing.assert_array_equal(table[WIND_TEMPERATURE], archived[WIND_TEMPERATURE])
    changed = set(table.index[table[WIND_SPEED] != archived[WIND_SPEED]])
    assert len(changed) == 33 and {"AF Lep b", "PDS 70 b"} <= changed


def test_speeds_solve_the_parker_equation_on_the_right_branch(profiles, catalog):
    for index in range(0, len(catalog), 97):
        temperature, critical = profiles.temperatures[index], profiles.critical_radii[index]
        mass, radius = catalog["st_mass"].iloc[index], catalog["pl_orbsmax"].iloc[index]
        speed = wind.solve_wind_speed(radius, temperature, mass, critical)
        assert abs(wind.parker_wind_residual(speed, temperature, mass, radius)) < 1e-6
        assert (speed < wind.sound_speed(temperature)) == (radius < critical)


@pytest.mark.parametrize("name", ["AF Lep b", "PDS 70 b"])
def test_previously_failing_orbital_solves_converge(profiles, catalog, name):
    index = int(np.flatnonzero(profiles.names == name).item())
    temperature, critical = profiles.temperatures[index], profiles.critical_radii[index]
    mass, radius = catalog["st_mass"].iloc[index], catalog["pl_orbsmax"].iloc[index]
    speed = profiles.speeds_at_orbit[index]
    assert speed > wind.sound_speed(temperature)
    assert abs(wind.parker_wind_residual(speed, temperature, mass, radius)) < 1e-6


@pytest.mark.parametrize("radius_factor", [0.5, 3.0])
@pytest.mark.parametrize("failure", ["failed", "large_residual", "wrong_branch"])
def test_bracketed_fallback(radius_factor, failure, monkeypatch):
    temperature, mass = 2e6, 1.0
    critical = wind.critical_radius(mass, temperature)
    radius = radius_factor * critical
    wrong = wind.sound_speed(temperature) * (2 if radius_factor < 1 else 0.5)

    def fake_fsolve(function, guess, full_output):
        if failure == "failed":
            return np.array([3.0]), {"fvec": np.array([0.0])}, 5, ""
        if failure == "large_residual":
            return np.array([3.0]), {"fvec": np.array([1.0])}, 1, ""
        return np.array([np.log10(wrong)]), {"fvec": np.array([0.0])}, 1, ""

    monkeypatch.setattr(wind, "fsolve", fake_fsolve)
    speed = wind.solve_wind_speed(radius, temperature, mass, critical)
    assert abs(wind.parker_wind_residual(speed, temperature, mass, radius)) < 1e-6
    assert (speed < wind.sound_speed(temperature)) == (radius < critical)


@pytest.mark.parametrize("bad", [0.0, -1.0, np.nan, np.inf])
def test_nonphysical_inputs_are_rejected(bad):
    with pytest.raises(ValueError, match="finite and positive"):
        wind.solve_wind_speed(bad, 2e6, 1.0, 0.01)


def test_wind_outputs(profiles, tmp_path):
    path = tmp_path / "stellar_wind_predictions_3004.tsv"
    wind.write_wind_outputs(profiles, path, tau_boo_path=tmp_path / "taub_wind.npz")
    table = pd.read_csv(path, sep="\t")
    assert list(table.columns) == ["Name", WIND_TEMPERATURE, WIND_SPEED]
    with np.load(tmp_path / "taub_wind.npz") as archive:
        assert archive["ranges"].shape == archive["speeds"].shape == (100,)
