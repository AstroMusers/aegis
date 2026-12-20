import numpy as np
import pandas as pd
import pytest

from aegis.catalog import align_wind_table, catalog_uncertainty, validate_catalog


def test_paper_catalog_is_valid(catalog):
    validate_catalog(catalog)
    assert len(catalog) == 1579


@pytest.mark.parametrize(("upper", "lower", "expected"), [(0.4, -0.2, 0.3), (0.0, 0.0, 0.0),
                                                          (np.nan, -0.2, 2.3 / 5), (0.4, np.nan, 2.3 / 5)])
def test_missing_errors_default_to_twenty_percent(upper, lower, expected):
    assert float(catalog_uncertainty(2.3, upper, lower)) == pytest.approx(expected)


@pytest.mark.parametrize(("column", "value", "message"), [
    ("st_mass", -1.0, "finite and positive"),
    ("pl_orbsmax", np.inf, "finite and positive"),
    ("pl_radjerr1", -0.1, "nonnegative upper"),
    ("pl_radjerr2", 0.1, "nonpositive lower"),
    ("pl_radjerr1", np.inf, "finite or missing"),
])
def test_invalid_measurements_are_rejected(catalog, column, value, message):
    broken = catalog.head(5).copy()
    broken.loc[broken.index[0], column] = value
    with pytest.raises(ValueError, match=message):
        validate_catalog(broken)


def test_missing_and_duplicate_rows_are_rejected(catalog):
    with pytest.raises(ValueError, match="missing required columns"):
        validate_catalog(catalog.drop(columns=["st_age"]))
    with pytest.raises(ValueError, match="more than once"):
        validate_catalog(pd.concat([catalog.head(2), catalog.head(1)]))


def test_winds_are_matched_by_name(catalog, winds):
    subset = catalog.iloc[[5, 2, 9]]
    aligned = align_wind_table(subset, winds.iloc[::-1])
    assert list(aligned["Name"]) == list(subset["pl_name"])
    with pytest.raises(ValueError, match="no prediction"):
        align_wind_table(subset, winds[winds["Name"] != subset["pl_name"].iloc[1]])
    with pytest.raises(ValueError, match="finite and positive"):
        bad = winds.copy()
        bad.loc[bad["Name"] == subset["pl_name"].iloc[0], "Wind Speed (km/s)"] = 0.0
        align_wind_table(subset, bad)
