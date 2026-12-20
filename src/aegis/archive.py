"""Live access to the NASA Exoplanet Archive.

Queries the Planetary Systems Composite Parameters table (``pscomppars``)
through the archive's TAP service, which always holds the latest parameters of
every confirmed planet::

    from aegis import archive

    sample = archive.fetch_catalog()                       # the paper's selection, today
    planets = archive.fetch_catalog(["tau Boo b", "55 Cnc e"])  # named planets
    path = archive.save_catalog(sample, "data")            # data/NASA[DDMM].csv

Only the Python standard library is used for the request.
"""

from __future__ import annotations

import datetime as dt
import io
import re
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
from tdpy.verbosity import print

from aegis.catalog import MEASUREMENTS

TAP_URL = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
TABLE = "pscomppars"
# The columns of the paper sample (data/NASA3004.csv), in its order.
COLUMNS = (
    "pl_name", "pl_controv_flag",
    "pl_orbper", "pl_orbpererr1", "pl_orbpererr2", "pl_orbperlim",
    "pl_orbsmax", "pl_orbsmaxerr1", "pl_orbsmaxerr2", "pl_orbsmaxlim",
    "pl_radj", "pl_radjerr1", "pl_radjerr2", "pl_radjlim",
    "pl_bmassj", "pl_bmassjerr1", "pl_bmassjerr2", "pl_bmassjlim", "pl_bmassprov",
    "pl_dens", "pl_denserr1", "pl_denserr2", "pl_denslim",
    "pl_orbeccen", "pl_orbeccenerr1", "pl_orbeccenerr2", "pl_orbeccenlim",
    "st_spectype", "st_teff", "st_tefferr1", "st_tefferr2", "st_tefflim",
    "st_rad", "st_raderr1", "st_raderr2", "st_radlim",
    "st_mass", "st_masserr1", "st_masserr2", "st_masslim",
    "st_age", "st_ageerr1", "st_ageerr2", "st_agelim",
    "ra", "dec", "sy_dist", "sy_disterr1", "sy_disterr2",
)
# The selection of Kaya & Daylan (2025), as recorded in the header of NASA3004.csv:
# uncontroversial planets below 13 Jupiter masses around stars cooler than
# 7,000 K within 300 pc, with every parameter the model needs.
PAPER_CRITERIA = (
    "pl_controv_flag = 0 and pl_orbper is not null and pl_orbsmax is not null "
    "and pl_radj is not null and pl_bmassj < 13 and pl_dens is not null "
    "and st_teff < 7000 and st_rad is not null and st_mass is not null "
    "and st_age is not null and sy_dist < 300"
)
PAPER_ORDER = "st_spectype asc, st_teff desc"
REQUIRED_VALUES = tuple(MEASUREMENTS) + ("sy_dist",)
NAMES_PER_QUERY = 100  # keeps each request URL short
DEFAULT_TIMEOUT_S = 120


class ArchiveError(RuntimeError):
    """The archive could not be reached or rejected the query."""


class UnknownPlanetError(LookupError):
    """Some requested planet names are not in the archive."""

    def __init__(self, missing: list[str], suggestions: dict[str, list[str]] | None = None):
        self.missing = missing
        self.suggestions = suggestions or {}
        hints = "; ".join(f"{name!r}: did you mean {', '.join(map(repr, options))}?"
                          for name, options in self.suggestions.items() if options)
        message = f"Not in the NASA Exoplanet Archive ({TABLE}): {', '.join(map(repr, missing))}"
        super().__init__(message + (f". {hints}" if hints else ""))


def _quote(text: str) -> str:
    """ADQL string literal."""
    return "'" + text.replace("'", "''") + "'"


def build_query(names: Iterable[str] | None = None, *, criteria: str | None = PAPER_CRITERIA,
                columns: Iterable[str] = COLUMNS, order: str | None = PAPER_ORDER) -> str:
    """ADQL query for ``pscomppars``, optionally restricted to planet names."""
    conditions = []
    if criteria:
        conditions.append(f"({criteria})")
    if names is not None:
        names = list(names)
        if not names:
            raise ValueError("Give at least one planet name")
        conditions.append(f"pl_name in ({', '.join(_quote(name) for name in names)})")
    query = f"select {', '.join(columns)} from {TABLE}"
    if conditions:
        query += " where " + " and ".join(conditions)
    if order:
        query += f" order by {order}"
    return query


def query_tap(query: str, *, timeout: float = DEFAULT_TIMEOUT_S, url: str = TAP_URL) -> pd.DataFrame:
    """Run an ADQL query on the archive's synchronous TAP service and return a table."""
    from aegis import __version__

    request = urllib.request.Request(
        f"{url}?{urllib.parse.urlencode({'query': query, 'format': 'csv'})}",
        headers={"User-Agent": f"aegis/{__version__} (https://github.com/AstroMusers/aegis)"},
    )
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            text = response.read().decode("utf-8")
    except urllib.error.HTTPError as error:
        detail = _error_message(error.read().decode("utf-8", errors="replace"))
        raise ArchiveError(f"The NASA Exoplanet Archive rejected the query (HTTP {error.code}): {detail}") from error
    except (urllib.error.URLError, TimeoutError, OSError) as error:
        raise ArchiveError(f"Could not reach the NASA Exoplanet Archive at {url}: {error}") from error
    if text.lstrip().startswith("<"):  # TAP reports errors as a VOTable
        raise ArchiveError(f"The NASA Exoplanet Archive returned an error: {_error_message(text)}")
    return pd.read_csv(io.StringIO(text))


def _error_message(text: str) -> str:
    match = re.search(r"<INFO[^>]*name=\"QUERY_STATUS\"[^>]*>(.*?)</INFO>", text, flags=re.S)
    return (match.group(1) if match else text).strip()[:500]


def fetch_catalog(names: Iterable[str] | None = None, *, criteria: str | None = "paper",
                  timeout: float = DEFAULT_TIMEOUT_S) -> pd.DataFrame:
    """Latest archive parameters, in the column layout of ``data/NASA3004.csv``.

    Without ``names``, returns every planet that passes ``criteria`` (by default
    the paper's selection). With ``names``, returns those planets in the given
    order and, by default, applies no selection, so that a planet is not dropped
    silently; check them with :func:`incomplete_planets`. Raises
    :class:`UnknownPlanetError` if a name is not in the archive (names are
    matched exactly, as the archive writes them, e.g. ``"tau Boo b"``).
    """
    if names is None:
        query = build_query(criteria=PAPER_CRITERIA if criteria == "paper" else criteria)
        print(f"Querying the NASA Exoplanet Archive ({TABLE})...")
        catalog = query_tap(query, timeout=timeout)
        return catalog.reindex(columns=list(COLUMNS))

    requested = list(dict.fromkeys(name.strip() for name in names))
    if not requested or not all(requested):
        raise ValueError("Planet names must be nonblank")
    selection = None if criteria == "paper" else criteria
    print(f"Querying the NASA Exoplanet Archive ({TABLE}) for {len(requested)} planet(s)...")
    parts = [query_tap(build_query(requested[start:start + NAMES_PER_QUERY], criteria=selection, order=None),
                       timeout=timeout)
             for start in range(0, len(requested), NAMES_PER_QUERY)]
    catalog = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=list(COLUMNS))
    missing = [name for name in requested if name not in set(catalog["pl_name"])]
    if missing and selection is not None:
        raise LookupError(f"Not in the NASA Exoplanet Archive or excluded by the criteria: "
                          f"{', '.join(map(repr, missing))}")
    if missing:
        raise UnknownPlanetError(missing, _suggest(missing, timeout))
    order = {name: index for index, name in enumerate(requested)}
    catalog = catalog.sort_values("pl_name", key=lambda column: column.map(order)).reset_index(drop=True)
    return catalog.reindex(columns=list(COLUMNS))


def _suggest(missing: list[str], timeout: float) -> dict[str, list[str]]:
    """Archive names that differ from each missing name only in case, spacing or punctuation."""
    suggestions = {}
    for name in missing:
        letters = re.sub(r"[^0-9a-z]", "", name.lower())
        if len(letters) < 3:
            continue
        host = re.split(r"\s+(?=\S+$)", name.strip())[0]  # drop the trailing planet letter
        pattern = "%" + "%".join(re.findall(r"[0-9A-Za-z]+", host)) + "%"
        try:
            found = query_tap(f"select pl_name from {TABLE} where upper(pl_name) like upper({_quote(pattern)})",
                              timeout=timeout)
        except ArchiveError:
            continue
        candidates = sorted(found["pl_name"].astype(str))
        exact = [c for c in candidates if re.sub(r"[^0-9a-z]", "", c.lower()) == letters]
        suggestions[name] = (exact or candidates)[:5]
    return suggestions


def incomplete_planets(catalog: pd.DataFrame) -> dict[str, list[str]]:
    """Planets the model cannot use, with the reasons.

    A planet needs a finite, positive value of every parameter in
    ``REQUIRED_VALUES``; reported errors must be finite, with a nonnegative upper
    and nonpositive lower error (a missing error is replaced by 20% of the value).
    """
    problems = {}
    for _, row in catalog.iterrows():
        reasons = []
        for column in REQUIRED_VALUES:
            value = pd.to_numeric(row.get(column), errors="coerce")
            if not (pd.notna(value) and np.isfinite(value) and value > 0):
                reasons.append(f"{column} is missing" if pd.isna(value) else f"{column} is not positive")
        for column in MEASUREMENTS:
            upper = pd.to_numeric(row.get(column + "err1"), errors="coerce")
            lower = pd.to_numeric(row.get(column + "err2"), errors="coerce")
            if (pd.notna(upper) and (np.isinf(upper) or upper < 0)) or (pd.notna(lower) and (np.isinf(lower) or lower > 0)):
                reasons.append(f"{column} has invalid errors")
        if reasons:
            problems[str(row["pl_name"])] = reasons
    return problems


def sample_label(date: dt.date | None = None) -> str:
    """DDMM label used in ``NASA[sample].csv`` file names (UTC date by default)."""
    return (date or dt.datetime.now(dt.timezone.utc).date()).strftime("%d%m")


def save_catalog(catalog: pd.DataFrame, directory: str | Path, *, label: str | None = None,
                 query: str | None = None, overwrite: bool = False) -> Path:
    """Write ``NASA[label].csv`` with a header recording where and when it was fetched."""
    path = Path(directory) / f"NASA{label or sample_label()}.csv"
    if path.exists() and not overwrite:
        raise FileExistsError(f"{path} exists; pass overwrite=True or choose another label")
    path.parent.mkdir(parents=True, exist_ok=True)
    fetched = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")
    header = [
        "# This file was produced by Aegis from the NASA Exoplanet Archive https://exoplanetarchive.ipac.caltech.edu",
        f"# Fetched: {fetched}",
        f"# Table: {TABLE}",
        f"# Query: {query or build_query()}",
        f"# Rows: {len(catalog)}",
    ]
    print(f"Writing to {path}...")
    with path.open("w", encoding="utf-8", newline="") as output:
        output.write("\n".join(header) + "\n")
        catalog.to_csv(output, index=False)
    return path


def download_latest_catalog(directory: str | Path, *, label: str | None = None, criteria: str | None = "paper",
                            overwrite: bool = False, timeout: float = DEFAULT_TIMEOUT_S) -> Path:
    """Fetch the latest sample with ``criteria`` and save it as ``NASA[DDMM].csv``."""
    selection = PAPER_CRITERIA if criteria == "paper" else criteria
    catalog = fetch_catalog(criteria=selection, timeout=timeout)
    return save_catalog(catalog, directory, label=label, query=build_query(criteria=selection), overwrite=overwrite)
