import csv
from html.parser import HTMLParser
import json
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

from aegis.site import CATALOG_COLUMNS, publish_radio_catalog
from tdpy.verbosity import print


def write_catalog(path: Path, rows: list[dict[str, str]]) -> None:
    print(f"Writing to {path}...")
    with path.open("w", newline="", encoding="utf-8") as output_file:
        writer = csv.DictWriter(output_file, fieldnames=CATALOG_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)


def test_publisher_writes_csv_and_json_for_catalog(tmp_path: Path) -> None:
    source_path = tmp_path / "append_table.csv"
    output_directory = tmp_path / "docs"
    rows = [
        {
            "Name": "Planet b",
            "RA (J2000)": "12:00:00",
            "DEC (J2000)": "+20:00:00",
            "vmax": "2.5",
            "Phi (Jy)": "4.0",
        }
    ]
    write_catalog(source_path, rows)

    csv_path, json_path = publish_radio_catalog(
        source_path,
        output_directory,
        boolcheckphys=True,
    )

    print(f"Reading from {csv_path}...")
    with csv_path.open(newline="", encoding="utf-8") as input_file:
        written_rows = list(csv.DictReader(input_file))
    print(f"Reading from {json_path}...")
    with json_path.open(encoding="utf-8") as input_file:
        json_rows = json.load(input_file)
    assert written_rows == rows
    assert json_rows == rows


@pytest.mark.parametrize("verbosity, expected_output", [("0", ""), ("1", None)])
def test_publisher_file_narration_respects_verbosity(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    verbosity: str,
    expected_output: str | None,
) -> None:
    source_path = tmp_path / "append_table.csv"
    output_directory = tmp_path / "docs"
    monkeypatch.setenv("TDPY_VERBOSITY", verbosity)
    write_catalog(
        source_path,
        [{
            "Name": "Planet b",
            "RA (J2000)": "12:00:00",
            "DEC (J2000)": "+20:00:00",
            "vmax": "2.5",
            "Phi (Jy)": "4.0",
        }],
    )
    capsys.readouterr()

    csv_path, json_path = publish_radio_catalog(source_path, output_directory)

    if expected_output is None:
        expected_output = (
            f"Reading from {source_path}...\n"
            f"Writing to {csv_path}...\n"
            f"Writing to {json_path}...\n"
        )
    assert capsys.readouterr().out == expected_output


def test_publisher_rejects_missing_catalog_columns(tmp_path: Path) -> None:
    source_path = tmp_path / "incomplete.csv"
    print(f"Writing to {source_path}...")
    source_path.write_text("Name,vmax\nPlanet b,2.5\n", encoding="utf-8")

    with pytest.raises(ValueError, match="missing required columns"):
        publish_radio_catalog(source_path, tmp_path / "docs")


@pytest.mark.parametrize(
    "frequency, flux_density",
    [("0", "4"), ("nan", "4"), ("2.5", "0"), ("2.5", "inf")],
)
def test_publisher_optional_physicality_check_rejects_invalid_predictions(
    tmp_path: Path,
    frequency: str,
    flux_density: str,
) -> None:
    source_path = tmp_path / "invalid.csv"
    write_catalog(
        source_path,
        [{
            "Name": "Planet b",
            "RA (J2000)": "12:00:00",
            "DEC (J2000)": "+20:00:00",
            "vmax": frequency,
            "Phi (Jy)": flux_density,
        }],
    )

    with pytest.raises(ValueError):
        publish_radio_catalog(source_path, tmp_path / "docs", boolcheckphys=True)


def test_catalog_page_exposes_accessible_filters_and_sorting() -> None:
    page_path = Path(__file__).resolve().parents[1] / "docs" / "index.html"
    print(f"Reading from {page_path}...")
    page = page_path.read_text(encoding="utf-8")

    assert 'id="search"' in page
    assert 'aria-live="polite"' in page
    assert 'data-sort="vmax"' in page
    assert 'data-sort="Phi (Jy)"' in page
    assert 'fetch("radio_catalog.json")' in page


def test_catalog_filter_boundaries_and_coordinate_sorting() -> None:
    runtime = (
        Path('/System/Library/Frameworks/JavaScriptCore.framework/Versions/A/Helpers/jsc')
        if sys.platform == 'darwin' else Path(shutil.which('node') or '')
    )
    if not runtime.is_file():
        pytest.skip('A JavaScript runtime is required')

    class ScriptCollector(HTMLParser):
        def __init__(self):
            super().__init__()
            self.inside_script = False
            self.parts = []

        def handle_starttag(self, tag, attrs):
            if tag == 'script':
                self.inside_script = True

        def handle_endtag(self, tag):
            if tag == 'script':
                self.inside_script = False

        def handle_data(self, data):
            if self.inside_script:
                self.parts.append(data)

    page_path = Path(__file__).resolve().parents[1] / "docs" / 'index.html'
    print(f'Reading from {page_path}...')
    parser = ScriptCollector()
    parser.feed(page_path.read_text(encoding='utf-8'))
    assert len(parser.parts) == 1
    harness = '''
function makeElement(value = "") {
    return {value, children: [], textContent: "", attributes: {}, validity: {badInput: false},
                    setAttribute(name, value) { this.attributes[name] = value; }, addEventListener() {},
          replaceChildren() { this.children = []; }, append(child) { this.children.push(child); }};
}
const elements = {"#search": makeElement(), "#frequency-min": makeElement("0.1"),
                  "#frequency-max": makeElement("10"), "#catalog-rows": makeElement(),
                  "#status": makeElement(), "table": {}};
const document = {querySelector: selector => elements[selector], querySelectorAll: () => [],
                  createElement: () => makeElement()};
const fetch = () => new Promise(() => {});
'''
    checks = '''
records = [
    {Name: "Alpha", "RA (J2000)": "03:00:00", "DEC (J2000)": "+05:00:00", vmax: "2", "Phi (Jy)": "1"},
    {Name: "Beta", "RA (J2000)": "20:00:00", "DEC (J2000)": "-31:00:00", vmax: "8", "Phi (Jy)": "1"},
    {Name: "Gamma", "RA (J2000)": "00:00:00", "DEC (J2000)": "-70:00:00", vmax: "12", "Phi (Jy)": "1"},
    {Name: "Delta", "RA (J2000)": "12:00:00", "DEC (J2000)": "-00:30:00", vmax: "0.05", "Phi (Jy)": "1"}
];
function expectCount(expected) {
  renderCatalog();
  if (elements["#catalog-rows"].children.length !== expected) throw new Error("Unexpected row count");
}
expectCount(2);
elements["#frequency-min"].value = "-1";
expectCount(0);
if (elements["#status"].textContent !== "Enter nonnegative finite frequency bounds.") throw new Error("Missing invalid bound message");
if (elements["#frequency-min"].attributes["aria-invalid"] !== "true") throw new Error("Minimum not marked invalid");
elements["#frequency-min"].value = "8";
elements["#frequency-max"].value = "1";
expectCount(0);
if (elements["#status"].textContent !== "Minimum frequency cannot exceed maximum frequency.") throw new Error("Missing reversed bound message");
if (elements["#frequency-min"].attributes["aria-invalid"] !== "true" || elements["#frequency-max"].attributes["aria-invalid"] !== "true") throw new Error("Reversed bounds not marked invalid");
elements["#frequency-min"].value = "0.1";
elements["#frequency-max"].value = "10";
elements["#frequency-max"].validity.badInput = true;
expectCount(0);
if (elements["#frequency-max"].attributes["aria-invalid"] !== "true") throw new Error("Bad numeric input not marked invalid");
elements["#frequency-max"].validity.badInput = false;
expectCount(2);
if (elements["#frequency-min"].attributes["aria-invalid"] !== "false" || elements["#frequency-max"].attributes["aria-invalid"] !== "false") throw new Error("Valid bounds still marked invalid");
elements["#frequency-max"].value = "-1";
expectCount(0);
if (elements["#frequency-max"].attributes["aria-invalid"] !== "true" || elements["#frequency-min"].attributes["aria-invalid"] !== "false") throw new Error("Maximum validity is wrong");
elements["#frequency-max"].value = "Infinity";
expectCount(0);
if (elements["#status"].textContent !== "Enter nonnegative finite frequency bounds.") throw new Error("Nonfinite bound accepted");
elements["#frequency-max"].value = "10";
elements["#frequency-min"].value = "";
elements["#search"].value = "beta";
expectCount(1);
elements["#search"].value = "";
elements["#frequency-min"].value = "0.1";
elements["#frequency-max"].value = "";
expectCount(3);
elements["#frequency-min"].value = "";
expectCount(4);
elements["#frequency-min"].value = "8";
expectCount(2);
elements["#search"].value = "beta";
expectCount(1);
elements["#search"].value = "";
elements["#frequency-min"].value = "";
sortColumn = "DEC (J2000)";
sortDirection = 1;
renderCatalog();
let coordinates = elements["#catalog-rows"].children.map(row => row.children[2].textContent);
if (coordinates.join(",") !== "-70:00:00,-31:00:00,-00:30:00,+05:00:00") throw new Error("Wrong ascending declination order");
sortDirection = -1;
renderCatalog();
coordinates = elements["#catalog-rows"].children.map(row => row.children[2].textContent);
if (coordinates.join(",") !== "+05:00:00,-00:30:00,-31:00:00,-70:00:00") throw new Error("Wrong descending declination order");
sortColumn = "RA (J2000)";
sortDirection = 1;
renderCatalog();
coordinates = elements["#catalog-rows"].children.map(row => row.children[1].textContent);
if (coordinates.join(",") !== "00:00:00,03:00:00,12:00:00,20:00:00") throw new Error("Wrong right ascension order");
'''
    result = subprocess.run([str(runtime), '-e', harness + parser.parts[0] + checks],
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr