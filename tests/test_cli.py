import json
import subprocess
import sys

import pandas as pd
import pytest

from aegis import paths
from aegis.cli import build_parser, main


def test_parser_rejects_bad_options(tmp_path):
    parser = build_parser()
    for arguments in (["predict", "--samples", "0"], ["predict", "--seed", "-1"],
                      ["reproduce", "--output", str(tmp_path)]):
        with pytest.raises(SystemExit):
            parser.parse_args(arguments)


def test_archived_reproduction(tmp_path):
    output = tmp_path / "paper"
    assert main(["reproduce", "--output", str(output)]) == 0
    manifest = json.loads((output / "reproduction.json").read_text())
    assert manifest["mode"] == "archived predictions"
    assert manifest["results"]["escaping_planets"] == 1111
    assert manifest["results"] == manifest["archived_results"]
    for number in range(1, 11):
        assert any(output.glob(f"figure_{number:02d}_*")), number
    table_2 = pd.read_csv(output / "table_2_space_candidates.csv")
    assert list(table_2["Name"]) == ["HD 36384 b", "AU Mic c", "AU Mic b", "HD 62509 b", "bet Cnc b"]
    assert "data/NASA3004.csv" in manifest["input_sha256"]


@pytest.mark.slow
def test_fresh_reproduction_is_seeded(tmp_path):
    for name in ("a", "b"):
        assert main(["reproduce", "--full", "--samples", "64", "--seed", "9", "--output", str(tmp_path / name)]) == 0
    first = pd.read_csv(tmp_path / "a" / "predictions.csv")
    second = pd.read_csv(tmp_path / "b" / "predictions.csv")
    pd.testing.assert_frame_equal(first, second)
    manifest = json.loads((tmp_path / "a" / "reproduction.json").read_text())
    assert manifest["archived_results"] is None and manifest["samples_per_planet"] == 64
    assert (tmp_path / "a" / "figure_06_tau_boo_distribution.png").is_file()


def test_predict_and_publish_from_the_command_line(tmp_path):
    catalog = pd.read_csv(paths.catalog_path(), comment="#")
    subset = tmp_path / "NASA0101.csv"
    catalog[catalog["pl_name"].isin(["tau Boo b", "HD 36384 b", "AU Mic c"])].to_csv(subset, index=False)
    run = [sys.executable, "-m", "aegis.cli"]
    subprocess.run(run + ["wind", "--catalog", str(subset), "--output", str(tmp_path / "wind")], check=True)
    winds = tmp_path / "wind" / "stellar_wind_predictions_0101.tsv"
    subprocess.run(run + ["predict", "--catalog", str(subset), "--winds", str(winds), "--samples", "300",
                          "--seed", "1", "--figures", "--output", str(tmp_path / "run")], check=True)
    assert (tmp_path / "run" / "population.pdf").is_file()
    subprocess.run(run + ["publish-catalog", "--source", str(tmp_path / "run" / "append_table.csv"),
                          "--output", str(tmp_path / "site"), "--check-physicality"], check=True)
    assert (tmp_path / "site" / "radio_catalog.json").is_file()
