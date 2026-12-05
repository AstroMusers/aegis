import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd
from PIL import Image
import pytest
from tdpy.verbosity import print


REPOSITORY = Path(__file__).resolve().parent
EXAMPLE = REPOSITORY / "examples" / "reproduce_kaya_daylan_2025.py"
SPEC = importlib.util.spec_from_file_location("paper_example", EXAMPLE)
example = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(example)


def test_archived_paper_results():
    summary = example.summarize_results(REPOSITORY)
    example.check_archived_results(summary)
    for key in summary:
        changed = dict(summary)
        changed[key] = 0
        with pytest.raises(ValueError, match=key):
            example.check_archived_results(changed)


def test_reproduction_rejects_changed_source(tmp_path):
    source = tmp_path / 'wind.py'
    source.write_text('before', encoding='utf-8')
    source_paths = {'wind.py': source}
    source_hashes = {'wind.py': hashlib.sha256(source.read_bytes()).hexdigest()}
    example.verify_source_hashes(source_paths, source_hashes)
    source.write_text('after', encoding='utf-8')
    with pytest.raises(RuntimeError, match='source changed'):
        example.verify_source_hashes(source_paths, source_hashes)


def test_fresh_reproduction_does_not_require_archived_outputs(tmp_path, monkeypatch):
    repository = tmp_path / 'inputs'
    repository.mkdir()
    for name in example.INPUTS[:4]:
        path = repository / name
        print(f'Writing to {path}...')
        path.write_bytes(b'input')
    monkeypatch.setattr(example, 'REPOSITORY', repository)
    monkeypatch.setattr(example.importlib.util, 'find_spec', lambda name: object())
    monkeypatch.setattr(example, 'summarize_results', lambda directory: pytest.fail('Archived results are not required'))
    monkeypatch.setattr(sys, 'argv', [str(EXAMPLE), '--full', '--output', str(tmp_path / 'output')])

    class InputsValidated(Exception):
        pass

    def stop_after_validation(source, destination):
        assert source == repository / example.INPUTS[0]
        raise InputsValidated

    monkeypatch.setattr(example, 'copy_input', stop_after_validation)
    with pytest.raises(InputsValidated):
        example.main()


def test_archived_reproduction_still_requires_archived_outputs(tmp_path, monkeypatch, capsys):
    repository = tmp_path / 'inputs'
    repository.mkdir()
    for name in example.INPUTS[:4]:
        path = repository / name
        print(f'Writing to {path}...')
        path.write_bytes(b'input')
    monkeypatch.setattr(example, 'REPOSITORY', repository)
    monkeypatch.setattr(example.importlib.util, 'find_spec', lambda name: object())
    output = tmp_path / 'output'
    monkeypatch.setattr(sys, 'argv', [str(EXAMPLE), '--output', str(output)])

    with pytest.raises(SystemExit):
        example.main()
    assert 'Missing archived input' in capsys.readouterr().err
    assert not output.exists()


def test_fresh_reproduction_runs_without_archived_outputs(tmp_path):
    pytest.importorskip('adjustText')
    repository = tmp_path / 'inputs'
    repository.mkdir()
    for name in example.INPUTS[:4]:
        print(f'Reading from {REPOSITORY / name}...')
        print(f'Writing to {repository / name}...')
        shutil.copy2(REPOSITORY / name, repository / name)
    for name in (
        'wind.py', 'sketch.py', 'parker_spiral.py', 'exoplanet_predictions.py',
        'plotter.py', 'extract.py', 'visibility.py', 'radius_valley.py',
        'radio_module.py', 'rotation_script.py', 'coordinate_formatting.py', 'repository_paths.py',
    ):
        print(f'Reading from {REPOSITORY / name}...')
        print(f'Writing to {repository / name}...')
        shutil.copy2(REPOSITORY / name, repository / name)
    output = tmp_path / 'fresh'
    script = '''
import importlib.util
from pathlib import Path
import sys
specification = importlib.util.spec_from_file_location('paper_example', sys.argv[1])
example = importlib.util.module_from_spec(specification)
specification.loader.exec_module(example)
example.REPOSITORY = Path(sys.argv[2])
sys.argv = [sys.argv[1], '--full', '--samples', '32', '--output', sys.argv[3]]
example.main()
'''
    result = subprocess.run(
        [sys.executable, '-c', script, str(EXAMPLE), str(repository), str(output)],
        cwd=tmp_path, env=dict(os.environ, TDPY_VERBOSITY='0', MPLBACKEND='Agg'),
        capture_output=True, text=True, timeout=180,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    manifest_path = output / 'reproduction.json'
    print(f'Reading from {manifest_path}...')
    manifest = json.loads(manifest_path.read_text(encoding='utf-8'))
    assert manifest['mode'] == 'fresh Monte Carlo'
    assert manifest['archived_results'] is None
    assert set(manifest['input_sha256']) == set(example.INPUTS[:4])
    assert manifest['source_sha256']['wind.py'] == hashlib.sha256((repository / 'wind.py').read_bytes()).hexdigest()
    assert manifest['source_sha256']['exoplanet_predictions.py'] == hashlib.sha256(
        (repository / 'exoplanet_predictions.py').read_bytes()).hexdigest()
    assert (output / 'final-table.csv').is_file()
    assert not (repository / 'Output Tables').exists()


def test_paper_example_end_to_end(tmp_path):
    original_hashes = {
        name: hashlib.sha256((REPOSITORY / name).read_bytes()).hexdigest()
        for name in example.INPUTS
    }
    environment = dict(os.environ, TDPY_VERBOSITY="0", AEGIS_PATH="/unused")
    output = tmp_path / "paper"
    result = subprocess.run(
        [sys.executable, str(EXAMPLE), "--output", str(output)],
        cwd=tmp_path, env=environment, capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    manifest = json.loads((output / "reproduction.json").read_text())
    example.check_archived_results(manifest["results"])
    assert manifest["mode"] == "archived predictions"
    assert manifest["input_sha256"] == original_hashes
    assert set(manifest["figures"]) == {str(number) for number in range(1, 11)}
    for number, figure in manifest["figures"].items():
        filename = output / figure["file"]
        assert filename.stat().st_size > 1000
        if number == "6":
            assert filename.read_bytes() == (REPOSITORY / "Distribution Plots" / "tau Boo b.pdf").read_bytes()
            assert "archived" in figure["origin"]
        else:
            with Image.open(filename) as image:
                assert min(image.size) > 500
                assert np.asarray(image.convert("RGB")).std() > 5
                assert image.info["dpi"][0] == pytest.approx(300, abs=1)
    pd.testing.assert_frame_equal(
        pd.read_csv(output / "final-table.csv"), pd.read_csv(REPOSITORY / "final-table.csv"),
    )
    assert pd.read_csv(output / "table_2_space_candidates.csv")["Name"].tolist() == [
        "HD 36384 b", "AU Mic c", "AU Mic b", "HD 62509 b", "bet Cnc b",
    ]
    for name, digest in original_hashes.items():
        assert hashlib.sha256((REPOSITORY / name).read_bytes()).hexdigest() == digest
    repeated = subprocess.run(
        [sys.executable, str(EXAMPLE), "--output", str(output)],
        cwd=tmp_path, env=environment, capture_output=True, text=True,
    )
    assert repeated.returncode != 0
    assert "FileExistsError" in repeated.stderr


def test_fresh_paper_example_is_seeded(tmp_path):
    outputs = [tmp_path / "first", tmp_path / "second"]
    for output in outputs:
        result = subprocess.run(
            [sys.executable, str(EXAMPLE), "--full", "--samples", "32", "--output", str(output)],
            cwd=tmp_path, env=dict(os.environ, TDPY_VERBOSITY="0"),
            capture_output=True, text=True,
        )
        assert result.returncode == 0, result.stdout + result.stderr
        manifest = json.loads((output / "reproduction.json").read_text())
        assert manifest["mode"] == "fresh Monte Carlo"
        assert manifest["archived_results"] is None
        assert manifest["samples_per_planet"] == 32
        assert set(manifest["input_sha256"]) == set(example.INPUTS[:4])
        assert manifest["figures"]["6"]["origin"] == "regenerated"
        assert (output / "figure_06_tau_boo_distribution.pdf").read_bytes() != (
            REPOSITORY / "Distribution Plots" / "tau Boo b.pdf"
        ).read_bytes()
    for filename in ("Output Tables/all.csv", "df1.csv", "detectables_both.csv"):
        pd.testing.assert_frame_equal(
            pd.read_csv(outputs[0] / filename), pd.read_csv(outputs[1] / filename),
        )