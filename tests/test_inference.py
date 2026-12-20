import importlib.util
import json
from pathlib import Path
import sys
from types import ModuleType, SimpleNamespace

import numpy as np
import pytest
from tdpy.verbosity import print

from aegis.inference import _cutoff_log_likelihood, infer_surface_field

REPOSITORY = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('missing', [False, True])
def test_field_interval_reuses_batched_percentiles(dtype, missing, monkeypatch):
    from unittest.mock import Mock
    import aegis.inference as inference
    from tdpy.statistics import percentile_triplet

    chain = np.array([[10., 20., 30.], [12., 22., 32.]], dtype=dtype)
    if missing:
        chain[0, 0] = np.nan
    original = chain.copy()
    posterior = inference.MagneticFieldPosterior(chain, np.zeros_like(chain), 12., 1., (0.1, 200.))
    expected = tuple(float(value) for value in np.percentile(chain, [16., 50., 84.]))
    shared = Mock(wraps=percentile_triplet)
    monkeypatch.setattr(inference, 'percentile_triplet', shared)
    actual = posterior.field_interval_gauss

    np.testing.assert_equal(actual, expected)
    assert all(type(value) is float for value in actual)
    shared.assert_called_once_with(chain)
    np.testing.assert_equal(chain, original)


def test_cutoff_notebook_uses_pcat_inference_and_keeps_paths_private():
    path = REPOSITORY / "examples" / "magnetic_field_cutoff.ipynb"
    print("Reading from examples/magnetic_field_cutoff.ipynb...")
    notebook = json.loads(path.read_text(encoding="utf-8"))
    code = "\n".join(
        "".join(cell["source"])
        for cell in notebook["cells"]
        if cell["cell_type"] == "code"
    )
    document = json.dumps(notebook)

    assert "from aegis.inference import infer_surface_field" in code
    assert "infer_surface_field(" in code
    assert "PCAT" in document
    assert "not telescope measurements" in document
    assert "/" + "Users/" not in document
    assert 'repository_root / "examples" / "visuals"' in code
    figure_path = REPOSITORY / "examples" / "visuals" / "aegis_synthetic_cutoff_field_posterior_20261023_143616.png"
    assert figure_path.is_file() and figure_path.stat().st_size > 0


def test_cutoff_example_narration_respects_verbosity(tmp_path, monkeypatch, capsys):
    example_path = REPOSITORY / "examples" / "infer_magnetic_field.py"
    print(f"Reading from {example_path.relative_to(REPOSITORY)}...")
    example_spec = importlib.util.spec_from_file_location(
        "aegis_infer_magnetic_field_example", example_path
    )
    assert example_spec is not None and example_spec.loader is not None
    example = importlib.util.module_from_spec(example_spec)
    example_spec.loader.exec_module(example)
    monkeypatch.setattr(
        example,
        "infer_surface_field",
        lambda *args, **kwargs: SimpleNamespace(
            field_interval_gauss=(20.0, 24.0, 28.0),
            chain_gauss=np.array([[22.0, 24.0]]),
        ),
    )
    output_path = tmp_path / "posterior.png"
    monkeypatch.setattr(
        sys,
        "argv",
        [str(example_path), "--output", str(output_path), "--seed", "0"],
    )

    monkeypatch.setenv("TDPY_VERBOSITY", "0")
    example.main()
    assert capsys.readouterr().out == ""

    monkeypatch.setenv("TDPY_VERBOSITY", "1")
    example.main()
    output = capsys.readouterr().out.splitlines()
    assert output[-1] == f"Writing to {output_path}..."
    assert len(output) == 2


def test_cutoff_likelihood_peaks_at_aegis_field_relation():
    observed_frequency_mhz = 40.0 * 24.0 / 14.0
    state = {"observed_frequency_mhz": observed_frequency_mhz, "uncertainty_mhz": 1.0}

    at_truth = _cutoff_log_likelihood([24.0], state)
    away_from_truth = _cutoff_log_likelihood([48.0], state)

    assert at_truth > away_from_truth
    assert np.isfinite(at_truth)


@pytest.mark.parametrize("field_gauss", [12.0, 24.0, 48.0])
@pytest.mark.parametrize("uncertainty_mhz", [0.02, 1.0, 9.0])
def test_cutoff_likelihood_preserves_normalized_measurement_density(field_gauss, uncertainty_mhz):
    from aegis.physics import max_freq

    observed = 40.0 * 24.0 / 14.0  # [MHz]
    predicted = max_freq(field_gauss) / 1.0e6  # [MHz]
    residual = (observed - predicted) / uncertainty_mhz
    expected = -0.5 * (residual**2 + np.log(2.0 * np.pi * uncertainty_mhz**2))
    state = {"observed_frequency_mhz": observed, "uncertainty_mhz": uncertainty_mhz}
    assert _cutoff_log_likelihood([field_gauss], state) == pytest.approx(expected, rel=1e-14)


@pytest.mark.parametrize("field_gauss", [0.0, -1.0, np.nan, np.inf])
def test_cutoff_likelihood_retains_invalid_field_rejection(field_gauss):
    assert _cutoff_log_likelihood([field_gauss], {}) == -np.inf


def test_infer_surface_field_delegates_to_pcat(monkeypatch):
    captured = {}
    fake_pcat = ModuleType("pcat")
    fake_pcat.__path__ = []
    fake_fixed = ModuleType("pcat.fixed")

    def sample_fixed_chains(*args, **kwargs):
        captured["args"] = args
        captured["kwargs"] = kwargs
        return np.full((2, 5, 1), 24.0), np.zeros((2, 5))

    fake_fixed.sample_fixed_chains = sample_fixed_chains
    monkeypatch.setitem(sys.modules, "pcat", fake_pcat)
    monkeypatch.setitem(sys.modules, "pcat.fixed", fake_fixed)

    posterior = infer_surface_field(
        40.0 * 24.0 / 14.0,
        1.0,
        field_bounds_gauss=(1.0, 100.0),
        chain_count=2,
        sample_count=10,
        burn_count=5,
    )

    assert captured["args"][3] == ("surface_field_gauss",)
    assert captured["kwargs"]["typeseed"] == 0
    assert posterior.chain_gauss.shape == (2, 5)
    assert posterior.field_interval_gauss == pytest.approx((24.0, 24.0, 24.0))


def test_infer_surface_field_rejects_invalid_measurement():
    with pytest.raises(ValueError, match="uncertainty_mhz"):
        infer_surface_field(50.0, 0.0)
