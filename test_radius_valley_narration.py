import os
import subprocess
import sys
from pathlib import Path

import pytest


@pytest.mark.parametrize("verbosity", ["0", "1"])
@pytest.mark.parametrize("typefileplot", ["png", "pdf"])
def test_radius_valley_file_narration_respects_verbosity(verbosity, typefileplot):
    repository_path = Path(__file__).resolve().parent
    environment = os.environ.copy()
    python_paths = [str(repository_path)]
    python_paths.extend(
        path for path in environment.get("PYTHONPATH", "").split(os.pathsep) if path
    )
    environment.update(
        {
            "AEGIS_PATH": str(repository_path),
            "PYTHONPATH": os.pathsep.join(python_paths),
            "TDPY_VERBOSITY": verbosity,
        }
    )
    code = (
        "import matplotlib.pyplot as plt; import radius_valley; "
        "plt.savefig = lambda *args, **kwargs: None; "
        f"radius_valley.plot_radius_valleys(save=True, typefileplot={typefileplot!r})"
    )
    result = subprocess.run(
        [sys.executable, "-c", code],
        cwd=repository_path,
        env=environment,
        capture_output=True,
        check=True,
        text=True,
    )

    if verbosity == "0":
        assert result.stdout == ""
    else:
        assert result.stdout.splitlines() == [
            f"Reading from {repository_path / 'NASA3004.csv'}...",
            f"Reading from {repository_path / 'Output Tables' / 'all.csv'}...",
            f"Writing to {repository_path / f'valleys.{typefileplot}'}...",
            f"Writing to {repository_path / f'single_valley.{typefileplot}'}...",
        ]


@pytest.mark.parametrize(("typefileplot", "expected_dpi"), [("png", 300), ("pdf", None)])
def test_radius_valley_output_format_and_dpi(monkeypatch, typefileplot, expected_dpi):
    import radius_valley

    saved = []
    monkeypatch.setattr(
        radius_valley.plt,
        "savefig",
        lambda path, **kwargs: saved.append((Path(path).suffix, kwargs.get("dpi"))),
    )

    radius_valley.plot_radius_valleys(save=True, typefileplot=typefileplot)

    assert saved == [(f".{typefileplot}", expected_dpi)] * 2


def test_radius_valley_rejects_unsupported_output_format():
    import radius_valley

    with pytest.raises(ValueError, match="typefileplot must be 'png' or 'pdf'"):
        radius_valley.plot_radius_valleys(typefileplot="svg")


def test_paper_radius_valley_matches_manuscript_size_and_preserves_rcparams():
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.text import Text
    import radius_valley

    original_font_size = plt.rcParams["font.size"]
    plt.rcParams["font.size"] = 13
    try:
        figures = radius_valley.plot_radius_valleys(save=False)

        assert plt.rcParams["font.size"] == 13
        assert figures[0].get_size_inches()[0] == pytest.approx(
            radius_valley.PAPER_COLUMN_WIDTH_INCHES
        )
        FigureCanvasAgg(figures[0]).draw()
        legend = figures[0].legends[0]
        legend_bbox = legend.get_window_extent()
        assert all(
            legend_bbox.y0 >= axis.get_window_extent().y1
            for axis in figures[0].axes
        )
        assert legend.get_frame().get_alpha() == 1
        assert type(legend.get_frame().get_boxstyle()).__name__ == "Round"
        assert [text.get_text() for text in legend.get_texts()] == [
            r"Longer $T_\mathrm{orb}$", r"Shorter $T_\mathrm{orb}$"
        ]
        assert all(
            handle.get_marker() == "o"
            for handle in legend.legend_handles
        )
        second_legend = figures[1].axes[1].get_legend()
        assert second_legend.get_frame().get_alpha() == 1
        assert type(second_legend.get_frame().get_boxstyle()).__name__ == "Round"
        for figure in figures:
            assert {
                text.get_fontsize() for text in figure.findobj(match=Text)
            } == {radius_valley.MAIN_TEXT_FONT_SIZE}
    finally:
        plt.rcParams["font.size"] = original_font_size
        plt.close("all")