"""Command-line interface: ``aegis wind | predict | reproduce | publish-catalog``."""

from __future__ import annotations

import argparse
from pathlib import Path

from aegis import paths

DEFAULT_OUTPUT = Path("output")


def _positive(value: str) -> int:
    number = int(value)
    if number < 1:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return number


def _seed(value: str) -> int:
    number = int(value)
    if not 0 <= number < 2 ** 32:
        raise argparse.ArgumentTypeError("must be in [0, 2**32)")
    return number


def _new_directory(value: str) -> Path:
    path = Path(value)
    if path.exists():
        raise argparse.ArgumentTypeError(f"{path} already exists; choose a new output directory")
    return path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="aegis", description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)

    wind = commands.add_parser("wind", help="solve the Parker wind for every host star")
    wind.add_argument("--catalog", type=Path, default=None,
                      help="NASA Exoplanet Archive CSV (default: data/NASA3004.csv)")
    wind.add_argument("--output", type=_new_directory, default=DEFAULT_OUTPUT / "wind")

    predict = commands.add_parser("predict", help="Monte Carlo radio predictions and candidate tables")
    predict.add_argument("--catalog", type=Path, default=None,
                         help="NASA Exoplanet Archive CSV (default: data/NASA3004.csv)")
    predict.add_argument("--winds", type=Path, default=None,
                         help="wind table from 'aegis wind' (default: the archived table for the paper sample)")
    predict.add_argument("--samples", type=_positive, default=10_000, help="draws per planet")
    predict.add_argument("--seed", type=_seed, default=None)
    predict.add_argument("--output", type=_new_directory, default=DEFAULT_OUTPUT / "predictions")
    predict.add_argument("--figures", action="store_true", help="also draw Figures 7 and 8 and the distributions")

    reproduce = commands.add_parser("reproduce", help="regenerate the tables and figures of Kaya & Daylan (2025)")
    reproduce.add_argument("--output", type=_new_directory, default=DEFAULT_OUTPUT / "kaya_daylan_2025")
    reproduce.add_argument("--full", action="store_true",
                           help="rerun winds and Monte Carlo instead of using the archived predictions")
    reproduce.add_argument("--samples", type=_positive, default=10_000, help="draws per planet with --full")
    reproduce.add_argument("--seed", type=_seed, default=2025)
    reproduce.add_argument("--typefileplot", choices=("png", "pdf"), default="png")

    publish = commands.add_parser("publish-catalog", help="write the radio catalog for the website")
    publish.add_argument("--source", type=Path, default=None,
                         help="append_table.csv to publish (default: the archived table)")
    publish.add_argument("--output", type=Path, default=None, help="default: docs/")
    publish.add_argument("--check-physicality", action="store_true",
                         help="reject nonpositive or nonfinite frequencies and fluxes")
    return parser


def _draw_prediction_figures(results, output: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from aegis import plotting
    from aegis.paths import slugify
    from aegis.telescopes import load_telescopes

    telescopes = load_telescopes()
    for zoom, name in ((False, "population"), (True, "candidates")):
        figure = plotting.scatter_plot(results, telescopes, zoom=zoom, others=10 if zoom else 0, return_figure=True)
        path = output / f"{name}.pdf"
        print(f"Writing to {path}...")
        figure.savefig(path)
        plt.close(figure)
    for name, draws in results.draws.items():
        figure = plotting.plot_target_distribution(name, draws)
        path = output / "distributions" / f"{slugify(name)}.pdf"
        print(f"Writing to {path}...")
        figure.savefig(path)
        plt.close(figure)


def main(argv: list[str] | None = None) -> int:
    arguments = build_parser().parse_args(argv)

    if arguments.command == "wind":
        from aegis import pipeline
        pipeline.compute_winds(arguments.catalog, arguments.output)
    elif arguments.command == "predict":
        from aegis import pipeline
        from aegis.montecarlo import MonteCarloConfig
        config = MonteCarloConfig(samples=arguments.samples, seed=arguments.seed)
        results = pipeline.predict(arguments.catalog, arguments.winds, arguments.output, config)
        if arguments.figures:
            _draw_prediction_figures(results, arguments.output)
    elif arguments.command == "reproduce":
        import json

        from aegis.reproduce import ReproductionOptions, reproduce
        summary = reproduce(ReproductionOptions(output=arguments.output, full=arguments.full,
                                                samples=arguments.samples, seed=arguments.seed,
                                                typefileplot=arguments.typefileplot))
        print(json.dumps(summary, indent=2))
    elif arguments.command == "publish-catalog":
        from aegis.site import publish_radio_catalog
        publish_radio_catalog(arguments.source, arguments.output or paths.repository_path() / "docs",
                              boolcheckphys=arguments.check_physicality)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
