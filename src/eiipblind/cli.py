"""Command-line interface ``eiipblind``.

Exit codes: 0 success; 1 unexpected error; 2 bad arguments/config/profile; 3 missing upstream artifact;
4 checksum or build mismatch; 5 leakage audit failure.
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import typer

from eiipblind import __version__
from eiipblind.config import load_config, load_experiment, project_root
from eiipblind.constants import GLOBAL_SEED
from eiipblind.errors import EiipBlindError

HG19_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.fa.gz"
GENCODE_URL = ("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/GRCh37_mapping/"
               "gencode.v50lift37.annotation.gtf.gz")


class _App(typer.Typer):
    def __call__(self, *args: Any, **kwargs: Any) -> Any:
        try:
            return super().__call__(*args, **kwargs)
        except EiipBlindError as exc:
            typer.echo(f"error: {exc}", err=True)
            sys.exit(exc.exit_code)


app = _App(name="eiipblind", no_args_is_help=True, add_completion=False, pretty_exceptions_enable=False,
           help="When EIIP Goes Blind: spectral vs positional DNA features for synonymous driver prediction.")


def _version(value: bool) -> None:
    if value:
        typer.echo(__version__)
        raise typer.Exit()


@app.callback()
def _main(version: bool = typer.Option(False, "--version", callback=_version, is_eager=True,
                                       help="Print the version and exit.")) -> None:
    """Global entry point."""


@app.command()
def synthetic(
    out: Path = typer.Option(Path("data/synthetic"), help="Output folder for the fixture pack."),
    seed: int = typer.Option(GLOBAL_SEED, help="Base seed."),
    genes_per_chrom: int = typer.Option(30, help="Genes per synthetic chromosome (10 chromosomes)."),
) -> None:
    """Generate the offline synthetic genome, GTF and variant lists."""
    from eiipblind.synthetic import generate

    target = out if out.is_absolute() else project_root() / out
    stats = generate(target, seed=seed, genes_per_chrom=genes_per_chrom)
    typer.echo(f"wrote {target}: {stats}")


@app.command()
def download(
    what: str = typer.Option("all", help="hg19, gencode or all."),
    data_dir: Path = typer.Option(Path("data/raw"), help="Destination folder."),
) -> None:
    """Download hg19 (decompressed to a plain FASTA) and the GENCODE v50lift37 GTF (GRCh37 only)."""
    from eiipblind.genome import download as dl

    base = data_dir if data_dir.is_absolute() else project_root() / data_dir
    if what in {"hg19", "all"}:
        typer.echo("downloading hg19 (~900 MB compressed, ~3 GB on disk) ...")
        dl(HG19_URL, base / "hg19" / "hg19.fa", decompress_gz=True)
    if what in {"gencode", "all"}:
        typer.echo("downloading GENCODE v50lift37 annotation ...")
        dl(GENCODE_URL, base / "gencode" / "gencode.v50lift37.annotation.gtf.gz")
    typer.echo("done")


@app.command()
def run(
    experiment: Path = typer.Option(Path("configs/experiments/mvp.yaml"), help="Experiment YAML."),
    profile: str = typer.Option(None, help="synthetic or epel (default from configs/default.yaml)."),
    config: Path = typer.Option(None, help="Main config (default configs/default.yaml)."),
    set_: list[str] = typer.Option([], "--set", help="Config override, e.g. paths.genome_fasta=D:/hg19.fa"),
    exp_set: list[str] = typer.Option([], "--exp-set", help="Experiment override, e.g. outer_folds=3"),
    models: str = typer.Option(None, help="Comma-separated subset of the experiment's models, e.g. lr"),
    bootstrap: int = typer.Option(None, help="Override bootstrap replicates (recorded as a deviation)."),
    export: bool = typer.Option(True, help="Save headline models (LR, primary W) for the demo UI."),
) -> None:
    """Run an experiment end to end and write results/<experiment>/<profile>/ (VERDICT.md, T1, F1-F3)."""
    from eiipblind.pipeline import run_experiment

    root = project_root()
    cfg = load_config(config or root / "configs" / "default.yaml", profile, set_)
    exp_path = experiment if experiment.is_absolute() else root / experiment
    exp = load_experiment(exp_path, exp_set)
    run_experiment(cfg, exp, root, models.split(",") if models else None, bootstrap, export)


@app.command()
def explore(
    experiment: Path = typer.Option(Path("configs/experiments/mvp.yaml"), help="Experiment YAML."),
    profile: str = typer.Option(None, help="synthetic or epel (default from configs/default.yaml)."),
    config: Path = typer.Option(None, help="Main config (default configs/default.yaml)."),
    set_: list[str] = typer.Option([], "--set", help="Config override, same as for `run`."),
    exp_set: list[str] = typer.Option([], "--exp-set", help="Experiment override, same as for `run`."),
    predictions: Path = typer.Option(None, help="predictions.csv of the run (default: runs/<run_id>/)."),
    bootstrap: int = typer.Option(None, help="Bootstrap replicates (default: the experiment's B)."),
) -> None:
    """Exploratory (not pre-registered) EIIP-blindness analysis: X1 feature level, X2 interaction."""
    from eiipblind.explore import run_explore

    root = project_root()
    cfg = load_config(config or root / "configs" / "default.yaml", profile, set_)
    exp_path = experiment if experiment.is_absolute() else root / experiment
    exp = load_experiment(exp_path, exp_set)
    run_explore(cfg, exp, root, predictions, bootstrap)


@app.command()
def demo(port: int = typer.Option(8501, help="Port for the Streamlit server.")) -> None:
    """Launch the Streamlit demo UI (needs the [demo] extra: uv sync --extra demo)."""
    import subprocess

    try:
        import streamlit  # noqa: F401
    except ImportError as exc:
        raise EiipBlindError("streamlit is not installed; run `uv sync --extra demo`") from exc
    app_path = Path(__file__).with_name("demo_app.py")
    raise typer.Exit(subprocess.call([sys.executable, "-m", "streamlit", "run", str(app_path),
                                      "--server.port", str(port), "--browser.gatherUsageStats", "false"]))


def main() -> None:
    app()
