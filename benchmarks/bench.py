#!/usr/bin/env python3
"""Time gxf2parquet commands with GNU time and append the results to TSV files.

Standard library only. Run through pixi, which supplies the system tools; the timed
gxf2parquet comes from the repository's uv environment.
"""

import argparse
import csv
import os
import platform
import shlex
import shutil
import signal
import statistics
import subprocess
import sys
import tempfile
from collections.abc import Sequence
from datetime import UTC, datetime
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

from fetch_data import (
    BENCH_DIR,
    DEFAULT_CHROMS,
    DEFAULT_DATA_DIR,
    GTF_NAME,
    TABIX_NAME,
    FetchError,
    fetch,
)

REPO_DIR = BENCH_DIR.parent
DEFAULT_RESULTS_DIR = BENCH_DIR / "results"
GENE_IDS_FILE = BENCH_DIR / "gene_ids.txt"

# 1 Mb with about 50 genes, present in both datasets.
REGION = "chr21:33000000-34000000"

_THREADS = ["--threads", "{threads}"]
_QUERY = ["gxf2parquet", "query", "{parquet}", *_THREADS]
_PYRANGES = ["python", "{benchdir}/baseline_pyranges.py", "{gtf}", *_THREADS]

# Placeholders are filled in per run; the results keep them unfilled so that rows
# are comparable between machines. {gene_ids} expands to one argument per ID.
SCENARIOS: dict[str, list[str]] = {
    "build": ["gxf2parquet", "build", "{gtf}", "{outdir}/out.parquet", *_THREADS],
    "build_partitioned": [
        *["gxf2parquet", "build", "{gtf}", "{outdir}/out"],
        *["--partition-cols", "Chromosome", "Feature", *_THREADS],
    ],
    "export_gtf": [*_QUERY, "--output", "{outdir}/out.gtf"],
    "query_region": [*_QUERY, "--region", REGION, "--output", "{outdir}/out.gtf"],
    "query_filter": [
        *[*_QUERY, "--filter", "Feature", "eq", "exon"],
        *["--filter", "gene_type", "eq", "protein_coding"],
        *["--output", "{outdir}/out.gtf"],
    ],
    "query_ids": [
        *[*_QUERY, "--filter", "gene_id", "isin", "{gene_ids}"],
        *["--output", "{outdir}/out.gtf"],
    ],
    "baseline_pyranges_region": [
        *[*_PYRANGES, "{outdir}/out.gtf", "--region", REGION],
    ],
    "baseline_pyranges_filter": [
        *[*_PYRANGES, "{outdir}/out.gtf", "--feature", "exon"],
        *["--gene-type", "protein_coding"],
    ],
    "baseline_pyranges_ids": [
        *[*_PYRANGES, "{outdir}/out.gtf", "--gene-ids", "{benchdir}/gene_ids.txt"],
    ],
    "baseline_tabix_region": [
        *["bash", "-c", f'tabix "$1" {REGION} > "$2/out.gtf"', "tabix_region"],
        *["{tabix_gtf}", "{outdir}"],
    ],
}

METRICS = ["wall_s", "user_s", "sys_s", "cpu_percent", "max_rss_mb", "output_bytes"]
CONTEXT_COLUMNS = [
    *["timestamp_utc", "commit", "tag", "dirty", "label", "dataset", "scenario"],
    *["threads", "cpu_list", "pyranges1", "pandas", "pyarrow"],
]
MACHINE_COLUMNS = ["output_size", "cpu_model", "cpus", "ram_gb", "command"]
RUNS_COLUMNS = [*CONTEXT_COLUMNS, "run", *METRICS, *MACHINE_COLUMNS]
SUMMARY_COLUMNS = [
    *[*CONTEXT_COLUMNS, "runs"],
    *[*(f"median_{metric}" for metric in METRICS), *MACHINE_COLUMNS],
]

TIME_LABELS = {
    "Elapsed (wall clock) time (h:mm:ss or m:ss)": "wall_s",
    "User time (seconds)": "user_s",
    "System time (seconds)": "sys_s",
    "Maximum resident set size (kbytes)": "max_rss_mb",
}


def log(message: str) -> None:
    print(f"[bench] {message}", file=sys.stderr, flush=True)


def git(*args: str) -> str:
    result = subprocess.run(
        ["git", *args], cwd=REPO_DIR, capture_output=True, text=True
    )
    return result.stdout.strip() if result.returncode == 0 else ""


def package_version(name: str) -> str:
    try:
        return version(name)
    except PackageNotFoundError:
        return ""


def cpu_model() -> str:
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                return line.partition(":")[2].strip()
    except OSError:
        pass
    return platform.machine()


def get_context(args: argparse.Namespace) -> dict[str, str]:
    """Collect everything that is the same for all rows of one invocation."""
    # New result rows do not count as code changes.
    status = git("status", "--porcelain", "--", ".", ":!benchmarks/results")
    ram_bytes = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    return {
        "timestamp_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "commit": git("rev-parse", "--short=10", "HEAD"),
        "tag": git("describe", "--tags", "--exact-match"),
        "dirty": "yes" if status else "no",
        "label": args.label,
        "dataset": args.dataset,
        "cpu_list": args.cpu_list,
        "pyranges1": package_version("pyranges1"),
        "pandas": package_version("pandas"),
        "pyarrow": package_version("pyarrow"),
        "cpu_model": cpu_model(),
        "cpus": str(len(os.sched_getaffinity(0))),
        "ram_gb": f"{ram_bytes / 1024**3:.1f}",
    }


def check_header(path: Path, columns: list[str]) -> None:
    """Fail before benchmarking if results could not be appended afterwards."""
    if path.exists():
        with path.open(newline="") as handle:
            if next(csv.reader(handle, delimiter="\t"), None) != columns:
                sys.exit(f"[bench] error: unexpected columns in {path}")


def append_rows(path: Path, columns: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    is_new = not path.exists()
    with path.open("a", newline="") as handle:
        writer = csv.DictWriter(handle, columns, delimiter="\t", lineterminator="\n")
        if is_new:
            writer.writeheader()
        writer.writerows(rows)


def parse_elapsed(value: str) -> float:
    """Convert GNU time's ``[h:]m:s`` to seconds."""
    seconds = 0.0
    for part in value.split(":"):
        seconds = seconds * 60 + float(part)
    return seconds


def parse_time_report(path: Path) -> dict[str, float]:
    metrics: dict[str, float] = {}
    for line in path.read_text().splitlines():
        label, _, value = line.strip().rpartition(": ")
        column = TIME_LABELS.get(label)
        if column == "wall_s":
            metrics[column] = parse_elapsed(value)
        elif column == "max_rss_mb":
            metrics[column] = float(value) / 1024
        elif column is not None:
            metrics[column] = float(value)
    missing = set(TIME_LABELS.values()) - set(metrics)
    if missing:
        sys.exit(f"[bench] error: {sorted(missing)} not found in {path}")
    cpu_s = metrics["user_s"] + metrics["sys_s"]
    # GNU time reports hundredths, so a very quick command can round to zero.
    metrics["cpu_percent"] = 100 * cpu_s / max(metrics["wall_s"], 0.01)
    return metrics


def output_bytes(outdir: Path) -> int:
    return sum(f.stat().st_size for f in outdir.rglob("*") if f.is_file())


def human_size(size: float) -> str:
    for unit in ("B", "K", "M", "G"):
        if size < 1024:
            break
        size /= 1024
    else:
        unit = "T"
    return f"{size:.0f}{unit}" if unit == "B" else f"{size:.1f}{unit}"


def fill(command: Sequence[str], values: dict[str, str]) -> list[str]:
    """Substitute placeholders. Unknown braces are left alone."""
    filled: list[str] = []
    for argument in command:
        if argument == "{gene_ids}":
            filled.extend(GENE_IDS_FILE.read_text().split())
            continue
        for name, value in values.items():
            argument = argument.replace("{" + name + "}", value)
        filled.append(argument)
    return filled


def run_logged(
    command: list[str], log_path: Path, *, keep: Path, timeout: float
) -> None:
    """Run a command, or exit with the end of its log if it fails or stalls."""
    with log_path.open("wb") as handle:
        try:
            # A new session, so that a timeout stops the timed command as well as
            # GNU time.
            process = subprocess.Popen(
                command, stdout=handle, stderr=handle, start_new_session=True
            )
        except OSError as error:
            sys.exit(f"[bench] error: cannot run {command[0]}: {error}")
        try:
            code: int | str = process.wait(timeout)
        except subprocess.TimeoutExpired:
            code = f"none, stopped after {timeout:g} s"
        finally:
            if process.poll() is None:
                os.killpg(process.pid, signal.SIGKILL)
                process.wait()
    if code != 0:
        tail = log_path.read_text(errors="replace").splitlines()[-30:]
        print("\n".join(tail), file=sys.stderr)
        sys.exit(
            f"[bench] error: exit code {code}; no result recorded for this "
            f"scenario. Files kept in {keep}"
        )


def benchmark(
    command: list[str],
    values: dict[str, str],
    work_dir: Path,
    args: argparse.Namespace,
) -> list[dict[str, float]]:
    """Time one command ``args.runs`` times and return the metrics of each run."""
    prefix = ["taskset", "-c", args.cpu_list] if args.cpu_list else []
    results = []
    for run in range(1, args.runs + 1):
        run_dir = work_dir / f"run_{run}"
        outdir = run_dir / "out"
        outdir.mkdir(parents=True)
        filled = fill(command, {**values, "outdir": str(outdir)})
        report = run_dir / "time.txt"
        run_logged(
            [str(shutil.which("time")), "-v", "-o", str(report), *prefix, *filled],
            run_dir / "command.log",
            keep=run_dir,
            timeout=args.timeout,
        )
        metrics = parse_time_report(report)
        metrics["output_bytes"] = output_bytes(outdir)
        results.append(metrics)
        log(
            f"  run {run}: {metrics['wall_s']:.2f} s, "
            f"{metrics['max_rss_mb']:.0f} MiB peak"
        )
        if not args.keep_outputs:
            shutil.rmtree(run_dir)
    return results


def format_metric(name: str, value: float) -> str:
    if name == "output_bytes":
        return str(int(value))
    return f"{value:.1f}" if name in ("cpu_percent", "max_rss_mb") else f"{value:.2f}"


def record(
    results: list[dict[str, float]], context: dict[str, str], results_dir: Path
) -> dict[str, float]:
    """Append one row per run and one row of medians. Returns the medians."""
    medians = {m: statistics.median(r[m] for r in results) for m in METRICS}
    runs = [
        {
            **context,
            "run": str(i),
            **{m: format_metric(m, result[m]) for m in METRICS},
            "output_size": human_size(result["output_bytes"]),
        }
        for i, result in enumerate(results, start=1)
    ]
    summary = {
        **context,
        "runs": str(len(results)),
        **{f"median_{m}": format_metric(m, medians[m]) for m in METRICS},
        "output_size": human_size(medians["output_bytes"]),
    }
    append_rows(results_dir / "runs.tsv", RUNS_COLUMNS, runs)
    append_rows(results_dir / "summary.tsv", SUMMARY_COLUMNS, [summary])
    return medians


def positive_int(value: str) -> int:
    number = int(value)
    if number < 1:
        raise argparse.ArgumentTypeError("must be at least 1")
    return number


def parse_args(argv: list[str]) -> tuple[argparse.Namespace, dict[str, list[str]]]:
    """Return the options and the commands to time, keyed by scenario name."""
    custom: list[str] | None = None
    if "--" in argv:
        split = argv.index("--")
        argv, custom = argv[:split], argv[split + 1 :]

    parser = argparse.ArgumentParser(
        description=__doc__.splitlines()[0],
        usage="%(prog)s [options] [-- command ...]",
        epilog=(
            "A command after -- replaces the scenarios. It may use {gtf}, {parquet}, "
            "{tabix_gtf}, {gene_ids}, {threads}, {benchdir} and {outdir}, an empty "
            "directory that is new for each run."
        ),
    )
    parser.add_argument(
        "--dataset",
        choices=["subset", "full"],
        default="subset",
        help=f"subset: {', '.join(DEFAULT_CHROMS)}; full: complete file "
        "(default: %(default)s)",
    )
    parser.add_argument(
        "--scenario",
        action="append",
        choices=list(SCENARIOS),
        help="scenario to time; may be repeated (default: all)",
    )
    parser.add_argument("--runs", type=positive_int, default=3)
    parser.add_argument(
        "--threads",
        type=positive_int,
        default=1,
        help="value of {threads}, for commands that use it (default: 1)",
    )
    parser.add_argument(
        "--cpu-list",
        default="",
        metavar="LIST",
        help="pin the command to these CPUs with taskset, e.g. 0 or 0-3",
    )
    parser.add_argument(
        "--timeout",
        type=float,
        default=900,
        metavar="SECONDS",
        help="stop a run that takes longer than this (default: %(default)s)",
    )
    parser.add_argument("--label", default="", help="free text stored with the results")
    parser.add_argument("--results-dir", type=Path, default=DEFAULT_RESULTS_DIR)
    parser.add_argument("--data-dir", type=Path, default=DEFAULT_DATA_DIR)
    parser.add_argument(
        "--keep-outputs", action="store_true", help="keep each run's output and logs"
    )
    args = parser.parse_args(argv)
    if custom is None:
        return args, {n: SCENARIOS[n] for n in args.scenario or SCENARIOS}
    if not custom:
        parser.error("no command after --")
    if args.scenario:
        parser.error("--scenario cannot be combined with a command after --")
    return args, {"custom": custom}


def main() -> None:
    args, commands = parse_args(sys.argv[1:])
    needed = ["time", *(["taskset"] if args.cpu_list else [])]
    missing = [tool for tool in needed if shutil.which(tool) is None]
    if missing:
        sys.exit(f"[bench] error: not on PATH: {', '.join(missing)}. Use pixi.")
    check_header(args.results_dir / "runs.tsv", RUNS_COLUMNS)
    check_header(args.results_dir / "summary.tsv", SUMMARY_COLUMNS)

    chroms = DEFAULT_CHROMS if args.dataset == "subset" else None
    try:
        variant_dir = fetch(chroms, data_dir=args.data_dir)
    except FetchError as error:
        sys.exit(f"[bench] error: {error}")

    context = get_context(args)
    if context["dirty"] == "yes":
        log("warning: uncommitted changes, rows will be marked dirty")

    work_root = args.data_dir.resolve() / "work"
    work_root.mkdir(parents=True, exist_ok=True)
    work_dir = Path(tempfile.mkdtemp(prefix="bench_", dir=work_root))
    values = {
        "gtf": str(variant_dir / GTF_NAME),
        "tabix_gtf": str(variant_dir / TABIX_NAME),
        "parquet": str(work_dir / "input.parquet"),
        "benchdir": str(BENCH_DIR),
        "threads": str(args.threads),
    }
    if any("{parquet}" in part for command in commands.values() for part in command):
        log("building the Parquet input (not timed)")
        build = ["gxf2parquet", "build", values["gtf"], values["parquet"]]
        run_logged(build, work_dir / "input.log", keep=work_dir, timeout=args.timeout)

    lines = []
    for name, command in commands.items():
        log(f"{name}: {shlex.join(command)}")
        scenario_dir = work_dir / name
        results = benchmark(command, values, scenario_dir, args)
        uses_threads = any("{threads}" in part for part in command)
        medians = record(
            results,
            {
                **context,
                "scenario": name,
                "threads": str(args.threads) if uses_threads else "",
                "command": shlex.join(command),
            },
            args.results_dir,
        )
        lines.append(
            f"{name:<26}{medians['wall_s']:>10.2f}{medians['cpu_percent']:>8.0f}"
            f"{medians['max_rss_mb']:>12.0f}{human_size(medians['output_bytes']):>10}"
        )
    if not args.keep_outputs:
        shutil.rmtree(work_dir)

    print(f"{'median':<26}{'wall_s':>10}{'cpu_%':>8}{'peak_MiB':>12}{'output':>10}")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
