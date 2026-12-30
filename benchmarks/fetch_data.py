#!/usr/bin/env python3
"""Download, subset and verify the GENCODE annotation used for benchmarking.

Usable as a script or through :func:`fetch`. Standard library only; the heavy lifting
is done by curl, gzip, gawk, sort, bgzip and tabix (see ``pixi.toml``).
"""

import argparse
import csv
import hashlib
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path

BENCH_DIR = Path(__file__).resolve().parent
DEFAULT_DATA_DIR = BENCH_DIR / "data"
DEFAULT_MANIFEST_DIR = BENCH_DIR / "manifests"
DEFAULT_CHROMS = ("chr20", "chr21", "chr22", "chrY")

BASE_URL = (
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50"
    "/gencode.v50.basic.annotation.gtf.gz"
)
MD5SUMS_URL = BASE_URL.rsplit("/", 1)[0] + "/MD5SUMS"

GTF_NAME = "annotation.gtf"
TABIX_NAME = "annotation.sorted.gtf.gz"

MANIFEST_COLUMNS = ["path", "size_bytes", "md5", "source_url"]
REQUIRED_TOOLS = ("curl", "gzip", "gawk", "sort", "bgzip", "tabix")


class FetchError(RuntimeError):
    """Raised when data cannot be downloaded, derived or verified."""


@dataclass(frozen=True)
class Variant:
    """One definition of the benchmark annotation: a chromosome subset or the full file."""

    chroms: tuple[str, ...] | None

    @property
    def name(self) -> str:
        return "full" if self.chroms is None else "subset_" + "_".join(self.chroms)


def log(message: str) -> None:
    print(f"[fetch] {message}", file=sys.stderr, flush=True)


def md5sum(path: Path) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "md5").hexdigest()


def check_tools() -> None:
    missing = [tool for tool in REQUIRED_TOOLS if shutil.which(tool) is None]
    if missing:
        raise FetchError(
            f"required tools not on PATH: {', '.join(missing)}. "
            "Run through pixi (see benchmarks/README.md)."
        )


def run_pipeline(commands: list[list[str]], output: Path) -> None:
    """Run commands as a pipeline into ``output``, checking every exit code."""
    env = {**os.environ, "LC_ALL": "C"}
    processes: list[subprocess.Popen] = []
    with output.open("wb") as out:
        for i, command in enumerate(commands):
            is_last = i == len(commands) - 1
            processes.append(
                subprocess.Popen(
                    command,
                    stdin=processes[-1].stdout if processes else subprocess.DEVNULL,
                    stdout=out if is_last else subprocess.PIPE,
                    env=env,
                )
            )
            if i > 0:
                # Drop our copy so an early exit downstream reaches the producer.
                processes[i - 1].stdout.close()
        codes = [process.wait() for process in processes]
    for command, code in zip(commands, codes, strict=True):
        if code != 0:
            raise FetchError(f"exit code {code} from: {shlex.join(command)}")


def read_manifest(path: Path) -> dict[str, dict[str, str]]:
    if not path.exists():
        return {}
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames != MANIFEST_COLUMNS:
            raise FetchError(f"unexpected columns in manifest {path}")
        return {row["path"]: row for row in reader}


def write_manifest(path: Path, entries: dict[str, dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(path.name + ".part")
    with part.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, MANIFEST_COLUMNS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(entries[key] for key in sorted(entries))
    part.replace(path)


def published_md5(url: str) -> str:
    """Look up a file's MD5 in the MD5SUMS file published next to it."""
    result = subprocess.run(
        ["curl", "-fsSL", "--retry", "3", "--retry-all-errors", MD5SUMS_URL],
        capture_output=True,
        text=True,
    )
    if result.returncode != 0:
        raise FetchError(f"cannot download {MD5SUMS_URL}: {result.stderr.strip()}")
    name = url.rsplit("/", 1)[1]
    for line in result.stdout.splitlines():
        fields = line.split()
        if len(fields) == 2 and fields[1] == name:
            return fields[0]
    raise FetchError(f"{name} is not listed in {MD5SUMS_URL}")


class Fetcher:
    """Creates files under ``data_dir`` and checks them against a manifest.

    There is one manifest per directory, so variants share the download's checksum.
    """

    def __init__(self, data_dir: Path, manifest_dir: Path, update_manifest: bool):
        self.data_dir = data_dir
        self.manifest_dir = manifest_dir
        self.update_manifest = update_manifest

    def manifest_path(self, path: Path) -> Path:
        return self.manifest_dir / f"{path.parent.name}.tsv"

    def is_verified(self, path: Path) -> bool:
        """Whether ``path`` exists and matches its manifest entry."""
        key = path.relative_to(self.data_dir).as_posix()
        entry = read_manifest(self.manifest_path(path)).get(key)
        if entry is None or not path.exists():
            return False
        # The size check spares hashing a file that is obviously wrong.
        if path.stat().st_size == int(entry["size_bytes"]):
            if md5sum(path) == entry["md5"]:
                log(f"{key}: verified, skipping")
                return True
        log(f"{key}: does not match the manifest, creating it again")
        return False

    def accept(self, part: Path, path: Path) -> None:
        """Check ``part`` against the manifest, then move it to ``path``."""
        key = path.relative_to(self.data_dir).as_posix()
        entry = {
            "path": key,
            "size_bytes": str(part.stat().st_size),
            "md5": md5sum(part),
            "source_url": BASE_URL,
        }
        manifest_path = self.manifest_path(path)
        manifest = read_manifest(manifest_path)
        known = manifest.get(key)
        changed = known is not None and known["md5"] != entry["md5"]
        if changed and not self.update_manifest:
            raise FetchError(
                f"{key}: MD5 {entry['md5']} differs from the manifest "
                f"({known['md5']}). The new file is left at {part}. "
                "If the change is intended, run again with --update-manifest."
            )
        part.replace(path)
        if known is None or changed:
            manifest[key] = entry
            write_manifest(manifest_path, manifest)
            log(f"{key}: recorded in {manifest_path.name}")

    def download(self) -> Path:
        path = self.data_dir / "downloads" / BASE_URL.rsplit("/", 1)[1]
        if self.is_verified(path):
            return path
        path.parent.mkdir(parents=True, exist_ok=True)
        part = path.with_name(path.name + ".part")
        log(f"downloading {BASE_URL}")
        command = ["curl", "-fsSL", "--retry", "3", "--retry-all-errors"]
        code = subprocess.run([*command, "-o", str(part), BASE_URL]).returncode
        if code != 0:
            raise FetchError(f"curl exited with code {code} for {BASE_URL}")
        expected = published_md5(BASE_URL)
        observed = md5sum(part)
        if observed != expected:
            raise FetchError(f"{part}: MD5 {observed}, but GENCODE lists {expected}")
        log("download matches the MD5 published by GENCODE")
        self.accept(part, path)
        return path

    def make_gtf(self, variant: Variant) -> Path:
        path = self.data_dir / variant.name / GTF_NAME
        if self.is_verified(path):
            return path
        source = self.download()
        path.parent.mkdir(parents=True, exist_ok=True)
        part = path.with_name(path.name + ".part")
        commands = [["gzip", "-dc", str(source)]]
        if variant.chroms is not None:
            program = (
                'BEGIN { FS = "\\t"; n = split(chroms, c, ","); '
                "for (i = 1; i <= n; i++) keep[c[i]] = 0 } "
                "/^#/ { print; next } "
                "$1 in keep { keep[$1]++; print } "
                "END { for (k in keep) if (!keep[k]) { "
                'print "no rows for " k > "/dev/stderr"; exit 3 } }'
            )
            chroms = ",".join(variant.chroms)
            commands.append(["gawk", "-v", f"chroms={chroms}", program])
        log(f"writing {variant.name}/{GTF_NAME}")
        run_pipeline(commands, part)
        self.accept(part, path)
        return path

    def make_tabix(self, gtf: Path) -> None:
        """Derive the sorted, indexed copy. Rebuilt when missing or outdated.

        Not checksummed: compressed bytes depend on the bgzip build.
        """
        path = gtf.with_name(TABIX_NAME)
        index = path.with_name(path.name + ".tbi")
        if index.exists() and path.exists():
            if path.stat().st_mtime >= gtf.stat().st_mtime:
                return
        log(f"writing {gtf.parent.name}/{TABIX_NAME} and its index")
        part = path.with_name("part." + path.name)
        with tempfile.TemporaryDirectory(dir=gtf.parent) as tmp:
            run_pipeline(
                [
                    ["gawk", "!/^#/", str(gtf)],
                    ["sort", "-s", "-T", tmp, "-t", "\t", "-k1,1", "-k4,4n"],
                    ["bgzip", "-c"],
                ],
                part,
            )
        if subprocess.run(["tabix", "-f", "-p", "gff", str(part)]).returncode != 0:
            raise FetchError(f"tabix could not index {part}")
        part.replace(path)
        part.with_name(part.name + ".tbi").replace(index)


def fetch(
    chroms: tuple[str, ...] | None = DEFAULT_CHROMS,
    *,
    data_dir: Path = DEFAULT_DATA_DIR,
    manifest_dir: Path = DEFAULT_MANIFEST_DIR,
    update_manifest: bool = False,
) -> Path:
    """Make a data variant available and return its directory.

    Args:
        chroms: Chromosomes to keep, or ``None`` for the complete file.
        data_dir: Where downloads and variants are stored.
        manifest_dir: Where the committed checksums live.
        update_manifest: Accept files whose MD5 differs from the manifest.

    Raises:
        FetchError: If a tool is missing, or a file cannot be created or verified.
    """
    check_tools()
    variant = Variant(tuple(sorted(set(chroms))) if chroms is not None else None)
    data_dir = data_dir.resolve()
    fetcher = Fetcher(data_dir, manifest_dir, update_manifest)
    gtf = fetcher.make_gtf(variant)
    fetcher.make_tabix(gtf)
    return gtf.parent


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument(
        "--chroms",
        nargs="+",
        default=list(DEFAULT_CHROMS),
        metavar="CHROM",
        help=f"chromosomes to keep (default: {' '.join(DEFAULT_CHROMS)})",
    )
    selection.add_argument(
        "--skip-subsetting",
        action="store_true",
        help="keep the complete file (about 3.2 GB unzipped)",
    )
    parser.add_argument("--data-dir", type=Path, default=DEFAULT_DATA_DIR)
    parser.add_argument("--manifest-dir", type=Path, default=DEFAULT_MANIFEST_DIR)
    parser.add_argument(
        "--update-manifest",
        action="store_true",
        help="accept and record files whose MD5 differs from the manifest",
    )
    args = parser.parse_args()
    try:
        directory = fetch(
            None if args.skip_subsetting else tuple(args.chroms),
            data_dir=args.data_dir,
            manifest_dir=args.manifest_dir,
            update_manifest=args.update_manifest,
        )
    except FetchError as error:
        sys.exit(f"[fetch] error: {error}")
    print(directory)


if __name__ == "__main__":
    main()
