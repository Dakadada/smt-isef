#!/usr/bin/env python3
"""Build the frozen H2 feature-only table without loading outcome columns."""

from __future__ import annotations

import csv
import importlib.util
import math
import os
import shutil
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path
from typing import Callable


for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
              "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_name] = "1"

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
sys.path.insert(0, str(REPO / "feng" / "src"))

from feng.rbp.liftover import load_chain_file  # noqa: E402


S4 = HERE / "s4_events.tsv"
S1 = HERE / "s1_comparisons.tsv"
FASTA = Path("/home/dashii/orcd/scratch/feng/gencode/v50/GRCh38.primary_assembly.genome.fa")
CHAIN = Path("/home/dashii/orcd/scratch/feng/liftover/hg19ToHg38.over.chain.gz")
OUTPUT = HERE / "h2_features.tsv"
REPORT = HERE / "FEATURES_REPORT.md"
S4_FIELDS = ("comparison_id", "chrom", "start", "end", "strand", "rnaplex_dG", "rnacofold_dG")
BASE_FIELDS = ("comparison_id", "sbo_id", "chrom", "start", "end", "strand", "strand_flip",
               "rnaplex_dG", "rnacofold_dG", "log10_exon_length", "exon_gc_fraction",
               "upstream_50nt_gc_fraction", "downstream_50nt_gc_fraction")
RNA_FIELDS = ("rnafold_3ss_mfe", "rnafold_5ss_mfe")


def _cut_tsv(path: Path, fields: str) -> list[list[str]]:
    """Project permitted fields before Python receives source table content."""
    result = subprocess.run(
        ["cut", "-f", fields, str(path)], check=True, capture_output=True, text=True,
        env={**os.environ, "LC_ALL": "C"},
    )
    return list(csv.reader(result.stdout.splitlines(), delimiter="\t"))


def read_s4_projection(path: Path) -> list[dict[str, str]]:
    projected = _cut_tsv(path, "1-5,15-16")
    if not projected or tuple(projected[0]) != S4_FIELDS:
        raise ValueError("unexpected permitted S4 projection")
    if any(len(row) != len(S4_FIELDS) for row in projected[1:]):
        raise ValueError("malformed permitted S4 projection")
    return [dict(zip(S4_FIELDS, row, strict=True)) for row in projected[1:]]


def read_sbo_map(path: Path) -> dict[str, str]:
    projected = _cut_tsv(path, "1-2")
    if not projected or projected[0] != ["comparison_id", "sbo_id"]:
        raise ValueError("unexpected permitted S1 projection")
    mapping = {row[0]: row[1] for row in projected[1:] if len(row) == 2}
    if len(mapping) != len(projected) - 1:
        raise ValueError("duplicate or malformed comparison-to-SBO mapping")
    return mapping


def reverse_complement(sequence: str) -> str:
    return sequence.upper().translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def gc_fraction(sequence: str) -> float | None:
    sequence = sequence.upper()
    if not sequence or set(sequence) - set("ACGT"):
        return None
    return (sequence.count("G") + sequence.count("C")) / len(sequence)


def feature_regions(start0: int, end0: int, strand: str) -> dict[str, tuple[int, int, bool]]:
    """Return 0-based regions plus whether to reverse-complement into transcript orientation."""
    if strand == "+":
        return {"upstream": (start0 - 50, start0, False),
                "downstream": (end0, end0 + 50, False),
                "3ss": (start0 - 50, start0 + 50, False),
                "5ss": (end0 - 50, end0 + 50, False)}
    if strand == "-":
        return {"upstream": (end0, end0 + 50, True),
                "downstream": (start0 - 50, start0, True),
                "3ss": (end0 - 50, end0 + 50, True),
                "5ss": (start0 - 50, start0 + 50, True)}
    raise ValueError(f"invalid strand: {strand!r}")


class IndexedFasta:
    def __init__(self, path: Path):
        self.path = path
        self.fai_path = Path(str(path) + ".fai")
        if not path.is_file() or not self.fai_path.is_file():
            raise FileNotFoundError(f"indexed FASTA unavailable: {path}")
        self.index: dict[str, tuple[int, int, int, int]] = {}
        with self.fai_path.open(encoding="ascii") as handle:
            for line in handle:
                name, length, offset, line_bases, line_width, *_ = line.rstrip().split("\t")
                self.index[name] = tuple(map(int, (length, offset, line_bases, line_width)))

    def fetch0(self, chrom: str, start: int, end: int) -> str | None:
        if chrom not in self.index:
            return None
        length, offset, line_bases, line_width = self.index[chrom]
        if not 0 <= start < end <= length or end - start > 100_000:
            return None
        first = offset + start // line_bases * line_width + start % line_bases
        last0 = end - 1
        last = offset + last0 // line_bases * line_width + last0 % line_bases
        with self.path.open("rb") as handle:
            handle.seek(first)
            raw = handle.read(last - first + 1)
        sequence = raw.replace(b"\n", b"").replace(b"\r", b"").decode("ascii").upper()
        return sequence if len(sequence) == end - start else None


def fmt(value: object) -> str:
    if value is None or value == "":
        return ""
    if isinstance(value, bool):
        return "1" if value else "0"
    if isinstance(value, float):
        return f"{value:.10g}"
    return str(value)


def timed_value(timings: Counter, name: str, fn: Callable[[], object]) -> object:
    started = time.perf_counter()
    value = fn()
    timings[name] += time.perf_counter() - started
    return value


def main() -> None:
    total_started = time.perf_counter()
    events = read_s4_projection(S4)
    sbos = read_sbo_map(S1)
    if len(events) != 724 or len(sbos) != 75 or len(set(sbos.values())) != 63:
        raise ValueError("unexpected source cardinality")

    genome = IndexedFasta(FASTA)
    chain = load_chain_file(CHAIN)
    rna_available = importlib.util.find_spec("RNA") is not None
    RNA = __import__("RNA") if rna_available else None
    maxent_available = all(shutil.which(name) for name in ("score3.pl", "score5.pl"))
    if maxent_available:
        raise RuntimeError("MaxEntScan became available; frozen implementation requires explicit scorer wiring")

    fields = list(BASE_FIELDS) + (list(RNA_FIELDS) if rna_available else [])
    rows: list[dict[str, object]] = []
    timings: Counter = Counter()
    for source in events:
        source_start = int(source["start"]) - 1  # A1-adopted 1-based-inclusive reading
        source_end = int(source["end"])
        lifts = chain.lift_interval(source["chrom"], source_start, source_end)
        if len(lifts) != 1:
            raise ValueError(f"non-unique lift for permitted event {source['comparison_id']}")
        chrom, start0, end0, chain_strand = lifts[0]
        strand = source["strand"] if chain_strand == "+" else {"+": "-", "-": "+"}[source["strand"]]
        regions = feature_regions(start0, end0, strand)

        exon = timed_value(timings, "exon_gc_fraction", lambda: genome.fetch0(chrom, start0, end0))
        upstream = timed_value(timings, "upstream_50nt_gc_fraction",
                               lambda: genome.fetch0(chrom, *regions["upstream"][:2]))
        downstream = timed_value(timings, "downstream_50nt_gc_fraction",
                                 lambda: genome.fetch0(chrom, *regions["downstream"][:2]))
        row: dict[str, object] = {
            "comparison_id": source["comparison_id"], "sbo_id": sbos[source["comparison_id"]],
            "chrom": chrom, "start": start0 + 1, "end": end0, "strand": strand,
            "strand_flip": chain_strand == "-", "rnaplex_dG": source["rnaplex_dG"],
            "rnacofold_dG": source["rnacofold_dG"],
            "log10_exon_length": timed_value(timings, "log10_exon_length",
                                               lambda: math.log10(end0 - start0)),
            "exon_gc_fraction": gc_fraction(exon) if exon is not None else None,
            "upstream_50nt_gc_fraction": gc_fraction(upstream) if upstream is not None else None,
            "downstream_50nt_gc_fraction": gc_fraction(downstream) if downstream is not None else None,
        }
        if rna_available:
            for region_name, field in (("3ss", "rnafold_3ss_mfe"), ("5ss", "rnafold_5ss_mfe")):
                def fold(region_name: str = region_name) -> float | None:
                    region = regions[region_name]
                    sequence = genome.fetch0(chrom, region[0], region[1])
                    if sequence is None or set(sequence) - set("ACGT"):
                        return None
                    if region[2]:
                        sequence = reverse_complement(sequence)
                    return float(RNA.fold(sequence.replace("T", "U"))[1])
                row[field] = timed_value(timings, field, fold)
        rows.append(row)

    with OUTPUT.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows({field: fmt(row.get(field)) for field in fields} for row in rows)

    availability = [("rnaplex_dG", True), ("rnacofold_dG", True),
                    ("log10_exon_length", True), ("exon_gc_fraction", True),
                    ("upstream_50nt_gc_fraction", True), ("downstream_50nt_gc_fraction", True),
                    ("rnafold_3ss_mfe", rna_available), ("rnafold_5ss_mfe", rna_available),
                    ("maxentscan_3ss_score", maxent_available), ("maxentscan_5ss_score", maxent_available)]
    lines = ["# H2 feature build report", "", "Feature-only build under the frozen H2 specification; no outcome, label-derived, association, or model computation was performed.", "",
             "## Build", "", f"- Rows: {len(rows)} (one per S4 event).", "- Coordinates: GRCh38, A1-adopted source reading (1-based inclusive); output is 1-based inclusive.",
             "- FASTA access: indexed random slices only through the existing `.fai`.", "- Thread environment: OPENBLAS/OMP/MKL/NUMEXPR/VECLIB each pinned to 1.",
             "- MaxEntScan availability check: both `score3.pl` and `score5.pl` must be on PATH; unavailable, so both frozen optional features were dropped.", "",
             "## Availability, missingness, and timing", "", "| feature | available | missing | compute seconds |", "|---|---:|---:|---:|"]
    for feature, available in availability:
        missing = sum(row.get(feature) in (None, "") for row in rows) if available else "NA"
        lines.append(f"| {feature} | {'yes' if available else 'no'} | {missing} | {timings[feature]:.6f} |")
    lines += ["", f"- Total wall time: {time.perf_counter() - total_started:.6f} seconds.", "", "## Sanity examples", "",
              "First three rows in source order; feature values only (no identifiers, coordinates, or outcomes).", "",
              "| " + " | ".join(fields[7:]) + " |", "|" + "---|" * len(fields[7:])]
    for row in rows[:3]:
        lines.append("| " + " | ".join(fmt(row.get(field)) or "NA" for field in fields[7:]) + " |")
    lines += ["", "## Unavailable frozen features", "", "- MaxEntScan 3′ score: unavailable; dropped.", "- MaxEntScan 5′ score: unavailable; dropped.", "- No substitute features were added.", ""]
    REPORT.write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
