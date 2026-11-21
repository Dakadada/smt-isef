#!/usr/bin/env python3
"""Amendment A1: fixed convention and edit-distance reproduction checks only."""

from __future__ import annotations

import csv
import hashlib
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path


HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
sys.path.insert(0, str(REPO / "feng" / "src"))

from feng.rbp.liftover import load_chain_file  # noqa: E402


FASTA = Path("/home/dashii/orcd/scratch/feng/gencode/v50/GRCh38.primary_assembly.genome.fa")
CHAIN = Path("/home/dashii/orcd/scratch/feng/liftover/hg19ToHg38.over.chain.gz")
SEED = 20261121
SAMPLE_N = 100
STRATUM_CAP = 5


def reverse_complement(sequence: str) -> str:
    sequence = sequence.upper().replace("U", "T")
    return sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def substring_edit_distance(query: str, target: str) -> int:
    """Levenshtein distance to the best target substring (indels included)."""
    query, target = query.upper(), target.upper()
    previous = [0] * (len(target) + 1)
    for i, qbase in enumerate(query, 1):
        current = [i]
        for j, tbase in enumerate(target, 1):
            current.append(min(
                previous[j] + 1,
                current[j - 1] + 1,
                previous[j - 1] + (qbase != tbase),
            ))
        previous = current
    return min(previous)


def allocate_strata(sizes: dict[str, int], total: int, cap: int) -> dict[str, int]:
    """Proportional capped allocation by iterative largest remainder."""
    if total > sum(min(size, cap) for size in sizes.values()):
        raise ValueError("sample exceeds capped stratum capacity")
    allocation = {key: 0 for key in sizes}
    remaining = total
    while remaining:
        eligible = {key: size for key, size in sizes.items()
                    if allocation[key] < min(size, cap)}
        weight = sum(eligible.values())
        quotas = {key: remaining * size / weight for key, size in eligible.items()}
        progressed = False
        for key in sorted(eligible):
            add = min(int(quotas[key]), min(sizes[key], cap) - allocation[key])
            if add:
                allocation[key] += add
                remaining -= add
                progressed = True
        if remaining and (not progressed or all(value < 1 for value in quotas.values())):
            order = sorted(eligible, key=lambda key: (-(quotas[key] % 1), key))
            for key in order:
                if remaining == 0:
                    break
                if allocation[key] < min(sizes[key], cap):
                    allocation[key] += 1
                    remaining -= 1
    return allocation


class IndexedFasta:
    def __init__(self, path: Path):
        self.path = path
        self.fai_path = Path(str(path) + ".fai")
        if not path.is_file() or not self.fai_path.is_file():
            raise FileNotFoundError(f"documented indexed FASTA unreadable: {path}")
        self.index: dict[str, tuple[int, int, int, int]] = {}
        with self.fai_path.open(encoding="ascii") as handle:
            for line in handle:
                name, length, offset, line_bases, line_width, *_ = line.rstrip().split("\t")
                self.index[name] = tuple(map(int, (length, offset, line_bases, line_width)))

    def fetch0(self, chrom: str, start: int, end: int) -> str:
        length, offset, line_bases, line_width = self.index[chrom]
        if not 0 <= start < end <= length or end - start > 100_000:
            raise ValueError(f"invalid bounded FASTA slice {chrom}:{start}-{end}")
        first = offset + start // line_bases * line_width + start % line_bases
        last0 = end - 1
        last = offset + last0 // line_bases * line_width + last0 % line_bases
        with self.path.open("rb") as handle:
            handle.seek(first)
            sequence = handle.read(last - first + 1).replace(b"\n", b"").replace(b"\r", b"")
        result = sequence.decode("ascii").upper()
        if len(result) != end - start:
            raise ValueError(f"short FASTA slice {chrom}:{start}-{end}")
        return result


def load_inputs() -> tuple[list[dict[str, str]], dict[str, dict[str, str]]]:
    with (HERE / "s4_events.tsv").open(newline="") as handle:
        events = list(csv.DictReader(handle, delimiter="\t"))
    with (HERE / "s1_comparisons.tsv").open(newline="") as handle:
        comparisons = {row["comparison_id"]: row for row in csv.DictReader(handle, delimiter="\t")}
    if len(events) != 724 or len(comparisons) != 75:
        raise ValueError("unexpected source cardinality")
    return events, comparisons


def lifted_event(row: dict[str, str], chain, reading: str) -> dict[str, object]:
    start, end = int(row["start"]), int(row["end"])
    if reading == "1-based-inclusive":
        start -= 1
    lifts = chain.lift_interval(row["chrom"], start, end)
    if len(lifts) != 1:
        raise ValueError(f"expected unique lift for {row['raw_interval_string']}: {lifts}")
    chrom, lift_start, lift_end, chain_strand = lifts[0]
    strand = row["strand"] if chain_strand == "+" else ({"+": "-", "-": "+"}[row["strand"]])
    return dict(chrom=chrom, start=lift_start, end=lift_end, strand=strand,
                strand_flip=chain_strand == "-")


def motifs(lift: dict[str, object], genome: IndexedFasta) -> tuple[str, str]:
    chrom, start, end, strand = (lift[key] for key in ("chrom", "start", "end", "strand"))
    left = genome.fetch0(str(chrom), int(start) - 2, int(start))
    right = genome.fetch0(str(chrom), int(end), int(end) + 2)
    if strand == "+":
        return left, right
    return reverse_complement(right), reverse_complement(left)


def stratified_sample(rows: list[dict[str, object]], rng: random.Random) -> list[dict[str, object]]:
    groups: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in rows:
        groups[str(row["sbo_id"])].append(row)
    allocation = allocate_strata({key: len(value) for key, value in groups.items()}, SAMPLE_N, STRATUM_CAP)
    sampled: list[dict[str, object]] = []
    for key in sorted(groups):
        sampled.extend(rng.sample(groups[key], allocation[key]))
    rng.shuffle(sampled)
    return sampled


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    genome = IndexedFasta(FASTA)
    chain = load_chain_file(CHAIN)
    events, comparisons = load_inputs()
    convention_rows: list[dict[str, object]] = []
    lifted_by_reading: dict[str, list[dict[str, object]]] = {}
    for reading in ("0-based-half-open", "1-based-inclusive"):
        lifted_rows: list[dict[str, object]] = []
        counts = Counter()
        for source in events:
            lift = lifted_event(source, chain, reading)
            lift["source"] = source
            lifted_rows.append(lift)
            if lift["strand_flip"]:
                counts["strand_flips"] += 1
                continue
            acceptor, donor = motifs(lift, genome)
            counts["eligible"] += 1
            counts["ag"] += acceptor == "AG"
            counts["gt"] += donor == "GT"
            counts["both"] += acceptor == "AG" and donor == "GT"
        lifted_by_reading[reading] = lifted_rows
        convention_rows.append(dict(
            reading=reading, events=len(events), strand_flips=counts["strand_flips"],
            non_flipped=counts["eligible"], AG=counts["ag"], GT=counts["gt"], both=counts["both"],
            both_pct=f"{100 * counts['both'] / counts['eligible']:.3f}",
        ))
    write_tsv(HERE / "a1_convention.tsv", convention_rows,
              ["reading", "events", "strand_flips", "non_flipped", "AG", "GT", "both", "both_pct"])
    rates = {row["reading"]: int(row["both"]) / int(row["non_flipped"]) for row in convention_rows}
    adopted = None
    for reading, other in (("0-based-half-open", "1-based-inclusive"),
                           ("1-based-inclusive", "0-based-half-open")):
        if rates[reading] >= .90 and rates[other] < .50:
            adopted = reading
    if adopted is None:
        write_report(convention_rows, None, [], genome)
        return

    prepared: list[dict[str, object]] = []
    for lift in lifted_by_reading[adopted]:
        source = lift["source"]
        comparison = comparisons[source["comparison_id"]]
        expected = source["exon_body_edit_distance"]
        if not (expected == "background" or expected.isdigit()):
            continue
        prepared.append(dict(**lift, comparison_id=source["comparison_id"],
                             raw_interval_string=source["raw_interval_string"],
                             sbo_id=comparison["sbo_id"], sbo_sequence=comparison["sbo_sequence"],
                             expected=expected))
    numeric = [row for row in prepared if str(row["expected"]).isdigit()]
    background = [row for row in prepared if row["expected"] == "background"]
    rng = random.Random(SEED)
    samples = [("numeric", row) for row in stratified_sample(numeric, rng)]
    samples += [("background", row) for row in stratified_sample(background, rng)]
    result_rows: list[dict[str, object]] = []
    for sample_type, row in samples:
        exon = genome.fetch0(str(row["chrom"]), int(row["start"]), int(row["end"]))
        if row["strand"] == "-":
            exon = reverse_complement(exon)
        query = reverse_complement(str(row["sbo_sequence"]))
        observed_distance = substring_edit_distance(query, exon)
        limit = 4 if len(str(row["sbo_sequence"]).replace("U", "T")) in (16, 17) else 5
        if sample_type == "numeric":
            agreement = observed_distance == int(str(row["expected"]))
        else:
            agreement = observed_distance > limit
        result_rows.append(dict(
            sample_type=sample_type, comparison_id=row["comparison_id"], sbo_id=row["sbo_id"],
            raw_interval_string=row["raw_interval_string"], lifted_interval=f"{row['chrom']}:{row['start']}-{row['end']}:{row['strand']}",
            strand_flip=row["strand_flip"], sbo_length=len(str(row["sbo_sequence"])),
            expected=row["expected"], observed_distance=observed_distance, background_limit=limit,
            agreement=agreement,
        ))
    write_tsv(HERE / "a1_edit_distance.tsv", result_rows,
              ["sample_type", "comparison_id", "sbo_id", "raw_interval_string", "lifted_interval",
               "strand_flip", "sbo_length", "expected", "observed_distance", "background_limit", "agreement"])
    write_report(convention_rows, adopted, result_rows, genome)


def write_report(conventions: list[dict[str, object]], adopted: str | None,
                 edits: list[dict[str, object]], genome: IndexedFasta) -> None:
    fai_sha = hashlib.sha256(genome.fai_path.read_bytes()).hexdigest()
    lines = [
        "# H2 Amendment A1 report", "",
        "## Reference", "",
        f"- FASTA: `{genome.path}`", f"- FASTA size: {genome.path.stat().st_size} bytes",
        f"- FAI SHA-256: `{fai_sha}`", "- Assembly/annotation: GRCh38 / GENCODE v50 (repo-documented J9/J3 reference).",
        "", "## Check 1 — coordinate convention", "",
    ]
    for row in conventions:
        lines.append(f"- {row['reading']}: AG {row['AG']}/{row['non_flipped']} ({100*int(row['AG'])/int(row['non_flipped']):.3f}%); "
                     f"GT {row['GT']}/{row['non_flipped']} ({100*int(row['GT'])/int(row['non_flipped']):.3f}%); "
                     f"both {row['both']}/{row['non_flipped']} ({row['both_pct']}%); strand flips {row['strand_flips']}/{row['events']} (excluded from threshold denominator).")
    if adopted is None:
        lines += ["", "**FAIL:** convention UNKNOWN; neither fixed asymmetric threshold rule selected a reading.",
                  "H2 is unidentified at the placement step. Per Amendment A1, edit-distance reproduction was not run.",
                  "", "## Deviations", "", "None."]
    else:
        other = "1-based-inclusive" if adopted == "0-based-half-open" else "0-based-half-open"
        lines += ["", f"**PASS:** adopted `{adopted}` (both ≥90%); `{other}` is <50%.",
                  "Strand flips were handled by inverting the lifted transcript strand and were excluded only from the convention threshold as specified.",
                  "", "## Check 2 — edit-distance reproduction", "",
                  "Definition fixed before examining agreement: the main-paper Methods define edit distance as Levenshtein distance "
                  "(insertions, deletions, substitutions). SBOs were normalized U→T, reverse-complemented as DNA, and compared by the minimum "
                  "Levenshtein distance over every exon-body substring. Background is distance >4 for 16–17 nt and >5 for ≥18 nt.",
                  f"Sampling used seed {SEED}; separate numeric/background proportional SBO strata, capped at {STRATUM_CAP} per SBO; iterative largest-remainder allocation and within-stratum random sampling."]
        passed = True
        for sample_type in ("numeric", "background"):
            subset = [row for row in edits if row["sample_type"] == sample_type]
            matches = sum(row["agreement"] is True for row in subset)
            rate = matches / len(subset)
            passed &= rate >= .80
            lines.append(f"- {sample_type}: {matches}/{len(subset)} exact agreements ({100*rate:.1f}%): {'PASS' if rate >= .80 else 'FAIL'} against fixed ≥80% threshold.")
        lines += ["", f"**Overall: {'PASS' if passed else 'FAIL'}**. " +
                  ("Both Amendment A1 checks passed." if passed else "H2 is unidentified at the placement step; stop."),
                  "", "## Deviations", "", "None."]
    (HERE / "A1_REPORT.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
