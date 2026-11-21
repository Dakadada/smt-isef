#!/usr/bin/env python3
"""Bounded H2 feasibility checks: input QC and two coordinate-aware liftover audits."""

from __future__ import annotations

import csv
from collections import Counter
from pathlib import Path

from feng.rbp.liftover import load_chain_file


HERE = Path(__file__).resolve().parent
CHAIN = Path("/home/dashii/orcd/scratch/feng/liftover/hg19ToHg38.over.chain.gz")


def audit(rows: list[dict[str, str]], chain, convention: str) -> Counter:
    counts: Counter = Counter(input=len(rows))
    for row in rows:
        start, end = int(row["start"]), int(row["end"])
        if convention == "1-based-inclusive":
            start -= 1
        lifts = chain.lift_interval(row["chrom"], start, end)
        if not lifts:
            counts["unmapped"] += 1
        elif len(lifts) > 1:
            counts["multimapped"] += 1
        else:
            counts["mapped_unique"] += 1
            counts["strand_flips"] += lifts[0][3] == "-"
    return counts


def main() -> None:
    with (HERE / "s4_events.tsv").open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    with (HERE / "s1_comparisons.tsv").open(newline="") as handle:
        comparisons = {row["comparison_id"]: row for row in csv.DictReader(handle, delimiter="\t")}
    if len(rows) != 724 or len(comparisons) != 75:
        raise ValueError("unexpected input cardinality")
    if len({row["sbo_id"] for row in comparisons.values()}) != 63:
        raise ValueError("unexpected SBO cardinality")

    length_background = Counter()
    for row in rows:
        length = len(comparisons[row["comparison_id"]]["sbo_sequence"])
        key = "16-17nt(limit=4)" if length in (16, 17) else ">=18nt(limit=5)"
        length_background[(key, row["exon_body_edit_distance"] == "background")] += 1

    chain = load_chain_file(CHAIN)
    print(f"inputs events={len(rows)} comparisons={len(comparisons)} sbos={len(set(r['sbo_id'] for r in comparisons.values()))}")
    print(f"chain sha256={chain.sha256} chains={chain.n_chains}")
    for (group, background), count in sorted(length_background.items()):
        print(f"exon_body {group} background={background} n={count}")
    for convention in ("0-based-half-open", "1-based-inclusive"):
        counts = audit(rows, chain, convention)
        print(convention, " ".join(f"{key}={counts[key]}" for key in
              ("input", "mapped_unique", "unmapped", "multimapped", "strand_flips")))


if __name__ == "__main__":
    main()
