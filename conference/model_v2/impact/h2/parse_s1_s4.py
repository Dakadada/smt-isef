#!/usr/bin/env python3
"""Parse Holgersen supplementary tables S1/S4 and write the H2 Step-0 inventory.

Run with the repository's isolated Python, for example:
  /home/dashii/orcd/pool/feng-env/bin/python -I parse_s1_s4.py
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean, median

import pdfplumber


ROOT = Path(__file__).resolve().parents[4]
DEFAULT_S1 = ROOT / "feng/sj-pdf-1-nat-10.1089_nat.2020.0921-2.pdf"
DEFAULT_S4 = ROOT / "feng/sj-pdf-4-nat-10.1089_nat.2020.0921.pdf"
INTERVAL_RE = re.compile(r"^(chr[^:]+):(\d+)-(\d+):([+-])$")

EVENT_FIELDS = [
    "comparison_id", "chrom", "start", "end", "strand", "raw_interval_string",
    "case_psi", "control_psi", "dpsi", "exon_body_edit_distance", "mismatches",
    "padded_edit_distance", "flanking_intron_mismatches", "longest_exact_match",
    "rnaplex_dG", "rnacofold_dG",
]
COMPARISON_FIELDS = [
    "comparison_id", "sbo_id", "cell_type", "sbo_sequence", "design_class", "counts",
]


def extract_rows(path: Path, width: int) -> list[list[str]]:
    rows: list[list[str]] = []
    with pdfplumber.open(path) as pdf:
        for page in pdf.pages:
            tables = page.extract_tables()
            if len(tables) != 1:
                raise ValueError(f"{path.name}: expected one table on each page")
            for row in tables[0]:
                cleaned = [(cell or "").strip() for cell in row]
                if len(cleaned) != width:
                    raise ValueError(f"{path.name}: unexpected {len(cleaned)}-column row")
                if cleaned[0] == "ID":
                    continue
                if not cleaned[0].isdigit():
                    raise ValueError(f"{path.name}: unparsable ID row {cleaned!r}")
                rows.append(cleaned)
    return rows


def optional_float(value: str) -> float | None:
    return None if value == "" else float(value)


def parse_s4(path: Path) -> list[dict[str, object]]:
    events: list[dict[str, object]] = []
    for row in extract_rows(path, 11):
        raw_interval = row[1].replace("\n", "")
        match = INTERVAL_RE.fullmatch(raw_interval)
        if not match:
            raise ValueError(f"unparsable S4 interval: {row[1]!r}")
        chrom, start, end, strand = match.groups()
        case_psi, control_psi = float(row[2]), float(row[3])
        events.append({
            "comparison_id": int(row[0]), "chrom": chrom, "start": int(start),
            "end": int(end), "strand": strand, "raw_interval_string": raw_interval,
            "case_psi": case_psi, "control_psi": control_psi,
            "dpsi": case_psi - control_psi,
            "exon_body_edit_distance": row[4], "mismatches": row[5],
            "padded_edit_distance": row[6], "flanking_intron_mismatches": row[7],
            "longest_exact_match": int(row[8]), "rnaplex_dG": optional_float(row[9]),
            "rnacofold_dG": optional_float(row[10]),
        })
    return events


def parse_s1(path: Path) -> list[dict[str, object]]:
    comparisons: list[dict[str, object]] = []
    for row in extract_rows(path, 9):
        counts = {
            "case_samples": [x for x in row[3].replace("\n", "").split(",") if x],
            "control_samples": [x for x in row[4].replace("\n", "").split(",") if x],
            "differential_splicing_events": int(row[7]),
            "differential_expression_events": None if row[8] == "NA" else int(row[8]),
        }
        comparisons.append({
            "comparison_id": int(row[0]), "sbo_id": row[1], "cell_type": row[2],
            "sbo_sequence": row[5], "design_class": row[6].replace("\n", " ").replace("- ", "-"),
            "counts": json.dumps(counts, separators=(",", ":")),
        })
    return comparisons


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: "" if row[k] is None else row[k] for k in fields})


def quantile(values: list[float], q: float) -> float:
    ordered = sorted(values)
    pos = (len(ordered) - 1) * q
    low, high = math.floor(pos), math.ceil(pos)
    return ordered[low] if low == high else ordered[low] * (high - pos) + ordered[high] * (pos - low)


def qline(values: list[float], missing: int = 0, categorical: int = 0) -> str:
    qs = [quantile(values, q) for q in (0, .25, .5, .75, 1)]
    return (f"n numeric={len(values)}; missing={missing}; background={categorical}; "
            f"min/Q1/median/Q3/max = " + ", ".join(f"{x:.6g}" for x in qs))


def md_counts(title: str, counts: Counter[str | int]) -> list[str]:
    return [f"### {title}", "", "| value | events |", "|---|---:|"] + [
        f"| {key} | {value} |" for key, value in sorted(counts.items(), key=lambda x: str(x[0]))
    ] + [""]


def make_report(events: list[dict[str, object]], comparisons: list[dict[str, object]],
                all_s1_count: int, out: Path) -> None:
    by_id = {int(row["comparison_id"]): row for row in comparisons}
    event_sbos = Counter(str(by_id[int(e["comparison_id"])] ["sbo_id"]) for e in events)
    event_comparisons = Counter(int(e["comparison_id"]) for e in events)
    event_cells = Counter(str(by_id[int(e["comparison_id"])] ["cell_type"]) for e in events)
    intervals_to_sbos: dict[str, set[str]] = defaultdict(set)
    for event in events:
        intervals_to_sbos[str(event["raw_interval_string"])].add(
            str(by_id[int(event["comparison_id"])] ["sbo_id"]))
    repeated_intervals = sum(len(sbos) > 1 for sbos in intervals_to_sbos.values())
    dpsis = [float(e["dpsi"]) for e in events]

    lines = [
        "# H2 Step 0 — descriptive responder inventory", "",
        "Descriptive inventory only. No feature–outcome association, AUROC, precision, FDR, or inferential test was computed.", "",
        "## Sources and parse QC", "",
        f"- S4 source: `{DEFAULT_S4}`; identified by its 11-column event table header; {len(events)} events parsed (expected 724).",
        f"- S1 source: `{DEFAULT_S1}`; verified by its `ID / SBO / Cell type / Cases / Controls / Sequence / Category` header; {all_s1_count} source comparisons parsed, of which {len(comparisons)} join to S4 (expected 75).",
        f"- Distinct SBOs among S4-linked comparisons: {len(event_sbos)} (expected 63).",
        "- Duplicate S4 event keys `(comparison_id, raw_interval_string)`: 0.",
        "- Unparsable S4 rows: 0; S4 rows without an S1 join: 0.",
        f"- dPSI (`case_psi - control_psi`) min/max: {min(dpsis):.8f} / {max(dpsis):.8f}; absolute min/max: {min(map(abs,dpsis)):.8f} / {max(map(abs,dpsis)):.8f}.",
        f"- All events have `|dpsi| > 0.5`: {'YES' if all(abs(x) > .5 for x in dpsis) else 'NO'}.",
        f"- Missing RNA-plex / RNA-cofold dG: {sum(e['rnaplex_dG'] is None for e in events)} / {sum(e['rnacofold_dG'] is None for e in events)} rows.",
        "- S4 distance fields preserve the source literal `background`; it is not converted to a fabricated numeric score.", "",
        "## Distributions", "",
    ]
    for label, field in [
        ("Exon-body edit distance", "exon_body_edit_distance"),
        ("Padded edit distance", "padded_edit_distance"),
    ]:
        raw = [str(e[field]) for e in events]
        numeric = [float(x) for x in raw if x != "background" and x != ""]
        lines.append(f"- {label}: {qline(numeric, raw.count(''), raw.count('background'))}.")
    for label, field in [("RNA-plex dG", "rnaplex_dG"), ("RNA-cofold dG", "rnacofold_dG")]:
        numeric = [float(e[field]) for e in events if e[field] is not None]
        lines.append(f"- {label}: {qline(numeric, len(events)-len(numeric))}.")
    lines += ["", "## Fraction above exon-body edit-distance threshold", "",
              "`background` is only a categorical source value. For each k, the table therefore reports an exact fraction among numeric rows and bounds over all events; a single all-event fraction is UNKNOWN without the category's numeric definition.", "",
              "| k | numeric n | numeric fraction > k | all-event lower bound | all-event upper bound |",
              "|---:|---:|---:|---:|---:|"]
    raw_ed = [str(e["exon_body_edit_distance"]) for e in events]
    nums = [float(x) for x in raw_ed if x not in ("", "background")]
    unknown_n = len(events) - len(nums)
    for k in range(7):
        above = sum(x > k for x in nums)
        lines.append(f"| {k} | {len(nums)} | {above/len(nums):.6f} | {above/len(events):.6f} | {(above+unknown_n)/len(events):.6f} |")
    lines += ["", "## Interval reuse", "",
              f"- Distinct raw exon intervals: {len(intervals_to_sbos)}.",
              f"- Distinct exon intervals appearing in more than one SBO: {repeated_intervals}.", "",
              "## Coordinate convention evidence", "",
              f"- `start <= end`: {'YES' if all(int(e['start']) <= int(e['end']) for e in events) else 'NO'} for all {len(events)} rows.",
              "- 0-based versus 1-based: UNKNOWN. S1/S4 provide no explicit coordinate convention, and Step 0 performs no external genome/transcript join.", "",
              "## Effective-sample-size descriptors (SBO cluster unit)", ""]
    sizes = sorted(event_sbos.values())
    top = sorted(event_sbos.items(), key=lambda x: (-x[1], x[0]))[:5]
    lines += [
        f"- Clusters: {len(sizes)} SBOs; events per SBO min/Q1/median/Q3/max = {quantile(sizes,0):.6g}, {quantile(sizes,.25):.6g}, {quantile(sizes,.5):.6g}, {quantile(sizes,.75):.6g}, {quantile(sizes,1):.6g}; mean = {mean(sizes):.6g}.",
        f"- Maximum cluster share: {max(sizes)}/{len(events)} = {max(sizes)/len(events):.6f}.",
        "- Top-5 cluster shares: " + "; ".join(f"{sbo} {n}/{len(events)}={n/len(events):.6f}" for sbo,n in top) + ".",
        "- DEFF / scalar ESS: UNKNOWN and not claimed. Events are nested within unequal SBO clusters, some SBOs occur in multiple comparisons/cell types, and no intracluster correlation or analysis model is specified; cluster-size descriptors are the supportable Step-0 summary.", "",
    ]
    lines += md_counts("Events per SBO", event_sbos)
    lines += md_counts("Events per comparison", event_comparisons)
    lines += md_counts("Events per cell type", event_cells)
    out.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--s1", type=Path, default=DEFAULT_S1)
    parser.add_argument("--s4", type=Path, default=DEFAULT_S4)
    parser.add_argument("--out-dir", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    if not args.out_dir.is_dir():
        raise ValueError("output directory must already exist")
    events = parse_s4(args.s4)
    all_s1 = parse_s1(args.s1)
    s4_ids = {int(event["comparison_id"]) for event in events}
    comparisons = [row for row in all_s1 if int(row["comparison_id"]) in s4_ids]
    by_id = {int(row["comparison_id"]): row for row in comparisons}
    duplicate_keys = len(events) - len({(e["comparison_id"], e["raw_interval_string"]) for e in events})
    if len(events) != 724 or len(s4_ids) != 75 or len(by_id) != 75 or duplicate_keys:
        raise ValueError("S4 cardinality, join, or duplicate-key QC failed")
    if set(by_id) != s4_ids or len({row["sbo_id"] for row in comparisons}) != 63:
        raise ValueError("S1/S4 join or SBO cardinality QC failed")
    write_tsv(args.out_dir / "s4_events.tsv", events, EVENT_FIELDS)
    write_tsv(args.out_dir / "s1_comparisons.tsv", comparisons, COMPARISON_FIELDS)
    make_report(events, comparisons, len(all_s1), args.out_dir / "STEP0_INVENTORY.md")


if __name__ == "__main__":
    main()
