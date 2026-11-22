#!/usr/bin/env python3
"""Bounded aggregation of existing Item-3 variant and alignment artifacts."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import tempfile
from collections import defaultdict
from pathlib import Path


ASO_ORDER = ("F18", "F14", "F10")
VARIANT_REQUIRED_COLUMNS = {
    "aso_id", "variant_id", "mismatch_count", "intarna_no_duplex",
    "delta_dg_vs_on_target_kcal_mol", "viable_10x",
}
SWEEP_REQUIRED_COLUMNS = {
    "aso_id", "threshold_fold", "exact_alignment_count",
    "energy_filtered_distinct_genes", "raw_bowtie1_v3_distinct_genes",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def median(values: list[float]) -> float | None:
    if not values:
        return None
    ordered = sorted(values)
    mid = len(ordered) // 2
    if len(ordered) % 2:
        return ordered[mid]
    return (ordered[mid - 1] + ordered[mid]) / 2


def require_columns(fieldnames: list[str] | None, required: set[str], path: Path) -> None:
    missing = required - set(fieldnames or [])
    if missing:
        raise ValueError(f"{path}: missing required columns: {sorted(missing)}")


def expected_mismatch_count(aso: str, mismatch: int) -> int:
    return math.comb(int(aso[1:]), mismatch) * 3 ** mismatch


def read_variants(path: Path) -> tuple[dict[tuple[str, int], dict], dict[str, dict]]:
    grouped: dict[tuple[str, int], dict] = defaultdict(
        lambda: {"n": 0, "no_duplex": 0, "ddg": [], "v10": 0}
    )
    totals: dict[str, dict] = defaultdict(lambda: {"n": 0, "v10": 0})
    seen_variant_ids: set[str] = set()
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        require_columns(reader.fieldnames, VARIANT_REQUIRED_COLUMNS, path)
        for row in reader:
            aso = row["aso_id"]
            if aso not in ASO_ORDER:
                continue
            variant_id = row["variant_id"]
            if variant_id in seen_variant_ids:
                raise ValueError(f"{path}: duplicate variant_id: {variant_id}")
            seen_variant_ids.add(variant_id)
            mismatch = int(row["mismatch_count"])
            if mismatch not in range(4):
                raise ValueError(f"{path}: mismatch_count outside 0-3: {mismatch}")
            bucket = grouped[(aso, mismatch)]
            bucket["n"] += 1
            totals[aso]["n"] += 1
            no_duplex = row["intarna_no_duplex"].lower() == "true"
            bucket["no_duplex"] += int(no_duplex)
            if row["delta_dg_vs_on_target_kcal_mol"]:
                bucket["ddg"].append(float(row["delta_dg_vs_on_target_kcal_mol"]))
            viable = row["viable_10x"].lower() == "true"
            bucket["v10"] += int(viable)
            totals[aso]["v10"] += int(viable)
    for aso in ASO_ORDER:
        for mismatch in range(4):
            observed = grouped[(aso, mismatch)]["n"]
            expected = expected_mismatch_count(aso, mismatch)
            if observed != expected:
                raise ValueError(
                    f"{path}: {aso} mismatch {mismatch} count {observed}, expected {expected}"
                )
    return grouped, totals


def read_sweep(path: Path) -> dict[tuple[str, int], dict]:
    rows = {}
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        require_columns(reader.fieldnames, SWEEP_REQUIRED_COLUMNS, path)
        for row in reader:
            aso = row["aso_id"]
            fold = int(row["threshold_fold"])
            if aso not in ASO_ORDER:
                continue
            key = (aso, fold)
            if key in rows:
                raise ValueError(f"{path}: duplicate (ASO, threshold): {key}")
            rows[key] = row
    return rows


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(repo: Path, out_dir: Path) -> None:
    variants_path = repo / "conference/artifacts/item3_energy_variant_scores.tsv"
    sweep_path = repo / "conference/artifacts/item3_energy_filtered_sweep.tsv"
    grouped, totals = read_variants(variants_path)
    sweep = read_sweep(sweep_path)

    required_sweep_keys = {(aso, fold) for aso in ASO_ORDER for fold in (1, 10)}
    missing_sweep_keys = required_sweep_keys - set(sweep)
    if missing_sweep_keys:
        raise ValueError(f"{sweep_path}: missing required (ASO, threshold) rows: {sorted(missing_sweep_keys)}")

    mismatch_rows = []
    for aso in ASO_ORDER:
        for mismatch in range(4):
            bucket = grouped[(aso, mismatch)]
            mismatch_rows.append({
                "state": "[candidate]",
                "aso_id": aso,
                "length_nt": int(aso[1:]),
                "mismatch_count": mismatch,
                "enumerated_variant_count": bucket["n"],
                "no_duplex_count": bucket["no_duplex"],
                "numeric_ddg_count": len(bucket["ddg"]),
                "median_ddg_vs_on_target_kcal_mol": "" if not bucket["ddg"] else f"{median(bucket['ddg']):.6f}",
                "viable_10x_variant_count": bucket["v10"],
                "viable_10x_variant_fraction": f"{bucket['v10'] / bucket['n']:.12g}",
            })

    tradeoff_rows = []
    for aso in ASO_ORDER:
        one = sweep[(aso, 1)]
        ten = sweep[(aso, 10)]
        tradeoff_rows.append({
            "state": "[candidate]",
            "aso_id": aso,
            "length_nt": int(aso[1:]),
            "variants_hamming_le_3": totals[aso]["n"],
            "viable_10x_variant_count": totals[aso]["v10"],
            "viable_10x_variant_fraction": f"{totals[aso]['v10'] / totals[aso]['n']:.12g}",
            "one_x_energy_filtered_exact_alignments": one["exact_alignment_count"],
            "one_x_energy_filtered_genes": one["energy_filtered_distinct_genes"],
            "ten_x_energy_filtered_exact_alignments": ten["exact_alignment_count"],
            "ten_x_energy_filtered_genes": ten["energy_filtered_distinct_genes"],
            "raw_bowtie_v3_genes": ten["raw_bowtie1_v3_distinct_genes"],
        })

    out_dir.mkdir(parents=True, exist_ok=True)
    mismatch_output = out_dir / "mismatch_energy_summary.tsv"
    tradeoff_output = out_dir / "tradeoff_summary.tsv"
    write_tsv(mismatch_output, list(mismatch_rows[0]), mismatch_rows)
    write_tsv(tradeoff_output, list(tradeoff_rows[0]), tradeoff_rows)
    script_path = Path(__file__).resolve()
    provenance = {
        "state": "[candidate]",
        "analysis": "bounded descriptive aggregation; no genome scan and no new energy scoring",
        "generation_worktree_state": "audit script and generated outputs were untracked at generation time",
        "generated_artifacts": {
            str(script_path.relative_to(repo)): sha256(script_path),
            str(mismatch_output.relative_to(repo)): sha256(mismatch_output),
            str(tradeoff_output.relative_to(repo)): sha256(tradeoff_output),
        },
        "inputs": {
            str(variants_path.relative_to(repo)): sha256(variants_path),
            str(sweep_path.relative_to(repo)): sha256(sweep_path),
        },
        "parameters": {
            "asos": list(ASO_ORDER),
            "mismatch_counts": [0, 1, 2, 3],
            "primary_energy_filter_fold": 10,
            "comparison_energy_filter_fold": 1,
            "seed": None,
        },
        "limitations": [
            "IntaRNA unmodified-RNA proxy is not a calibrated 2-MOE binding model.",
            "The 1x set can include non-identical variants with energy no weaker than on-target; it is not always a pure exact-sequence count.",
            "Gene spans include introns and are predictions, not observed off-target effects.",
        ],
    }
    (out_dir / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")


def self_test() -> None:
    assert median([3.0, 1.0, 2.0]) == 2.0
    assert median([4.0, 1.0, 3.0, 2.0]) == 2.5
    assert median([]) is None
    assert [expected_mismatch_count("F10", mismatch) for mismatch in range(4)] == [1, 30, 405, 3240]

    variant_fields = [
        "aso_id", "variant_id", "mismatch_count", "intarna_no_duplex",
        "delta_dg_vs_on_target_kcal_mol", "viable_10x",
    ]
    sweep_fields = [
        "aso_id", "threshold_fold", "exact_alignment_count",
        "energy_filtered_distinct_genes", "raw_bowtie1_v3_distinct_genes",
    ]
    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)
        variants = tmp_dir / "variants.tsv"
        write_tsv(variants, variant_fields, [
            {"aso_id": "F18", "variant_id": "duplicate", "mismatch_count": 0,
             "intarna_no_duplex": "False", "delta_dg_vs_on_target_kcal_mol": "0",
             "viable_10x": "True"},
            {"aso_id": "F18", "variant_id": "duplicate", "mismatch_count": 1,
             "intarna_no_duplex": "False", "delta_dg_vs_on_target_kcal_mol": "1",
             "viable_10x": "False"},
        ])
        try:
            read_variants(variants)
        except ValueError as exc:
            assert "duplicate variant_id" in str(exc)
        else:
            raise AssertionError("duplicate variant_id was accepted")

        bad_range = dict(
            aso_id="F18", variant_id="bad-range", mismatch_count=4,
            intarna_no_duplex="False", delta_dg_vs_on_target_kcal_mol="1",
            viable_10x="False",
        )
        write_tsv(variants, variant_fields, [bad_range])
        try:
            read_variants(variants)
        except ValueError as exc:
            assert "outside 0-3" in str(exc)
        else:
            raise AssertionError("out-of-range mismatch_count was accepted")

        try:
            require_columns(["aso_id"], VARIANT_REQUIRED_COLUMNS, variants)
        except ValueError as exc:
            assert "missing required columns" in str(exc)
        else:
            raise AssertionError("missing required columns were accepted")

        sweep = tmp_dir / "sweep.tsv"
        duplicate_sweep_row = {
            "aso_id": "F18", "threshold_fold": 1, "exact_alignment_count": 2,
            "energy_filtered_distinct_genes": 2, "raw_bowtie1_v3_distinct_genes": 1518,
        }
        write_tsv(sweep, sweep_fields, [duplicate_sweep_row, duplicate_sweep_row])
        try:
            read_sweep(sweep)
        except ValueError as exc:
            assert "duplicate (ASO, threshold)" in str(exc)
        else:
            raise AssertionError("duplicate (ASO, threshold) row was accepted")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        self_test()
        return
    repo = Path(__file__).resolve().parents[4]
    run(repo, Path(__file__).resolve().parent)


if __name__ == "__main__":
    main()
