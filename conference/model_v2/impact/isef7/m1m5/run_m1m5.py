#!/usr/bin/env python3
"""Bounded M1/M5 RNA:RNA proxy analysis; no genome or sealed-data access."""
from __future__ import annotations

import csv
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys

import numpy as np
import RNA

ROOT = Path(__file__).resolve().parents[5]
OUT = Path(__file__).resolve().parent
RNA_DUPLEX = Path("/home/dashii/orcd/pool/feng-env/bin/RNAduplex")
PYTHON = Path("/home/dashii/orcd/pool/feng-env/bin/python")
SOURCE = ROOT / "conference/aso_pipeline/sequences.py"
TRANS_SOURCE = ROOT / "conference/model_v2/trans_intervention.py"
ITEM1_README = ROOT / "conference/artifacts/item1_README.md"
ITEM1_PROV = ROOT / "conference/artifacts/item1_provenance.json"
ITEM1_RAW = ROOT / "conference/artifacts/item1_dg_raw.tsv"
SCRIPT = Path(__file__).resolve()
INPUTS = (SOURCE, TRANS_SOURCE, ITEM1_README, ITEM1_PROV, ITEM1_RAW)
OUTPUT_NAMES = (
    "sequence_verification.tsv", "sensitivity_grid.tsv", "mismatch_variants.tsv",
    "position_summary.tsv", "model_summary.tsv", "designed_mutant_ensemble_proxy.tsv",
    "results.json", "provenance.json", "SHA256SUMS",
)

ASOS = {
    "F18": "UCACUUUCAUAAUGCUGG",
    "F14": "UUUCAUAAUGCUGG",
    "F10": "AUAAUGCUGG",
}
TARGETS = {
    "F18": "CCAGCAUUAUGAAAGUGA",
    "F14": "CCAGCAUUAUGAAA",
    "F10": "CCAGCAUUAU",
}
PROMPT_ISS_N1 = "CCAGCAUUAUGAAAG"
TEMPS = (32.0, 37.0, 42.0)
NA_MOLAR = (0.050, 0.150, 0.300)
MG_MILLIMOLAR = (0.0, 1.5)
PRIMARY_TEMP = 37.0
REFERENCE_SALT = 1.021
BOOT_SEED = 20261121
BOOT_N = 10_000
R_KCAL = 0.00198720425864083
CYCLIC = {"A": "C", "C": "G", "G": "U", "U": "A"}
RNA_COMP = str.maketrans("ACGU", "UGCA")
DG_RE = re.compile(r"\(\s*(-?\d+(?:\.\d+)?)\s*\)\s*$")
RANGE_RE = re.compile(r"(\d+),(\d+)\s*:\s*(\d+),(\d+)")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def reverse_complement(seq: str) -> str:
    return seq.translate(RNA_COMP)[::-1]


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run_duplex(aso: str, target: str, temp: float, salt: float) -> tuple[float, str]:
    proc = subprocess.run(
        [str(RNA_DUPLEX), "-T", str(temp), f"--salt={salt}"],
        input=f"{aso}\n{target}\n", text=True, capture_output=True, timeout=20, check=True,
    )
    line = proc.stdout.strip().splitlines()[-1]
    match = DG_RE.search(line)
    if not match:
        raise RuntimeError(f"could not parse RNAduplex output: {line!r}")
    return float(match.group(1)), line


def fixed_register_structure(aso: str, target: str,
                             edited_positions: tuple[int, ...]) -> tuple[str, tuple[str, ...]]:
    """Return the intended register with explicit edit geometry.

    Non-G:U terminal edits leave two external terminal bases unpaired; only
    non-G:U internal edits create symmetric 1x1 internal loops.
    """
    if len(aso) != len(target):
        raise ValueError("fixed-register evaluator requires equal strand lengths")
    aso_structure = list("(" * len(aso))
    target_structure = list(")" * len(target))
    modes = []
    for target_pos in edited_positions:
        aso_index = len(aso) - target_pos
        target_index = target_pos - 1
        if {aso[aso_index], target[target_index]} == {"G", "U"}:
            modes.append("GU_paired")
        else:
            aso_structure[aso_index] = "."
            target_structure[target_index] = "."
            modes.append("terminal_unpaired" if target_pos in (1, len(target)) else "internal_1x1")
    return "".join(aso_structure + target_structure), tuple(modes)


def eval_fixed_register(aso: str, target: str,
                        edited_positions: tuple[int, ...]) -> tuple[float, str, tuple[str, ...]]:
    structure, modes = fixed_register_structure(aso, target, edited_positions)
    md = RNA.md()
    md.temperature = PRIMARY_TEMP
    md.salt = REFERENCE_SALT
    fc = RNA.fold_compound(f"{aso}&{target}", md)
    energy = float(fc.eval_structure(structure))
    if not math.isfinite(energy) or energy >= 100_000:
        raise RuntimeError(f"invalid fixed-register structure: {structure} energy={energy}")
    return energy, structure, modes


def parse_registry(path: Path) -> dict[str, str]:
    text = path.read_text()
    found = {}
    for aso_id in ASOS:
        match = re.search(rf'"{aso_id}"\s*:\s*ASO\("{aso_id}",\s*"([ACGTU]+)"', text)
        if not match:
            raise RuntimeError(f"missing {aso_id} in {path}")
        found[aso_id] = match.group(1).replace("T", "U")
    return found


def sequence_rows() -> list[dict]:
    pipeline = parse_registry(SOURCE)
    intervention = parse_registry(TRANS_SOURCE)
    with ITEM1_RAW.open() as handle:
        item1 = {r["aso_id"]: r for r in csv.DictReader(handle, delimiter="\t") if r["aso_id"] in ASOS}
    rows = []
    for aso_id, aso in ASOS.items():
        target = TARGETS[aso_id]
        source = pipeline[aso_id]
        trans = intervention[aso_id]
        item = item1[aso_id]
        rows.append({
            "aso_id": aso_id, "length_nt": len(aso), "aso_rna_5to3": aso,
            "source_record_rna_5to3": source, "source_match": source == aso,
            "trans_intervention_rna_5to3": trans, "trans_intervention_match": trans == aso,
            "item1_aso_rna_5to3": item["aso_rna_5to3"], "item1_aso_match": item["aso_rna_5to3"] == aso,
            "target_rna_5to3": target, "reverse_complement_match": reverse_complement(aso) == target,
            "target_register_intron7": "+10..+" + str(9 + len(target)),
            "item1_target_rna_5to3": item["target_rna_5to3"],
            "item1_target_match": item["target_rna_5to3"] == target,
            "item1_context_start_1based": item["target_start_1based"],
            "item1_context_end_1based": item["target_end_1based"],
            "item1_register_match": item["target_start_1based"] == "10" and item["target_end_1based"] == str(9+len(target)),
            "prompt_iss_n1_15nt": PROMPT_ISS_N1,
            "prompt_motif_relation": (
                "exact" if target == PROMPT_ISS_N1 else
                "prompt_prefix" if PROMPT_ISS_N1.startswith(target) else
                "target_extends_prompt" if target.startswith(PROMPT_ISS_N1) else "different"
            ),
        })
    assert all(r["source_match"] and r["trans_intervention_match"] and r["item1_aso_match"]
               and r["reverse_complement_match"] and r["item1_target_match"]
               and r["item1_register_match"] for r in rows)
    return rows


def sensitivity_rows() -> list[dict]:
    rows = []
    for aso_id in ASOS:
        for temp in TEMPS:
            for na in NA_MOLAR:
                dg, raw = run_duplex(ASOS[aso_id], TARGETS[aso_id], temp, na)
                rows.append({"aso_id": aso_id, "temperature_c": temp, "na_mM": na*1000,
                             "requested_mg_mM": "UNSPECIFIED", "status": "OK_MG_UNMODELED",
                             "dg_kcal_mol": f"{dg:.6f}", "structure_raw": raw,
                             "note": "T/Na computation only; RNAduplex has no Mg2+ parameter"})
                for mg in MG_MILLIMOLAR:
                    rows.append({"aso_id": aso_id, "temperature_c": temp, "na_mM": na*1000,
                                 "requested_mg_mM": mg, "status": "NOT_SUPPORTED",
                                 "dg_kcal_mol": "", "structure_raw": "",
                                 "note": "requested Mg2+ value cannot be passed to RNAduplex 2.7.2"})
    return rows


def aligned_pair(aso: str, target: str, target_pos_1b: int) -> tuple[str, str, int]:
    aso_pos = len(aso) - target_pos_1b + 1
    return aso[aso_pos - 1], target[target_pos_1b - 1], aso_pos


def selected_geometry(raw: str, target_length: int, edited_positions: tuple[int, ...]) -> dict:
    match = RANGE_RE.search(raw)
    if not match:
        raise RuntimeError(f"missing RNAduplex ranges: {raw!r}")
    a1, a2, t1, t2 = map(int, match.groups())
    structure = raw.split()[0]
    aso_struct, target_struct = structure.split("&")
    lo, hi = min(t1, t2), max(t1, t2)
    paired = 0
    for pos in edited_positions:
        if lo <= pos <= hi:
            local = pos - lo
            if local < len(target_struct) and target_struct[local] != ".":
                paired += 1
    return {"selected_aso_start_1b": min(a1, a2), "selected_aso_end_1b": max(a1, a2),
            "selected_target_start_1b": lo, "selected_target_end_1b": hi,
            "selected_target_full_length": lo == 1 and hi == target_length,
            "edited_positions_paired_count": paired,
            "all_edited_positions_paired": paired == len(edited_positions)}


def variant_rows() -> tuple[list[dict], dict[str, float], dict[str, float]]:
    rows, on_dg, fixed_on_dg = [], {}, {}
    for aso_id, aso in ASOS.items():
        target = TARGETS[aso_id]
        perfect, _ = run_duplex(aso, target, PRIMARY_TEMP, REFERENCE_SALT)
        fixed_perfect, fixed_perfect_structure, _ = eval_fixed_register(aso, target, ())
        on_dg[aso_id] = perfect
        fixed_on_dg[aso_id] = fixed_perfect
        specs = []
        for pos in range(1, len(target) + 1):
            for alt in "ACGU":
                if alt != target[pos - 1]:
                    specs.append(("single_all3", (pos,), (alt,)))
        for p1 in range(1, len(target)):
            for p2 in range(p1 + 1, len(target) + 1):
                specs.append(("double_cyclic", (p1, p2), (CYCLIC[target[p1-1]], CYCLIC[target[p2-1]])))
        for scheme, positions, alts in specs:
            chars = list(target)
            identities, aso_positions, gu_flags = [], [], []
            for pos, alt in zip(positions, alts):
                ref = chars[pos - 1]
                chars[pos - 1] = alt
                aso_base, _, aso_pos = aligned_pair(aso, "".join(chars), pos)
                gu = {aso_base, alt} == {"G", "U"}
                identities.append(f"{ref}>{alt}")
                aso_positions.append(aso_pos)
                gu_flags.append(gu)
            variant = "".join(chars)
            dg, raw = run_duplex(aso, variant, PRIMARY_TEMP, REFERENCE_SALT)
            geometry = selected_geometry(raw, len(target), positions)
            fixed_dg, fixed_structure, fixed_modes = eval_fixed_register(aso, variant, positions)
            center = (len(aso) + 1) / 2
            position_classes = tuple(
                "terminal" if pos in (1, len(target)) else "internal" for pos in positions)
            rows.append({
                "aso_id": aso_id, "length_nt": len(aso), "scheme": scheme,
                "mismatch_count": len(positions), "target_rna_5to3": variant,
                "target_positions_5to3_1b": ",".join(map(str, positions)),
                "aso_positions_5to3_1b": ",".join(map(str, aso_positions)),
                "aso_distance_from_5prime_norm": ",".join(f"{(p-1)/(len(aso)-1):.6f}" for p in aso_positions),
                "aso_distance_from_3prime_norm": ",".join(f"{(len(aso)-p)/(len(aso)-1):.6f}" for p in aso_positions),
                "aso_distance_from_center_norm": ",".join(f"{abs(p-center)/((len(aso)-1)/2):.6f}" for p in aso_positions),
                "substitution_identity": ",".join(identities),
                "edit_position_class": ",".join(position_classes),
                "all_edits_internal": all(c == "internal" for c in position_classes),
                "gu_wobble_any": any(gu_flags), "gu_wobble_by_mismatch": ",".join(map(str, gu_flags)),
                "perfect_dg_kcal_mol": f"{perfect:.6f}",
                "rnaduplex_reoptimized_dg_kcal_mol": f"{dg:.6f}",
                "rnaduplex_reoptimized_ddg_kcal_mol": f"{dg-perfect:.6f}",
                "rnaduplex_reoptimized_structure_raw": raw,
                "fixed_register_perfect_dg_kcal_mol": f"{fixed_perfect:.6f}",
                "fixed_register_variant_dg_kcal_mol": f"{fixed_dg:.6f}",
                "fixed_register_ddg_kcal_mol": f"{fixed_dg-fixed_perfect:.6f}",
                "fixed_register_structure": fixed_structure,
                "fixed_register_edit_modes": ",".join(fixed_modes),
                "fixed_register_edited_positions_paired_count": fixed_modes.count("GU_paired"),
                "fixed_register_all_edited_positions_paired": all(m == "GU_paired" for m in fixed_modes),
                "fixed_register_perfect_structure": fixed_perfect_structure,
                **geometry,
            })
    return rows, on_dg, fixed_on_dg


def r2(y: np.ndarray, x: np.ndarray) -> float:
    fit = x @ np.linalg.lstsq(x, y, rcond=None)[0]
    denom = np.sum((y - np.mean(y)) ** 2)
    return float(1 - np.sum((y - fit) ** 2) / denom) if denom > 0 else float("nan")


def model_stats(rows: list[dict], aso_id: str, rng: np.random.Generator,
                scoring_method: str, ddg_field: str, analysis_subset: str) -> dict:
    subset = [r for r in rows if r["aso_id"] == aso_id and
              (analysis_subset == "all_edits" or r["all_edits_internal"])]
    n, length = len(subset), int(subset[0]["length_nt"])
    y = np.array([float(r[ddg_field]) for r in subset])
    count = np.array([int(r["mismatch_count"]) for r in subset], dtype=float)
    indicators = np.zeros((n, length))
    for i, row in enumerate(subset):
        for p in map(int, row["aso_positions_5to3_1b"].split(",")):
            indicators[i, p - 1] = 1
    xc = np.column_stack([np.ones(n), count])
    xp = np.column_stack([np.ones(n), indicators])
    rc, rp = r2(y, xc), r2(y, xp)
    deltas = []
    for _ in range(BOOT_N):
        ix = rng.integers(0, n, n)
        deltas.append(r2(y[ix], xp[ix]) - r2(y[ix], xc[ix]))
    lo, hi = np.quantile(deltas, [0.025, 0.975])
    return {"aso_id": aso_id, "scoring_method": scoring_method,
            "analysis_subset": analysis_subset, "n_variants": n, "count_only_r2": rc,
            "additive_position_r2": rp, "incremental_position_r2": rp - rc,
            "incremental_position_r2_ci_low": float(lo), "incremental_position_r2_ci_high": float(hi),
            "bootstrap_n": BOOT_N, "bootstrap_seed": BOOT_SEED}


def position_rows(rows: list[dict], scoring_method: str, ddg_field: str) -> list[dict]:
    out = []
    for aso_id, aso in ASOS.items():
        center = (len(aso) + 1) / 2
        for pos in range(1, len(aso) + 1):
            vals = []
            gu = 0
            identities = []
            for row in rows:
                positions = list(map(int, row["aso_positions_5to3_1b"].split(",")))
                if row["aso_id"] == aso_id and row["mismatch_count"] == 1 and pos in positions:
                    vals.append(float(row[ddg_field]))
                    gu += row["gu_wobble_any"] is True
                    identities.append(row["substitution_identity"])
            assert len(vals) == 3
            out.append({"aso_id": aso_id, "scoring_method": scoring_method, "aso_position_5to3_1b": pos,
                        "distance_from_5prime_norm": (pos-1)/(len(aso)-1),
                        "distance_from_3prime_norm": (len(aso)-pos)/(len(aso)-1),
                        "distance_from_center_norm": abs(pos-center)/((len(aso)-1)/2),
                        "n_single_substitutions": len(vals), "n_gu_wobble": gu,
                        "substitution_identities": ",".join(identities),
                        "mean_ddg_kcal_mol": float(np.mean(vals)),
                        "median_ddg_kcal_mol": float(np.median(vals)),
                        "min_ddg_kcal_mol": min(vals), "max_ddg_kcal_mol": max(vals)})
    return out


def relative_decision(rows: list[dict], on_dg: dict[str, float], rng: np.random.Generator,
                      scoring_method: str, ddg_field: str, analysis_subset: str) -> dict:
    singles = {a: np.array([float(r[ddg_field]) for r in rows
                            if r["aso_id"] == a and r["mismatch_count"] == 1 and
                            (analysis_subset == "all_edits" or r["all_edits_internal"])]) for a in ASOS}
    rel = {a: float(np.median(v) / abs(on_dg[a])) for a, v in singles.items()}
    ratios = []
    for _ in range(BOOT_N):
        f10 = rng.choice(singles["F10"], len(singles["F10"]), replace=True)
        f18 = rng.choice(singles["F18"], len(singles["F18"]), replace=True)
        ratios.append((np.median(f10)/abs(on_dg["F10"])) / (np.median(f18)/abs(on_dg["F18"])))
    ratio = rel["F10"] / rel["F18"]
    lo, hi = np.quantile(ratios, [0.025, 0.975])
    clustered = []
    by_position = {a: {} for a in ("F10", "F18")}
    for row in rows:
        if (row["aso_id"] in by_position and row["mismatch_count"] == 1 and
                (analysis_subset == "all_edits" or row["all_edits_internal"])):
            p = int(row["aso_positions_5to3_1b"])
            by_position[row["aso_id"]].setdefault(p, []).append(float(row[ddg_field]))
    cluster_rng = np.random.default_rng(BOOT_SEED)
    for _ in range(BOOT_N):
        sampled = {}
        for a in ("F10", "F18"):
            positions = sorted(by_position[a])
            chosen = cluster_rng.choice(positions, len(positions), replace=True)
            values = [v for p in chosen for v in by_position[a][int(p)]]
            sampled[a] = float(np.median(values) / abs(on_dg[a]))
        clustered.append(sampled["F10"] / sampled["F18"])
    cluster_lo, cluster_hi = np.quantile(clustered, [0.025, 0.975])
    unstable = abs(on_dg["F10"]) < 2 or abs(on_dg["F18"]) < 2
    decision = "INDETERMINATE_UNSTABLE" if unstable else (
        "SUPPORTED" if ratio >= 1.25 and lo > 1 else "NOT_SUPPORTED")
    return {"analysis_label": "EXPLORATORY", "scoring_method": scoring_method,
            "analysis_subset": analysis_subset,
            "single_edit_counts": {a: len(v) for a, v in singles.items()},
            "relative_single_penalty": rel, "f10_over_f18_ratio": ratio,
            "ratio_ci_low": float(lo), "ratio_ci_high": float(hi),
            "threshold_rule_outcome": decision, "near_zero_dg_instability": unstable,
            "postreview_position_cluster_bootstrap_ci_low": float(cluster_lo),
            "postreview_position_cluster_bootstrap_ci_high": float(cluster_hi),
            "postreview_cluster_robust": bool(cluster_lo > 1.0),
            "threshold_ratio": 1.25, "ci_rule": "95% CI lower bound > 1.0",
            "bootstrap_n": BOOT_N, "bootstrap_seed": BOOT_SEED}


def select_ensemble(rows: list[dict], composition: str, dg_field: str = "rnaduplex_reoptimized_dg_kcal_mol") -> dict[str, list[float]]:
    if composition not in {"all_defined", "singles_only"}:
        raise ValueError(f"unknown composition: {composition}")
    return {aso_id: [float(r[dg_field]) for r in rows if r["aso_id"] == aso_id and
                     (composition == "all_defined" or r["mismatch_count"] == 1)]
            for aso_id in ASOS}


def occupancy_rows(rows: list[dict], on_by_method: dict[str, dict[str, float]]) -> list[dict]:
    out = []
    rt = R_KCAL * (273.15 + PRIMARY_TEMP)
    scoring_fields = {
        "RNAduplex_reoptimized": "rnaduplex_reoptimized_dg_kcal_mol",
        "fixed_register": "fixed_register_variant_dg_kcal_mol",
    }
    for scoring_method, dg_field in scoring_fields.items():
      on_dg = on_by_method[scoring_method]
      for composition in ("all_defined", "singles_only"):
       selected = select_ensemble(rows, composition, dg_field)
       for aso_id in ASOS:
        off = np.array(selected[aso_id])
        max_log = float(np.max(-off / rt))
        log_mean_ka = max_log + math.log(float(np.mean(np.exp(-off/rt - max_log))))
        effective_off_dg = -rt * log_mean_ka
        si = math.exp((effective_off_dg - on_dg[aso_id]) / rt)
        for conc_nm in (1.0, 10.0, 100.0):
            conc_m = conc_nm * 1e-9
            kd_on = math.exp(on_dg[aso_id] / rt)
            kd_off = math.exp(effective_off_dg / rt)
            out.append({"aso_id": aso_id, "scoring_method": scoring_method,
                        "ensemble_composition": composition, "ensemble_size": len(off),
                        "temperature_c": PRIMARY_TEMP,
                        "aso_concentration_nM": conc_nm, "on_dg_kcal_mol": on_dg[aso_id],
                        "designed_mutant_ensemble_association_dg_kcal_mol": effective_off_dg,
                        "ensemble_definition": ("all defined single+double variants" if composition == "all_defined"
                                                else "single substitutions only; same 3-per-position recipe"),
                        "median_ddg_all_kcal_mol": float(np.median(off-on_dg[aso_id])),
                        "intended_over_designed_mutant_association_proxy": si,
                        "intended_fraction_bound_proxy": conc_m/(kd_on+conc_m),
                        "designed_mutant_ensemble_occupancy_proxy": conc_m/(kd_off+conc_m)})
    return out


def main() -> int:
    if not RNA_DUPLEX.is_file():
        raise RuntimeError(f"RNAduplex absent: {RNA_DUPLEX}")
    existing = [name for name in OUTPUT_NAMES if (OUT / name).exists()]
    if existing:
        raise FileExistsError(f"refusing to overwrite outputs: {existing}")
    seq = sequence_rows()
    sens = sensitivity_rows()
    variants, on_dg, fixed_on_dg = variant_rows()
    scoring_fields = {
        "RNAduplex_reoptimized": ("rnaduplex_reoptimized_ddg_kcal_mol", on_dg),
        "fixed_register": ("fixed_register_ddg_kcal_mol", fixed_on_dg),
    }
    models = []
    positions = []
    decisions = {}
    for scoring_method, (ddg_field, method_on_dg) in scoring_fields.items():
      for analysis_subset in ("all_edits", "internal_only"):
        rng_models = np.random.default_rng(BOOT_SEED)
        models.extend(model_stats(variants, a, rng_models, scoring_method, ddg_field, analysis_subset)
                      for a in ASOS)
        decisions[f"{scoring_method}:{analysis_subset}"] = relative_decision(
            variants, method_on_dg, np.random.default_rng(BOOT_SEED), scoring_method,
            ddg_field, analysis_subset)
      positions.extend(position_rows(variants, scoring_method, ddg_field))
    on_by_method = {"RNAduplex_reoptimized": on_dg, "fixed_register": fixed_on_dg}
    occupancy = occupancy_rows(variants, on_by_method)

    write_tsv(OUT/"sequence_verification.tsv", seq, list(seq[0]))
    write_tsv(OUT/"sensitivity_grid.tsv", sens, list(sens[0]))
    write_tsv(OUT/"mismatch_variants.tsv", variants, list(variants[0]))
    write_tsv(OUT/"position_summary.tsv", positions, list(positions[0]))
    write_tsv(OUT/"model_summary.tsv", models, list(models[0]))
    write_tsv(OUT/"designed_mutant_ensemble_proxy.tsv", occupancy, list(occupancy[0]))
    result = {"state": "EXPLORATORY", "proxy": "unmodified RNA:RNA only",
              "decision_rule_timing": "written in same session; not independently timestamped",
              "perfect_match_dg_kcal_mol": on_by_method, "exploratory_decisions": decisions,
              "model_summaries": models,
              "counts": {a: sum(r["aso_id"] == a for r in variants) for a in ASOS},
              "single_edit_pairing": {a: {
                  "rnaduplex_reoptimized_edited_nt_paired": sum(
                      r["aso_id"] == a and r["mismatch_count"] == 1 and r["all_edited_positions_paired"]
                      for r in variants),
                  "fixed_register_gu_paired": sum(
                      r["aso_id"] == a and r["mismatch_count"] == 1 and
                      r["fixed_register_all_edited_positions_paired"] for r in variants),
                  "total": sum(r["aso_id"] == a and r["mismatch_count"] == 1 for r in variants),
              } for a in ASOS},
              "sensitivity_supported_rows": sum(r["status"] == "OK_MG_UNMODELED" for r in sens),
              "sensitivity_not_supported_rows": sum(r["status"] == "NOT_SUPPORTED" for r in sens)}
    (OUT/"results.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    version = subprocess.run([str(RNA_DUPLEX), "--version"], text=True, capture_output=True, check=True).stdout.strip()
    try:
        import nupack  # type: ignore
        nupack_probe = f"IMPORTABLE {getattr(nupack, '__version__', 'unknown')}"
    except ImportError:
        nupack_probe = "NOT_IMPORTABLE"
    prov = {"parameters": {"temperatures_c": TEMPS, "na_mM": [x*1000 for x in NA_MOLAR],
                            "mg_mM": MG_MILLIMOLAR, "primary_temperature_c": PRIMARY_TEMP,
                            "primary_salt_molar": REFERENCE_SALT, "bootstrap_seed": BOOT_SEED,
                            "bootstrap_replicates": BOOT_N, "double_substitution": CYCLIC},
            "tools": {"RNAduplex": version, "python": sys.version.replace("\n", " "),
                      "numpy": np.__version__, "platform": platform.platform(),
                      "NUPACK": nupack_probe,
                      "NUPACK_executable": shutil.which("nupack") or "NOT_FOUND_ON_PATH",
                      "ViennaRNA_python": f"IMPORTABLE {RNA.__version__}"},
            "capabilities": {"temperature": "SUPPORTED (-T)", "Na+": "SUPPORTED (--salt, M)",
                             "Mg2+": "NOT_SUPPORTED", "indels": "NOT_COMPUTED; no anchored indel model",
                             "fixed_register": ("SUPPORTED by ViennaRNA fold_compound.eval_structure; "
                                                "G:U retained; other terminal edits are external unpaired "
                                                "bases and other internal edits are symmetric 1x1 loops")},
            "sha256_inputs_and_script": {str(p.relative_to(ROOT)): sha256(p) for p in (*INPUTS, SCRIPT)},
            "sha256_outputs": {name: sha256(OUT/name) for name in OUTPUT_NAMES[:-2]},
            "prior_v1_sha256": {p.name: sha256(p) for p in sorted((OUT/"prior_v1").iterdir()) if p.is_file()},
            "prior_v2_sha256": {p.name: sha256(p) for p in sorted((OUT/"prior_v2").iterdir()) if p.is_file()}}
    with (OUT/"provenance.json").open("x") as handle:
        json.dump(prov, handle, indent=2, sort_keys=True)
        handle.write("\n")
    manifest_paths = [*INPUTS, SCRIPT, OUT/"README.md", *(OUT/name for name in OUTPUT_NAMES[:-1])]
    with (OUT/"SHA256SUMS").open("x") as handle:
        for path in manifest_paths:
            handle.write(f"{sha256(path)}  {path.relative_to(ROOT)}\n")
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
