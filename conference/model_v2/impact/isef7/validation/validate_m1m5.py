#!/usr/bin/env python3
"""Bounded adversarial validation of the existing M1/M5 RNA:RNA proxy.

Reads only the existing M1/M5 tables, invokes the configured ViennaRNA tools,
and writes new validation artifacts.  It never edits or replaces prior output.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import re
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import RNA


HERE = Path(__file__).resolve().parent
ISEF7 = HERE.parent
M1M5 = ISEF7 / "m1m5"
RNA_DUPLEX = Path("/home/dashii/orcd/pool/feng-env/bin/RNAduplex")
RNA_EVAL = Path("/home/dashii/orcd/pool/feng-env/bin/RNAeval")
ASOS = {"F18": "UCACUUUCAUAAUGCUGG", "F14": "UUUCAUAAUGCUGG", "F10": "AUAAUGCUGG"}
TARGETS = {"F18": "CCAGCAUUAUGAAAGUGA", "F14": "CCAGCAUUAUGAAA", "F10": "CCAGCAUUAU"}
SALTS = (0.050, 0.150, 0.300, 1.021)
TEMPS = (32.0, 37.0, 42.0)
DG_RE = re.compile(r"\(\s*(-?\d+(?:\.\d+)?)\s*\)\s*$")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict]) -> None:
    if path.exists():
        raise FileExistsError(f"refusing to overwrite {path}")
    if not rows:
        raise ValueError(f"no rows for {path}")
    with path.open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def parse_energy(stdout: str) -> float | None:
    lines = [line for line in stdout.splitlines() if line.strip()]
    match = DG_RE.search(lines[-1]) if lines else None
    return float(match.group(1)) if match else None


def run_probe(tool: Path, args: list[str], stdin: str, label: str, **metadata) -> dict:
    proc = subprocess.run([str(tool), *args], input=stdin, text=True, capture_output=True, timeout=20)
    return {"probe_id": label, "tool": tool.name, "args": " ".join(args),
            "stdin_raw": stdin, "stdout_raw": proc.stdout, "stderr_raw": proc.stderr,
            "exit_code": proc.returncode, "parsed_dg_kcal_mol": parse_energy(proc.stdout), **metadata}


def normalization_rows(rows: list[dict], ddg_field: str, perfect: dict[str, float],
                       scoring_method: str) -> list[dict]:
    singles = {aso: [abs(float(r[ddg_field])) for r in rows
                     if r["aso_id"] == aso and int(r["mismatch_count"]) == 1]
               for aso in ASOS}
    lengths = {aso: len(ASOS[aso]) for aso in ASOS}
    metrics = {
        "mean_abs_ddg_kcal_mol": {a: float(np.mean(v)) for a, v in singles.items()},
        "median_abs_ddg_kcal_mol": {a: float(np.median(v)) for a, v in singles.items()},
        "mean_abs_ddg_per_mismatch_nt": {a: float(np.mean(v)) for a, v in singles.items()},
        "mean_abs_ddg_per_aso_nt": {a: float(np.mean(v)) / lengths[a] for a, v in singles.items()},
        "mean_abs_ddg_over_abs_perfect_dg": {
            a: float(np.mean(v)) / abs(perfect[a]) for a, v in singles.items()},
        "denominator_only_amplification": {
            "F18": 1.0, "F14": abs(perfect["F18"]) / abs(perfect["F14"]),
            "F10": abs(perfect["F18"]) / abs(perfect["F10"])},
    }
    out = []
    for metric, values in metrics.items():
        out.append({"scoring_method": scoring_method, "variant_subset": "all_single_substitutions",
                    "metric": metric, "F18": values["F18"], "F14": values["F14"],
                    "F10": values["F10"], "f10_over_f18": values["F10"] / values["F18"],
                    "interpretation": (
                        "factor contributed solely by unequal perfect-match |dG| denominators"
                        if metric == "denominator_only_amplification" else "descriptive exact enumeration")})
    return out


def geometry_class(row: dict) -> str:
    length = int(row["length_nt"])
    full = (int(row["selected_aso_start_1b"]) == 1 and int(row["selected_aso_end_1b"]) == length and
            int(row["selected_target_start_1b"]) == 1 and int(row["selected_target_end_1b"]) == length)
    if not full:
        return "truncated"
    observed = row["rnaduplex_reoptimized_structure_raw"].split()[0].replace("&", "")
    if observed == row["fixed_register_structure"]:
        return "kept_register"
    return "bulged_or_shifted"


def geometry_rows(rows: list[dict]) -> list[dict]:
    out = []
    for aso in ASOS:
        for subset, selected in (
            ("all_variants", [r for r in rows if r["aso_id"] == aso]),
            ("single_substitutions", [r for r in rows if r["aso_id"] == aso and r["mismatch_count"] == "1"]),
        ):
            counts = Counter(geometry_class(r) for r in selected)
            kept = [r for r in selected if geometry_class(r) == "kept_register"]
            out.append({"aso_id": aso, "subset": subset, "n_total": len(selected),
                        "n_kept_register": counts["kept_register"], "n_truncated": counts["truncated"],
                        "n_bulged_or_shifted": counts["bulged_or_shifted"],
                        "mean_reoptimized_ddg_kept": (float(np.mean([
                            float(r["rnaduplex_reoptimized_ddg_kcal_mol"]) for r in kept])) if kept else "NA")})
    return out


def distribution_rows(rows: list[dict]) -> list[dict]:
    out = []
    fields = {"RNAduplex_reoptimized": "rnaduplex_reoptimized_ddg_kcal_mol",
              "fixed_register": "fixed_register_ddg_kcal_mol"}
    for method, field in fields.items():
        for aso in ASOS:
            singles = [r for r in rows if r["aso_id"] == aso and r["mismatch_count"] == "1"]
            strata = [("all", singles), ("terminal", [r for r in singles if r["edit_position_class"] == "terminal"]),
                      ("internal", [r for r in singles if r["edit_position_class"] == "internal"]),
                      ("GU", [r for r in singles if r["gu_wobble_any"] == "True"]),
                      ("non_GU", [r for r in singles if r["gu_wobble_any"] == "False"])]
            for stratum, selected in strata:
                values = np.array([float(r[field]) for r in selected])
                out.append({"scoring_method": method, "aso_id": aso, "stratum": stratum,
                            "n": len(values), "mean_ddg": float(np.mean(values)),
                            "median_ddg": float(np.median(values)), "min_ddg": float(np.min(values)),
                            "q25_ddg": float(np.quantile(values, .25)), "q75_ddg": float(np.quantile(values, .75)),
                            "max_ddg": float(np.max(values)),
                            "geometry_rule": "GU remains paired; non-GU terminal edits are external unpaired bases; non-GU internal edits are symmetric 1x1 loops"})
    return out


def position_mean(rows: list[dict], aso: str, field: str) -> dict[int, float]:
    grouped = defaultdict(list)
    for row in rows:
        if row["aso_id"] == aso and row["mismatch_count"] == "1":
            grouped[int(row["aso_positions_5to3_1b"])].append(float(row[field]))
    return {position: float(np.mean(values)) for position, values in grouped.items()}


def paired_position_rows(rows: list[dict]) -> list[dict]:
    out = []
    for method, field in (("RNAduplex_reoptimized", "rnaduplex_reoptimized_ddg_kcal_mol"),
                          ("fixed_register", "fixed_register_ddg_kcal_mol")):
        f10, f18 = position_mean(rows, "F10", field), position_mean(rows, "F18", field)
        pairs = []
        for p10 in sorted(f10):
            frac = (p10 - 1) / 9
            p18 = round(frac * 17) + 1
            pairs.append((p10, p18, frac))
            out.append({"row_type": "fractional_nearest", "scoring_method": method,
                        "f10_position_5to3": p10, "f18_position_5to3": p18,
                        "fractional_position": frac, "distance_from_nearest_end": min(p10-1, 10-p10),
                        "f10_mean_ddg": f10[p10], "f18_mean_ddg": f18[p18],
                        "f10_minus_f18": f10[p10] - f18[p18], "omitted_pair": "NONE"})
        baseline = float(np.mean([f10[a] - f18[b] for a, b, _ in pairs]))
        out.append({"row_type": "leave_one_position_out_baseline", "scoring_method": method,
                    "f10_position_5to3": "ALL", "f18_position_5to3": "ALL", "fractional_position": "NA",
                    "distance_from_nearest_end": "NA", "f10_mean_ddg": float(np.mean(list(f10.values()))),
                    "f18_mean_ddg": float(np.mean([f18[b] for _, b, _ in pairs])),
                    "f10_minus_f18": baseline, "omitted_pair": "NONE"})
        for omitted, pair in enumerate(pairs):
            retained = [x for i, x in enumerate(pairs) if i != omitted]
            out.append({"row_type": "leave_one_position_out", "scoring_method": method,
                        "f10_position_5to3": "ALL_MINUS_ONE", "f18_position_5to3": "ALL_MINUS_ONE",
                        "fractional_position": "NA", "distance_from_nearest_end": "NA",
                        "f10_mean_ddg": float(np.mean([f10[a] for a, _, _ in retained])),
                        "f18_mean_ddg": float(np.mean([f18[b] for _, b, _ in retained])),
                        "f10_minus_f18": float(np.mean([f10[a] - f18[b] for a, b, _ in retained])),
                        "omitted_pair": f"F10:{pair[0]}|F18:{pair[1]}"})
    return out


def fixed_structure(aso: str, target: str, positions: tuple[int, ...], allow_gu: bool) -> str:
    left, right = list("(" * len(aso)), list(")" * len(target))
    for pos in positions:
        ai, ti = len(aso) - pos, pos - 1
        is_gu = {aso[ai], target[ti]} == {"G", "U"}
        if not (is_gu and allow_gu):
            left[ai] = "."
            right[ti] = "."
    # Python fold_compound() already carries the strand break in the sequence;
    # eval_structure() expects the concatenated structure without an ampersand.
    return "".join(left) + "".join(right)


def eval_structure(aso: str, target: str, structure: str, temperature: float,
                   dangles: int, salt: float = 1.021) -> float:
    md = RNA.md()
    md.temperature, md.dangles, md.salt = temperature, dangles, salt
    value = float(RNA.fold_compound(f"{aso}&{target}", md).eval_structure(structure))
    if not math.isfinite(value) or value >= 100_000:
        raise RuntimeError(f"invalid structure energy {value}: {structure}")
    return value


def robustness_rows(rows: list[dict]) -> list[dict]:
    out = []
    choices = []
    for parameter_set in ("Turner2004", "Turner1999"):
        for temp in TEMPS:
            for dangles in (0, 1, 2, 3):
                for allow_gu in (True, False):
                    choices.append((parameter_set, temp, dangles, allow_gu))
    for parameter_set, temp, dangles, allow_gu in choices:
        getattr(RNA, f"params_load_RNA_{parameter_set}")()
        values = {}
        for aso_id, aso in ASOS.items():
            target = TARGETS[aso_id]
            perfect = eval_structure(aso, target, fixed_structure(aso, target, (), allow_gu), temp, dangles)
            ddgs = []
            for row in rows:
                if row["aso_id"] != aso_id or row["mismatch_count"] != "1":
                    continue
                positions = tuple(map(int, row["target_positions_5to3_1b"].split(",")))
                variant = row["target_rna_5to3"]
                energy = eval_structure(aso, variant, fixed_structure(aso, variant, positions, allow_gu), temp, dangles)
                ddgs.append(energy - perfect)
            values[aso_id] = {"perfect": perfect, "mean": float(np.mean(ddgs)),
                              "relative": float(np.mean(ddgs)) / abs(perfect)}
        ratio = values["F10"]["relative"] / values["F18"]["relative"]
        out.append({"parameter_set": parameter_set, "temperature_c": temp, "dangles": dangles,
                    "gu_treatment": "paired" if allow_gu else "forced_unpaired",
                    "F18_perfect_dg": values["F18"]["perfect"], "F10_perfect_dg": values["F10"]["perfect"],
                    "F18_mean_ddg": values["F18"]["mean"], "F10_mean_ddg": values["F10"]["mean"],
                    "F10_over_F18_raw_mean_ddg": values["F10"]["mean"] / values["F18"]["mean"],
                    "F10_over_F18_relative_mean_ddg": ratio,
                    "survives_prior_1_25_point_threshold": ratio >= 1.25,
                    "note": "point estimate over exact enumeration; no sampling CI and no threshold optimization"})
    RNA.params_load_RNA_Turner2004()
    return out


def salt_probes() -> tuple[list[dict], list[dict]]:
    raw = []
    for args, label in ((["--version"], "rnaduplex_version"), (["--help"], "rnaduplex_help"),
                        (["--detailed-help"], "rnaduplex_detailed_help"),
                        (["--definitely-unknown=7"], "rnaduplex_unknown_option")):
        raw.append(run_probe(RNA_DUPLEX, args, "", label, aso_id="NA", temperature_c="NA", salt_molar="NA"))
    diagnostic = []
    for aso_id in ("F10", "F18"):
        aso, target = ASOS[aso_id], TARGETS[aso_id]
        structure = "(" * len(aso) + "&" + ")" * len(target)
        for temp in TEMPS:
            no_salt = run_probe(RNA_DUPLEX, ["-T", str(temp)], f"{aso}\n{target}\n",
                                f"rnaduplex_{aso_id}_T{temp}_default", aso_id=aso_id,
                                temperature_c=temp, salt_molar="default_1.021")
            raw.append(no_salt)
            for salt in SALTS:
                probe = run_probe(RNA_DUPLEX, ["-T", str(temp), f"--salt={salt}"], f"{aso}\n{target}\n",
                                  f"rnaduplex_{aso_id}_T{temp}_S{salt}", aso_id=aso_id,
                                  temperature_c=temp, salt_molar=salt)
                raw.append(probe)
                diagnostic.append({"tool": "RNAduplex", "aso_id": aso_id, "temperature_c": temp,
                                   "salt_molar": salt, "dg_kcal_mol": probe["parsed_dg_kcal_mol"],
                                   "fixed_structure": "NO; tool re-optimizes"})
                eval_probe = run_probe(RNA_EVAL, ["-T", str(temp), f"--salt={salt}"],
                                       f"{aso}&{target}\n{structure}\n",
                                       f"RNAeval_{aso_id}_T{temp}_S{salt}", aso_id=aso_id,
                                       temperature_c=temp, salt_molar=salt)
                raw.append(eval_probe)
                diagnostic.append({"tool": "RNAeval", "aso_id": aso_id, "temperature_c": temp,
                                   "salt_molar": salt, "dg_kcal_mol": eval_probe["parsed_dg_kcal_mol"],
                                   "fixed_structure": "YES; full perfect-match register"})
    return raw, diagnostic


def main() -> int:
    if HERE.exists() and any((HERE / name).exists() for name in (
        "v3_salt_command_probes.tsv", "v3_normalization.tsv", "README.md")):
        raise FileExistsError("validation outputs already exist; refusing to overwrite")
    HERE.mkdir(parents=True, exist_ok=True)
    variants = read_tsv(M1M5 / "mismatch_variants.tsv")
    results = json.loads((M1M5 / "results.json").read_text())
    raw, salt = salt_probes()
    normalization = []
    perfects = results["perfect_match_dg_kcal_mol"]
    normalization.extend(normalization_rows(variants, "rnaduplex_reoptimized_ddg_kcal_mol",
                                             perfects["RNAduplex_reoptimized"], "RNAduplex_reoptimized"))
    normalization.extend(normalization_rows(variants, "fixed_register_ddg_kcal_mol",
                                             perfects["fixed_register"], "fixed_register"))
    outputs = {
        "v3_salt_command_probes.tsv": raw,
        "v3_salt_diagnostic.tsv": salt,
        "v3_normalization.tsv": normalization,
        "v3_reoptimization_geometry.tsv": geometry_rows(variants),
        "v3_single_edit_distributions.tsv": distribution_rows(variants),
        "v3_position_pairs_and_loo.tsv": paired_position_rows(variants),
        "v3_model_robustness.tsv": robustness_rows(variants),
    }
    for name, rows in outputs.items():
        write_tsv(HERE / name, rows)
    provenance_inputs = [M1M5 / "mismatch_variants.tsv", M1M5 / "results.json", M1M5 / "run_m1m5.py",
                         M1M5 / "sensitivity_grid.tsv", Path(__file__).resolve()]
    provenance = {"state": "EXPLORATORY_ADVERSARIAL_VALIDATION", "tools": {
                      "RNAduplex": subprocess.run([str(RNA_DUPLEX), "--version"], text=True,
                                                  capture_output=True, check=True).stdout.strip(),
                      "RNAeval": subprocess.run([str(RNA_EVAL), "--version"], text=True,
                                               capture_output=True, check=True).stdout.strip(),
                      "ViennaRNA_python": RNA.__version__, "numpy": np.__version__},
                  "inputs": {str(p.relative_to(ISEF7)): sha256(p) for p in provenance_inputs},
                  "outputs": {name: sha256(HERE / name) for name in outputs},
                  "constraints": "unmodified RNA:RNA proxy; no MOE or physiological ionic correction"}
    (HERE / "v3_provenance.json").write_text(json.dumps(provenance, indent=2, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
