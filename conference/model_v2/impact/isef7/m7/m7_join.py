#!/usr/bin/env python3
"""Bounded J3/GTEx expression-context join for M7."""

from __future__ import annotations

import argparse, csv, gzip, hashlib, json, re, sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
import pyarrow, pyarrow.parquet as pq

ASOS = ("F18", "F14", "F10")
FOLDS = (1, 10)
J3_COLS = ("site_id", "aso_id", "gene_id", "gene_name", "target_sequence", "assembly", "annotation")
FENCE = "gene expression != isoform expression != site presence != drug exposure != off-target activity != toxicity"


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def split_ensembl(value):
    versioned = value.strip()
    match = re.fullmatch(r"(ENSG\d+)\.(\d+)(_PAR_Y)?", versioned)
    if match:
        return versioned, match.group(1) + (match.group(3) or ""), match.group(2)
    return versioned, versioned, ""


def expressed(values, columns, threshold):
    return any(values[c] >= threshold for c in columns)


def btext(value):
    return "true" if value else "false"


def read_gtex(path):
    records, collisions = {}, defaultdict(list)
    with gzip.open(path, "rt", newline="") as f:
        gct_version, dimensions = f.readline().strip(), f.readline().strip()
        reader = csv.DictReader(f, delimiter="\t")
        tissues = reader.fieldnames[2:]
        cns = [c for c in tissues if c.startswith("Brain_") or c.startswith("Spinal_cord")]
        non_cns = [c for c in tissues if c not in cns]
        for row in reader:
            versioned, base, _ = split_ensembl(row["Name"])
            collisions[base].append(versioned)
            records[base] = dict(versioned=versioned, base=base, symbol=row["Description"],
                                 values={t: float(row[t]) for t in tissues})
    ambiguous = {k: v for k, v in collisions.items() if len(v) != 1}
    if ambiguous:
        raise ValueError(f"GTEx base-ID collisions: {list(ambiguous.items())[:5]}")
    declared = dimensions.split("\t")
    if declared != [str(len(records)), str(len(tissues))] or not cns or not non_cns:
        raise ValueError("GTEx dimensions/tissue partition failed validation")
    return records, cns, non_cns, dict(gct_version=gct_version, dimensions=dimensions,
                                       rows=len(records), tissues=len(tissues), base_id_collisions=0)


def read_viable(path):
    viable = {(a, f): set() for a in ASOS for f in FOLDS}
    with Path(path).open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"aso_id", "variant_target_rna_5to3", "viable_1x", "viable_10x"}
        if required - set(reader.fieldnames or []):
            raise ValueError("energy score table lacks required columns")
        for row in reader:
            if row["aso_id"] in ASOS:
                target = row["variant_target_rna_5to3"].upper().replace("U", "T")
                for fold in FOLDS:
                    if row[f"viable_{fold}x"].lower() == "true":
                        viable[(row["aso_id"], fold)].add(target)
    if any(not x for x in viable.values()):
        raise ValueError("empty viable sequence set")
    return viable


def marker_tail(path):
    with Path(path).open("rb") as f:
        f.seek(0, 2); size = f.tell(); f.seek(max(0, size - 131072)); tail = f.read().decode()
    def last(pattern):
        values = re.findall(pattern, tail)
        if not values:
            raise ValueError(f"missing marker field in {path}")
        return values[-1]
    return dict(rows=int(last(r'"rows":(\d+)')), sha256=last(r'"sha256":"([0-9a-f]{64})"'),
                shard_count=int(last(r'"shard_count":(\d+)')), shard_index=int(last(r'"shard_index":(\d+)')))


def validate_j3(j3_dir, gate_path):
    gate = json.loads(gate_path.read_text())
    if not (gate.get("shards") == 256 and gate.get("bad") == 0 and gate.get("rows_match") is True
            and gate.get("rows") == gate.get("expected_rows") == 11002701 and gate.get("missing") == []):
        raise ValueError("J3 validation gate is not passing")
    shards = sorted(j3_dir.glob("j3_shard????_of0256.parquet"))
    markers = sorted(j3_dir.glob("j3_shard????_of0256.done"))
    if len(shards) != 256 or len(markers) != 256:
        raise ValueError(f"expected 256 shards/markers; got {len(shards)}/{len(markers)}")
    declared = []
    for i, (shard, marker) in enumerate(zip(shards, markers)):
        fields = marker_tail(marker)
        rows = pq.ParquetFile(shard).metadata.num_rows
        if fields["shard_index"] != i or fields["shard_count"] != 256 or fields["rows"] != rows:
            raise ValueError(f"marker identity/row failure: {marker}")
        declared.append(dict(path=str(shard), sha256=fields["sha256"],
                             sha256_source=str(marker), rows=rows))
    if sum(x["rows"] for x in declared) != gate["rows"]:
        raise ValueError("J3 marker rows do not reconcile")
    return shards, declared, gate


def collect(shards, viable):
    genes = {}
    qc = dict(input_j3_rows=0, qualifying_site_gene_rows={f"{a}_{f}x": 0 for a in ASOS for f in FOLDS})
    for shard in shards:
        pf = pq.ParquetFile(shard)
        if set(J3_COLS) - set(pf.schema_arrow.names):
            raise ValueError(f"missing projected columns: {shard}")
        # J3 contains millions of tiny row groups.  Read one projected shard
        # table in Arrow/C++ rather than crossing Python once per row group.
        table = pf.read(columns=list(J3_COLS), use_threads=True)
        d = table.to_pydict(); qc["input_j3_rows"] += table.num_rows
        for i in range(table.num_rows):
            aso = d["aso_id"][i]
            if aso not in ASOS:
                continue
            if d["assembly"][i] != "GRCh38" or d["annotation"][i] != "GENCODE v50":
                raise ValueError("unexpected J3 assembly/annotation")
            target = d["target_sequence"][i].upper().replace("U", "T")
            for fold in FOLDS:
                if target not in viable[(aso, fold)]:
                    continue
                qc["qualifying_site_gene_rows"][f"{aso}_{fold}x"] += 1
                versioned, base, version = split_ensembl(d["gene_id"][i])
                item = genes.setdefault((fold, aso, base), dict(sites=set(), ids=set(), versions=set(), names=set()))
                item["sites"].add(d["site_id"][i]); item["ids"].add(versioned)
                item["versions"].add(version); item["names"].add(d["gene_name"][i])
    return genes, qc


GENE_FIELDS = ["record_type", "effect_evidence", "threshold_fold", "aso_id", "j3_gene_id_versioned",
 "j3_gene_id_base", "j3_gene_id_version", "j3_gene_name", "qualifying_site_count", "expression_join_status",
 "gtex_gene_id_versioned", "gtex_gene_id_base", "gtex_gene_symbol", "max_cns_median_tpm", "max_non_cns_median_tpm",
 "cns_tpm_ge_1", "cns_tpm_ge_5", "any_non_cns_tpm_ge_1", "any_non_cns_tpm_ge_5"]


def make_rows(genes, gtex, cns, non_cns):
    rows = []
    for (fold, aso, base), item in sorted(genes.items(), key=lambda x: (x[0][0], ASOS.index(x[0][1]), x[0][2])):
        match = gtex.get(base); values = match["values"] if match else None
        rows.append(dict(record_type="predicted_site_gene", effect_evidence="none; descriptive expression context only",
          threshold_fold=fold, aso_id=aso, j3_gene_id_versioned=";".join(sorted(item["ids"])),
          j3_gene_id_base=base, j3_gene_id_version=";".join(sorted(item["versions"])),
          j3_gene_name=";".join(sorted(item["names"])), qualifying_site_count=len(item["sites"]),
          expression_join_status="matched" if match else "unmatched_site_gene",
          gtex_gene_id_versioned=match["versioned"] if match else "", gtex_gene_id_base=match["base"] if match else "",
          gtex_gene_symbol=match["symbol"] if match else "",
          max_cns_median_tpm=f"{max(values[t] for t in cns):.7g}" if values else "",
          max_non_cns_median_tpm=f"{max(values[t] for t in non_cns):.7g}" if values else "",
          cns_tpm_ge_1=btext(expressed(values, cns, 1)) if values else "",
          cns_tpm_ge_5=btext(expressed(values, cns, 5)) if values else "",
          any_non_cns_tpm_ge_1=btext(expressed(values, non_cns, 1)) if values else "",
          any_non_cns_tpm_ge_5=btext(expressed(values, non_cns, 5)) if values else ""))
    cases = [x for x in gtex.values() if x["symbol"] == "POLR2H"]
    if len(cases) != 1:
        raise ValueError(f"expected one POLR2H row, got {len(cases)}")
    m = cases[0]; v = m["values"]
    rows.append(dict(record_type="literature_case", effect_evidence="literature-only", threshold_fold="", aso_id="",
      j3_gene_id_versioned="", j3_gene_id_base="", j3_gene_id_version="", j3_gene_name="POLR2H",
      qualifying_site_count="", expression_join_status="GTEx_lookup_only", gtex_gene_id_versioned=m["versioned"],
      gtex_gene_id_base=m["base"], gtex_gene_symbol="POLR2H", max_cns_median_tpm=f"{max(v[t] for t in cns):.7g}",
      max_non_cns_median_tpm=f"{max(v[t] for t in non_cns):.7g}", cns_tpm_ge_1=btext(expressed(v,cns,1)),
      cns_tpm_ge_5=btext(expressed(v,cns,5)), any_non_cns_tpm_ge_1=btext(expressed(v,non_cns,1)),
      any_non_cns_tpm_ge_5=btext(expressed(v,non_cns,5))))
    return rows


SUMMARY_FIELDS = ["threshold_fold", "aso_id", "unique_site_genes", "matched_to_gtex", "unmatched_to_gtex",
 "cns_tpm_ge_1", "cns_tpm_ge_5", "any_non_cns_tpm_ge_1", "any_non_cns_tpm_ge_5",
 "cns_tpm_ge_1_fraction_of_matched", "cns_tpm_ge_5_fraction_of_matched", "background_definition",
 "background_matched_genes", "background_cns_tpm_ge_1", "background_cns_tpm_ge_5",
 "background_cns_tpm_ge_1_fraction", "background_cns_tpm_ge_5_fraction"]


def summarize(rows):
    predicted = [r for r in rows if r["record_type"] == "predicted_site_gene"]
    out = []
    for fold in FOLDS:
        background = {r["j3_gene_id_base"]: r for r in predicted if r["threshold_fold"] == fold and r["expression_join_status"] == "matched"}
        bn = len(background); bg1 = sum(r["cns_tpm_ge_1"] == "true" for r in background.values()); bg5 = sum(r["cns_tpm_ge_5"] == "true" for r in background.values())
        for aso in ASOS:
            subset = [r for r in predicted if r["threshold_fold"] == fold and r["aso_id"] == aso]
            matched = [r for r in subset if r["expression_join_status"] == "matched"]
            n = len(matched); c1 = sum(r["cns_tpm_ge_1"] == "true" for r in matched); c5 = sum(r["cns_tpm_ge_5"] == "true" for r in matched)
            out.append(dict(threshold_fold=fold, aso_id=aso, unique_site_genes=len(subset), matched_to_gtex=n,
              unmatched_to_gtex=len(subset)-n, cns_tpm_ge_1=c1, cns_tpm_ge_5=c5,
              any_non_cns_tpm_ge_1=sum(r["any_non_cns_tpm_ge_1"] == "true" for r in matched),
              any_non_cns_tpm_ge_5=sum(r["any_non_cns_tpm_ge_5"] == "true" for r in matched),
              cns_tpm_ge_1_fraction_of_matched=f"{c1/n:.6f}" if n else "",
              cns_tpm_ge_5_fraction_of_matched=f"{c5/n:.6f}" if n else "",
              background_definition=f"union of GTEx-matched qualifying genes across F18/F14/F10 at {fold}x",
              background_matched_genes=bn, background_cns_tpm_ge_1=bg1, background_cns_tpm_ge_5=bg5,
              background_cns_tpm_ge_1_fraction=f"{bg1/bn:.6f}" if bn else "",
              background_cns_tpm_ge_5_fraction=f"{bg5/bn:.6f}" if bn else ""))
    return out


def write_tsv(path, fields, rows):
    with Path(path).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)


def results_md(summary, rows, cns, qc, gm):
    lines = ["# M7 GTEx v10 expression-context results", "", "## Descriptive summary", "",
      "| Filter | ASO | Site-genes | GTEx matched | CNS >=1 TPM | CNS >=5 TPM | Any non-CNS >=1 TPM | Any non-CNS >=5 TPM |",
      "|---:|---|---:|---:|---:|---:|---:|---:|"]
    for r in summary:
        lines.append(f"| {r['threshold_fold']}x | {r['aso_id']} | {r['unique_site_genes']} | {r['matched_to_gtex']} | {r['cns_tpm_ge_1']} | {r['cns_tpm_ge_5']} | {r['any_non_cns_tpm_ge_1']} | {r['any_non_cns_tpm_ge_5']} |")
    lines += ["", "Fractions relative to matched genes and the declared cross-ASO background are in `m7_gene_expression_summary.tsv`.",
      "", "## Tissue definition", "", "CNS columns (exact GTEx GCT header names):"] + [f"- `{c}`" for c in cns]
    p = next(r for r in rows if r["record_type"] == "literature_case")
    lines += ["", "Non-CNS means any remaining GTEx tissue column; the statistic uses the maximum tissue median TPM.",
      "", "## POLR2H literature case", "", f"POLR2H (`{p['gtex_gene_id_versioned']}`) is **literature-only**. Its maximum CNS median TPM is {p['max_cns_median_tpm']}; no measured effect is assigned here.",
      "", "## Join/QC", "", f"- GTEx: {gm['rows']:,} genes x {gm['tissues']} tissues; suffix-removal collisions: 0.",
      f"- J3 rows streamed with projection: {qc['input_j3_rows']:,}; GRCh38 / GENCODE v50 enforced.",
      "- Source versioned IDs are retained; only separate base IDs are joined. Unmatched IDs retain null expression.",
      "- J3 is a gene-body, transcript-compatible-strand universe; site presence does not establish isoform membership.",
      "", "## Interpretation fence", "", f"**{FENCE}.** GTEx is descriptive adult bulk-tissue context and cannot establish uptake, accessibility, binding, splice modulation, adverse effect, or safety.",
      "", "No claim is made that F10 is safer or riskier than F14 or F18."]
    return "\n".join(lines) + "\n"


def self_test():
    assert split_ensembl("ENSG00000163882.12") == ("ENSG00000163882.12", "ENSG00000163882", "12")
    assert split_ensembl("ENSG00000163882") == ("ENSG00000163882", "ENSG00000163882", "")
    assert split_ensembl("ENSG00000163882.12_PAR_Y") == ("ENSG00000163882.12_PAR_Y", "ENSG00000163882_PAR_Y", "12")
    assert expressed({"Brain_A": 5.0, "Liver": 9.0}, ["Brain_A"], 5.0)
    assert not expressed({"Brain_A": 4.999}, ["Brain_A"], 5.0)


def run(repo):
    out = repo / "conference/model_v2/impact/isef7/m7"
    gtex_path = repo / "conference/model_v2/data/external/gtex_v10/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz"
    scores = repo / "conference/artifacts/item3_energy_variant_scores.tsv"
    sweep = repo / "conference/artifacts/item3_energy_filtered_sweep.tsv"
    j3_dir = Path("/home/dashii/orcd/scratch/feng/model_v2/j3_genome_v1"); gate_path = j3_dir / "gate_report.json"
    shards, declared, gate = validate_j3(j3_dir, gate_path)
    gtex, cns, non_cns, gm = read_gtex(gtex_path); viable = read_viable(scores)
    genes, qc = collect(shards, viable)
    if qc["input_j3_rows"] != gate["rows"]: raise ValueError("streamed J3 rows != gate")
    rows = make_rows(genes, gtex, cns, non_cns); summary = summarize(rows)
    gene_path = out/"m7_per_aso_gene_list.tsv"; summary_path = out/"m7_gene_expression_summary.tsv"
    results_path = out/"M7_RESULTS.md"; blocked_path = out/"M7_BLOCKED.md"; script_path = Path(__file__).resolve()
    write_tsv(gene_path, GENE_FIELDS, rows); write_tsv(summary_path, SUMMARY_FIELDS, summary)
    results_path.write_text(results_md(summary, rows, cns, qc, gm)); blocked_path.write_text("UNBLOCKED, see M7_RESULTS.md\n")
    provenance = dict(generated_utc=datetime.now(timezone.utc).isoformat(), state="[candidate]",
      analysis="bounded descriptive J3 site-gene to GTEx v10 gene-median TPM join",
      inputs={str(gtex_path.relative_to(repo)): {"sha256": sha256(gtex_path)},
        str(scores.relative_to(repo)): {"sha256": sha256(scores)}, str(sweep.relative_to(repo)): {"sha256": sha256(sweep)},
        str(gate_path): {"sha256": sha256(gate_path)}, "j3_shards": declared},
      generated_artifacts={str(script_path.relative_to(repo)): sha256(script_path),
        str(summary_path.relative_to(repo)): sha256(summary_path), str(gene_path.relative_to(repo)): sha256(gene_path),
        str(results_path.relative_to(repo)): sha256(results_path), str(blocked_path.relative_to(repo)): sha256(blocked_path)},
      parameters=dict(asos=list(ASOS), energy_filter_folds=list(FOLDS), tpm_thresholds=[1,5], cns_columns=cns,
        non_cns_rule="any remaining GTEx tissue column", gene_deduplication="fold, ASO, Ensembl base gene ID; retain site count", seeds=None),
      releases={"j3":"GRCh38 / GENCODE v50", "gtex":"Adult GTEx v10 RNA-SeQC v2.4.2; GENCODE v39 per repository plan (not encoded in GCT header)"},
      qc={**qc, "gtex":gm, "viable_variant_counts":{f"{a}_{f}x":len(viable[(a,f)]) for a in ASOS for f in FOLDS}},
      interpretation_fence=FENCE, safety_claim="No claim that F10 is safer or riskier.",
      notes=["J3 SHA-256 values are marker-declared values under the passing 256-shard gate; 91 GB were not rehashed because the slice limit is 10 GB.",
             "Missing expression is null/unmatched, never zero.", "POLR2H effect evidence is literature-only."],
      software={"python":sys.version.split()[0], "pyarrow":pyarrow.__version__})
    (out/"provenance.json").write_text(json.dumps(provenance, indent=2)+"\n")


def main():
    p=argparse.ArgumentParser(); p.add_argument("--repo",type=Path,default=Path(__file__).resolve().parents[5]); p.add_argument("--self-test",action="store_true"); a=p.parse_args()
    self_test() if a.self_test else run(a.repo.resolve())


if __name__ == "__main__": main()
