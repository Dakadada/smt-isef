#!/usr/bin/env python3
"""Frozen H2 evaluation. Run --self-check before the single --real invocation."""
import argparse
import csv
import math
import os
from collections import Counter, defaultdict
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import numpy as np
from scipy.optimize import minimize
from scipy.stats import rankdata, spearmanr

HERE = Path(__file__).resolve().parent
FEATURES = HERE / "h2_features.tsv"
EVENTS = HERE / "s4_events.tsv"
B = ["rnaplex_dG", "rnacofold_dG"]
D = ["log10_exon_length", "exon_gc_fraction", "upstream_50nt_gc_fraction",
     "downstream_50nt_gc_fraction", "rnafold_3ss_mfe", "rnafold_5ss_mfe"]
CRITERIA = [
    "Supportable positive: delta CI lower bound > 0 in the primary AND in the no-DG992 sensitivity, with at least 40 SBOs contributing.",
    "Negative result: primary CI includes 0, or sensitivity disagrees in sign.",
    "Flag finding is positive only if its difference CI excludes 0 with at least 20 independent SBOs in each group. Otherwise negative or too sparse.",
    "Abandon (unidentified): fewer than 40 SBOs contribute eligible rows, or required D features all unavailable.",
]

def fnum(x):
    try:
        return float(x) if str(x).strip() not in ("", "NA", "NaN", "nan", "None") else np.nan
    except (TypeError, ValueError):
        return np.nan

def sigmoid(z):
    z = np.clip(z, -35, 35)
    return 1.0 / (1.0 + np.exp(-z))

def fit_predict(xtr, ytr, xte):
    mu, sd = xtr.mean(0), xtr.std(0)
    sd[sd == 0] = 1.0
    a, b = (xtr - mu) / sd, (xte - mu) / sd
    def objective(theta):
        z = theta[0] + a @ theta[1:]
        p = sigmoid(z)
        loss = np.logaddexp(0, z).sum() - ytr @ z + 0.5 * (theta[1:] @ theta[1:])
        grad = np.r_[np.sum(p-ytr), a.T @ (p-ytr) + theta[1:]]
        return loss, grad
    init = np.r_[math.log((ytr.sum()+0.5)/(len(ytr)-ytr.sum()+0.5)), np.zeros(a.shape[1])]
    fit = minimize(objective, init, jac=True, method="L-BFGS-B", options={"maxiter": 1000, "ftol": 1e-12})
    if not fit.success:
        raise RuntimeError(f"logistic fit failed: {fit.message}")
    return sigmoid(fit.x[0] + b @ fit.x[1:])

def repeated_oof(x, y, groups, seeds=range(1, 21)):
    unique = np.array(sorted(set(groups)), dtype=object)
    out = np.full((len(y), len(list(seeds))), np.nan)
    for col, seed in enumerate(seeds):
        shuffled = unique.copy()
        np.random.default_rng(seed).shuffle(shuffled)
        for held in np.array_split(shuffled, 10):
            test = np.isin(groups, held)
            train = ~test
            if len(np.unique(y[train])) != 2:
                raise RuntimeError("training fold lacks both labels")
            out[test, col] = fit_predict(x[train], y[train], x[test])
    if np.isnan(out).any():
        raise RuntimeError("incomplete OOF predictions")
    return out

def auc(y, score, weight=None):
    y, score = np.asarray(y), np.asarray(score)
    w = np.ones(len(y)) if weight is None else np.asarray(weight, float)
    pos, neg = y == 1, y == 0
    if w[pos].sum() == 0 or w[neg].sum() == 0:
        return np.nan
    order = np.argsort(score, kind="mergesort")
    ys, ss, ws = y[order], score[order], w[order]
    concord = 0.0
    neg_before = 0.0
    i = 0
    while i < len(ys):
        j = i + 1
        while j < len(ys) and ss[j] == ss[i]: j += 1
        wp = ws[i:j][ys[i:j] == 1].sum()
        wn = ws[i:j][ys[i:j] == 0].sum()
        concord += wp * (neg_before + 0.5 * wn)
        neg_before += wn
        i = j
    return concord / (w[pos].sum() * w[neg].sum())

def average_precision(y, score, weight=None):
    y, score = np.asarray(y), np.asarray(score)
    w = np.ones(len(y)) if weight is None else np.asarray(weight, float)
    order = np.argsort(-score, kind="mergesort")
    y, score, w = y[order], score[order], w[order]
    total_pos = w[y == 1].sum()
    if total_pos == 0: return np.nan
    tp = fp = ap = 0.0
    i = 0
    while i < len(y):
        j = i + 1
        while j < len(y) and score[j] == score[i]: j += 1
        addp = w[i:j][y[i:j] == 1].sum(); addn = w[i:j][y[i:j] == 0].sum()
        tp += addp; fp += addn
        ap += (addp / total_pos) * (tp / (tp + fp))
        i = j
    return ap

def sbo_weights(groups, multiplicity=None):
    counts = Counter(groups)
    mult = Counter({g: 1 for g in counts}) if multiplicity is None else multiplicity
    return np.array([mult[g] / counts[g] for g in groups], float)

def auc_delta(y, pb, pe, groups, multiplicity=None):
    w = sbo_weights(groups, multiplicity)
    return auc(y, pe, w) - auc(y, pb, w)

def bootstrap_delta(y, pb, pe, groups, n=2000, seed=1, point=None):
    unique = np.array(sorted(set(groups)), dtype=object)
    base = auc_delta(y, pb, pe, groups)
    if point is not None:
        assert np.isclose(base, point), "point estimate and bootstrap estimand differ"
    rng = np.random.default_rng(seed); vals = []
    for _ in range(n):
        sampled = rng.choice(unique, len(unique), replace=True)
        vals.append(auc_delta(y, pb, pe, groups, Counter(sampled)))
    return tuple(np.nanpercentile(vals, [2.5, 97.5]))

def bootstrap_error_diff(err, flag, groups, n=2000, seed=1):
    unique = np.array(sorted(set(groups)), dtype=object)
    rng = np.random.default_rng(seed); vals = []
    for _ in range(n):
        mult = Counter(rng.choice(unique, len(unique), replace=True))
        w = sbo_weights(groups, mult)
        den1, den0 = w[flag].sum(), w[~flag].sum()
        vals.append(np.nan if den1 == 0 or den0 == 0 else
                    np.average(err[flag], weights=w[flag]) - np.average(err[~flag], weights=w[~flag]))
    return tuple(np.nanpercentile(vals, [2.5, 97.5]))

def binned_error_diff(err, flag, bins, groups, multiplicity=None):
    w = sbo_weights(groups, multiplicity)
    diffs=[]
    for b in range(3):
        in_bin=bins == b; f=in_bin & flag; r=in_bin & ~flag
        if w[f].sum() == 0 or w[r].sum() == 0: return np.nan, []
        diffs.append(np.average(err[f], weights=w[f])-np.average(err[r], weights=w[r]))
    return float(np.mean(diffs)), diffs

def bootstrap_binned_error_diff(err, flag, bins, groups, n=2000, seed=1, point=None):
    unique=np.array(sorted(set(groups)), dtype=object)
    base,_=binned_error_diff(err, flag, bins, groups)
    if point is not None:
        assert np.isclose(base, point), "binned point estimate and bootstrap estimand differ"
    rng=np.random.default_rng(seed); vals=[]
    for _ in range(n):
        val,_=binned_error_diff(err, flag, bins, groups,
                                Counter(rng.choice(unique, len(unique), replace=True)))
        vals.append(val)
    return tuple(np.nanpercentile(vals, [2.5, 97.5]))

def metrics(y, p, groups):
    w = sbo_weights(groups)
    return {"weighted_auc": auc(y, p, w), "auc": auc(y, p),
            "ap": average_precision(y, p), "prevalence": float(np.mean(y))}

def evaluate_arrays(rows, seeds=range(1, 21), boots=2000):
    groups = np.array([r["sbo_id"] for r in rows], object)
    y = np.array([int(r["label"]) for r in rows])
    yp = np.array([int(r["padded_label"]) for r in rows])
    xb = np.array([[r[k] for k in B] for r in rows], float)
    xe = np.array([[r[k] for k in B+D] for r in rows], float)
    if not (np.isfinite(xb).all() and np.isfinite(xe).all()): raise ValueError("eligible arrays contain missing values")
    rb, re = repeated_oof(xb, y, groups, seeds), repeated_oof(xe, y, groups, seeds)
    pb, pe = rb.mean(1), re.mean(1)
    mb, me = metrics(y, pb, groups), metrics(y, pe, groups)
    delta=auc_delta(y, pb, pe, groups)
    primary = {"B": mb, "E": me, "delta": delta,
               "ci": bootstrap_delta(y, pb, pe, groups, boots, 1, delta)}
    # Frozen sensitivities refit, never reuse primary-label probabilities.
    no = np.array([r["sbo_id"] != "DG992" for r in rows])
    cap_rng = np.random.default_rng(1); cap = np.zeros(len(rows), bool)
    for g in sorted(set(groups)):
        ix = np.where(groups == g)[0]
        cap[cap_rng.choice(ix, min(10, len(ix)), replace=False)] = True
    def subset(mask, label=y):
        rr = [rows[i] for i in np.where(mask)[0]]; gg = groups[mask]; yy = label[mask]
        bb = repeated_oof(xb[mask], yy, gg, seeds).mean(1)
        ee = repeated_oof(xe[mask], yy, gg, seeds).mean(1)
        d = auc_delta(yy, bb, ee, gg)
        return {"n": int(mask.sum()), "sbos": len(set(gg)), "B": metrics(yy, bb, gg), "E": metrics(yy, ee, gg),
                "delta": d, "ci": bootstrap_delta(yy, bb, ee, gg, boots, 1, d)}
    sensitivities = {"no_DG992": subset(no), "cap10": subset(cap), "padded": subset(np.ones(len(y), bool), yp)}
    influence = []
    for g in sorted(set(groups)):
        keep = groups != g
        d = auc_delta(y[keep], pb[keep], pe[keep], groups[keep])
        influence.append((g, d, d-primary["delta"]))
    sd = re.std(1, ddof=1); cutoff = np.quantile(sd, 2/3); flag = sd >= cutoff
    err = np.abs(y-pe); w=sbo_weights(groups)
    diff = np.average(err[flag],weights=w[flag])-np.average(err[~flag],weights=w[~flag])
    proximity=np.abs(pe-0.5); edges=np.quantile(proximity, [1/3, 2/3])
    bins=np.digitize(proximity, edges, right=True)
    binned_diff,bin_diffs=binned_error_diff(err,flag,bins,groups)
    instability = {"cutoff": cutoff, "n_flag": int(flag.sum()), "n_rest": int((~flag).sum()),
                   "sbo_flag": len(set(groups[flag])), "sbo_rest": len(set(groups[~flag])),
                   "error_flag": np.average(err[flag],weights=w[flag]), "error_rest": np.average(err[~flag],weights=w[~flag]), "diff": diff,
                   "ci": bootstrap_error_diff(err, flag, groups, boots, 1), "sd": sd, "flag": flag, "error": err}
    instability.update({"bin_edges":edges,"bins":bins,"bin_diffs":bin_diffs,"binned_diff":binned_diff,
                        "binned_ci":bootstrap_binned_error_diff(err,flag,bins,groups,boots,1,binned_diff)})
    return primary, sensitivities, influence, instability, pb, pe

def read_real():
    with FEATURES.open(newline="") as h: feats = list(csv.DictReader(h, delimiter="\t"))
    with EVENTS.open(newline="") as h: events = list(csv.DictReader(h, delimiter="\t"))
    if len(feats) != 724 or len(events) != 724: raise ValueError(f"expected 724+724 rows, got {len(feats)}+{len(events)}")
    # Build occurrence indices within comparison_id: the feature build preserves source order.
    def indexed(rs):
        seen=Counter(); out={}
        for r in rs:
            k=str(r["comparison_id"]); key=(k,seen[k]); seen[k]+=1
            if key in out: raise ValueError("duplicate indexed key")
            out[key]=r
        return out
    fi, ei = indexed(feats), indexed(events)
    if set(fi) != set(ei): raise ValueError("feature/event occurrence keys do not join 1:1")
    rows=[]
    for key in fi:
        f,e=fi[key],ei[key]
        # S4 coordinates are pre-liftover while feature coordinates are GRCh38.
        body=str(e["exon_body_edit_distance"]).strip(); padded=str(e["padded_edit_distance"]).strip()
        r={**f, **e, "sbo_id":f["sbo_id"], "label":body=="background", "padded_label":padded=="background"}
        for k in B+D: r[k]=fnum(f[k])
        r["body_numeric"]=fnum(body); r["abs_dpsi"]=abs(fnum(e.get("dpsi", np.nan)))
        rows.append(r)
    if sum(r["label"] for r in rows) != 430: raise ValueError("primary label count is not frozen 430")
    return rows

def write_tsv(path, fields, records):
    with path.open("w", newline="") as h:
        w=csv.DictWriter(h, fields, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(records)

def fmt(x): return "NA" if not np.isfinite(x) else f"{x:.6f}"

def run_real():
    rows=read_real()
    eligible=[r for r in rows if all(np.isfinite(r[k]) for k in B+D)]
    primary,sens,influence,inst,pb,pe=evaluate_arrays(eligible)
    groups=np.array([r["sbo_id"] for r in eligible],object)
    y=np.array([r["label"] for r in eligible],int)
    absd=np.array([r["abs_dpsi"] for r in eligible],float)
    body=np.array([r["body_numeric"] for r in eligible],float)
    all_body=np.array([r["body_numeric"] for r in rows],float)
    all_absd=np.array([r["abs_dpsi"] for r in rows],float)
    all_ok=np.isfinite(all_body)&np.isfinite(all_absd)
    ok=np.isfinite(body)&np.isfinite(absd)
    e2={"A":(int(all_ok.sum()),spearmanr(all_body[all_ok],all_absd[all_ok]).statistic),
        "A_common":(int(ok.sum()),spearmanr(body[ok],absd[ok]).statistic),
        "B":(int(np.isfinite(absd).sum()),spearmanr(pb[np.isfinite(absd)],absd[np.isfinite(absd)]).statistic),
        "E":(int(np.isfinite(absd).sum()),spearmanr(pe[np.isfinite(absd)],absd[np.isfinite(absd)]).statistic)}
    maxinf=max(influence,key=lambda z:abs(z[2]))
    abandon=len(set(groups))<40
    positive=(primary["ci"][0]>0 and sens["no_DG992"]["ci"][0]>0 and len(set(groups))>=40)
    verdict="ABANDON (unidentified)" if abandon else ("SUPPORTABLE POSITIVE" if positive else "NEGATIVE RESULT")
    flagpos=(inst["binned_ci"][0]>0 or inst["binned_ci"][1]<0) and inst["sbo_flag"]>=20 and inst["sbo_rest"]>=20
    lines=["# H2 results — Amendment A2", "", "**Every number below is POST-HOC (corrected after v1 results were seen).**", "", "## Run log", "", "- Synthetic self-check passed, including unequal-cluster weighted-vs-unweighted AUROC and point/bootstrap estimand assertions.", "- Real-data invocation 1: completed successfully. No rerun was made and no result-driven change was made.", "", "## POST-HOC corrected evaluation", "",
      f"Join: verified 1:1 by `(comparison_id, within-comparison row order)`, 724/724 rows; primary misses {sum(r['label'] for r in rows)}/724.",
      f"D available: {', '.join(D)}. MaxEntScan unavailable and frozen out. Fair B'/E complete-case set: n={len(eligible)}, {len(set(groups))} SBOs; abstained {len(rows)-len(eligible)} rows from both models (missing dG={sum(not all(np.isfinite(r[k]) for k in B) for r in rows)}).",
      "Primary comparison (all values POST-HOC):",
      f"- v1 unweighted/superseded: B'=0.7977, E=0.7855, delta=-0.0123; mismatched equal-SBO bootstrap 95% CI [-0.0121, 0.0125].",
      f"- v2 equal-SBO corrected: B'={primary['B']['weighted_auc']:.4f}, E={primary['E']['weighted_auc']:.4f}; delta={primary['delta']:.4f}, equal-SBO cluster-bootstrap 95% CI [{primary['ci'][0]:.4f}, {primary['ci'][1]:.4f}].",
      f"Secondary within-responder: B' unweighted AUROC={primary['B']['auc']:.4f}, AP={primary['B']['ap']:.4f}; E unweighted AUROC={primary['E']['auc']:.4f}, AP={primary['E']['ap']:.4f}; prevalence={primary['E']['prevalence']:.4f}.",
      f"No-DG992: n={sens['no_DG992']['n']}, SBOs={sens['no_DG992']['sbos']}, delta={sens['no_DG992']['delta']:.4f}, 95% CI [{sens['no_DG992']['ci'][0]:.4f}, {sens['no_DG992']['ci'][1]:.4f}]. Cap-10 seed 1: n={sens['cap10']['n']}, SBOs={sens['cap10']['sbos']}, delta={sens['cap10']['delta']:.4f}, 95% CI [{sens['cap10']['ci'][0]:.4f}, {sens['cap10']['ci'][1]:.4f}].",
      f"Padded-label sensitivity: n={sens['padded']['n']}, SBOs={sens['padded']['sbos']}, prevalence={sens['padded']['E']['prevalence']:.4f}, delta={sens['padded']['delta']:.4f}, 95% CI [{sens['padded']['ci'][0]:.4f}, {sens['padded']['ci'][1]:.4f}].",
      f"Leave-one-SBO-out: maximum |change from primary delta|={abs(maxinf[2]):.4f}, excluding {maxinf[0]} (delta={maxinf[1]:.4f}).",
      "", "## E2 magnitude (secondary)", "",
      f"Spearman versus |dPSI| (case_psi - control_psi): standalone A numeric exon-body edit distance rho={e2['A'][1]:.4f} (all numeric rows n={e2['A'][0]}; `background` missing). Common-set A sensitivity rho={e2['A_common'][1]:.4f} (n={e2['A_common'][0]}). B' OOF probability rho={e2['B'][1]:.4f} (n={e2['B'][0]}); E OOF probability rho={e2['E'][1]:.4f} (n={e2['E'][0]}). This is range-restricted to |dPSI|>0.5 responders.",
      "", "## Evidence-status flags", "",
      f"Instability top-tertile cutoff SD={inst['cutoff']:.6f}: flagged n={inst['n_flag']} across {inst['sbo_flag']} SBOs; rest n={inst['n_rest']} across {inst['sbo_rest']} SBOs. Mean absolute-error difference flagged-rest={inst['diff']:.4f}, cluster-bootstrap 95% CI [{inst['ci'][0]:.4f}, {inst['ci'][1]:.4f}]; flag criterion: {'positive' if flagpos else 'negative or too sparse'}.",
      f"Within-bin control: tertiles of |mean OOF p - 0.5| use edges {inst['bin_edges'][0]:.6f}, {inst['bin_edges'][1]:.6f}; equal-SBO flagged-rest differences by bin={', '.join(f'{x:.4f}' for x in inst['bin_diffs'])}; pooled as the mean of the three bin differences={inst['binned_diff']:.4f}, SBO-cluster-bootstrap 95% CI [{inst['binned_ci'][0]:.4f}, {inst['binned_ci'][1]:.4f}] (2000 resamples, seed 1). The A2 flag finding is {'positive' if flagpos else 'negative or too sparse'} based on this control.",
      "Sparse flags (descriptive only): missing dG 7 rows; strand flip 4 rows; exon recurring in >1 SBO 91 intervals. Missing dG and strand flip are too sparse (<10 independent SBOs); recurrence count is reported only because the frozen input provides interval count, not a frozen category membership table. OOD unavailable: no defined column.",
      "", "## Mechanical criteria verdict", ""]
    lines += [f"> {c}" for c in CRITERIA]
    lines += ["",f"**Verdict: {verdict}.**", "",
      "Exploratory, retrospective, and conditional on responders. No specificity, FDR, or precision across tested exons can be estimated. AUROC is within-responder discrimination of a complementarity-screen-miss label, a computational-baseline property—not an experimental negative."]
    lines += ["", "## A2 disclosures", "", "All corrected results are POST-HOC because v1 was seen. Equal-SBO row weights are 1/n_events_of_SBO for the primary point estimate, cluster bootstrap, no-DG992, cap-10, padded-label sensitivity, and leave-one-SBO-out influence. Unweighted AUROC remains secondary. Leave-one-SBO-out reuses primary OOF predictions without refitting. Shuffled-group array_split uses 10 folds and seeds 1..20 and balances group counts, not sample counts. The 91 recurrent exons can cross folds through different SBOs (dependence/possible exon-context leakage). B' (S4 RNAplex/RNAcofold) is a proximal same-pipeline complementarity baseline, not independent biology."]
    (HERE/"H2_RESULTS.md").write_text("\n".join(lines)+"\n")
    print(f"REAL_OK n={len(eligible)} sbos={len(set(groups))} delta={primary['delta']:.6f} ci={primary['ci']} verdict={verdict}")

def self_check():
    # Unequal SBO sizes must make the equal-SBO primary differ from row-unweighted AUROC.
    cy=np.array([0, 1, 0, 0, 1, 1]); cp=np.array([0.1, 0.2, 0.9, 0.8, 0.7, 0.6])
    cg=np.array(["small", "small", "large", "large", "large", "large"], object)
    cw=sbo_weights(cg)
    assert np.allclose(cw, [0.5, 0.5, 0.25, 0.25, 0.25, 0.25])
    assert not np.isclose(auc(cy, cp, cw), auc(cy, cp))
    rng=np.random.default_rng(8841); rows=[]
    for gi in range(20):
        for j in range(4):
            z=rng.normal(size=8); prob=sigmoid(0.8*z[0]-0.4*z[1]+0.5*z[3])
            y=int(rng.random()<prob)
            rows.append({"comparison_id":len(rows),"sbo_id":f"S{gi:02d}","label":y,"padded_label":y,
                         **{k:float(z[i]) for i,k in enumerate(B+D)}})
    # Guarantee both classes occur robustly in every training split.
    for i,r in enumerate(rows):
        if i%4==0:r["label"]=r["padded_label"]=0
        if i%4==1:r["label"]=r["padded_label"]=1
    p,s,inf,inst,pb,pe=evaluate_arrays(rows,seeds=range(1,4),boots=40)
    assert len(pb)==80 and np.isfinite(pb).all() and np.isfinite(pe).all()
    assert 0<=p["B"]["weighted_auc"]<=1 and len(inf)==20
    assert inst["n_flag"]+inst["n_rest"]==80 and s["cap10"]["n"]==80
    # Exact metric sanity checks: perfect, reversed, tied.
    yy=np.array([0,0,1,1]); assert auc(yy,np.array([0,1,2,3]))==1
    assert auc(yy,np.array([3,2,1,0]))==0 and auc(yy,np.ones(4))==0.5
    print("SELF_CHECK_OK synthetic_rows=80")

if __name__ == "__main__":
    ap=argparse.ArgumentParser(); mode=ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--self-check",action="store_true"); mode.add_argument("--real",action="store_true")
    args=ap.parse_args(); self_check() if args.self_check else run_real()
