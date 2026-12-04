"""Stage 3: execute exactly the design frozen in FREEZE.md. Read-only on repo; writes only to wang3/."""
import sys, os, re, json, math, hashlib, random
import RNA

SCR = os.path.dirname(os.path.abspath(__file__))
GB = "/home/dashii/orcd/pool/smt-isef-data/sequences/SMN2_NG_008728.gb"
WIN798 = os.path.join(SCR, "..", "wang2", "win798.txt")
PROF = os.path.join(SCR, "work", "dmso_profile.tsv")
OUT = os.path.join(SCR, "out")
os.makedirs(OUT, exist_ok=True)

TEMP = 37.0
SEED = 20261129
BLOCK = 18
NBOOT = 10000

# ---------- sequence ----------
def load_ref():
    s, on = [], False
    for line in open(GB):
        if line.startswith("ORIGIN"):
            on = True; continue
        if on:
            if line.startswith("//"): break
            s.append(re.sub(r"[^A-Za-z]", "", line))
    return "".join(s).upper()

REF = load_ref()
assert len(REF) == 35073, len(REF)

CONTEXTS = {  # id -> (ref_start, ref_end)  1-based inclusive
    "C798":  (31799, 32596),
    "A276":  (31891, 32166),
    "C1798": (30999, 32596),
}
AMP_REF_START, AMP_REF_END = 31891, 32166   # amplicon# 1..276

ctx_seq = {}
for cid, (a, b) in CONTEXTS.items():
    dna = REF[a-1:b]
    ctx_seq[cid] = dna.replace("T", "U")
    assert len(dna) == b - a + 1

# frozen-hash check on C798
w798 = open(WIN798).read().strip()
assert w798 == REF[31799-1:32596], "win798 mismatch"
assert hashlib.sha256(w798.encode()).hexdigest() == \
    "b7ab0f72c0a3d8a8abb1faf5f0dc4ab80c902e03b63cfa3eebea9284d20d4f89"

# ---------- SHAPE data ----------
rows = [l.rstrip("\n").split("\t") for l in open(PROF)]
amp_no = [int(r[0]) for r in rows]
amp_base = [r[1] for r in rows]
react = [float(r[2]) for r in rows]
assert amp_no == list(range(1, 277))
assert "".join(amp_base) == ctx_seq["A276"], "amplicon base string != reference slice"

CORE = [i for i in range(276) if 24 <= amp_no[i] <= 253 and react[i] != -999.0]
ALLS = [i for i in range(276) if react[i] != -999.0]
assert len(CORE) == 230 and len(ALLS) == 271

# ---------- models ----------
def global_unpaired(seq, max_span=None):
    md = RNA.md()
    md.temperature = TEMP
    if max_span is not None:
        md.max_bp_span = max_span
    fc = RNA.fold_compound(seq, md)
    _, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    fc.pf()
    bpp = fc.bpp()
    n = len(seq)
    paired = [0.0] * (n + 1)
    for i in range(1, n + 1):
        for j in range(i + 1, n + 1):
            p = bpp[i][j]
            if p:
                paired[i] += p; paired[j] += p
    return [max(0.0, min(1.0, 1.0 - paired[i])) for i in range(1, n + 1)], mfe

def local_unpaired(seq, W, L):
    RNA.cvar.temperature = TEMP
    md = RNA.md(); md.temperature = TEMP
    up = RNA.pfl_fold_up(seq, 1, W, L)
    n = len(seq)
    return [float(up[i][1]) for i in range(1, n + 1)]

# ---------- stats ----------
def ranks(v):
    o = sorted(range(len(v)), key=lambda i: v[i]); r = [0.0] * len(v); i = 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and v[o[j+1]] == v[o[i]]: j += 1
        m = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1): r[o[k]] = m
        i = j + 1
    return r

def pearson(a, b):
    n = len(a); ma = sum(a)/n; mb = sum(b)/n
    num = sum((a[i]-ma)*(b[i]-mb) for i in range(n))
    da = sum((a[i]-ma)**2 for i in range(n)); db = sum((b[i]-mb)**2 for i in range(n))
    if da == 0 or db == 0: return float("nan")
    return num / math.sqrt(da*db)

def spearman(x, y):
    return pearson(ranks(x), ranks(y))

def blocks_of(idx):
    return [idx[i:i+BLOCK] for i in range(0, len(idx), BLOCK)]

def boot_ci(x, y, idx_local=None, seed=SEED, paired_y2=None):
    """block bootstrap on contiguous blocks of positions. x,y are aligned lists over idx_local order.
    If paired_y2 given, also returns CI of spearman(x,y)-spearman(paired_y2,y) difference."""
    bl = blocks_of(list(range(len(x))))
    rng = random.Random(seed)
    rs, ds = [], []
    nb = len(bl)
    for _ in range(NBOOT):
        sel = []
        while len(sel) < len(x):
            sel.extend(bl[rng.randrange(nb)])
        sel = sel[:len(x)]
        xs = [x[i] for i in sel]; ys = [y[i] for i in sel]
        r = spearman(xs, ys)
        rs.append(r)
        if paired_y2 is not None:
            r2 = spearman([paired_y2[i] for i in sel], ys)
            ds.append(r - r2)
    rs.sort()
    lo, hi = rs[int(0.025*NBOOT)], rs[int(0.975*NBOOT)]
    out = (lo, hi, nb)
    if paired_y2 is not None:
        ds.sort()
        out = out + (ds[int(0.025*NBOOT)], ds[int(0.975*NBOOT)])
    return out

# ---------- regions (amplicon#, inclusive) ----------
REGIONS = {
    "FULL":      None,
    "EXON7":     (109, 162),
    "ISS_N1":    (172, 186),
    "TSL2":      (146, 164),
    "TSL3":      (173, 211),
    "TSL3_CORE": (195, 203),
    "TSL1_W":    (95, 115),
    "TSL1_S":    (109, 130),
    "ISTL1_5P":  (165, 172),
    "ISTL2_5P":  (212, 220),
    "SS5":       (160, 168),
    "GC_CORE":   (169, 176),
}
SMALL = {"ISS_N1","TSL2","TSL3_CORE","ISTL1_5P","ISTL2_5P","SS5","GC_CORE"}

MODELS = [("plfold_W80_L40", ("plfold", 80, 40)),
          ("plfold_W120_L60", ("plfold", 120, 60)),
          ("plfold_W200_L100", ("plfold", 200, 100)),
          ("rnafold_global", ("global", None, None))]
EXTRA = [("rnafold_span150", ("global", 150, None))]

pred = {}   # (model, ctx) -> list over amplicon index 0..275 of P(unpaired)
meta = {}
for cid in CONTEXTS:
    seq = ctx_seq[cid]
    off = AMP_REF_START - CONTEXTS[cid][0]          # 0-based offset of amplicon start in context
    assert seq[off:off+276] == ctx_seq["A276"]
    todo = list(MODELS) + (EXTRA if cid == "C798" else [])
    for mname, (kind, p1, p2) in todo:
        if kind == "plfold":
            v = local_unpaired(seq, p1, p2)
        else:
            v, mfe = global_unpaired(seq, p1)
            meta[(mname, cid)] = {"mfe_kcal": mfe}
        pred[(mname, cid)] = v[off:off+276]
        print("done", mname, cid, "n", len(v), flush=True)

json.dump({"contexts": {k: {"ref": CONTEXTS[k], "len": len(ctx_seq[k]),
                            "sha256_rna": hashlib.sha256(ctx_seq[k].encode()).hexdigest()}
                        for k in CONTEXTS},
           "mfe": {f"{m}|{c}": v["mfe_kcal"] for (m, c), v in meta.items()},
           "vienna": RNA.__version__, "temperature": TEMP},
          open(os.path.join(OUT, "provenance.json"), "w"), indent=1)

# ---------- main table ----------
res = []
for (mname, cid), v in sorted(pred.items()):
    for setname, idx in (("CORE", CORE), ("ALL", ALLS)):
        for rname, rng_ in REGIONS.items():
            if rng_ is None:
                sel = idx
            else:
                a, b = rng_
                sel = [i for i in idx if a <= amp_no[i] <= b]
            if len(sel) < 5:
                continue
            x = [v[i] for i in sel]; y = [react[i] for i in sel]
            rho = spearman(x, y)
            row = {"model": mname, "context": cid, "set": setname, "region": rname,
                   "n": len(sel), "rho": rho}
            if rname == "FULL" or (rname not in SMALL and len(sel) >= 2*BLOCK):
                lo, hi, nb = boot_ci(x, y)[:3]
                row.update({"ci_lo": lo, "ci_hi": hi, "nblocks": nb})
            res.append(row)

# local vs global paired differences (CORE, FULL and large regions)
diffs = []
for cid in CONTEXTS:
    g = pred[("rnafold_global", cid)]
    for mname, _ in MODELS[:3]:
        l = pred[(mname, cid)]
        for rname in ("FULL", "EXON7", "TSL3"):
            sel = CORE if rname == "FULL" else [i for i in CORE if REGIONS[rname][0] <= amp_no[i] <= REGIONS[rname][1]]
            if len(sel) < 2*BLOCK: continue
            x = [l[i] for i in sel]; y = [react[i] for i in sel]; x2 = [g[i] for i in sel]
            lo, hi, nb, dlo, dhi = boot_ci(x, y, sel, paired_y2=x2)
            diffs.append({"context": cid, "local": mname, "region": rname, "n": len(sel),
                          "rho_local": spearman(x, y), "rho_global": spearman(x2, y),
                          "drho": spearman(x, y) - spearman(x2, y), "drho_ci": [dlo, dhi], "nblocks": nb})
# span contrast
g798 = pred[("rnafold_global", "C798")]; s150 = pred[("rnafold_span150", "C798")]
x = [s150[i] for i in CORE]; y = [react[i] for i in CORE]; x2 = [g798[i] for i in CORE]
lo, hi, nb, dlo, dhi = boot_ci(x, y, CORE, paired_y2=x2)
span = {"region": "FULL", "set": "CORE", "n": len(CORE),
        "rho_span150": spearman(x, y), "rho_unrestricted": spearman(x2, y),
        "drho_span150_minus_unrestricted": spearman(x, y) - spearman(x2, y),
        "drho_ci": [dlo, dhi], "rho_pred_pred": spearman(x, x2)}

# model-model agreement on CORE (primary context)
mm = {}
keys = [m for m, _ in MODELS] + ["rnafold_span150"]
for i, a in enumerate(keys):
    for b in keys[i+1:]:
        mm[f"{a}|{b}"] = spearman([pred[(a, "C798")][k] for k in CORE],
                                  [pred[(b, "C798")][k] for k in CORE])
# cross-context agreement of predictions
cc = {}
for m, _ in MODELS:
    for ca, cb in (("C798", "A276"), ("C798", "C1798"), ("A276", "C1798")):
        cc[f"{m}|{ca}-{cb}"] = spearman([pred[(m, ca)][k] for k in CORE],
                                        [pred[(m, cb)][k] for k in CORE])

# spatial residuals (20-nt windows) for primary context
def scaled_ranks(v):
    r = ranks(v); n = len(r); return [(x - 1) / (n - 1) for x in r]
resid = {}
for mname in ("plfold_W120_L60", "rnafold_global", "rnafold_span150"):
    v = pred[(mname, "C798")]
    rx = scaled_ranks([v[i] for i in CORE]); ry = scaled_ranks([react[i] for i in CORE])
    d = [rx[k] - ry[k] for k in range(len(CORE))]
    wins = []
    for s in range(0, len(CORE), 20):
        ch = list(range(s, min(s+20, len(CORE))))
        if len(ch) < 10: continue
        wins.append({"amp_start": amp_no[CORE[ch[0]]], "amp_end": amp_no[CORE[ch[-1]]],
                     "n": len(ch), "mean_resid": sum(d[k] for k in ch)/len(ch)})
    resid[mname] = wins

json.dump({"rho_table": res, "local_vs_global": diffs, "span_contrast": span,
           "model_model_rho_C798_CORE": mm, "pred_cross_context_rho_CORE": cc,
           "residual_windows_C798": resid,
           "freeze_sha256_at_run": hashlib.sha256(open(os.path.join(SCR, "FREEZE.md"), "rb").read()).hexdigest()},
          open(os.path.join(OUT, "results.json"), "w"), indent=1)
print("WROTE", os.path.join(OUT, "results.json"))
