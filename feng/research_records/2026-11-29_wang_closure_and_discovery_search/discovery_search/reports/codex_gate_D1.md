# D1 feasibility gate: KATMAP × OpenSplice

**Gate verdict: FAIL. D1 as framed stops.**

The required threshold was at least **3 of KATMAP’s 5 cis-validated factors** having a validated element inside an OpenSplice actually assayed window.

Observed intersection:

- Factors surviving: **0/5**
- Validated target exons surviving: **0/5**
- Independently tested SRE regions surviving: **0/7**
- Mutant reporter constructs surviving: **0/8**

This is an exon-level zero: none of the five validated exons occurs among OpenSplice’s 608 assayed exons. Consequently, none of their validated elements can be tested against OpenSplice, regardless of the precise within-exon SRE coordinates.

No effect analysis or modelling was performed.

## 1. KATMAP position-specific coefficients

### Availability

**VERIFIED-OPENED.**

The KATMAP paper defines an “activity map” as position-specific coefficients assigning enhancing activity above zero or suppressing activity below zero around the 3′ and 5′ splice sites. Models score **200 nt on the intronic side and 60 nt on the exonic side** of each splice site. Coefficients are shared across exons, spatially smoothed, and represented by posterior samples and credible intervals. [KATMAP article](https://www.nature.com/articles/s41587-025-02881-9)

The public locations are:

1. [Zenodo DOI 10.5281/zenodo.15298341](https://doi.org/10.5281/zenodo.15298341)

   - Resolves to record **15298342**.
   - One file: `KatmapModels.zip`
   - Size: **478,356,764 bytes**
   - Zenodo metadata licence: **MIT**
   - No explicit version string in the API metadata.
   - **Manifest VERIFIED-OPENED; archive NOT DOWNLOADED** because it violates the 50 MB limit.

2. [GitLab KATMAP repository](https://gitlab.com/LaptopBiologist/katmap)

   - Repository licence file: **Apache License 2.0**
   - Inspected `main` at commit  
     `a8507c22628a4d67a2d4656ab826c63960c448b7`, committed 2025-11-03.
   - The DOI does **not** pin this Git commit; identity of the GitLab models and the oversized Zenodo archive was not checksum-verified.
   - `.katmap` is documented as a **gzip-compressed Python `dill` pickle** intended for loading with `KatmapModel.load()`.
   - Each model contains the motif model, posterior sample, posterior summary, `activity_coefficients_0` through at least `activity_coefficients_51`, intronic/exonic-window settings, and methods for positional impact and regulation.

### Small files actually opened

| Model | Cell line / motif | Compressed bytes |
|---|---:|---:|
| `QKI_HepG2_PWM.katmap` | HepG2 / PWM | 1,813,168 |
| `RBFOX2_HepG2_RBPamp.katmap` | HepG2 / RBPamp | 1,605,241 |
| `DAZAP1_HepG2_RBPamp.katmap` | HepG2 / RBPamp | 1,979,315 |
| `PCBP1_HepG2_PWM.katmap` | HepG2 / PWM | 1,856,537 |
| `HNRNPC_K562_RBPamp.katmap` | K562 / RBPamp | 1,868,511 |

All five were **VERIFIED-OPENED** as gzip/dill files. Safe string-level inspection confirmed the activity-coefficient and posterior fields; the pickles were not executed.

The `best_model_per_SF` directory contains **16 model files**:

DAZAP1, HNRNPC, HNRNPF, HNRNPH1, HNRNPK, HNRNPL, MATR3, PCBP1, PTBP1, PUF60, QKI, RBFOX2, SRSF1, SRSF7, TRA2AB and U2AF2.

The paper reports **18 SFs** with significant activity among 35 tested: 9 enhancing, 6 repressing and 3 with both activities; 14 had both K562 and HepG2 data. Thus the paper’s 18-factor result and the repository’s 16 “best model” files are not identical denominators. **VERIFIED-OPENED.**

### Reproducibility judgment

**Usable, with qualifications.**

The individual GitLab files are small and contain the required posterior activity coefficients in an executable model format, with documented loading and scoring code. However:

- they are not plain tabular coefficient files;
- loading requires KATMAP and its Python dependencies;
- GitLab uses Apache-2.0 while Zenodo metadata says MIT;
- the DOI pins the oversized deposit, not the inspected Git commit;
- exact GitLab-versus-Zenodo file identity remains **UNVERIFIED**.

## 2. KATMAP’s five-factor cis validation

Supplementary Table 5 was fetched directly from the publisher and opened:

- `41587_2025_2881_MOESM7_ESM.xlsx`
- **15,729 bytes**
- SHA-256: `176fc7d4c2cd063a5ad9dc65f2a51ed34e82a2e96700358d10daf9f5f8ac7dc6`
- [Publisher article and supplements](https://www.nature.com/articles/s41587-025-02881-9)

Figure 4 source data was also opened:

- `41587_2025_2881_MOESM10_ESM.xlsx`
- **22,445 bytes**
- SHA-256: `820c08733a3436e20842d390289b3ee1fcab4101bca4b34bef35c2f658379fda`

### Assay

**VERIFIED-OPENED.**

- Reporter: RHCglo minigene.
- Inserts: target exon plus **250 nt upstream and 250 nt downstream intron**.
- Cells: HepG2.
- Perturbation: factor-specific siRNA versus control siRNA.
- Readout: semiquantitative RT–PCR, 3% agarose gel, ImageJ band quantification, PSI from inclusion/(inclusion + skipping).
- Replication: **three biological replicates**.
- Exception: the PCBP1 upstream mutant was tested once, without the siRNA step, and excluded from later experiments because it altered 3′ splice-site strength.

### Validated targets and results

Coordinates below are Supplementary Table 5’s **hg19/GRCh37** half-open intervals.

| Factor | Target | Transcript | hg19 exon interval | Tested SRE region | No-KD WT → mutant PSI | Main-text interpretation |
|---|---|---|---:|---|---:|---|
| QKI | NF2 exon 16 | NM_016418 | chr22:30079009–30079053 | downstream | 37.70 → 20.98 | Expected decrease; comparable to QKI KD |
| RBFOX2 | EPB41 exon 15 | NM_203342 | chr1:29386934–29386996 | downstream | 42.72 → 29.33 | Expected decrease |
| DAZAP1 | MBNL1 exon 6 | NM_207293 | chr3:152164493–152164546 | upstream, plural sites | 71.63 → 58.41 | Expected decrease; larger than KD |
| PCBP1 | SELENBP1 exon 7 | NM_003944 | chr1:151338751–151338929 | upstream | 59.63 → 98.58 | Opposite prediction; single replicate and PPT/3′SS-confounded |
| PCBP1 | SELENBP1 exon 7 | NM_003944 | same | downstream | 59.63 → 54.26 | Moderate expected decrease |
| HNRNPC | HNRNPC exon 2 | NM_004500 | chr14:21731470–21731495 | upstream | 64.39 → 98.88 | Expected derepression |
| HNRNPC | HNRNPC exon 2 | NM_004500 | same | downstream | 64.39 → 95.34 | Expected derepression |
| HNRNPC | HNRNPC exon 2 | NM_004500 | same | both | 64.39 → 100.00 | Expected derepression; not an independent third site |

The source data’s SD and SE imply **n=3** for all listed quantitative comparisons except the PCBP1 upstream construct.

The main text summarizes the result as **7 of 8 mutant reporters changing inclusion in the expected direction**. **VERIFIED-OPENED.**

### Exact mutations and positions

Supplementary Table 5 supplies the complete wild-type and mutant insert sequences but does **not** provide a dedicated SRE-coordinate column or explicitly label every mutated nucleotide relative to the splice sites.

Unambiguous sequence comparison established:

- HNRNPC upstream: changes at approximately **−21/−20 and −14**.
- HNRNPC downstream: changes around **+19 to +22**.
- PCBP1 upstream mutations lie between approximately **−33 and −4**.
- PCBP1 downstream mutations begin around **+10** and extend beyond the OpenSplice +25 limit.

For QKI, RBFOX2 and DAZAP1, the full sequences are open, but repeated low-complexity sequence and an apparent one-base construct-prefix discrepancy make an exact automated alignment non-unique. The paper itself identifies their locations only as downstream, downstream and upstream, respectively. Their exact nucleotide-level SRE coordinates are therefore **UNVERIFIED**, not guessed.

This uncertainty cannot change the gate because the corresponding exons themselves are absent from OpenSplice.

## 3. OpenSplice’s actually assayed windows

### Manifest and permissible metadata

**VERIFIED-OPENED.**

[Figshare record 32337414, version 5](https://figshare.com/articles/dataset/OpenSplice_the_impact_of_half_a_million_mutations_on_the_alternative_splicing_of_600_human_exons/32337414)

- Licence: **CC BY 4.0**
- Version: **5**
- Files: **19**
- Total record size: **6,764,403,464 bytes**

Relevant files:

| File | Bytes | Action |
|---|---:|---|
| Master table `.tsv.gz` | 425,453,242 | Not downloaded; prohibited |
| Exon metadata TSV | 6,220,008 | Downloaded and opened |
| Variant metadata TSV | 182,758,966 | Not downloaded; prohibited |
| Predictor exon metadata | 6,220,008 | Opened |
| Remaining barcode/predictor files | 6 KB–1.68 GB | Not needed or over limit |

The exon metadata contained exactly **608 unique Ensembl exon IDs**.

### Geometry

The preprint and data agree:

- **70 nt upstream intron**
- entire target exon
- **25 nt downstream intron**
- saturation mutagenesis across that complete region
- HEK293T cells
- biological triplicate
- FAS minigene backbone

OpenSplice reports **598,953 measured variants around 608 exons**, including 310,405 substitutions. [Europe PMC preprint record](https://europepmc.org/article/PPR/PPR1237626)

**VERIFIED-OPENED.**

## 4. Coordinate resolution and intersection

KATMAP Table 5 coordinates were converted from GRCh37/hg19 to GRCh38 using the Ensembl REST assembly mapper. OpenSplice exon IDs were independently resolved through Ensembl REST; **591/608** current IDs resolved, while 17 returned no current record.

| Factor | KATMAP target | GRCh38 mapped exon interval | OpenSplice exact exon | Intersection |
|---|---|---:|---|---:|
| QKI | NF2 exon 16 | chr22:29683021–29683064 | absent; OpenSplice has no currently resolved chr22 exon at all | 0 |
| RBFOX2 | EPB41 exon 15 | chr1:29060423–29060484 | absent | 0 |
| DAZAP1 | MBNL1 exon 6 | chr3:152446705–152446757 | absent | 0 |
| PCBP1 | SELENBP1 exon 7 | chr1:151366276–151366453 | absent | 0 |
| HNRNPC | HNRNPC exon 2 | chr14:21263312–21263336 | absent | 0 |

Checks performed:

1. exact GRCh38 coordinate matching, including ±1 coordinate-convention tolerance;
2. exact exon-sequence search within all 608 OpenSplice `wt_seq` fields;
3. exact complete-window sequence search;
4. bulk Ensembl lookup of OpenSplice exon identifiers and chromosome coordinates.

All four routes yielded **zero matches**. **VERIFIED-OPENED.**

Therefore:

- QKI: **0/1 validated exon; 0 elements**
- RBFOX2: **0/1; 0**
- DAZAP1: **0/1; 0**
- PCBP1: **0/1; 0/2 regions**
- HNRNPC: **0/1; 0/2 independent regions**

## 5. Compatibility assessment

| Feature | KATMAP validation/models | OpenSplice | Compatibility |
|---|---|---|---|
| Exon identifiers | RefSeq NM transcripts and hg19 coordinates | Ensembl exon IDs and GRCh38 coordinates | Convertible, but no target overlap |
| Genome build | hg19/GRCh37 | GRCh38 | Requires lift-over |
| Strand | Transcript-oriented KATMAP sequence | genomic coordinates plus strand | Manageable with reverse-complement handling |
| Model window | 200 intronic / 60 exonic nt at each splice site | 70 upstream / full exon / 25 downstream | Only partial positional coverage |
| Trans context | ENCODE KD in K562/HepG2 | No factor KD | Different endpoint |
| Cis-validation context | HepG2, RHCglo reporter | HEK293T, FAS reporter | Cell and backbone mismatch |
| Measured outcome | RT–PCR PSI after site mutation and/or factor KD | barcode-sequenced PSI after saturation mutation | Same broad outcome, different assay |
| Replication | Usually n=3; one PCBP1 construct n=1 | triplicate | Mostly compatible replication |
| Exon definitions | Specific RefSeq transcript exon numbers | Ensembl exon IDs | Must be reconciled individually |

Even if overlap existed, the OpenSplice +25 downstream window would not cover every KATMAP downstream site because KATMAP models extend farther.

## 6. Has the question already been answered?

### KATMAP

**Partially yes; VERIFIED-OPENED.**

KATMAP already performed low-throughput cis validation for these five factors and reported that **7/8 mutant reporters** behaved as predicted. It also showed that predicted targets were enriched for eCLIP peaks for **9/11** factors with available eCLIP.

What it did not establish was large-scale transfer to independent saturation-mutagenesis measurements.

### COMPASS

**Substantially overlaps the general question; VERIFIED-OPENED.**

COMPASS states:

> “we aim to explain variant effects by identifying putative RBP motifs and comparing the impact of variants that disrupt them across different sequence contexts.”

It clustered motifs into **209 consensus motif clusters**, compared variants that retained versus disrupted motifs, and required ≥75% agreement in direction across exon families for its concordance filter. It also emphasized that motif-to-factor assignment is not unique. [COMPASS full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12633039/)

Thus COMPASS already asks whether RBP-motif disruption predicts cis splicing effects. It does **not** specifically test the shape of KATMAP’s position-dependent activity coefficients.

### OpenSplice

**The precise trans-factor connection remains open; VERIFIED-OPENED.**

OpenSplice says:

> “An additional important challenge for future work will be to mechanistically connect splicing cis regulatory architectures to the trans factors that bind them.”

It proposes combining systematic trans-factor perturbation with saturation mutagenesis. That supports the scientific motivation, but it does not supply the required positive-control overlap.

### What D1 could uniquely have established

Had the gate passed, the distinct contribution would have been whether the **sign and position dependence** of KATMAP’s activity maps transfer to an independent cis-mutation assay—not merely whether generic motif disruption affects splicing.

Because the positive-control intersection is zero, OpenSplice cannot establish that claim using KATMAP’s five validated examples.

## 7. Verification ledger

| Claim | Status | Evidence opened |
|---|---|---|
| Zenodo contains one 478,356,764-byte archive | **VERIFIED-OPENED** | Zenodo API manifest |
| Zenodo licence is MIT; DOI resolves to record 15298342 | **VERIFIED-OPENED** | Zenodo API |
| GitLab provides individual pretrained `.katmap` files | **VERIFIED-OPENED** | GitLab tree and raw files |
| GitLab licence is Apache-2.0 | **VERIFIED-OPENED** | Repository `LICENSE` |
| `.katmap` is gzip/dill and contains activity coefficients/posteriors | **VERIFIED-OPENED** | README and five raw models |
| Paper reports 18 significant SFs, 14 in both cell lines | **VERIFIED-OPENED** | KATMAP full text |
| Five cis-tested factors and their five exons | **VERIFIED-OPENED** | Supplementary Table 5 |
| Eight mutant reporters; seven expected-direction results | **VERIFIED-OPENED** | Main text and Figure 4 source data |
| Assay was RHCglo/HepG2/RT–PCR, usually n=3 | **VERIFIED-OPENED** | Methods and source data |
| PCBP1 upstream assay was n=1 and 3′SS-confounded | **VERIFIED-OPENED** | Methods/source data |
| OpenSplice version 5 has 19 files and CC BY 4.0 | **VERIFIED-OPENED** | Figshare API |
| OpenSplice assayed 70 nt upstream + exon + 25 nt downstream | **VERIFIED-OPENED** | Preprint and exon metadata |
| OpenSplice contains 608 unique exon IDs | **VERIFIED-OPENED** | Downloaded metadata |
| Five KATMAP validated exons intersect OpenSplice at 0/5 | **VERIFIED-OPENED** | Sequence, coordinate and Ensembl-ID checks |
| COMPASS already tested motif-disruption effects | **VERIFIED-OPENED** | PMC full text |
| No exact KATMAP × OpenSplice study exists | **INHERITED / UNVERIFIED negative** | Prior reports; not provable exhaustively here |
| Ke 2018 one-exon precedent | **SNIPPET-ONLY** | Prior review/search snippet; not relied on for verdict |

## 8. What I could not verify

- Exact nucleotide coordinates for every QKI, RBFOX2 and DAZAP1 mutated SRE. The supplement provides full construct sequences but not an explicit SRE-coordinate column; repeated sequence makes automated alignment ambiguous.
- Whether the GitLab model bytes are identical to the models inside the 478 MB Zenodo ZIP. Downloading that archive was prohibited.
- A formal release version connecting Git commit `a8507c2…` to the DOI deposit.
- The 17 OpenSplice Ensembl IDs that no longer resolved in the current REST lookup. Exact sequence comparison nevertheless excludes the five KATMAP targets.
- The OpenSplice master and variant-metadata tables, because both exceed the allowed per-file size.
- An exhaustive literature-negative claim that no other group has run the exact KATMAP × OpenSplice comparison.

## Final gate decision

**FAIL: 0/5 factors, 0/5 validated exons, and 0/7 independent validated SRE regions fall inside an OpenSplice actually assayed window.**

The required denominator was at least **3/5 factors**. Because the result is **0/5**, D1 as framed stops.
