# Staged untracking: exact changes for approval

Date: 2026-11-21. **Nothing is committed.** Permission from the Singh lab is UNKNOWN. This file lists exactly what
is staged, so the user can approve or reject the untracking commit.

## What is staged (index only; working copies untouched)
- 41 deletions from the git index (`git rm --cached`). All 41 original files still exist on disk (spot-checked
  `exon 3_7 /Raw Exports` and `psi25`; re-verify with the command below).
- `.gitignore` is modified but NOT staged. It adds the four patterns shown in section 3. The commit should include it.

Verify before approving:
```
git diff --cached --name-status | awk '{print $1}' | sort | uniq -c    # expect: 41 D
git ls-files --others --ignored --exclude-standard | head               # files remain, now ignored
```

## 1. The 41 files (path, as of HEAD)
- `Singh Lab Quantified Data - 7-12-26 dCas13d samples 10-18 endogenous.csv`
- `Singh Lab Quantified Data - 7-12-26 dCas13d samples 19-20 endogenous.csv`
- `Singh Lab Quantified Data - 7-17-26 100nm dCas13d samples 1-8 endogenous gene try 2.csv`
- `Singh Lab Quantified Data - 7-17-26 dCas13d samples 1-8 endogenous gene.csv`
- `Singh Lab Quantified Data - 7-27 truncated ASOs endogenous (including RT PCR) samples 1-9.csv`
- `Singh Lab Quantified Data - 7-28 ASO size comparison w samples 1-9 on endogenous gene (+RT PCR).csv`
- `Singh Lab Quantified Data - 7-7-26 ASO 5nM super minigene.csv`
- `Singh Lab Quantified Data - 7-9-26 ASO 5nm super minigene.csv`
- `Singh Lab Quantified Data - 8-1011-26 rna isolation practice no ASO treatments.csv`
- `Singh Lab Quantified Data - 8-4-26 samples 10-20 set 2 trial 2 fusion protein.csv`
- `dcas13d, fusion protein/Raw Gel Images /raw 7-12-26 dCas13d samples 1-9 endogenous.tif`
- `dcas13d, fusion protein/Raw Gel Images /raw 7-12-26 dCas13d samples 10-18 endogenous.tif`
- `dcas13d, fusion protein/Raw Gel Images /raw 7-12-26 dCas13d samples 19-20 endogenous.tif`
- `dcas13d, fusion protein/Raw Gel Images /raw 7-17-26 try 1 dCas13d samples 1-8 endogenous gene.tif`
- `dcas13d, fusion protein/Raw Gel Images /raw 7-17-26 try 2 100nm dCas13d samples 1-8 endogenous gene.tif`
- `dcas13d, fusion protein/Raw Gel Images /raw 8-10 and 8_11-26 rna isolation practice no ASO treatments.tif`
- `dcas13d, fusion protein/Raw Gel Images /raw 8-4-26 samples 11-20 set 2 trial 2 fusion protein.tif`
- `dcas13d, fusion protein/Raw Gel Images /raw 8-6-26 samples 1-10 set 2 trial 2 fusion protein.tif`
- `exon 3_7 /Gel Analyzer Work/7-27-26 gel work/7-27 bands gel work.JPG`
- `exon 3_7 /Gel Analyzer Work/7-27-26 gel work/image 7-27 truncated ASOs endogenous (including RT PCR) samples 1-9-image.jpg`
- `exon 3_7 /Gel Analyzer Work/7-27-26 gel work/mw curve 7-27 truncated ASOs endogenous (including RT PCR) samples 1-9-mwCalCurve.jpg`
- `exon 3_7 /Gel Analyzer Work/7-28-26 gel work/7-28 ASO size comparison w samples 1-9 on endogenous gene (+RT PCR)-image.jpg`
- `exon 3_7 /Gel Analyzer Work/7-28-26 gel work/7-28 ASO size comparison w samples 1-9 on endogenous gene (+RT PCR)-mwCalCurve.jpg`
- `exon 3_7 /Gel Analyzer Work/7-28-26 gel work/7-28-26 bands.JPG`
- `exon 3_7 /Gel Analyzer Work/7-7-26 gel work/7-7-26  gel work-image.jpg`
- `exon 3_7 /Gel Analyzer Work/7-7-26 gel work/7-7-26 bands gel work.JPG`
- `exon 3_7 /Gel Analyzer Work/7-7-26 gel work/7-7-26 gel work-mwCalCurve.jpg`
- `exon 3_7 /Gel Analyzer Work/7-9-26 gel work/7-9-26 ASO 5nm super minigene-horizontal-image.jpg`
- `exon 3_7 /Gel Analyzer Work/7-9-26 gel work/7-9-26 ASO 5nm super minigene-horizontal-mwCalCurve.jpg`
- `exon 3_7 /Gel Analyzer Work/7-9-26 gel work/7-9-26 bands gel work.JPG`
- `exon 3_7 /Raw Exports/7-27-unlabeled export - Sheet1.csv`
- `exon 3_7 /Raw Exports/7-28-unlabeled export - Sheet1.csv`
- `exon 3_7 /Raw Exports/7-7-26_unlabeled_export - Sheet1.csv`
- `exon 3_7 /Raw Exports/7-9-26-unlabeled export - Sheet1.csv`
- `exon 3_7 /Raw Gel Images/7-9-26 ASO 5nm super minigene-horizontal.gap`
- `exon 3_7 /Raw Gel Images/raw 7-27 samples 1-9 truncated ASOs endogenous (including RT PCR).tif`
- `exon 3_7 /Raw Gel Images/raw 7-28 ASO size comparison w samples 1-9 on endogenous gene (+RT PCR).tif`
- `exon 3_7 /Raw Gel Images/raw 7-7-26 ASO 5nM super minigene.tif`
- `exon 3_7 /Raw Gel Images/raw 7-9-26 ASO 5nm super minigene.tif`
- `psi25/SMN2_all_sources_PSI_band_assignment_audit.xlsx`
- `psi25/Singh Lab Quantified Data.pdf`

## 2. Not removed, flagged for human review
These tracked files may quote or describe lab values and are NOT part of the 41. Review before any public push:
`conference/model_v2/ops/WETLAB_MANIFEST.json`, `conference/model_v2/ops/briefs/WETLAB_exon3*.md`,
`conference/model_v2/ops/logs/WETLAB_exon3_codex*.out`, `conference/model_v2/wetlab/*`, `feng/HANDOFF.md`,
`pre/docs/lab-request.md`. The two normalized workbooks under `conference/model_v2/data/wetlab/` are
git-ignored and were never tracked at HEAD (history not checked).

## 3. Proposed `.gitignore` additions (present in working tree, unstaged)
```
Singh Lab Quantified Data - *.csv
exon 3_7 /
dcas13d, fusion protein/
psi25/
```

## 4. Three different things

**A. Removing files from future commits (what is staged).** After the untracking commit, new commits and
the branch tip no longer contain the files. Anyone cloning the new tip does not get them. This is cheap,
reversible and keeps your local copies. It changes nothing about earlier commits.

**B. Removing them from historical commits (not done, procedure for review only).**
See `LAB_FILES_REMEDIATION.md` section 2. In short: back up with `git clone --mirror`, work in a second mirror
clone, run `git filter-repo --invert-paths` with every path listed explicitly, verify with
`git rev-list --objects --all`, re-add the remote, force-push all branches and tags, ask GitHub support to
purge cached views and PR refs. It rewrites every commit SHA after the first affected commit, breaks every existing
clone and any SHA recorded in HANDOFF notes or manifests, and invalidates signed tags and releases.
Needs your explicit authorization. Not run.

**C. Limits of reversing earlier public exposure.** The repository is public and the files were reachable in
earlier commits. Anyone who cloned, forked, or cached the repository, any search index, and GitHub's own cached
objects and PR refs may still hold them. History rewriting reduces future exposure and does not recall copies
already taken. Treat the content as already disclosed until the lab says otherwise. Whether any copy was taken
is UNKNOWN. A private-repo switch limits further exposure while permission is sought, and is your call.

## 5. Needed from you
- Approve or reject the untracking commit (A) after reading section 1.
- Written permission status from the Singh lab (stays UNKNOWN until then).
- Separate explicit authorization before any history rewrite, force-push or remote purge (B).
