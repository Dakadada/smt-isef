# Tracked Singh lab files: inventory and proposed remediation (for human review)

Permission status for public release: **UNKNOWN**, pending explicit human confirmation from the
Singh lab. Tracked status in git is not permission. Nothing here has been executed: no files
deleted, no history rewritten, nothing pushed.

## 1. Bounded inventory (`git ls-files` at HEAD fe792b4, lab-like patterns, 52 matches)

Likely unpublished lab records (tracked, in a public GitHub repository):

| Group | Count | Path pattern | Type | Likely unpublished lab record |
|---|---|---|---|---|
| Quantified densitometry | 10 | `Singh Lab Quantified Data - *.csv` (repo root) | CSV | Yes |
| Raw exports | 4 | `exon 3_7 /Raw Exports/*unlabeled export*.csv` | CSV | Yes |
| Raw gel images | 4 + 1 `.gap` | `exon 3_7 /Raw Gel Images/*.tif`, `*.gap` | TIFF / gel project | Yes |
| Gel analyzer work | 12 | `exon 3_7 /Gel Analyzer Work/*/*.jpg, *.JPG` | JPG | Yes |
| dCas13d / fusion raw gels | 8 | `dcas13d, fusion protein/Raw Gel Images /*.tif` | TIFF | Yes |
| PSI audit bundle | 2 | `psi25/*.xlsx`, `psi25/Singh Lab Quantified Data.pdf` | XLSX, PDF | Yes |

Pattern matches that are repo code or notes rather than lab records, so not in scope for
untracking: `conference/model_v2/wetlab/*` (parser, plan, tests),
`conference/model_v2/ops/WETLAB_MANIFEST.json`, `conference/model_v2/ops/briefs/WETLAB_exon3*.md`,
`conference/model_v2/ops/logs/WETLAB_exon3_codex*.out` and `pre/docs/lab-request.md`. These may
quote or describe lab data (WETLAB_MANIFEST.json and the briefs likely carry hashes or values),
so a human should skim them before deciding.

Not tracked: the two normalized workbooks under `conference/model_v2/data/wetlab/` (git-ignored
by the broad `data` rule in `.gitignore`). Verify that they never entered history.

Also check separately: commit history, `feng/HANDOFF.md`, and any PDFs under `feng/` for
embedded lab values or identifying metadata, since this pattern scan covers filenames only.

## 2. Proposed procedure, in escalating order

**Step 0. Ask the Singh lab (blocking for any further push).** Get written permission, or a
decision that the files should not be public. If permission exists, none of the steps below are
needed, though a license or attribution file should still be added.

**Step 1. Stop adding more (future commits only).** Does not remove existing exposure.
1. Add the lab patterns to `.gitignore` (quote paths: directory names contain a trailing space).
2. `git rm --cached -- <paths>` for the files in the table. It keeps working copies on disk and
   stages only a deletion.
3. Commit. New clones' HEAD no longer contains the files.
4. Consequence: every earlier commit, and any clone or fork made earlier, still contains them.

**Step 2. Remove from history (only with explicit human approval).**
1. Back up first: `git clone --mirror <remote> backup.git`.
2. Work in a second fresh `--mirror` clone, never in place. Enumerate every path explicitly with
   `--path` or `--path-glob` (quote them, since directory names end in a space), then run
   `git filter-repo --invert-paths <those paths>`.
3. Verify absence: `git rev-list --objects --all | grep -F <each path>` returns nothing. Also check
   that no lab values remain in tracked notes (HANDOFF, briefs, manifests).
4. `git filter-repo` removes the `origin` remote. Re-add it, then force-push all rewritten branches
   and tags. This breaks every collaborator clone and invalidates branch SHAs referenced in HANDOFF
   notes and manifests that record commit IDs. Signed tags and releases built on old commits are
   invalidated and need recreating. Collaborators must re-clone and not merge old history back.
5. Ask GitHub support to purge cached views and orphaned objects, and to clear PR refs. Without
   that, old commits can remain reachable by SHA.
6. Consequence: even then, the content must be treated as already disclosed if anyone cloned,
   forked or cached the repo. History removal reduces exposure and does not undo it.

**Step 3. Interim containment (human decision).** Temporarily making the repository private
limits further exposure while permission is resolved.

## 3. What I will not do without instruction
- Push any commit that adds lab materials.
- Delete original files or rewrite history.
- Describe permission as granted.
- Use any lab file as a prospective validation set.

## FINDING 2026-11-21 (read-only checks; nothing changed): lab files appear to be already public
- `gh repo view Dakadada/smt-isef`: visibility PUBLIC.
- Remote-tracking refs `origin/feng-arm` and `origin/model-v2-explore` contain commit 35a0df8, which added the Singh-lab gel/quantified-data paths
  (as of the last fetch; not re-fetched). Local untracking commit ec6cb9e is unpushed, so those blobs remain in public history.
- Consequences: untracking alone does not remove them; the public repo is presumably still serving them from those branches and history. Forks/clones/caches may exist.
- Not done (stop gate, needs explicit user authorisation): any push, force-push, branch deletion, history rewrite, GitHub purge request.
- Time-sensitive options for the user (least to most disruptive): (a) make the repo private now (reversible, one setting, stops further public access);
  (b) after lab consultation, history rewrite per the review-only procedure above plus GitHub support cache purge; (c) lab decides the data is acceptable to remain.
