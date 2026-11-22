# M4 Mechanism Deliverable Implementation Plan

> **For agentic workers:** Implement natively in this session; no subagents, tests, commits, pushes, or background jobs.

**Goal:** Create a source-bounded M4 mechanism note and clearly non-structural conceptual schematic.

**Architecture:** `M4_MECHANISM.md` is the claim ledger and interpretive boundary. `mechanism_schematic.svg` mirrors only those claims as labeled conceptual relationships, without molecular contacts or atomic geometry.

**Tech Stack:** Markdown and hand-authored SVG 1.1.

**Spec:** User task dated 2026-11-22; consistency constraint from `conference/model_v2/impact/ISEF_1_TO_7_CLAIM_AUDIT.md` row M4.

## Global Constraints

- Cite only the sources named in the task; primary papers were not reached.
- Use the five required evidence-status sections.
- Mark TSL3 `UNVERIFIED-FROM-REPO` because bounded search found no support.
- Never depict or claim specific 10-mer protein displacement, restored U1 recruitment, protein contacts, or atomic configuration.
- End with a “What our computation measures” summary of at most 10 lines.

## Review Focus

- Every mechanistic arrow must be distinguishable as established background, proposed hypothesis, or simplification.
- The SVG must say “CONCEPTUAL SCHEMATIC” and “NOT A STRUCTURE.”
- Protein/RNA symbols must not imply invented contacts.
- The computation boundary must exclude protein binding, U1 recruitment, and splicing outcome.
- Citations must remain within the supplied list.

### Task 1: Claim ledger

**Files:** Create `conference/model_v2/impact/isef7/m4/M4_MECHANISM.md`.

- [ ] State scope and source limitations.
- [ ] Populate all five evidence-status sections with source-bounded claims.
- [ ] Add a ≤10-line computation summary.

### Task 2: Conceptual schematic

**Files:** Create `conference/model_v2/impact/isef7/m4/mechanism_schematic.svg`.

- [ ] Draw abstract pre-mRNA, ISS-N1, ISTL1, ASO hybridization, and proposed outcomes.
- [ ] Label evidence status and prohibited interpretations directly in the figure.

### Task 3: Static validation

- [ ] Parse the SVG as XML.
- [ ] Check required headings/labels, source tokens, summary line count, and prohibited wording.
- [ ] Inspect the final diff and report exact results without pytest.
