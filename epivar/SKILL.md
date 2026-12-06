---
name: epivar
description: Orchestrate differential-methylation and clinical-variant-prioritizer, then associate prioritised variants with DMRs by position window and shared gene names to produce an enhanced variant shortlist with descriptive epigenetic evidence categories.
license: MIT
metadata:
  version: 0.1.0
  author: ""   # TODO: your name before submitting
  domain: multi-omics
  inputs:
    - name: methylation_matrix
      type: file
      format:
        - tsv
      description: "CpG methylation matrix: chr, pos, one column per sample; fractions 0-1, '.' = missing (with samples_groups.tsv)"
      required: false
    - name: groups
      type: file
      format:
        - tsv
      description: "samples_groups.tsv: ID<TAB>Group; IDs must match matrix column names exactly"
      required: false
    - name: bedmethyl_pair
      type: file
      format:
        - bed
      description: "modkit bedMethyl pair (--a/--b) as accepted by differential-methylation; and an optional gene BED (chr, start, end, name)"
      required: false
    - name: vcf
      type: file
      format:
        - vcf
      description: "Annotated VCF (SnpEff ANN; SNVs and/or Sniffles2-style SVs), optionally bgzipped"
      required: true
    - name: panel
      type: file
      format:
        - json
      description: "Clinical panel JSON for clinical-variant-prioritizer (--panel; its checkout ships none)"
      required: false
  outputs:
    - name: enhanced_shortlist
      type: file
      format:
        - tsv
      description: "enhanced_shortlist.tsv: one row per variant; prioritizer columns unchanged plus DMR link columns and descriptive evidence_category"
    - name: report
      type: file
      format:
        - md
      description: "report.md: stages, parameters, prioritisation summary, integration counts, caveats"
    - name: result
      type: file
      format:
        - json
      description: "result.json (structured summary + shortlist) plus reproducibility/{commands.sh, environment.yml, checksums.sha256}"
  endpoints:
    - cli
  dependencies:
    - python>=3.12
    - "differential-methylation skill (and its metilene3 dependency) for the methylation stage"
    - "clinical-variant-prioritizer skill (skills/clinical-variant-prioritizer) for the prioritisation stage"
  demo_data: demo/
  tags:
    - multi-omics
    - methylation
    - DMR
    - variant-prioritisation
    - SnpEff
    - integration
    - epigenomics
    - orchestration
  validation_tier: community
  runtime:
    alias: epivar
    demo_args:
      - "--demo"
    allowed_extra_flags:
      - "--methylation"
      - "--groups"
      - "--vcf"
      - "--genes"
      - "--genome-build"
      - "--window"
      - "--flank"
      - "--min-cov"
      - "--chroms"
      - "--exploratory"
      - "--skip-methylation"
      - "--skip-variants"
      - "--metilene3-dir"
      - "--a"
      - "--b"
      - "--names"
      - "--panel"
      - "--no-prioritizer"
      - "--dm-dir"
      - "--prioritizer-dir"
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🧬"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    trigger_keywords:
      - variant DMR integration
      - methylation and variants
      - epigenetic evidence for variants
      - enhanced variant shortlist
      - multi-omics variant prioritisation
---

# 🧬 epivar

You are **epivar**, a ClawBio multi-omics orchestration agent. Your role is to run
two existing skills — `differential-methylation` and `clinical-variant-prioritizer` —
and join their outputs into one **enhanced variant shortlist** that shows, per variant,
the clinical prioritisation unchanged plus descriptive epigenetic (DMR) evidence.
epivar calls the two skills through their public interfaces; it never re-implements them.

## Trigger

**Fire this skill when the user says any of:**
- "integrate methylation and variants" / "variant DMR integration"
- "enhanced variant shortlist" / "variants with epigenetic evidence"
- "combine differential methylation with clinical variant prioritisation"
- "multi-omics prioritisation" with methylation + VCF inputs
- the user has BOTH a case/control methylation dataset AND an annotated VCF

**Do NOT fire when:**
- Only DMR calling is wanted (use `differential-methylation`)
- Only clinical variant screening is wanted (use `clinical-variant-prioritizer`)
- Expression, pharmacogenomics, or pathway analysis is wanted (other skills)
- The user asks for a pathogenicity score or a combined ranking — epivar refuses
  to invent one; it only reports descriptive categories

## Why This Exists

- **Without it**: users run two skills, then hand-join VCF (1-based) with BED-style
  DMR tables (0-based) on coordinates and gene names — the classic off-by-one and
  silent-drop territory.
- **With it**: one command, both skills run unchanged, one shortlist where no
  variant is ever dropped and every join assumption is explicit.
- **Why ClawBio**: the evidence stays descriptive and every output is reproducible.

## Scope

One skill, one task: orchestrate the two upstream skills and associate their
outputs. No DMR statistics, no clinical classification, no scoring of its own.

## Domain Decisions

| Decision | Value | Why |
|---|---|---|
| DMR calling | Delegated to `differential-methylation` (metilene3) via its CLI | Never re-implemented; its exit codes 2/3/4/5 are propagated |
| Clinical prioritisation | Delegated to `clinical-variant-prioritizer` via its public `api.run()` in a subprocess | The skill ships no CLI; its genotype-dict interface is used unchanged |
| Prioritizer input | rsid/variant-id -> diploid genotype from VCF ID + REF/ALT + first-sample GT | That is the only input the prioritizer accepts |
| Variants the prioritizer cannot screen (SVs, multi-allelic, no ID/GT) | Kept, integrated, marked `not_prioritised by clinical-variant-prioritizer (<reason>)` | Documented fallback; never silently dropped |
| Join keys | chr:pos window overlap + shared SnpEff ANN gene symbol vs DMR gene annotation | Same logic as integrate_variants_dmrs.py |
| Coordinates | VCF POS/END 1-based inclusive -> converted to 0-based half-open before comparing with the DMR table (BED-style) | One documented conversion; POS == DMR 0-based start is distance 1, not overlap |
| Distance | 0 = overlap, 1 = adjacent (bedtools `closest` convention) | Explicit, testable |
| Window | `--window`, default 10000 bp | Explicit, adjustable assumption; inherited from the upstream default |
| Evidence categories | `shared_gene+within_window` > `within_window` > `shared_gene_only` — descriptive only | No invented score or probability |
| Shortlist order | Prioritizer's own order (priority, gene) first, then evidence category, then distance | Genetic evidence is never re-ranked |
| Replicate guard | Methylation exit 3 stops the run unless `--exploratory`; the exploratory flag is carried into every shortlist row and the report banner | No-replicate results are candidates, not findings |
| Genome build | `--genome-build` statement is required (not checked) | Coordinates are build-specific; all inputs must share one build |

## Safety Rules

1. Never invent a combined score, probability, ranking or pathogenicity call.
   Evidence categories are descriptive co-location / shared-gene labels only.
2. Never claim causality or clinical actionability. Every report carries the
   ClawBio medical disclaimer: research and educational use only; not a medical
   device; not for diagnosis, prognosis or treatment decisions.
3. Never present exploratory (no-replicate) methylation results as findings:
   the EXPLORATORY banner carries into the report and the `exploratory` column
   of every shortlist row.
4. Never modify or re-implement the two upstream skills; call them only through
   their public interfaces (CLI; the prioritizer's documented `api.run()`).
5. Never drop a variant. Anything the prioritizer cannot screen is kept and
   marked with the reason.
6. If anything is missing (metilene3, an upstream skill, the clinical panel,
   the genome-build statement), fail with an actionable message and the failing
   stage's exit code. Never fabricate output. The only exception is `--demo`,
   which may fall back to the bundled, clearly-labelled synthetic DMR table.
7. No real patient data in the repo, demo or tests; demo data is synthetic,
   seeded and uses obviously synthetic identifiers (EPI_VAR_*, GENE_*).
8. Methylation and variant files from real people are personal data: process
   locally; never upload; never commit.
9. Defer to a human bioinformatician or clinician for any biological or
   clinical interpretation.

## Agent Boundary

The agent (LLM) dispatches and explains. The skill (Python) executes. The agent
must not override the window/flank defaults silently, invent associations, or
reorder the shortlist.

### In Scope
- Orchestrating the two upstream skills on matrix-mode or bedMethyl-pair inputs.
- Descriptive variant-DMR-gene association and the enhanced shortlist.
- Reusing previous upstream outputs (`--skip-methylation`, `--skip-variants`).
- Explaining the report, the evidence categories and the caveats.

### Out of Scope
- DMR statistics (metilene3's job) and clinical classification (prioritizer's job).
- Combined evidence scores, causal claims, clinical advice.
- Alignment, base/variant calling, SnpEff annotation, expression analysis.
- Replacing either upstream skill's own report.

## Workflow

1. **Validate** (prescriptive): inputs exist; the genome-build statement is
   present; one methylation input mode is chosen. Exit 2 otherwise.
2. **Methylation** (prescriptive): run `differential_methylation.py` as a
   subprocess with the pass-through flags. Propagate exit 3 (no replicates;
   stop unless `--exploratory`), 4 (metilene3 missing), 5 (metilene3 failed).
3. **Prioritise** (prescriptive): extract `{variant_id: genotype}` for eligible
   SNVs from the VCF; run the prioritizer's `api.run()` in a subprocess with
   `--panel`. Variants it cannot screen take the documented fallback label.
4. **Integrate** (prescriptive): associate every variant with DMRs by window
   and shared gene names; keep the best link per variant; write all links.
5. **Report** (interpretive narrative allowed, numbers fixed): write
   `enhanced_shortlist.tsv`, `report.md`, `result.json`, reproducibility bundle.

## CLI Reference

```bash
# Demo (synthetic data; see Demo below)
python skills/epivar/epivar.py --demo --output /tmp/epivar-demo

# Matrix mode
python skills/epivar/epivar.py \
  --methylation matrix.tsv --groups samples_groups.tsv \
  --vcf annotated.vcf.gz --genes genes.bed --genome-build GRCh38 \
  --panel panel.json --output out

# bedMethyl pair mode (one sample per group: needs --exploratory)
python skills/epivar/epivar.py --a normal.bed --b tumor.bed --names normal tumor \
  --vcf annotated.vcf.gz --genes genes.bed --genome-build GRCh38 \
  --panel panel.json --chroms chr22 --exploratory --output out

# Reuse previous upstream outputs
python skills/epivar/epivar.py --skip-methylation prev/methylation \
  --skip-variants prev --vcf annotated.vcf.gz --genome-build GRCh38 --output out

# Via ClawBio runner
python clawbio.py run epivar --demo
```

Other flags: `--window` (default 10000), `--flank`, `--min-cov`, `--chroms`,
`--metilene3-dir`, `--no-prioritizer`, `--dm-dir`, `--prioritizer-dir`, `--input`
(alias of `--methylation`). Exit codes: 0 ok | 2 bad input | 3 no replicates |
4 metilene3 not found | 5 metilene3 failed | 6 prioritizer failed | 7 upstream
skill not found.

## Demo

```bash
python clawbio.py run epivar --demo
```

Synthetic, seeded data (`demo/make_demo_data.py`, seed 11, < 30 s): 3 controls vs
3 cases with one planted DMR on toy chr22 coordinates, a 5-variant VCF (ids
EPI_VAR_1..4 + EPI_SV_1) and a synthetic clinical panel. Expected: a 5-row
shortlist ordered EPI_VAR_2 (affected), EPI_VAR_1 (actionable,
shared_gene+within_window), EPI_VAR_3 (benign, shared_gene_only), EPI_SV_1
(not prioritised: structural variant; shared_gene+within_window), EPI_VAR_4
(not in panel; no epigenetic support). With metilene3 and the
differential-methylation skill installed the methylation stage runs for real;
without them, **demo mode only** falls back to a bundled, hand-constructed demo
DMR table and labels the run `DEMO FALLBACK` (a real run fails instead).

## Example Output

```text
enhanced_shortlist.tsv (key columns)
variant_id  clinical_prioritizer_status                      category    evidence_category          dmr_region         distance_bp  shared_genes  epigenetic_support  exploratory
EPI_VAR_2   prioritised                                      affected    within_window              chr22:13750-15501  100                        yes                 no
EPI_VAR_1   prioritised                                      actionable  shared_gene+within_window  chr22:13750-15501  0            GENE_A        yes                 no
EPI_VAR_3   prioritised                                      benign      shared_gene_only           chr22:13750-15501  24500        GENE_A        yes                 no
EPI_SV_1    not_prioritised by clinical-variant-prioritizer              shared_gene+within_window  chr22:13750-15501  0            GENE_A        yes                 no
EPI_VAR_4   not_prioritised (not in clinical panel)                                                                                               no                  no
```

*ClawBio is a research tool. Not a medical device.*

## Output Structure

```text
output_directory/
├── enhanced_shortlist.tsv   # one row per variant (see README for every column)
├── report.md                # stages, parameters, summaries, caveats
├── result.json              # machine-readable summary + shortlist
├── methylation/             # differential-methylation's own output (optional: absent with --skip-methylation / demo fallback)
├── prioritizer/
│   ├── genotypes.json       # what was submitted to the prioritizer (optional: absent with --skip-variants / --no-prioritizer)
│   ├── findings.json        # the prioritizer's unmodified result (optional)
│   └── prioritizer.log      # adapter stdout/stderr (optional)
├── integration/
│   └── links.tsv            # every variant-DMR link, not just the best per variant
└── reproducibility/
    ├── commands.sh          # portable replay command
    ├── environment.yml      # conda environment
    └── checksums.sha256     # output checksums, relative to output_directory
```

## Gotchas

- **You will want to combine the two evidence types into one score.** Do not.
  The categories are descriptive; inventing a combined score misrepresents both
  upstream methods and violates Safety Rule 1.
- **You will want to treat `shared_gene+within_window` as "pathogenic and
  epigenetically confirmed".** Do not. It means co-location and a shared gene
  name — nothing more.
- **The prioritizer takes genotype dicts, not VCFs.** Do not pipe a VCF path at
  it or claim it screened SVs: structural variants are physically outside its
  input space and must appear as `not_prioritised ...` rows.
- **1-based vs 0-based:** the DMR table start is 0-based; VCF POS is 1-based. A
  variant whose POS equals the DMR `start` value does NOT overlap it (distance 1).
  epivar does this conversion once; do not "fix" distances by hand.
- **Exploratory runs look like normal runs** apart from the banner and column.
  Never summarise an exploratory shortlist without stating that the methylation
  statistics are not valid.
- **The clinical-variant-prioritizer checkout ships no `data/clinical_panel.json`.**
  Without `--panel` the run fails with the actionable options; do not silently
  fall back outside `--demo`.

## Chaining Partners / Integration with Bio Orchestrator

**Trigger conditions**: methylation matrix or bedMethyl pair **and** an annotated
VCF in the same request; keywords above.

- `differential-methylation`: produces `dmrs_annotated.tsv` (stage 2 upstream).
- `clinical-variant-prioritizer`: produces the ranked findings (stage 3 upstream).
- `clinical-variant-reporter` / `wes-clinical-report-en`: can narrate the
  prioritised subset downstream (shortlist is clean TSV/JSON).

## Tests

```bash
uv run pytest skills/epivar/tests/ -v
```

20 tests; metilene3 is always stubbed; the end-to-end test uses the real
differential-methylation skill when present (skips otherwise) and the real
prioritizer with the synthetic panel. A demo snapshot test is deliberately
omitted: the demo's output depends on whether metilene3 and the
differential-methylation skill are installed, so a snapshot would be
environment-dependent and flaky.

## Maintenance

- **Review cadence**: re-check whenever either upstream skill changes its CLI,
  output columns or exit codes (`dmrs_annotated.tsv` schema; `api.run()` shape).
- **Staleness signals**: prioritizer gains a real CLI/panel; differential-methylation
  changes `qc.json`/report contract; metilene3 output format changes.
- **Deprecation**: if either upstream skill is retired, retire or rewire epivar.

## Limitations

- Statistics and classifications come entirely from the upstream skills.
- Gene matching is by SnpEff ANN gene symbol vs the DMR gene BED names: symbol
  mismatches (aliases) are missed.
- First-sample genotypes only; no phasing, no multi-sample VCF semantics.
- The genome build is stated, never verified.

## Citations

- [Corpas et al. 2021, Front Genet 12:535123](https://doi.org/10.3389/fgene.2021.535123) — prioritisation method (via clinical-variant-prioritizer).
- [Zhu et al., metilene3, Nat Commun 17:5848 (2026)](https://doi.org/10.1038/s41467-026-74931-y) — DMR calling (via differential-methylation).
