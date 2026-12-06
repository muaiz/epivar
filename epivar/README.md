# epivar — enhanced variant shortlist from genetic + epigenetic evidence

`epivar` is a thin orchestration wrapper over two existing ClawBio skills. It runs them
unchanged, then joins their outputs:

```mermaid
flowchart LR
    M[Methylation data<br/>cases vs controls] --> DM[differential-methylation<br/>QC + metilene3 + DMR annotation]
    V[Genetic variants<br/>annotated VCF, SnpEff ANN] --> CVP[clinical-variant-prioritizer<br/>panel screening + clinical prioritisation]
    DM -->|dmrs_annotated.tsv| INT[Multi-omics integration<br/>variant-DMR-gene association]
    CVP -->|findings.json| INT
    INT --> OUT[Enhanced variant shortlist<br/>genetic + epigenetic evidence]
```

Plain-text version:

```text
methylation (cases/controls) --> differential-methylation --> dmrs_annotated.tsv --\
                                                                                    +--> integration --> enhanced_shortlist.tsv
annotated VCF ---------------> clinical-variant-prioritizer --> findings.json  ----/        (window + shared genes)
```

**What epivar does NOT do.** It computes no DMR statistics, makes no clinical
classification, invents no combined score, probability or pathogenicity call, and makes
no causal or actionability claim. Evidence categories are descriptive labels for
co-location and shared gene names — nothing more. Research and educational use only;
not a medical device.

---

## 1. How the pieces connect (data contract)

### differential-methylation (upstream skill 1, called via its CLI)

- Runner: `differential_methylation.py` with `--matrix/--input --groups` (matrix mode),
  `--a/--b/--names` (bedMethyl pair mode), `--genes`, `--flank`, `--min-cov`,
  `--chroms`, `--metilene3-dir`, `--exploratory`, `-o/--output`, `--demo`.
- Output epivar consumes: `dmrs_annotated.tsv` with columns
  `chr, start, end, length_cpgs, meandiffabs, fdr_kwt, genes` (genes `;`-separated,
  flank-only hits suffixed `(near)`), plus `qc.json` (used to detect no-replicate
  exploratory runs) and `report.md`.
- Exit codes (propagated by epivar): `0` ok, `2` bad input, `3` refused — no
  replicates, `4` metilene3 not found, `5` metilene3 failed.

### clinical-variant-prioritizer (upstream skill 2, called via its Python API)

- **It has no CLI and does not read VCFs.** Its public interface is
  `api.run(genotypes, options)` where `genotypes` is `{rsid_or_variant_id: "CT", ...}`
  and `options={"panel_path": ...}` selects the clinical panel JSON. epivar runs it in
  a subprocess through a small adapter (`epivar_prioritizer_runner.py`) that imports
  `api.py` unchanged.
- **The checkout ships no `data/clinical_panel.json`**, so a panel must be supplied
  with `--panel` (the demo bundles a synthetic one). Without a panel epivar fails with
  the available options; it never fabricates prioritisation.
- Output epivar consumes: `findings` — a ranked list whose entries carry
  `id, rsid, gene, hgvs_c, hgvs_p, consequence, clinvar_significance, clinvar_review,
  clinvar_id, gnomad_af, vep, condition, inheritance, panels, source, genotype,
  zygosity, category, priority, rationale`. These columns go into the shortlist
  **unchanged**; the shortlist is sorted by the prioritizer's own order
  (`priority`, then gene) first.

### Join keys and coordinate conventions

- **Position join**: VCF `POS`/`END` are 1-based inclusive; the DMR table uses
  BED-style 0-based half-open `[start, end)`. epivar converts the variant once to
  0-based half-open `[POS-1, max(END, POS))` and intersects. Consequences:
  a variant whose 1-based `POS` equals the DMR's 0-based `start` is **1 bp away, not
  overlapping**; distance 0 = overlap, 1 = adjacent (bedtools `closest` convention).
- **Gene join**: SnpEff `ANN` gene symbols (field 4; `intergenic_region` excluded)
  vs the DMR's annotated gene names (BED column 4; `(near)` suffix stripped).
  Matching is by exact symbol — aliases are missed.
- **Genome build**: all inputs (matrix/bedMethyl, VCF, gene BED) must share one
  build. epivar **requires** a `--genome-build` statement and records it, but cannot
  verify it. A build mismatch silently produces wrong joins — this is on you.

### Structural variants: the documented fallback

The prioritizer's genotype-dict interface can only screen biallelic SNVs with an
ID and a diploid genotype. Sniffles2 structural variants (symbolic ALT, SVTYPE),
multi-allelic sites, records without an ID or GT **cannot be clinically prioritised
by clinical-variant-prioritizer**. epivar does not silently drop them: integration
runs directly on the annotated VCF, and such rows appear in the shortlist with
`clinical_prioritizer_status = "not_prioritised by clinical-variant-prioritizer
(<reason>)"` and empty prioritizer columns, sorted after the prioritised rows.

---

## 2. Requirements and install

- **Python** ≥ 3.12 (ClawBio's floor). epivar itself is standard-library only; the
  reproducibility helpers come from the ClawBio repo (`clawbio.common`).
- **ClawBio repo + the two upstream skills**:

  ```bash
  git clone https://github.com/ClawBio/ClawBio.git && cd ClawBio
  curl -LsSf https://astral.sh/uv/install.sh | sh   # or: brew install uv
  uv sync
  # clinical-variant-prioritizer ships in skills/clinical-variant-prioritizer/.
  # differential-methylation: place its folder at skills/differential-methylation/
  # (or next to the ClawBio checkout, or point --dm-dir / $EPIVAR_DM_DIR at it).
  ```

- **metilene3** (needed by the methylation stage; Linux, WSL or macOS — it needs
  `gcc` and `make`):

  ```bash
  git clone https://github.com/zzhu1372/metilene3.git ~/metilene3
  cd ~/metilene3 && make
  export METILENE3_DIR=~/metilene3     # or pass --metilene3-dir
  ```

- **Conda alternative** for the Python side: `conda env create -f environment.yml`
  (in this folder), then install metilene3 as above.

## 3. Quick start (demo)

```bash
uv run python skills/epivar/epivar.py --demo --output /tmp/epivar-demo
# or, through the runner:
uv run python clawbio.py run epivar --demo
```

Runs in well under 30 s on synthetic, seeded data (3 controls vs 3 cases, one
planted DMR on toy chr22 coordinates, 5 synthetic variants, synthetic panel).
Expected output files: `enhanced_shortlist.tsv`, `report.md`, `result.json`,
`integration/links.tsv`, `prioritizer/{genotypes,findings}.json`,
`methylation/` (when the methylation stage ran), `reproducibility/{commands.sh,
environment.yml, checksums.sha256}`.

A correct demo shortlist has 5 rows in this order:

| variant | status | prioritizer category | evidence_category |
|---|---|---|---|
| EPI_VAR_2 | prioritised | affected | within_window (100 bp) |
| EPI_VAR_1 | prioritised | actionable | shared_gene+within_window (GENE_A, distance 0) |
| EPI_VAR_3 | prioritised | benign | shared_gene_only (GENE_A, 24500 bp) |
| EPI_SV_1 | not_prioritised by clinical-variant-prioritizer (structural variant) | — | shared_gene+within_window |
| EPI_VAR_4 | not_prioritised (not in clinical panel) | — | — (epigenetic_support = no) |

If metilene3 or the differential-methylation skill is missing, **demo mode only**
falls back to the bundled hand-constructed demo DMR table and the report says
`DEMO FALLBACK` prominently. A real run fails instead (exit 4 / 7).

## 4. Running on real data

**Input formats**

- *Methylation matrix* (`--methylation` + `--groups`): TSV `chr  pos  sample1 ...`,
  methylation as fractions 0–1 (values > 1 are rejected upstream), `.` for missing,
  sorted by position. `--groups` is `ID<TAB>Group` with IDs matching matrix columns
  exactly.
- *bedMethyl pair mode* (`--a/--b/--names`): two modkit bedMethyl files (column 10 =
  valid coverage, column 11 = percent modified); sites with coverage < `--min-cov`
  (default 10) in either file are dropped. One sample per group ⇒ no replicates ⇒
  you must pass `--exploratory` and the whole shortlist is flagged.
- *Annotated VCF* (`--vcf`, optionally `.gz`): SnpEff `ANN` field for gene names;
  SNVs and/or Sniffles2-style SVs (`SVTYPE`, `END`); first sample's GT is used.
- *Gene BED* (`--genes`): `chr  start  end  name`, same build as everything else.
- *Clinical panel* (`--panel`): clinical-variant-prioritizer panel JSON.

**Worked command**

```bash
uv run python skills/epivar/epivar.py \
  --methylation cohort_matrix.tsv --groups samples_groups.tsv \
  --vcf sniffles2_snpeff.vcf.gz --genes genes_grch38.bed \
  --genome-build GRCh38 --panel my_panel.json \
  --window 10000 --output results/epivar_run1
```

**Runtime expectations**: epivar's own work (VCF parsing + integration) is seconds
even for large VCFs; total runtime is dominated by metilene3 on the methylation
matrix (minutes for a chromosome, longer genome-wide). **Test one chromosome
first**: add `--chroms chr22` (restricts both the methylation stage and the VCF)
and check the report before a genome-wide run.

## 5. Output reference

| File | Content |
|---|---|
| `enhanced_shortlist.tsv` | One row per VCF variant (never fewer) — columns below |
| `report.md` | Stages, parameters, prioritizer summary, integration counts, top-10 table, caveats |
| `result.json` | `status/ok`, summary (counts per category, exploratory flag, genome build, stages) and the full shortlist |
| `methylation/` | differential-methylation's complete own output (its report, qc.json, dmrs.bed, …) |
| `prioritizer/genotypes.json` | Exactly what was submitted to the prioritizer |
| `prioritizer/findings.json` | The prioritizer's unmodified `api.run()` result |
| `prioritizer/prioritizer.log` | Adapter stdout/stderr |
| `integration/links.tsv` | Every variant-DMR link (a variant can have several); the shortlist keeps the best |
| `reproducibility/commands.sh` | Portable replay script (`bash reproducibility/commands.sh`) |
| `reproducibility/environment.yml` | Conda environment for the run |
| `reproducibility/checksums.sha256` | `cd <output_dir> && sha256sum -c reproducibility/checksums.sha256` |

**Every column of `enhanced_shortlist.tsv`:**

| Column | Meaning |
|---|---|
| `chr, pos, end` | VCF CHROM, POS (1-based), END (1-based inclusive; = pos for SNVs) |
| `variant_id` | VCF ID (rsid or caller id) |
| `ref, alt, svtype` | VCF REF/ALT and INFO SVTYPE (empty for SNVs) |
| `variant_genes` | Gene symbols from SnpEff ANN (`;`-separated) |
| `clinical_prioritizer_status` | `prioritised`, or `not_prioritised …` with the exact reason (SV, no panel entry, no GT, skipped stage) |
| `rsid … rationale` (19 columns) | clinical-variant-prioritizer's finding fields, **unchanged**: `rsid, gene, hgvs_c, hgvs_p, consequence, clinvar_significance, clinvar_review, clinvar_id, gnomad_af, vep, condition, inheritance, panels, source, genotype, zygosity, category, priority, rationale`. Empty when not prioritised |
| `dmr_region` | Best-linked DMR as `chr:start-end` (0-based start, as in dmrs_annotated.tsv) |
| `dmr_meandiffabs, dmr_fdr` | That DMR's metilene3 statistics, verbatim |
| `dmr_genes` | The DMR's annotated genes (flank hits included, `(near)` stripped) |
| `distance_bp` | 0 = overlap, 1 = adjacent, else gap in bp; empty if no link |
| `shared_genes` | Gene symbols present in both the variant's ANN and the DMR annotation |
| `evidence_category` | `shared_gene+within_window` / `within_window` / `shared_gene_only` — descriptive only |
| `epigenetic_support` | `yes` if any DMR link exists, else `no` |
| `exploratory` | `yes` when the methylation comparison had no replicates — those DMR statistics are not valid |

Sort order: prioritised rows first in the prioritizer's own order (`priority`,
gene), then non-prioritised rows; within ties, by evidence category then distance.
Genetic evidence is **never** re-ranked by the epigenetic columns.

## 6. How to test

```bash
# Unit + orchestration + end-to-end tests (metilene3 always stubbed; see the
# test file header for exactly what is stubbed vs real)
uv run pytest skills/epivar/tests/ -v

# Demo
uv run python skills/epivar/epivar.py --demo --output /tmp/epivar-demo

# SKILL.md validation (needs the clawbio / agentskills tooling)
clawbio validate skills/epivar/
# in-repo equivalent used by CI:
agentskills validate skills/epivar
```

**Manual checklist for a first real run**

1. State the genome build (`--genome-build`) and confirm matrix, VCF and gene BED
   all use it.
2. Run on one chromosome first: `--chroms chr22`.
3. Open `methylation/report.md`: QC sane? replicate guard silent? DMR count plausible?
4. Open `prioritizer/genotypes.json`: are the expected rsids/ids and genotypes there?
5. Check `report.md` stages table — every stage `ok`, no `DEMO FALLBACK`, no
   EXPLORATORY banner (unless intended).
6. Spot-check 2–3 shortlist rows against `integration/links.tsv` and the raw VCF.
7. Verify the bundle: `cd <out> && sha256sum -c reproducibility/checksums.sha256`.

## 7. Interpreting results responsibly

- `shared_gene+within_window` means: the variant lies within `--window` bp of a DMR
  **and** shares a gene symbol with its annotation. It does **not** mean the variant
  is pathogenic, causal, regulatory or clinically actionable.
- `within_window` is proximity only; `shared_gene_only` is a name match at any
  distance (including a whole chromosome away). Both are hypothesis generators.
- The clinical columns mean exactly what clinical-variant-prioritizer says they
  mean — a panel screen, not a diagnosis; confirm any finding in an accredited
  clinical assay.
- `exploratory = yes`: the methylation comparison had **no replicates**; metilene3's
  p-values/FDR are not valid and DMR evidence marks candidates only. Never quote
  such rows as findings.
- There is deliberately no combined score. If you need one, that is a modelling
  decision for a human analyst, outside this skill's boundary.

## 8. Troubleshooting

| Symptom | Cause / fix |
|---|---|
| exit 4, "metilene3 not found" | Build it (`git clone https://github.com/zzhu1372/metilene3.git && make`) and pass `--metilene3-dir` or set `METILENE3_DIR`. |
| exit 7, "differential-methylation skill not found" | Put the skill folder at `skills/differential-methylation/` or next to the ClawBio checkout, or pass `--dm-dir` / set `EPIVAR_DM_DIR`. |
| exit 2, "no clinical panel" | The prioritizer checkout ships no panel. Pass `--panel panel.json`, or `--skip-variants <previous run>`, or `--no-prioritizer`. |
| exit 3, "refused … no replicates" | One sample per group. Get replicates, or accept candidate-only output with `--exploratory`. |
| exit 2, "group IDs must match matrix columns" | `samples_groups.tsv` IDs differ from matrix header names — fix the IDs (exact match, case-sensitive). |
| Empty DMR table / empty evidence columns | Few samples or strict thresholds upstream commonly yield 0 DMRs; check `methylation/report.md` and metilene3.log. The shortlist still contains every variant. |
| Genome build mismatch (joins look absurd: everything `shared_gene_only`, distances huge) | Lift over or re-annotate so matrix, VCF and BED share one build; epivar cannot detect this for you. |
| SV VCF "not accepted by the prioritizer" | Expected: SVs are structurally outside its genotype-dict interface. They stay in the shortlist as `not_prioritised …` rows (section 1). |
| macOS: metilene3 `make` fails with missing compiler | `xcode-select --install`, then `make` again. |
| Windows | metilene3 needs gcc/make (use WSL). epivar itself and the tests run natively. |

## 9. Limitations and next steps

**Limitations**

- Everything statistical/clinical is inherited from the upstream skills — including
  their limitations (metilene3's model; the panel's coverage: a variant absent from
  the panel is "not prioritised", not "benign").
- Gene matching is exact-symbol; aliases/synonyms are missed.
- First sample's genotype only; no trio/multi-sample logic; no phasing.
- The prioritizer keys on VCF IDs: variants without an rsid/stable id in the ID
  column cannot be screened even if they are on the panel.
- Genome build is stated, never verified.
- The `--demo` fallback DMR table is hand-constructed, not metilene3 output (and is
  labelled as such).

**Next steps**

- Replace exact gene-symbol matching with an alias-aware lookup.
- Support position-based panel matching (chr:pos:ref:alt) once the prioritizer
  grows such keys, removing the VCF-ID dependency.
- Optional annotation of shortlist rows with the DMR's direction of change.
- Multi-sample VCF support (per-sample shortlists).

---

*ClawBio is a research tool. Not a medical device. No real patient data anywhere in
this skill, its demo or its tests.*
