<p align="center">
  <img src="assets/epivar-logo.svg" alt="EpiVar — connect genetic variants with epigenetic evidence" width="360">
</p>

<h1 align="center">EpiVar</h1>

<p align="center">
  An evidence-aware workflow for connecting genetic variants with differential methylation.
</p>

<p align="center">
  <a href="EpiVar%20team%20ClawBio.pdf">Team presentation</a>
  · Research and educational use only
</p>

EpiVar brings together an annotated variant call set and case/control methylation
results to produce an **enhanced variant shortlist**. It orchestrates two existing
ClawBio skills and joins their outputs by genomic proximity and gene names; it does
not replace either skill or reinterpret their findings.

> **Important:** EpiVar does not calculate DMR statistics, make clinical
> classifications, or produce a combined score or causal claim. Its evidence
> categories describe proximity and shared gene names only. It is not a medical
> device and must not be used for diagnosis, prognosis, or treatment decisions.

## Contents

- [Quick start](#quick-start)
- [Requirements and installation](#requirements-and-installation)
- [How EpiVar works](#how-epivar-works)
- [Run on your data](#run-on-your-data)
- [Outputs](#outputs)
- [Interpret results responsibly](#interpret-results-responsibly)
- [Tests](#tests)
- [Troubleshooting](#troubleshooting)
- [Limitations](#limitations)

## Quick start

From the ClawBio checkout root, after installing this repository at
`skills/epivar/` and making the `clinical-variant-prioritizer` skill available:

```bash
uv run python skills/epivar/epivar.py --demo --output /tmp/epivar-demo
```

The demo uses seeded synthetic data: three controls, three cases, five synthetic
variants, and a synthetic clinical panel. If the differential-methylation skill or
metilene3 is unavailable, **demo mode only** uses a bundled, hand-constructed DMR
table and marks the report `DEMO FALLBACK`. This fallback is not metilene3 output.
Real runs fail with an actionable message instead of using synthetic results.
The upstream prioritizer skill itself is not bundled. To smoke-test integration
without it, add `--no-prioritizer`; the resulting shortlist will not include
clinical prioritization. The ClawBio runtime is still required for report and
reproducibility output.

The expected shortlist has five rows, in this order:

| Variant | Prioritizer result | Epigenetic evidence |
|---|---|---|
| `EPI_VAR_2` | Affected | Within 100 bp |
| `EPI_VAR_1` | Actionable | Shared `GENE_A`, overlapping DMR |
| `EPI_VAR_3` | Benign | Shared `GENE_A`, 24,500 bp away |
| `EPI_SV_1` | Not eligible for the prioritizer (structural variant) | Shared gene and within window |
| `EPI_VAR_4` | Not in the clinical panel | No epigenetic support |

## Requirements and installation

- Python 3.12 or newer and the ClawBio runtime.
- The ClawBio `differential-methylation` and `clinical-variant-prioritizer` skills.
- `metilene3` for real methylation analysis (Linux, WSL, or macOS; requires `gcc`
  and `make`).

EpiVar's orchestration uses the Python standard library; report and
reproducibility output use helpers from the ClawBio runtime. The test suite also
needs `pytest` and `hypothesis`; `environment.yml` provides a Conda environment
for them.

Clone ClawBio, install this repository as its `epivar` skill, and install the
runtime dependencies:

```bash
git clone https://github.com/ClawBio/ClawBio.git
cd ClawBio
git clone https://github.com/muaiz/epivar.git skills/epivar
uv sync
```

Place the `differential-methylation` skill at
`skills/differential-methylation/`, or set `EPIVAR_DM_DIR` / pass `--dm-dir`.
The prioritizer is expected at `skills/clinical-variant-prioritizer/` or can be
selected with `--prioritizer-dir`. The prioritizer checkout does **not** include a
clinical panel; provide one with `--panel`. The demo includes a synthetic panel.

Build metilene3 separately and configure its location:

```bash
git clone https://github.com/zzhu1372/metilene3.git ~/metilene3
cd ~/metilene3 && make
export METILENE3_DIR=~/metilene3
```

Alternatively, create the Python test environment with Conda from this repository:

```bash
conda env create -f environment.yml
```

## How EpiVar works

```mermaid
flowchart LR
    M[Methylation data<br/>cases vs controls] --> DM[differential-methylation<br/>QC, DMR calling and annotation]
    V[Annotated VCF<br/>SnpEff ANN] --> CVP[clinical-variant-prioritizer<br/>panel screening]
    DM -->|dmrs_annotated.tsv| INT[Integration<br/>position and gene joins]
    CVP -->|findings.json| INT
    INT --> OUT[Enhanced variant shortlist<br/>genetic + epigenetic evidence]
```

1. **Methylation:** EpiVar calls `differential-methylation` through its CLI.
2. **Variant prioritization:** it submits eligible VCF variants to the
   prioritizer's public `api.run(genotypes, options)` interface in a subprocess.
3. **Integration:** it associates every input variant with DMRs by genomic
   distance and exact gene-symbol matches.
4. **Reporting:** it writes the shortlist, run report, machine-readable result,
   and reproducibility files.

### Data and join contract

- `differential-methylation` supplies `dmrs_annotated.tsv` with
  `chr, start, end, length_cpgs, meandiffabs, fdr_kwt, genes`, plus QC and report
  files. EpiVar does not calculate DMR statistics.
- The prioritizer accepts a mapping of variant ID to diploid genotype, not a VCF.
  Its findings and ranking are retained unchanged. Variants it cannot screen
  (including structural variants, multi-allelic records, or records missing an ID
  or genotype) remain in the shortlist with a reason.
- VCF positions are 1-based inclusive; DMR coordinates are BED-style 0-based
  half-open. EpiVar converts variants to 0-based half-open intervals before
  intersecting. A VCF `POS` equal to a DMR's 0-based `start` is one base away, not
  an overlap. Distance `0` means overlap; `1` means adjacent.
- Gene matching compares SnpEff `ANN` gene symbols (excluding
  `intergenic_region`) with annotated DMR gene names. Matching is exact, so aliases
  may not match.
- All input coordinates must use the same genome build. `--genome-build` records
  the build but cannot verify it; mismatched builds can produce incorrect joins.

## Run on your data

### Input formats

- **Methylation matrix:** TSV with `chr`, `pos`, then one column per sample.
  Values are fractions from 0 to 1; `.` denotes missing data. Supply a
  `--groups` TSV containing `ID<TAB>Group`, with IDs matching matrix headers
  exactly.
- **bedMethyl pair:** use `--a`, `--b`, and `--names`. Column 10 is valid coverage
  and column 11 is percent modified; sites below `--min-cov` (default 10) in
  either file are dropped. With one sample per group, pass `--exploratory`.
- **Annotated VCF:** supply `--vcf` (optionally gzipped), with SnpEff `ANN` gene
  annotations. SNVs and Sniffles2-style structural variants are supported;
  EpiVar uses the first sample's genotype.
- **Gene BED:** optional `--genes` file with `chr, start, end, name`, on the same
  genome build as the other inputs.
- **Clinical panel:** supply `--panel` with a panel JSON supported by the
  clinical-variant-prioritizer.

### Example

```bash
uv run python skills/epivar/epivar.py \
  --methylation cohort_matrix.tsv --groups samples_groups.tsv \
  --vcf annotated.vcf.gz --genes genes_grch38.bed \
  --genome-build GRCh38 --panel my_panel.json \
  --window 10000 --output results/epivar_run1
```

Start with one chromosome (`--chroms chr22`) and review the report before running
genome-wide. EpiVar's parsing and integration usually take seconds; methylation
analysis can take minutes or longer.

To run through ClawBio after installing EpiVar as a skill:

```bash
python clawbio.py run epivar --demo
```

### Useful options

| Option | Purpose |
|---|---|
| `--window` | Maximum distance for a proximity link (default: 10,000 bp) |
| `--flank` | Passed to differential-methylation (default: 2,000 bp) |
| `--chroms` | Restrict both stages to comma-separated chromosomes |
| `--exploratory` | Permit no-replicate methylation analysis; results are flagged |
| `--skip-methylation DIR` | Reuse a prior methylation output directory |
| `--skip-variants DIR` | Reuse prior prioritizer findings |
| `--no-prioritizer` | Skip clinical prioritization |
| `--dm-dir`, `--prioritizer-dir` | Select upstream skill directories |
| `--metilene3-dir` | Select the metilene3 installation |

Exit codes: `0` success, `2` invalid input, `3` methylation refused due to no
replicates, `4` metilene3 missing, `5` metilene3 failed, `6` prioritizer failed,
`7` upstream skill missing.

## Outputs

| Path | Contents |
|---|---|
| `enhanced_shortlist.tsv` | One row per VCF variant, including variants not prioritized |
| `report.md` | Stages, parameters, summaries, top results, and caveats |
| `result.json` | Structured summary and full shortlist |
| `methylation/` | Differential-methylation outputs (when that stage runs) |
| `prioritizer/genotypes.json` | Genotypes submitted to the prioritizer |
| `prioritizer/findings.json` | Unmodified prioritizer result |
| `prioritizer/prioritizer.log` | Prioritizer adapter output |
| `integration/links.tsv` | All variant-DMR links; the shortlist retains the best link |
| `reproducibility/` | Replay command, Conda environment, and SHA-256 checksums |

The shortlist includes the original prioritizer fields
(`rsid, gene, hgvs_c, hgvs_p, consequence, clinvar_significance, clinvar_review,
clinvar_id, gnomad_af, vep, condition, inheritance, panels, source, genotype,
zygosity, category, priority, rationale`) and these integration fields:

| Field | Meaning |
|---|---|
| `variant_genes` | Gene symbols extracted from SnpEff `ANN` |
| `clinical_prioritizer_status` | Prioritized status or the reason it was not |
| `dmr_region` | Best-linked DMR (`chr:start-end`, 0-based start) |
| `dmr_meandiffabs`, `dmr_fdr` | DMR statistics as supplied by the upstream skill |
| `dmr_genes` | DMR gene annotations, with `(near)` suffix removed |
| `distance_bp` | 0 = overlap; 1 = adjacent; otherwise distance in base pairs |
| `shared_genes` | Exact gene symbols present in both annotations |
| `evidence_category` | `shared_gene+within_window`, `within_window`, or `shared_gene_only` |
| `epigenetic_support` | `yes` if a DMR link exists; otherwise `no` |
| `exploratory` | `yes` when methylation analysis had no replicates |

Prioritized rows retain the prioritizer's order (`priority`, then gene); epigenetic
evidence does not re-rank genetic findings. Non-prioritized variants are kept and
sorted after prioritized rows.

## Interpret results responsibly

- `shared_gene+within_window` means the variant is within the configured distance
  of a DMR and shares a gene symbol with its annotation. It does **not** establish
  pathogenicity, causality, regulation, or clinical actionability.
- `within_window` describes proximity only. `shared_gene_only` can refer to a
  match at any distance, even far away on the same chromosome.
- Prioritizer fields report what the upstream panel-screening method returned;
  they are not a diagnosis. Confirm clinical findings through appropriate
  accredited testing and qualified professionals.
- An `exploratory = yes` result had no biological replicates. Its DMR statistics
  are not valid for inferential claims; treat the output as candidate-generating
  only.
- There is intentionally no combined score, probability, or pathogenicity call.

## Tests

From the ClawBio checkout root:

```bash
uv run pytest skills/epivar/tests/ -q
```

Run tests with this repository installed at `skills/epivar/` and the
`clinical-variant-prioritizer` skill available, as described above.

The tests exercise EpiVar's orchestration, VCF parsing, integration, shortlist,
and report. metilene3 is stubbed; tests that need the real
differential-methylation skill are skipped when it is unavailable. The end-to-end
demo uses synthetic data and a synthetic panel.

## Troubleshooting

| Symptom | Likely cause and remedy |
|---|---|
| Exit `4`: metilene3 not found | Build it with `make`; set `METILENE3_DIR` or pass `--metilene3-dir`. |
| Exit `7`: differential-methylation not found | Install the skill at `skills/differential-methylation/`, set `EPIVAR_DM_DIR`, or pass `--dm-dir`. |
| Exit `2`: no clinical panel | Pass `--panel`, reuse findings with `--skip-variants`, or use `--no-prioritizer`. |
| Exit `3`: no replicates | Add replicates or explicitly opt into candidate-only output with `--exploratory`. |
| Group IDs do not match matrix columns | Make `--groups` IDs exactly match the matrix headers (case-sensitive). |
| Empty DMR table or evidence fields | Check methylation QC/report and upstream thresholds; the shortlist still includes every variant. |
| Implausible distances or gene-only matches | Confirm all inputs use the same genome build; EpiVar cannot validate this. |
| Structural variants are not prioritized | Expected: the prioritizer accepts genotype dictionaries, not SVs. SV rows remain in the shortlist with a reason. |
| metilene3 build fails on macOS | Install the Xcode command-line tools with `xcode-select --install`, then retry. |
| Windows | Run metilene3 under WSL with `gcc` and `make`; EpiVar and tests can run natively. |

## Limitations

- Statistical and clinical interpretation comes entirely from the upstream skills.
- Exact gene-symbol matching can miss aliases and synonyms.
- Only the first VCF sample is used; there is no phasing or multi-sample analysis.
- The prioritizer uses VCF IDs, so a variant without a stable ID cannot be screened.
- The genome build is recorded, not verified.
- The demo's fallback DMR table is synthetic and hand-constructed, not metilene3 output.

## References

- [Corpas et al. 2021, Frontiers in Genetics 12:535123](https://doi.org/10.3389/fgene.2021.535123) — prioritization method via clinical-variant-prioritizer.
- [Zhu et al., metilene3, Nature Communications 17:5848 (2026)](https://doi.org/10.1038/s41467-026-74931-y) — DMR calling via differential-methylation.

ClawBio is a research tool. EpiVar and its demo use synthetic data only; never
commit or upload real patient data.
