#!/usr/bin/env python3
"""epivar: enhanced variant shortlist from genetic + epigenetic evidence.

A thin orchestration wrapper over two existing ClawBio skills - it calls them,
it never re-implements them:

  methylation (cases/controls) -> differential-methylation  (QC, metilene3, DMR annotation)
  annotated VCF                -> clinical-variant-prioritizer (clinical screening)
  both                         -> variant-DMR-gene association -> enhanced_shortlist.tsv

Stages (each logged; each failure names the stage and exit code):
  1 validate inputs and the genome-build statement
  2 differential-methylation as a subprocess -> dmrs_annotated.tsv
  3 clinical-variant-prioritizer as a subprocess (or the documented fallback)
  4 integrate: variant-DMR-gene association (position window + shared gene names)
  5 write enhanced_shortlist.tsv, report.md, result.json, reproducibility/

Exit codes:
  0 ok | 2 bad input / validation | 3 methylation refused (no replicates; propagated)
  | 4 metilene3 not found (propagated) | 5 metilene3 failed (propagated)
  | 6 prioritizer stage failed | 7 upstream skill not found

Evidence categories are descriptive only. No combined score, no pathogenicity
call, no causal or clinical claim. Research/educational use only. Not a
medical device.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from collections import Counter, OrderedDict
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
REPO_ROOT = SKILL_DIR.parents[1]
for p in (str(SKILL_DIR), str(REPO_ROOT)):
    if p not in sys.path:
        sys.path.insert(0, p)

import epivar_integration as integ  # noqa: E402  (skill-local module)

VERSION = "0.1.0"
DISCLAIMER = ("Research and educational use only. Not a medical device. "
              "Do not use for diagnosis, prognosis or treatment decisions.")

EXIT_OK, EXIT_BAD_INPUT, EXIT_NO_REPLICATES = 0, 2, 3
EXIT_METILENE_MISSING, EXIT_METILENE_FAILED = 4, 5
EXIT_PRIORITIZER_FAILED, EXIT_SKILL_MISSING = 6, 7

PRIORITIZER_COLS = ["rsid", "gene", "hgvs_c", "hgvs_p", "consequence",
                    "clinvar_significance", "clinvar_review", "clinvar_id", "gnomad_af",
                    "vep", "condition", "inheritance", "panels", "source",
                    "genotype", "zygosity", "category", "priority", "rationale"]
VARIANT_COLS = ["chr", "pos", "end", "variant_id", "ref", "alt", "svtype", "variant_genes"]
EPI_COLS = ["dmr_region", "dmr_meandiffabs", "dmr_fdr", "dmr_genes", "distance_bp",
            "shared_genes", "evidence_category", "epigenetic_support", "exploratory"]
SHORTLIST_COLS = VARIANT_COLS + ["clinical_prioritizer_status"] + PRIORITIZER_COLS + EPI_COLS


class StageError(Exception):
    def __init__(self, stage: str, code: int, message: str):
        super().__init__(message)
        self.stage, self.code = stage, code


def log(msg: str) -> None:
    print("[epivar] %s" % msg)


# ---------------------------------------------------------------- CLI
def parse_args(argv):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--methylation", help="CpG methylation matrix TSV (chr, pos, one column per sample)")
    ap.add_argument("--input", help="alias of --methylation (ClawBio convention)")
    ap.add_argument("--groups", help="samples_groups.tsv: ID<TAB>Group, IDs matching matrix columns")
    ap.add_argument("--a", help="bedMethyl file A (pair mode, passed to differential-methylation)")
    ap.add_argument("--b", help="bedMethyl file B (pair mode)")
    ap.add_argument("--names", nargs=2, metavar=("NAME_A", "NAME_B"), help="sample names for pair mode")
    ap.add_argument("--vcf", help="annotated VCF (SnpEff ANN; SNV and/or SV), optionally .gz")
    ap.add_argument("--genes", help="gene BED (chr, start, end, name) for DMR annotation")
    ap.add_argument("--output", "-o", required=True, help="output directory (everything is written here)")
    ap.add_argument("--demo", action="store_true", help="run on the bundled synthetic demo data")
    ap.add_argument("--genome-build", default="", help="genome build of ALL inputs, e.g. GRCh38 (required outside --demo)")
    ap.add_argument("--window", type=int, default=10000, help="bp window for variant-DMR proximity (default 10000)")
    ap.add_argument("--flank", type=int, default=2000, help="passed to differential-methylation --flank")
    ap.add_argument("--min-cov", type=int, default=10, help="passed to differential-methylation --min-cov (pair mode)")
    ap.add_argument("--chroms", default="", help="comma-separated chromosomes to restrict both stages to")
    ap.add_argument("--exploratory", action="store_true",
                    help="passed through to differential-methylation; results are labelled exploratory")
    ap.add_argument("--metilene3-dir", help="passed to differential-methylation --metilene3-dir")
    ap.add_argument("--skip-methylation", metavar="DIR",
                    help="reuse an existing differential-methylation output directory (needs dmrs_annotated.tsv)")
    ap.add_argument("--skip-variants", metavar="DIR",
                    help="reuse an existing epivar prioritizer output directory (needs prioritizer/findings.json)")
    ap.add_argument("--panel", default="", help="clinical panel JSON for clinical-variant-prioritizer")
    ap.add_argument("--no-prioritizer", action="store_true",
                    help="skip clinical prioritisation entirely; every variant is marked not prioritised")
    ap.add_argument("--dm-dir", help="differential-methylation skill folder (default: see --help epilog)")
    ap.add_argument("--prioritizer-dir", help="clinical-variant-prioritizer skill folder")
    return ap.parse_args(argv)


def resolve_skill_dir(explicit, env_var, marker, candidates, what):
    """Find an upstream skill folder. An explicit path must be valid - no fallback."""
    import os
    if explicit:
        d = Path(explicit)
        if (d / marker).is_file():
            return d.resolve()
        raise StageError("resolve-upstream", EXIT_SKILL_MISSING,
                         "%s not found: %s has no %s" % (what, d, marker))
    env = os.environ.get(env_var)
    for cand in ([Path(env)] if env else []) + candidates:
        if (cand / marker).is_file():
            return cand.resolve()
    raise StageError("resolve-upstream", EXIT_SKILL_MISSING,
                     "%s not found. Tried $%s and: %s. Clone/copy the skill or pass its folder explicitly."
                     % (what, env_var, "; ".join(str(c) for c in candidates)))


# ---------------------------------------------------------------- stage 2: methylation
def run_methylation(args, out: Path, notes: list) -> tuple[Path, bool, str]:
    """Run differential-methylation (or reuse/fallback). Returns
    (dmrs_annotated.tsv path, exploratory flag, stage description)."""
    if args.skip_methylation:
        d = Path(args.skip_methylation)
        table = d / "dmrs_annotated.tsv"
        if not table.is_file():
            raise StageError("methylation", EXIT_BAD_INPUT,
                             "--skip-methylation: %s has no dmrs_annotated.tsv" % d)
        log("stage 2 methylation: reusing %s" % table.name)
        return table, detect_exploratory(d), "reused existing output (--skip-methylation)"

    try:
        dm_dir = resolve_skill_dir(
            args.dm_dir, "EPIVAR_DM_DIR", "differential_methylation.py",
            [SKILL_DIR.parent / "differential-methylation", REPO_ROOT.parent / "differential-methylation"],
            "differential-methylation skill")
    except StageError:
        if args.demo:
            return demo_precomputed(notes, "differential-methylation skill not found")
        raise

    meth_out = out / "methylation"
    cmd = [sys.executable, str(dm_dir / "differential_methylation.py"), "--output", str(meth_out),
           "--flank", str(args.flank), "--min-cov", str(args.min_cov)]
    if args.a and args.b:
        cmd += ["--a", args.a, "--b", args.b]
        if args.names:
            cmd += ["--names", *args.names]
    else:
        cmd += ["--matrix", str(args.methylation), "--groups", str(args.groups)]
    if args.genes:
        cmd += ["--genes", str(args.genes)]
    if args.chroms:
        cmd += ["--chroms", args.chroms]
    if args.metilene3_dir:
        cmd += ["--metilene3-dir", args.metilene3_dir]
    if args.exploratory:
        cmd += ["--exploratory"]

    log("stage 2 methylation: running differential-methylation")
    rc = subprocess.run(cmd, cwd=str(dm_dir)).returncode
    if rc == EXIT_NO_REPLICATES:
        raise StageError("methylation", EXIT_NO_REPLICATES,
                         "differential-methylation refused to call DMRs: fewer than 2 samples in a group. "
                         "Statistics are not valid without replicates. Re-run epivar with --exploratory "
                         "to see candidate regions labelled as exploratory.")
    if rc == EXIT_METILENE_MISSING:
        if args.demo:
            return demo_precomputed(notes, "metilene3 not found")
        raise StageError("methylation", EXIT_METILENE_MISSING,
                         "metilene3 not found. Install it (git clone https://github.com/zzhu1372/metilene3.git "
                         "&& make) and pass --metilene3-dir or set METILENE3_DIR.")
    if rc != 0:
        raise StageError("methylation", rc if rc in (EXIT_BAD_INPUT, EXIT_METILENE_FAILED) else EXIT_METILENE_FAILED,
                         "differential-methylation exited %d. See %s" % (rc, meth_out / "report.md"))
    table = meth_out / "dmrs_annotated.tsv"
    if not table.is_file():
        raise StageError("methylation", EXIT_METILENE_FAILED,
                         "differential-methylation exited 0 but wrote no dmrs_annotated.tsv")
    return table, detect_exploratory(meth_out), "ran differential-methylation"


def demo_precomputed(notes: list, reason: str) -> tuple[Path, bool, str]:
    """--demo only: fall back to the bundled, hand-constructed demo DMR table.

    Never used outside --demo; a real run fails with an actionable message
    instead. The table is synthetic and clearly labelled - nothing is
    fabricated as a metilene3 result."""
    table = SKILL_DIR / "demo" / "precomputed" / "dmrs_annotated.tsv"
    note = ("DEMO FALLBACK: %s. The methylation stage used the bundled synthetic demo DMR table "
            "(demo/precomputed/dmrs_annotated.tsv, hand-constructed from the planted demo DMR, "
            "NOT metilene3 output). This fallback exists in --demo mode only." % reason)
    log("stage 2 methylation: " + note)
    notes.append(note)
    return table, False, "demo fallback: bundled precomputed DMR table (%s)" % reason


def detect_exploratory(meth_dir: Path) -> bool:
    """True when the methylation run had no replicates (EXPLORATORY banner)."""
    qc = meth_dir / "qc.json"
    if qc.is_file():
        try:
            d = json.loads(qc.read_text())
        except ValueError:
            return False
        params, groups = d.get("params") or {}, d.get("groups") or {}
        min_n = params.get("min_samples_per_group", 2)
        return bool(params.get("exploratory")) and (
            len(groups) < 2 or any(n < min_n for n in groups.values()))
    report = meth_dir / "report.md"
    return report.is_file() and "EXPLORATORY" in report.read_text()


# ---------------------------------------------------------------- stage 3: prioritizer
def run_prioritizer(args, out: Path, variants: list) -> tuple[dict | None, str]:
    """Run clinical-variant-prioritizer on eligible SNVs, or the documented
    fallback. Returns (api result dict or None, global not-prioritised reason)."""
    if args.skip_variants:
        d = Path(args.skip_variants)
        for cand in (d / "prioritizer" / "findings.json", d / "findings.json"):
            if cand.is_file():
                log("stage 3 prioritizer: reusing %s" % cand.name)
                return json.loads(cand.read_text()), ""
        raise StageError("prioritizer", EXIT_BAD_INPUT,
                         "--skip-variants: %s has no prioritizer/findings.json" % d)
    if args.no_prioritizer:
        log("stage 3 prioritizer: skipped (--no-prioritizer)")
        return None, "prioritizer stage skipped (--no-prioritizer)"

    cvp_dir = resolve_skill_dir(
        args.prioritizer_dir, "EPIVAR_CVP_DIR", "api.py",
        [SKILL_DIR.parent / "clinical-variant-prioritizer"], "clinical-variant-prioritizer skill")
    panel = args.panel
    if not panel:
        bundled = cvp_dir / "data" / "clinical_panel.json"
        if bundled.is_file():
            panel = str(bundled)
        else:
            raise StageError("prioritizer", EXIT_BAD_INPUT,
                             "no clinical panel: the clinical-variant-prioritizer checkout ships no "
                             "data/clinical_panel.json. Pass --panel <panel.json>, or --skip-variants <dir> "
                             "to reuse previous output, or --no-prioritizer to proceed with every variant "
                             "marked as not prioritised.")

    genotypes = {v["id"]: v["genotype"] for v in variants if v["genotype"]}
    pdir = out / "prioritizer"
    pdir.mkdir(parents=True, exist_ok=True)
    (pdir / "genotypes.json").write_text(json.dumps(genotypes, indent=2))
    findings_path = pdir / "findings.json"
    cmd = [sys.executable, str(SKILL_DIR / "epivar_prioritizer_runner.py"),
           "--skill-dir", str(cvp_dir), "--genotypes", str(pdir / "genotypes.json"),
           "--panel", panel, "--output", str(findings_path)]
    log("stage 3 prioritizer: screening %d eligible SNV genotype(s)" % len(genotypes))
    proc = subprocess.run(cmd, capture_output=True, text=True)
    (pdir / "prioritizer.log").write_text((proc.stdout or "") + (proc.stderr or ""))
    if proc.returncode != 0:
        raise StageError("prioritizer", EXIT_PRIORITIZER_FAILED,
                         "clinical-variant-prioritizer failed (adapter exit %d). See %s"
                         % (proc.returncode, pdir / "prioritizer.log"))
    return json.loads(findings_path.read_text()), ""


def findings_by_variant(result: dict | None) -> dict:
    out = {}
    for f in (result or {}).get("findings", []):
        for key in (f.get("id"), f.get("rsid")):
            if key:
                out.setdefault(key, f)
    return out


# ---------------------------------------------------------------- stage 5: outputs
def build_rows(variants, per_variant_link, findings, global_reason, exploratory):
    rows = []
    for i, v in enumerate(variants):
        link = per_variant_link.get(i)
        f = findings.get(v["id"])
        if f:
            status = "prioritised"
        elif global_reason:
            status = "not_prioritised (%s)" % global_reason
        elif v["ineligible_reason"]:
            status = "not_prioritised by clinical-variant-prioritizer (%s)" % v["ineligible_reason"]
        else:
            status = "not_prioritised (not in clinical panel)"
        row = {c: v.get(c, "") for c in ("chr", "pos", "end", "ref", "alt", "svtype")}
        row.update({"variant_id": v["id"], "variant_genes": ";".join(sorted(v["genes"])),
                    "clinical_prioritizer_status": status})
        for c in PRIORITIZER_COLS:
            val = f.get(c, "") if f else ""
            row[c] = ";".join(str(x) for x in val) if isinstance(val, list) else ("" if val is None else val)
        row.update({
            "dmr_region": link["dmr"] if link else "",
            "dmr_meandiffabs": link["dmr_meandiffabs"] if link else "",
            "dmr_fdr": link["dmr_fdr"] if link else "",
            "dmr_genes": link["dmr_genes"] if link else "",
            "distance_bp": link["distance_bp"] if link else "",
            "shared_genes": link["shared_genes"] if link else "",
            "evidence_category": link["evidence"] if link else "",
            "epigenetic_support": "yes" if link else "no",
            "exploratory": "yes" if exploratory else "no",
        })
        prioritised = f is not None
        rows.append((
            (0 if prioritised else 1,
             f.get("priority", 99) if prioritised else 99,
             str(f.get("gene") or "") if prioritised else "",
             integ.ORDER.get(row["evidence_category"], 9),
             row["distance_bp"] if row["distance_bp"] != "" else 10 ** 12,
             row["chr"], row["pos"]),
            row))
    rows.sort(key=lambda t: t[0])
    return [r for _, r in rows]


def write_shortlist(path: Path, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(SHORTLIST_COLS) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in SHORTLIST_COLS) + "\n")


def write_report(out: Path, status, params, stages, rows, prioritizer_result, exploratory, notes):
    lines = ["# epivar report", "", "**Status:** %s" % status, ""]
    if exploratory:
        lines += ["> **EXPLORATORY: the methylation comparison had no replicates. p-values and FDR "
                  "are not valid; DMR evidence here marks candidates only, never findings. Every "
                  "shortlist row carries exploratory=yes.**", ""]
    lines += ["## Parameters", ""] + ["- %s: `%s`" % (k, v) for k, v in params.items()] + [""]
    lines += ["## Stages", "", "| Stage | Outcome |", "|---|---|"]
    lines += ["| %s | %s |" % (k, v) for k, v in stages.items()] + [""]
    if prioritizer_result:
        s = prioritizer_result.get("summary", {})
        lines += ["## Clinical prioritisation (clinical-variant-prioritizer)", "",
                  "- headline: %s" % prioritizer_result.get("headline", ""),
                  "- loci tested: %s | actionable: %s | affected: %s | carriers: %s | uncertain: %s | benign: %s"
                  % (s.get("loci_tested"), s.get("actionable"), s.get("affected"),
                     s.get("carriers"), s.get("uncertain"), s.get("benign")), ""]
    cats = Counter(r["evidence_category"] for r in rows if r["evidence_category"])
    lines += ["## Variant-DMR integration", "",
              "- variants in shortlist: %d" % len(rows),
              "- with epigenetic support: %d" % sum(1 for r in rows if r["epigenetic_support"] == "yes")]
    lines += ["- %s: %d" % (c, cats[c]) for c in integ.ORDER if c in cats] + [""]
    if rows:
        lines += ["## Shortlist (top 10)", "",
                  "| Variant | Status | Category | Evidence | DMR | Distance (bp) | Shared genes |",
                  "|---|---|---|---|---|---|---|"]
        for r in rows[:10]:
            lines.append("| %s %s:%s | %s | %s | %s | %s | %s | %s |"
                         % (r["variant_id"], r["chr"], r["pos"],
                            r["clinical_prioritizer_status"].split(" (")[0], r["category"] or "-",
                            r["evidence_category"] or "-", r["dmr_region"] or "-",
                            r["distance_bp"] if r["distance_bp"] != "" else "-", r["shared_genes"] or "-"))
        lines.append("")
    lines += ["## Notes", ""] + ["- %s" % n for n in notes]
    lines += ["- Evidence categories are descriptive (co-location / shared gene name). They are not "
              "probabilities, not a combined score, and not a pathogenicity or causality claim.",
              "- Genetic prioritisation order comes from clinical-variant-prioritizer unchanged; "
              "epivar never re-ranks it.",
              "- %s" % DISCLAIMER, ""]
    (out / "report.md").write_text("\n".join(lines))


def write_outputs(args, out, rows, links, prioritizer_result, exploratory, stages, notes, status, ok):
    from clawbio.common.report import write_result_json
    from clawbio.common.reproducibility import (ReproCommand, ReproPath,
                                                write_checksums, write_environment_yml,
                                                write_portable_commands_sh)

    params = OrderedDict([
        ("version", VERSION), ("genome_build", args.genome_build or "NOT STATED"),
        ("window_bp", args.window), ("flank_bp", args.flank), ("min_cov", args.min_cov),
        ("chroms", args.chroms or "all"), ("exploratory", args.exploratory),
        ("vcf", Path(args.vcf).name if args.vcf else ""),
    ])
    write_report(out, status, params, stages, rows, prioritizer_result, exploratory, notes)

    cats = Counter(r["evidence_category"] for r in rows if r["evidence_category"])
    summary = {
        "variants": len(rows),
        "prioritised": sum(1 for r in rows if r["clinical_prioritizer_status"] == "prioritised"),
        "not_prioritised": sum(1 for r in rows if r["clinical_prioritizer_status"] != "prioritised"),
        "with_epigenetic_support": sum(1 for r in rows if r["epigenetic_support"] == "yes"),
        "evidence_categories": dict(cats),
        "exploratory": exploratory,
        "genome_build": args.genome_build or "NOT STATED",
        "stages": dict(stages),
    }
    checksum = ""
    if args.vcf and Path(args.vcf).is_file():
        from clawbio.common.checksums import sha256_file
        checksum = sha256_file(Path(args.vcf))
    write_result_json(out, "epivar", VERSION, summary,
                      {"shortlist": rows, "n_links": len(links)},
                      input_checksum=checksum, status=status, ok=ok)

    # reproducibility bundle last, so checksums cover every output
    rendered: list = []
    argv = list(sys.argv[1:])
    i = 0
    while i < len(argv):
        a = argv[i]
        if a in ("--output", "-o") and i + 1 < len(argv):
            rendered += [a, ReproPath(out, anchor="output_dir")]
            i += 2
            continue
        if not a.startswith("-") and Path(a).exists():
            rendered.append(ReproPath(Path(a).resolve()))
        else:
            rendered.append(a)
        i += 1
    sh = write_portable_commands_sh(out, ReproCommand(script_path=Path("skills") / "epivar" / "epivar.py",
                                                      args=rendered, comment="epivar v%s" % VERSION),
                                    repo_root=REPO_ROOT)
    # commands.sh is a bash script: keep the script reference POSIX even when generated on Windows
    sh.write_text(sh.read_text().replace("skills\\epivar\\epivar.py", "skills/epivar/epivar.py"), newline="\n")
    write_environment_yml(out, "clawbio-epivar", pip_deps=[])
    files = sorted(p for p in out.rglob("*") if p.is_file() and p.name != "checksums.sha256")
    write_checksums(files, out, anchor=out)


# ---------------------------------------------------------------- main
def validate(args):
    if args.demo:
        d = SKILL_DIR / "demo"
        args.methylation = args.methylation or str(d / "demo_matrix.tsv")
        args.groups = args.groups or str(d / "demo_groups.tsv")
        args.genes = args.genes or str(d / "demo_genes.bed")
        args.vcf = args.vcf or str(d / "demo_variants.vcf")
        args.panel = args.panel or str(d / "synthetic_panel.json")
        args.genome_build = args.genome_build or "synthetic-demo (toy chr22 coordinates, no real build)"
    if args.input and not args.methylation:
        args.methylation = args.input
    if not args.genome_build:
        raise StageError("validate", EXIT_BAD_INPUT,
                         "state the genome build of ALL inputs with --genome-build (e.g. GRCh38). "
                         "Coordinates are build-specific: variants, methylation and the gene BED must "
                         "share one build or every join in this skill is wrong.")
    if not args.vcf:
        raise StageError("validate", EXIT_BAD_INPUT, "--vcf is required (annotated VCF, SnpEff ANN)")
    have_matrix = bool(args.methylation and args.groups)
    have_pair = bool(args.a and args.b)
    if not (have_matrix or have_pair or args.skip_methylation):
        raise StageError("validate", EXIT_BAD_INPUT,
                         "give methylation input: --methylation + --groups (matrix mode), "
                         "--a/--b (bedMethyl pair mode), or --skip-methylation <dir> to reuse a "
                         "previous differential-methylation output")
    for label, p in (("--vcf", args.vcf), ("--methylation", args.methylation), ("--groups", args.groups),
                     ("--genes", args.genes), ("--a", args.a), ("--b", args.b),
                     ("--panel", args.panel or None)):
        if p and not Path(p).is_file():
            raise StageError("validate", EXIT_BAD_INPUT, "%s file not found: %s" % (label, p))
    for label, v in (("--window", args.window), ("--flank", args.flank), ("--min-cov", args.min_cov)):
        if v < 0:
            raise StageError("validate", EXIT_BAD_INPUT, "%s must be >= 0" % label)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    sys.argv = [sys.argv[0]] + argv  # so the reproducibility bundle records the real call
    args = parse_args(argv)
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    stages: OrderedDict[str, str] = OrderedDict()
    notes = ["Variant-DMR window: an explicit, adjustable assumption (--window)."]
    try:
        log("stage 1 validate")
        validate(args)
        notes.insert(0, "Genome build is stated, not checked: %s" % args.genome_build)
        stages["1 validate"] = "ok (genome build: %s)" % args.genome_build

        dmr_table, exploratory, meth_desc = run_methylation(args, out, notes)
        stages["2 methylation"] = meth_desc
        if exploratory:
            notes.append("EXPLORATORY methylation run (no replicates): DMR statistics are not valid; "
                         "the exploratory flag is carried into every shortlist row.")

        chroms = {c for c in args.chroms.split(",") if c}
        variants = integ.parse_vcf_variants(args.vcf, chroms or None)
        if not variants:
            raise StageError("prioritizer", EXIT_BAD_INPUT,
                             "no variants parsed from %s (after --chroms filter)" % Path(args.vcf).name)
        prioritizer_result, global_reason = run_prioritizer(args, out, variants)
        stages["3 prioritizer"] = (global_reason or "ran clinical-variant-prioritizer: "
                                   + (prioritizer_result or {}).get("headline", ""))

        log("stage 4 integrate: %d variant(s), window %d bp" % (len(variants), args.window))
        per_variant, links = integ.integrate(variants, dmr_table, args.window)
        idir = out / "integration"
        idir.mkdir(parents=True, exist_ok=True)
        integ.write_links(idir / "links.tsv", links)
        stages["4 integrate"] = "%d variant-DMR link(s)" % len(links)

        log("stage 5 write outputs")
        findings = findings_by_variant(prioritizer_result)
        rows = build_rows(variants, per_variant, findings, global_reason, exploratory)
        write_shortlist(out / "enhanced_shortlist.tsv", rows)
        stages["5 outputs"] = "enhanced_shortlist.tsv (%d row(s))" % len(rows)
        write_outputs(args, out, rows, links, prioritizer_result, exploratory, stages,
                      notes, "completed", True)
        log("done: %s" % (out / "enhanced_shortlist.tsv"))
        return EXIT_OK
    except StageError as e:
        stages[e.stage] = "FAILED (exit %d)" % e.code
        print("[epivar] FAILED at stage '%s' (exit %d): %s" % (e.stage, e.code, e), file=sys.stderr)
        try:
            write_outputs(args, out, [], [], None, False, stages,
                          notes + ["FAILED at stage '%s': %s" % (e.stage, e)],
                          "FAILED at stage '%s'" % e.stage, False)
        except Exception as bundle_exc:  # never mask the stage failure
            print("[epivar] (failure report could not be written: %s)" % bundle_exc, file=sys.stderr)
        return e.code


if __name__ == "__main__":
    sys.exit(main())
