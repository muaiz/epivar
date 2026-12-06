"""Tests for the epivar skill (red/green + property tests).

What is REAL and what is STUBBED here:
  * epivar's own code (orchestration, VCF parsing, integration, shortlist,
    report): always REAL.
  * metilene3: ALWAYS STUBBED (``stub_metilene3`` writes a fixed DMRs.tsv),
    the same pattern differential-methylation's own tests use. No test in
    this file exercises real metilene3 statistics.
  * differential-methylation: the REAL skill is used where the checkout
    provides it (tests marked ``needs_dm`` skip otherwise); orchestration and
    exit-code tests use a STUB runner (``stub_dm``) that honours the skill's
    CLI and output contract (dmrs_annotated.tsv + qc.json + exit codes).
  * clinical-variant-prioritizer: the REAL ``api.py`` from
    skills/clinical-variant-prioritizer, always driven with the bundled
    SYNTHETIC demo panel (the skill itself ships no panel file).
"""
from __future__ import annotations

import gzip
import importlib.util
import json
import sys
import textwrap
from pathlib import Path

import pytest
from hypothesis import example, given, settings
from hypothesis import strategies as st

SKILL = Path(__file__).resolve().parents[1]
REPO = SKILL.parents[1]
DEMO = SKILL / "demo"
DM_DIR = next((d for d in (SKILL.parent / "differential-methylation",
                           REPO.parent / "differential-methylation")
               if (d / "differential_methylation.py").is_file()), None)
needs_dm = pytest.mark.skipif(DM_DIR is None, reason=(
    "real differential-methylation skill not found next to the ClawBio checkout; "
    "orchestration is still covered by the stub_dm tests"))


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


ei = _load("epivar_integration", SKILL / "epivar_integration.py")
ep = _load("epivar_main", SKILL / "epivar.py")


# ---------------------------------------------------------------- helpers
def variant(chrom="chr22", pos=100, vid="V1", end=None, genes=(), svtype="",
            ref="A", alt="T", genotype="AT", reason=None):
    return {"chr": chrom, "pos": pos, "end": end or pos, "id": vid, "ref": ref,
            "alt": alt, "svtype": svtype, "genes": set(genes),
            "genotype": genotype, "ineligible_reason": reason}


def dmr_table(tmp_path, rows):
    p = tmp_path / "dmrs_annotated.tsv"
    lines = ["chr\tstart\tend\tlength_cpgs\tmeandiffabs\tfdr_kwt\tgenes"]
    lines += ["%s\t%d\t%d\t10\t0.5\t0.01\t%s" % r for r in rows]
    p.write_text("\n".join(lines) + "\n")
    return p


def best(tmp_path, v, rows, window=10000):
    per_variant, _ = ei.integrate([v], dmr_table(tmp_path, rows), window)
    return per_variant[0]


@pytest.fixture
def stub_metilene3(tmp_path):
    """STUB for metilene3 (writes one fixed DMR; no statistics are computed)."""
    d = tmp_path / "m3"
    d.mkdir()
    (d / "metilene3.py").write_text(textwrap.dedent("""
        import os, sys
        a = sys.argv
        assert os.path.exists(a[a.index("-i") + 1]) and os.path.exists(a[a.index("-g") + 1])
        o = a[a.index("-o") + 1]
        os.makedirs(o, exist_ok=True)
        with open(os.path.join(o, "DMRs.tsv"), "w") as f:
            f.write("chr\\tstart\\tstop\\tmeandiffabs\\tp-kwt\\tlength\\tfdr-kwt\\n")
            f.write("chr22\\t13751\\t15501\\t0.5\\t0.01\\t71\\t0.04\\n")
    """))
    return str(d)


@pytest.fixture
def stub_dm(tmp_path):
    """STUB for the differential-methylation runner, honouring its CLI/output
    contract. Behaviour is set through behaviour.json: {"exit": N}."""
    d = tmp_path / "dm_stub"
    d.mkdir()
    (d / "behaviour.json").write_text('{"exit": 0}')
    (d / "differential_methylation.py").write_text(textwrap.dedent("""
        import json, os, sys
        here = os.path.dirname(os.path.abspath(__file__))
        beh = json.load(open(os.path.join(here, "behaviour.json")))
        argv = sys.argv[1:]
        out = argv[argv.index("--output") + 1]
        os.makedirs(out, exist_ok=True)
        with open(os.path.join(out, "argv.json"), "w") as f:
            json.dump(argv, f)
        if beh.get("exit", 0):
            sys.exit(beh["exit"])
        explor = "--exploratory" in argv
        with open(os.path.join(out, "dmrs_annotated.tsv"), "w") as f:
            f.write("chr\\tstart\\tend\\tlength_cpgs\\tmeandiffabs\\tfdr_kwt\\tgenes\\n")
            f.write("chr22\\t13749\\t15500\\t71\\t0.5\\t0.01\\tGENE_A;GENE_B(near)\\n")
        groups = {"A": 1, "B": 1} if explor else {"control": 3, "case": 3}
        with open(os.path.join(out, "qc.json"), "w") as f:
            json.dump({"qc": {}, "groups": groups,
                       "params": {"exploratory": explor, "min_samples_per_group": 2}}, f)
        sys.exit(0)
    """))
    return d


def base_args(tmp_path, stub_dm):
    """A valid matrix-mode invocation against the stub dm skill, the real
    prioritizer and the synthetic demo panel."""
    return ["--methylation", str(DEMO / "demo_matrix.tsv"),
            "--groups", str(DEMO / "demo_groups.tsv"),
            "--vcf", str(DEMO / "demo_variants.vcf"),
            "--genes", str(DEMO / "demo_genes.bed"),
            "--panel", str(DEMO / "synthetic_panel.json"),
            "--dm-dir", str(stub_dm),
            "--genome-build", "synthetic-test",
            "--output", str(tmp_path / "out")]


def read_shortlist(out):
    lines = (out / "enhanced_shortlist.tsv").read_text().splitlines()
    header = lines[0].split("\t")
    return [dict(zip(header, l.split("\t"))) for l in lines[1:]]


# ---------------------------------------------------------------- integration logic
def test_overlap_and_distance_zero_vs_one_based_edges(tmp_path):
    """VCF POS is 1-based; the DMR table start is 0-based half-open. A DMR at
    0-based [100, 200) covers 1-based positions 101..200 exactly."""
    rows = [("chr22", 100, 200, "GENE_A")]
    assert best(tmp_path, variant(pos=101, genes={"X"}), rows)["distance_bp"] == 0  # first base
    assert best(tmp_path, variant(pos=200, genes={"X"}), rows)["distance_bp"] == 0  # last base
    assert best(tmp_path, variant(pos=100, genes={"X"}), rows)["distance_bp"] == 1  # 1-based 100 = 0-based 99
    assert best(tmp_path, variant(pos=201, genes={"X"}), rows)["distance_bp"] == 1
    # an SV spanning the DMR via INFO END overlaps even though POS is upstream
    assert best(tmp_path, variant(pos=50, end=150, svtype="DEL", genes={"X"}), rows)["distance_bp"] == 0


def test_evidence_categories(tmp_path):
    rows = [("chr22", 13749, 15500, "GENE_A;GENE_B(near)")]
    both = best(tmp_path, variant(pos=13900, genes={"GENE_A"}), rows)
    near = best(tmp_path, variant(pos=15600, genes={"GENE_Z"}), rows)
    gene_only = best(tmp_path, variant(pos=40000, genes={"GENE_A"}), rows)
    none = best(tmp_path, variant(chrom="chr1", pos=500, genes={"GENE_X"}), rows)
    assert both["evidence"] == "shared_gene+within_window" and both["distance_bp"] == 0
    assert near["evidence"] == "within_window" and near["shared_genes"] == ""
    assert gene_only["evidence"] == "shared_gene_only" and gene_only["distance_bp"] == 24500
    assert none is None
    # "(near)" annotations count as DMR genes for matching
    assert best(tmp_path, variant(pos=40000, genes={"GENE_B"}), rows)["evidence"] == "shared_gene_only"


def test_window_parameter_is_adjustable(tmp_path):
    rows = [("chr22", 13749, 15500, "GENE_A")]
    near_no_gene = variant(pos=15600, genes={"GENE_Z"})       # 100 bp from the DMR
    assert best(tmp_path, near_no_gene, rows, window=10) is None
    assert best(tmp_path, near_no_gene, rows, window=100)["evidence"] == "within_window"
    # a shared gene links at any distance, independent of the window
    far_shared = variant(pos=400000, genes={"GENE_A"})
    assert best(tmp_path, far_shared, rows, window=10)["evidence"] == "shared_gene_only"


@settings(deadline=None, max_examples=200)
@given(pos=st.integers(1, 500), start=st.integers(0, 500), length=st.integers(1, 100),
       window=st.integers(0, 150), shared=st.booleans())
@example(pos=100, start=100, length=50, window=0, shared=False)  # 1-based POS == 0-based start: NOT an overlap
def test_link_category_and_distance_invariants(pos, start, length, window, shared):
    """Property: categories follow exactly from (overlap/gap vs window, shared
    gene); distance 0 iff the 0-based intervals truly intersect."""
    end = start + length
    d = {"chr": "c", "start": start, "end": end,
         "genes": {"G"} if shared else {"H"}, "meandiffabs": "", "fdr_kwt": ""}
    index = ei.build_index({"c": [(start, end, d)]})
    by_gene = {g: [d] for g in d["genes"]}
    links = ei.links_for_variant(variant(chrom="c", pos=pos, genes={"G"}), index, by_gene, window)
    vs, ve = pos - 1, pos
    dist = ei.distance_bp(vs, ve, start, end)
    overlap = vs < end and ve > start
    assert (dist == 0) == overlap
    near = dist <= window
    if not near and not shared:
        assert links == []
    else:
        assert len(links) == 1
        link = links[0]
        expected = ("shared_gene+within_window" if shared and near
                    else "within_window" if near else "shared_gene_only")
        assert link["evidence"] == expected
        assert link["distance_bp"] == dist


# ---------------------------------------------------------------- VCF parsing
def test_genotype_extraction_and_eligibility(tmp_path):
    vcf = tmp_path / "t.vcf"
    vcf.write_text("\n".join([
        "##fileformat=VCFv4.2",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
        "chr22\t10\tV_HET\tA\tT\t50\tPASS\tANN=T|missense_variant|M|GENE_A|GENE_A|t|T1|||||||\tGT\t0/1",
        "chr22\t20\tV_HOM\tC\tG\t50\tPASS\t.\tGT:DP\t1|1:30",
        "chr22\t30\tV_REF\tA\tG\t50\tPASS\t.\tGT\t0/0",
        "chr22\t40\tV_NOCALL\tA\tG\t50\tPASS\t.\tGT\t./.",
        "chr22\t50\tV_SV\tN\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=90\tGT\t0/1",
        "chr22\t60\tV_MULTI\tA\tG,C\t50\tPASS\t.\tGT\t1/2",
        "chr22\t70\t.\tA\tG\t50\tPASS\t.\tGT\t0/1",
    ]) + "\n")
    v = {x["id"]: x for x in ei.parse_vcf_variants(vcf)}
    assert v["V_HET"]["genotype"] == "AT" and v["V_HET"]["ineligible_reason"] is None
    assert v["V_HET"]["genes"] == {"GENE_A"}
    assert v["V_HOM"]["genotype"] == "GG"           # phased separator and extra FORMAT keys
    assert v["V_REF"]["genotype"] == "AA"           # reference calls are still screened
    assert v["V_NOCALL"]["genotype"] is None and "missing" in v["V_NOCALL"]["ineligible_reason"]
    assert v["V_SV"]["genotype"] is None and "structural variant" in v["V_SV"]["ineligible_reason"]
    assert v["V_SV"]["end"] == 90
    assert v["V_MULTI"]["ineligible_reason"] == "multi-allelic site"
    assert v["."]["ineligible_reason"] == "no variant identifier to match the clinical panel"
    assert len(v) == 7  # nothing dropped


def test_gzipped_vcf_is_accepted(tmp_path):
    gz = tmp_path / "t.vcf.gz"
    with gzip.open(gz, "wt") as fh:
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
                 "chr22\t10\tV1\tA\tT\t50\tPASS\t.\tGT\t0/1\n")
    assert ei.parse_vcf_variants(gz)[0]["genotype"] == "AT"


# ---------------------------------------------------------------- orchestration (stub dm, real prioritizer)
@pytest.mark.parametrize("code", [2, 3, 4, 5])
def test_exit_codes_propagate_from_methylation_stage(tmp_path, stub_dm, code, capsys):
    (stub_dm / "behaviour.json").write_text(json.dumps({"exit": code}))
    rc = ep.main(base_args(tmp_path, stub_dm))
    assert rc == code
    assert "FAILED at stage 'methylation'" in capsys.readouterr().err


def test_no_replicate_guard_message_points_to_exploratory(tmp_path, stub_dm, capsys):
    (stub_dm / "behaviour.json").write_text('{"exit": 3}')
    rc = ep.main(base_args(tmp_path, stub_dm))
    assert rc == 3
    err = capsys.readouterr().err
    assert "replicates" in err and "--exploratory" in err
    assert not (tmp_path / "out" / "enhanced_shortlist.tsv").exists()  # never fabricated


def test_exploratory_passes_through_and_flags_every_row(tmp_path, stub_dm):
    rc = ep.main(base_args(tmp_path, stub_dm) + ["--exploratory"])
    assert rc == 0
    out = tmp_path / "out"
    argv = json.loads((out / "methylation" / "argv.json").read_text())
    assert "--exploratory" in argv                       # passed through to differential-methylation
    rows = read_shortlist(out)
    assert rows and all(r["exploratory"] == "yes" for r in rows)
    assert "EXPLORATORY" in (out / "report.md").read_text()


def test_sv_fallback_keeps_unprioritisable_variants(tmp_path, stub_dm):
    """Sniffles2-style SVs cannot be screened by clinical-variant-prioritizer
    (genotype-dict API, SNV zygosity only): they must be kept, integrated and
    marked - never silently dropped."""
    rc = ep.main(base_args(tmp_path, stub_dm))
    assert rc == 0
    rows = {r["variant_id"]: r for r in read_shortlist(tmp_path / "out")}
    assert len(rows) == 5
    sv = rows["EPI_SV_1"]
    assert sv["clinical_prioritizer_status"].startswith(
        "not_prioritised by clinical-variant-prioritizer (structural variant")
    assert sv["evidence_category"] == "shared_gene+within_window"
    assert rows["EPI_VAR_4"]["clinical_prioritizer_status"] == "not_prioritised (not in clinical panel)"
    assert rows["EPI_VAR_4"]["epigenetic_support"] == "no"


def test_sorting_keeps_prioritizer_order_then_evidence(tmp_path, stub_dm):
    rc = ep.main(base_args(tmp_path, stub_dm))
    assert rc == 0
    ids = [r["variant_id"] for r in read_shortlist(tmp_path / "out")]
    # prioritizer order (affected < actionable < benign) first, never re-ranked
    # by epigenetic evidence; non-prioritised variants follow, by evidence category.
    assert ids == ["EPI_VAR_2", "EPI_VAR_1", "EPI_VAR_3", "EPI_SV_1", "EPI_VAR_4"]


def test_prioritizer_failure_is_exit_6(tmp_path, stub_dm, capsys):
    bad_panel = tmp_path / "broken_panel.json"
    bad_panel.write_text("{not json")
    args = base_args(tmp_path, stub_dm)
    args[args.index("--panel") + 1] = str(bad_panel)
    rc = ep.main(args)
    assert rc == 6
    assert "FAILED at stage 'prioritizer'" in capsys.readouterr().err


def test_missing_dm_skill_is_exit_7(tmp_path, capsys):
    empty = tmp_path / "nothing"
    empty.mkdir()
    rc = ep.main(base_args(tmp_path, empty))
    assert rc == 7
    assert "differential-methylation skill not found" in capsys.readouterr().err


def test_genome_build_statement_is_required(tmp_path, stub_dm, capsys):
    args = base_args(tmp_path, stub_dm)
    del args[args.index("--genome-build"):args.index("--genome-build") + 2]
    rc = ep.main(args)
    assert rc == 2
    assert "--genome-build" in capsys.readouterr().err


def test_skip_methylation_and_no_prioritizer_reuse_paths(tmp_path):
    meth = tmp_path / "previous_methylation"
    meth.mkdir()
    (meth / "dmrs_annotated.tsv").write_text(
        "chr\tstart\tend\tlength_cpgs\tmeandiffabs\tfdr_kwt\tgenes\n"
        "chr22\t13749\t15500\t71\t0.5\t0.01\tGENE_A\n")
    rc = ep.main(["--skip-methylation", str(meth), "--no-prioritizer",
                  "--vcf", str(DEMO / "demo_variants.vcf"),
                  "--genome-build", "synthetic-test",
                  "--output", str(tmp_path / "out")])
    assert rc == 0
    rows = read_shortlist(tmp_path / "out")
    assert len(rows) == 5
    assert all(r["clinical_prioritizer_status"].startswith("not_prioritised (prioritizer stage skipped")
               for r in rows)
    assert {r["variant_id"]: r["evidence_category"] for r in rows}["EPI_VAR_1"] == "shared_gene+within_window"


# ---------------------------------------------------------------- end to end
def test_demo_fallback_runs_without_dm_or_metilene3(tmp_path):
    """--demo must work in a bare checkout: with no differential-methylation
    skill it falls back to the bundled precomputed demo DMR table and says so
    loudly. (REAL prioritizer; nothing presented as metilene3 output.)"""
    empty = tmp_path / "nothing"
    empty.mkdir()
    rc = ep.main(["--demo", "--dm-dir", str(empty), "--output", str(tmp_path / "out")])
    assert rc == 0
    report = (tmp_path / "out" / "report.md").read_text()
    assert "DEMO FALLBACK" in report and "NOT metilene3 output" in report
    assert len(read_shortlist(tmp_path / "out")) == 5


@needs_dm
def test_demo_end_to_end_with_real_dm_and_stub_metilene3(tmp_path, stub_metilene3):
    """End-to-end --demo: REAL differential-methylation runner, REAL
    clinical-variant-prioritizer (synthetic panel), STUB metilene3."""
    out = tmp_path / "out"
    rc = ep.main(["--demo", "--dm-dir", str(DM_DIR), "--metilene3-dir", stub_metilene3,
                  "--output", str(out)])
    assert rc == 0
    rows = read_shortlist(out)
    assert [r["variant_id"] for r in rows] == ["EPI_VAR_2", "EPI_VAR_1", "EPI_VAR_3", "EPI_SV_1", "EPI_VAR_4"]
    v1 = rows[1]
    assert v1["category"] == "actionable" and v1["evidence_category"] == "shared_gene+within_window"
    assert v1["dmr_region"] == "chr22:13750-15501" and v1["shared_genes"] == "GENE_A"
    assert v1["exploratory"] == "no" and v1["epigenetic_support"] == "yes"
    # real upstream outputs are present (not the demo fallback)
    assert (out / "methylation" / "dmrs.bed").read_text() == "chr22\t13750\t15501\n"
    assert "DEMO FALLBACK" not in (out / "report.md").read_text()
    # output contract
    for f in ("enhanced_shortlist.tsv", "report.md", "result.json",
              "integration/links.tsv", "prioritizer/findings.json",
              "reproducibility/commands.sh", "reproducibility/environment.yml",
              "reproducibility/checksums.sha256"):
        assert (out / f).is_file(), f
    result = json.loads((out / "result.json").read_text())
    assert result["skill"] == "epivar" and result["ok"] is True
    assert result["summary"]["prioritised"] == 3
    assert result["summary"]["with_epigenetic_support"] == 4
    assert result["summary"]["evidence_categories"] == {
        "shared_gene+within_window": 2, "within_window": 1, "shared_gene_only": 1}
