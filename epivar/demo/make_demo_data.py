#!/usr/bin/env python3
"""Generate SYNTHETIC epivar demo data. No real patient data, no real
identifiers (variant ids EPI_VAR_*, genes GENE_*). Deterministic (seed 11).

Layout (chr22, toy coordinates; one planted DMR at 0-based 13750-15501):
  GENE_A 13000-14500 | GENE_B 15600-16500 (near the DMR) | GENE_C 30000-31000
  EPI_VAR_1  chr22:13900 A>T 0/1  ANN GENE_A -> inside DMR, shared gene; panel: pathogenic AD
  EPI_VAR_2  chr22:15600 C>G 1/1  ANN GENE_Z -> 100 bp from DMR, no shared gene; panel: pathogenic AR
  EPI_VAR_3  chr22:40000 T>C 0/1  ANN GENE_A -> shared gene, ~24.5 kb away; panel: benign
  EPI_VAR_4  chr1:500   G>A 0/1  ANN GENE_X -> unrelated; NOT on the panel
  EPI_SV_1   chr22:13800 DEL END=14200 0/1 ANN GENE_A -> overlaps DMR, shared gene;
             structural variant -> cannot be screened by clinical-variant-prioritizer
"""
import json
import random
from pathlib import Path

HERE = Path(__file__).resolve().parent
random.seed(11)

CHROM, N = "chr22", 400
POS = [10000 + 25 * i for i in range(N)]
DMR = range(150, 221)  # CpGs at 1-based 13750..15500
CTRL, CASE = ["ctrl_1", "ctrl_2", "ctrl_3"], ["case_1", "case_2", "case_3"]


def clip(x):
    return max(0.0, min(1.0, x))


def write_matrix():
    with open(HERE / "demo_matrix.tsv", "w") as fh:
        fh.write("chr\tpos\t" + "\t".join(CTRL + CASE) + "\n")
        for i, p in enumerate(POS):
            base = random.uniform(0.7, 0.9)
            cells = []
            for s in CTRL + CASE:
                mu = base
                if i in DMR:
                    mu = 0.85 if s.startswith("ctrl") else 0.35
                cells.append("%.3f" % clip(random.gauss(mu, 0.05)))
            if i % 97 == 0:
                cells[random.randrange(6)] = "."
            fh.write("%s\t%d\t%s\n" % (CHROM, p, "\t".join(cells)))


def write_groups():
    with open(HERE / "demo_groups.tsv", "w") as fh:
        fh.write("ID\tGroup\n")
        fh.writelines("%s\tcontrol\n" % s for s in CTRL)
        fh.writelines("%s\tcase\n" % s for s in CASE)


def write_genes():
    (HERE / "demo_genes.bed").write_text(
        "chr22\t13000\t14500\tGENE_A\n"
        "chr22\t15600\t16500\tGENE_B\n"
        "chr22\t30000\t31000\tGENE_C\n")


def ann(alt, effect, gene):
    return "ANN=%s|%s|MODIFIER|%s|%s|transcript|T1|||||||" % (alt, effect, gene, gene)


def write_vcf():
    rows = [
        ("chr22", 13900, "EPI_VAR_1", "A", "T", "%s" % ann("T", "missense_variant", "GENE_A"), "GT", "0/1"),
        ("chr22", 15600, "EPI_VAR_2", "C", "G", "%s" % ann("G", "intron_variant", "GENE_Z"), "GT", "1/1"),
        ("chr22", 40000, "EPI_VAR_3", "T", "C", "%s" % ann("C", "synonymous_variant", "GENE_A"), "GT", "0/1"),
        ("chr1", 500, "EPI_VAR_4", "G", "A", "%s" % ann("A", "intron_variant", "GENE_X"), "GT", "0/1"),
        ("chr22", 13800, "EPI_SV_1", "N", "<DEL>",
         "SVTYPE=DEL;END=14200;%s" % ann("<DEL>", "transcript_ablation", "GENE_A"), "GT", "0/1"),
    ]
    with open(HERE / "demo_variants.vcf", "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write("##source=epivar synthetic demo generator (make_demo_data.py, seed 11); no real data\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTH_SAMPLE\n")
        for c, p, vid, ref, alt, info, fmt, gt in rows:
            fh.write("%s\t%d\t%s\t%s\t%s\t50\tPASS\t%s\t%s\t%s\n" % (c, p, vid, ref, alt, info, fmt, gt))


def panel_entry(vid, gene, ref, alt, sig, inh, sev=""):
    return {
        "id": vid, "rsid": None, "gene": gene, "ref_allele": ref, "alt_allele": alt,
        "hgvs_c": "c.0%s>%s(synthetic)" % (ref, alt), "hgvs_p": "p.(synthetic)",
        "consequence": "synthetic_demo_consequence", "clinvar_significance": sig,
        "clinvar_review": "synthetic demo entry, no ClinVar record", "clinvar_id": None,
        "gnomad_af": 0.01, "vep": None, "condition": "Synthetic demo condition",
        "condition_severity": sev, "inheritance": inh,
        "panels": ["Synthetic-Demo-Panel"], "source": "epivar synthetic demo panel",
    }


def write_panel():
    panel = [
        panel_entry("EPI_VAR_1", "GENE_A", "A", "T", "Pathogenic", "ad"),
        panel_entry("EPI_VAR_2", "GENE_Z", "C", "G", "Pathogenic", "ar"),
        panel_entry("EPI_VAR_3", "GENE_A", "T", "C", "Benign", "ar"),
    ]
    (HERE / "synthetic_panel.json").write_text(json.dumps(panel, indent=2))


def write_precomputed():
    # Hand-constructed from the planted DMR above; NOT metilene3 output. Used by
    # the --demo-only fallback when metilene3 or differential-methylation is absent.
    pre = HERE / "precomputed"
    pre.mkdir(exist_ok=True)
    (pre / "dmrs_annotated.tsv").write_text(
        "chr\tstart\tend\tlength_cpgs\tmeandiffabs\tfdr_kwt\tgenes\n"
        "chr22\t13749\t15500\t71\t0.5\t0.01\tGENE_A;GENE_B(near)\n")
    (pre / "README.txt").write_text(
        "Synthetic, hand-constructed demo DMR table matching the DMR planted by make_demo_data.py.\n"
        "It is NOT metilene3 output. epivar uses it only in --demo mode when metilene3 or the\n"
        "differential-methylation skill is unavailable, and labels the run accordingly.\n")


if __name__ == "__main__":
    write_matrix()
    write_groups()
    write_genes()
    write_vcf()
    write_panel()
    write_precomputed()
    print("synthetic epivar demo data written to %s" % HERE)
