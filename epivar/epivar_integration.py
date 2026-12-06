#!/usr/bin/env python3
"""Variant-DMR-gene association for the epivar skill.

Implements the association logic of differential-methylation's
``integrate_variants_dmrs.py`` (same ``--window`` semantics, same three
descriptive evidence categories) as a standalone module, so epivar can
aggregate one row per variant for the enhanced shortlist without importing
from the upstream skill folder.

Coordinate conventions (the one place epivar converts coordinates):
  * VCF POS is 1-based inclusive. INFO ``END`` (structural variants) is
    1-based inclusive too.
  * ``dmrs_annotated.tsv`` from differential-methylation uses a BED-style
    0-based half-open interval [start, end).
  * A variant at POS p spanning to END e is converted to the 0-based
    half-open interval [p-1, max(e, p)). Overlap and distance are computed
    in that space, so a variant whose 1-based POS equals a DMR's 0-based
    ``start`` is 1 bp away, not overlapping.

Evidence categories (descriptive only - NOT probabilities, NOT a score,
NO pathogenicity claim):
  shared_gene+within_window > within_window > shared_gene_only
Research and educational use only. Not a medical device.
"""
from __future__ import annotations

import bisect
import gzip

ORDER = {"shared_gene+within_window": 0, "within_window": 1, "shared_gene_only": 2}

LINK_COLS = ["chr", "pos", "end", "variant_id", "svtype", "variant_genes", "dmr",
             "dmr_meandiffabs", "dmr_fdr", "dmr_genes", "distance_bp", "shared_genes", "evidence"]

_BASES = {"A", "C", "G", "T"}


def _opener(path):
    path = str(path)
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


# ---------------------------------------------------------------- interval index
def build_index(items_by_chrom):
    """items: {chrom: [(start, end, payload)]}, half-open intervals."""
    index = {}
    for chrom, lst in items_by_chrom.items():
        lst = sorted(lst, key=lambda x: (x[0], x[1]))
        maxend, running = [], -1
        for item in lst:
            running = max(running, item[1])
            maxend.append(running)
        index[chrom] = (lst, [x[0] for x in lst], maxend)
    return index


def overlapping(index, chrom, qs, qe):
    """All intervals in ``index`` on ``chrom`` intersecting half-open [qs, qe)."""
    if chrom not in index:
        return []
    lst, starts, maxend = index[chrom]
    i, out = bisect.bisect_left(starts, qe) - 1, []
    while i >= 0 and maxend[i] > qs:
        s, e, payload = lst[i]
        if e > qs and s < qe:
            out.append((s, e, payload))
        i -= 1
    return out


# ---------------------------------------------------------------- DMR table
def load_dmrs(path):
    """Read dmrs_annotated.tsv -> (interval index, gene -> [dmr], n_dmrs).

    ``genes`` entries carry a ``(near)`` suffix for flank-only annotations;
    the suffix is stripped for gene matching, as in integrate_variants_dmrs.py.
    """
    items, by_gene, n = {}, {}, 0
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        col = {h: i for i, h in enumerate(header)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            raw = f[col["genes"]] if "genes" in col and col["genes"] < len(f) else ""
            genes = {g.replace("(near)", "") for g in raw.split(";") if g}
            d = {"chr": f[0], "start": int(f[1]), "end": int(f[2]), "genes": genes,
                 "meandiffabs": f[col["meandiffabs"]] if "meandiffabs" in col and col["meandiffabs"] < len(f) else "",
                 "fdr_kwt": f[col["fdr_kwt"]] if "fdr_kwt" in col and col["fdr_kwt"] < len(f) else ""}
            items.setdefault(d["chr"], []).append((d["start"], d["end"], d))
            for gene in genes:
                by_gene.setdefault(gene, []).append(d)
            n += 1
    return build_index(items), by_gene, n


# ---------------------------------------------------------------- VCF
def parse_vcf_variants(path, chroms=None):
    """Parse an annotated VCF into variant dicts; no variant is ever dropped.

    Returns one dict per record: chr, pos (1-based), end (1-based inclusive),
    id, ref, alt, svtype, genes (from SnpEff ANN, intergenic excluded),
    genotype (diploid base string such as 'CT', or None), and
    ineligible_reason (why the clinical-variant-prioritizer cannot screen it,
    or None when it can).
    """
    out = []
    with _opener(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8 or (chroms and f[0] not in chroms):
                continue
            pos = int(f[1])
            end, svtype, genes = pos, "", set()
            for kv in f[7].split(";"):
                if kv.startswith("SVTYPE="):
                    svtype = kv[7:]
                elif kv.startswith("END="):
                    try:
                        end = int(kv[4:])
                    except ValueError:
                        pass
                elif kv.startswith("ANN="):
                    for entry in kv[4:].split(","):
                        p = entry.split("|")
                        if len(p) > 3 and p[1] != "intergenic_region" and p[3]:
                            genes.add(p[3])
            v = {"chr": f[0], "pos": pos, "end": max(end, pos), "id": f[2],
                 "ref": f[3].upper(), "alt": f[4].upper(), "svtype": svtype, "genes": genes,
                 "genotype": None, "ineligible_reason": None}
            v["genotype"], v["ineligible_reason"] = _genotype(v, f)
            out.append(v)
    return out


def _genotype(v, fields):
    """(diploid genotype string, None) when the prioritizer can screen the
    variant, else (None, reason). Never raises; never drops the variant."""
    ref, alt = v["ref"], v["alt"]
    if v["svtype"] or alt.startswith("<") or "[" in alt or "]" in alt:
        return None, "structural variant (SVTYPE=%s)" % (v["svtype"] or "symbolic/breakend ALT")
    if "," in alt:
        return None, "multi-allelic site"
    if len(ref) != 1 or len(alt) != 1 or ref not in _BASES or alt not in _BASES:
        return None, "not a biallelic SNV"
    if v["id"] in (".", ""):
        return None, "no variant identifier to match the clinical panel"
    if len(fields) < 10:
        return None, "no sample genotype column"
    fmt = fields[8].split(":")
    if "GT" not in fmt:
        return None, "no GT in FORMAT"
    gt = fields[9].split(":")[fmt.index("GT")].replace("|", "/")
    alleles = gt.split("/")
    if len(alleles) != 2 or any(a not in ("0", "1") for a in alleles):
        return None, "genotype call is missing or not biallelic diploid (GT=%s)" % gt
    return "".join(ref if a == "0" else alt for a in alleles), None


# ---------------------------------------------------------------- association
def variant_interval0(v):
    """0-based half-open interval covered by the variant (see module docstring)."""
    return v["pos"] - 1, max(v["end"], v["pos"])


def distance_bp(vs, ve, ds, de):
    """Gap in bp between half-open [vs, ve) and [ds, de); 0 when they overlap."""
    if ve > ds and vs < de:
        return 0
    return ds - ve + 1 if ds >= ve else vs - de + 1


def links_for_variant(v, index, by_gene, window):
    """All DMR links for one variant, best (ORDER, distance) first."""
    vs, ve = variant_interval0(v)
    cands = {id(d): d for _, _, d in overlapping(index, v["chr"], vs - window, ve + window)}
    for g in v["genes"]:
        for d in by_gene.get(g, []):
            cands[id(d)] = d
    links = []
    for d in cands.values():
        same = d["chr"] == v["chr"]
        dist = distance_bp(vs, ve, d["start"], d["end"]) if same else None
        near = same and dist is not None and dist <= window
        shared = sorted(v["genes"] & d["genes"])
        if not near and not shared:
            continue
        cat = ("shared_gene+within_window" if shared and near
               else "within_window" if near else "shared_gene_only")
        links.append({"chr": v["chr"], "pos": v["pos"], "end": v["end"], "variant_id": v["id"],
                      "svtype": v["svtype"], "variant_genes": ";".join(sorted(v["genes"])),
                      "dmr": "%s:%d-%d" % (d["chr"], d["start"], d["end"]),
                      "dmr_meandiffabs": d["meandiffabs"], "dmr_fdr": d["fdr_kwt"],
                      "dmr_genes": ";".join(sorted(d["genes"])),
                      "distance_bp": "" if dist is None else dist,
                      "shared_genes": ";".join(shared), "evidence": cat})
    links.sort(key=lambda r: (ORDER[r["evidence"]],
                              r["distance_bp"] if r["distance_bp"] != "" else 10 ** 12))
    return links


def integrate(variants, dmr_table, window):
    """Associate every variant with DMRs.

    Returns (per_variant, all_links): ``per_variant`` maps each variant's list
    index to its best link (or None); ``all_links`` is the full link table,
    sorted like integrate_variants_dmrs.py output.
    """
    index, by_gene, _ = load_dmrs(dmr_table)
    per_variant, all_links = {}, []
    for i, v in enumerate(variants):
        links = links_for_variant(v, index, by_gene, window)
        per_variant[i] = links[0] if links else None
        all_links.extend(links)
    all_links.sort(key=lambda r: (ORDER[r["evidence"]],
                                  r["distance_bp"] if r["distance_bp"] != "" else 10 ** 12))
    return per_variant, all_links


def write_links(path, links):
    with open(path, "w") as fh:
        fh.write("\t".join(LINK_COLS) + "\n")
        for r in links:
            fh.write("\t".join(str(r[c]) for c in LINK_COLS) + "\n")
