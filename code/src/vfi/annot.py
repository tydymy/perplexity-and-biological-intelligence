"""Gene and region annotation from GENCODE (basic, v46), by position."""
from __future__ import annotations

import gzip
from functools import lru_cache
from pathlib import Path

import numpy as np

GTF = Path(__file__).resolve().parents[2] / "data" / "gencode" / "gencode.v46.basic.annotation.gtf.gz"


@lru_cache(maxsize=1)
def _tables():
    genes, cds, exon = {}, {}, {}
    with gzip.open(GTF, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.split("\t", 9)
            kind = f[2]
            if kind not in ("gene", "CDS", "exon"):
                continue
            c, s, e, attr = f[0].removeprefix("chr"), int(f[3]), int(f[4]), f[8]
            pc = 'gene_type "protein_coding"' in attr
            if kind == "gene":
                if pc:
                    name = attr.split('gene_name "')[1].split('"')[0]
                    genes.setdefault(c, []).append((s, e, name))
            elif kind == "CDS":
                cds.setdefault(c, []).append((s, e))
            elif pc:
                exon.setdefault(c, []).append((s, e))
    return genes, cds, exon


def _covered(intervals, pos):
    """Boolean per position: inside any interval. intervals: list of (start, end)."""
    if not intervals:
        return np.zeros(len(pos), bool)
    a = np.array(sorted(intervals))
    starts, ends = a[:, 0], np.maximum.accumulate(a[:, 1])
    i = np.searchsorted(starts, pos, side="right") - 1
    return (i >= 0) & (pos <= ends[np.clip(i, 0, None)])


def annotate(chrom, pos):
    """Return (gene, region) arrays. region is one of CDS / UTR / intron / intergenic,
    for protein-coding genes; gene is the longest-spanning protein-coding gene at the
    position, or ''."""
    genes, cds, exon = _tables()
    chrom = np.asarray([str(c).removeprefix("chr") for c in chrom])
    pos = np.asarray(pos, dtype=np.int64)
    gene = np.full(len(pos), "", dtype=object)
    region = np.full(len(pos), "intergenic", dtype=object)
    for c in np.unique(chrom):
        m = np.flatnonzero(chrom == c)
        p = pos[m]
        g = sorted(genes.get(c, []), key=lambda t: t[1] - t[0])      # short first, long wins
        name = np.full(len(p), "", dtype=object)
        for s, e, n in g:
            hit = (p >= s) & (p <= e)
            if hit.any():
                name[hit] = n
        in_cds, in_exon = _covered(cds.get(c, []), p), _covered(exon.get(c, []), p)
        r = np.where(in_cds, "CDS", np.where(in_exon, "UTR",
                     np.where(name != "", "intron", "intergenic")))
        gene[m], region[m] = name, r
    return gene, region
