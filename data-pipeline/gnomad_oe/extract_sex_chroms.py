"""One-off Hail export of raw MANE Select consequences on chrX and chrY.

Hail only reads and selects raw fields (per-row transformations such as strand
collapsing leak off-heap memory on a single machine); the trimer context, strand
collapsing, CpG flag, most severe consequence and methylation binning are done
in Polars by `build_sex_chroms.py`.
Outputs Parquet:
  - <out>/sites:        chrom, pos, ref, alt, heptamer, transcript, gene, csq_terms
  - <out>/methylation:  chrom, pos, meth_raw (methylation_all.ht)
"""

import argparse

import hail as hl
from gnomad.resources.grch38 import reference_data as ref38
from paths import INPUTS, hail_init

METH_ALL = "gs://gcp-public-data--gnomad/resources/grch38/methylation_sites/methylation_all.ht"


def main(args):
    hail_init(args.cores, "extract_xy", "150g")
    intervals = [hl.parse_locus_interval(r, "GRCh38") for r in args.regions.split(",")]

    ht = hl.filter_intervals(ref38.vep_context.versions["105"].ht(), intervals)
    ht = ht.select(
        chrom=ht.locus.contig,
        pos=ht.locus.position,
        ref=ht.alleles[0],
        alt=ht.alleles[1],
        heptamer=ht.context,
        tc=ht.vep.transcript_consequences.filter(lambda t: hl.is_defined(t.mane_select))
        .map(lambda t: hl.struct(transcript=t.transcript_id, gene=t.gene_symbol,
                                 csq_terms=hl.delimit(t.consequence_terms, ","))),
    )
    ht = ht.filter((hl.len(ht.alleles) == 2) & (hl.len(ht.tc) > 0))
    ht.key_by().drop("locus", "alleles").to_spark().write.mode("overwrite").parquet(
        f"{args.out}/sites"
    )

    meth = hl.filter_intervals(hl.read_table(METH_ALL), intervals)
    meth = meth.select(chrom=meth.locus.contig, pos=meth.locus.position,
                       meth_raw=meth.methylation_level)
    meth.key_by().drop("locus").to_spark().write.mode("overwrite").parquet(
        f"{args.out}/methylation"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--regions", default="chrX,chrY")
    p.add_argument("--out", default=f"{INPUTS}/sex_chroms_raw")
    p.add_argument("--cores", type=int, default=64)
    main(p.parse_args())
