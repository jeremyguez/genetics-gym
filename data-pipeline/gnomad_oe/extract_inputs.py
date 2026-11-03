"""One-off Hail export of the gnomAD v4.1.1 exome inputs needed by the expected model.

Writes Parquet (via Spark) with only the columns used downstream:
  - exomes_an/:      chrom, pos, an (adj AN); the AN% denominator goes in an_denominator.txt
  - exomes_sites/:   chrom, pos, ref, alt, ac, af, pass for exome SNVs
"""

import argparse

import hail as hl
from gnomad.resources.grch38 import gnomad as g38
from paths import INPUTS, hail_init

EXOMES = {
    "4.1": "gs://gcp-public-data--gnomad/release/4.1/ht/exomes/gnomad.exomes.v4.1.sites.ht",
    "4.1.1": "gs://gcp-public-data--gnomad/release/4.1.1/ht/exomes/gnomad.exomes.v4.1.1.sites.ht",
}


def main(args):
    hail_init(args.cores, "extract", "150g")
    out = args.out

    an = g38.all_sites_an("exomes").ht()
    denom = hl.eval(an.strata_sample_count[0]) * 2
    with open(f"{out}/an_denominator.txt", "w") as f:
        f.write(f"{denom}\n")
    an = an.select(chrom=an.locus.contig, pos=an.locus.position, an=hl.int32(an.AN[0]))
    an.key_by().drop("locus").to_spark().write.mode("overwrite").parquet(f"{out}/exomes_an")

    ex = hl.read_table(EXOMES[args.exomes])
    ex = ex.filter(hl.is_snp(ex.alleles[0], ex.alleles[1]))
    ex = ex.select(
        chrom=ex.locus.contig,
        pos=ex.locus.position,
        ref=ex.alleles[0],
        alt=ex.alleles[1],
        ac=ex.freq[0].AC,
        af=ex.freq[0].AF,
        pass_=hl.len(ex.filters) == 0,
    )
    ex = ex.key_by().drop("locus", "alleles").rename({"pass_": "pass"})
    ex.to_spark().write.mode("overwrite").parquet(f"{out}/exomes_sites")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", default=INPUTS)
    p.add_argument("--exomes", default="4.1.1", choices=list(EXOMES))
    p.add_argument("--cores", type=int, default=64)
    main(p.parse_args())
