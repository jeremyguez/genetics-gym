"""Build chrX/chrY MANE Select missense and synonymous sites from the raw Hail export, in Polars.

Reproduces gnomad-constraint site preparation: trimer from heptamer, strand
collapsing (ref G/T flipped), CpG flag, most severe consequence per MANE
transcript (gnomAD CSQ_ORDER), raw methylation score and PAR flag.
"""

import argparse

import polars as pl
from gnomad.utils.vep import CSQ_ORDER
from paths import INPUTS

CSQS = ("missense_variant", "synonymous_variant")
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
# GRCh38 pseudoautosomal regions, as defined in Hail's reference genome.
PAR = {
    "chrX": [(10001, 2781479), (155701383, 156030895)],
    "chrY": [(10001, 2781479), (56887903, 57217415)],
}


def revcomp(col):
    return col.str.reverse().str.replace_many(list(COMP), list(COMP.values()))


def main(args):
    rank = {c: i for i, c in enumerate(CSQ_ORDER)}
    in_par = pl.lit(False)
    for chrom, ranges in PAR.items():
        for s, e in ranges:
            in_par = in_par | ((pl.col("chrom") == chrom) & pl.col("pos").is_between(s, e))

    sites = (
        pl.scan_parquet(f"{args.raw}/sites/*.parquet")
        .filter(pl.col("ref").str.contains("^[ACGT]$") & pl.col("alt").str.contains("^[ACGT]$"))
        .with_columns(trimer=pl.col("heptamer").str.slice(2, 3))
        .filter(pl.col("trimer").str.contains("^[ACGT]{3}$"))
        .explode("tc")
        .unnest("tc")
        .with_columns(
            top_rank=pl.col("csq_terms").str.split(",")
            .list.eval(pl.element().replace_strict(rank, default=len(rank))).list.min()
        )
        .filter(pl.col("top_rank").is_in([rank[c] for c in CSQS]))
        .with_columns(flip=pl.col("ref").is_in(["G", "T"]))
        .select(
            "chrom", "pos",
            ref_orig="ref", alt_orig="alt",
            context=pl.when("flip").then(revcomp(pl.col("trimer"))).otherwise("trimer"),
            ref=pl.when("flip").then(revcomp(pl.col("ref"))).otherwise("ref"),
            alt=pl.when("flip").then(revcomp(pl.col("alt"))).otherwise("alt"),
            transcript="transcript", gene="gene",
            csq=pl.col("top_rank").replace_strict({rank[c]: c for c in CSQS}),
        )
        .with_columns(
            cpg=((pl.col("ref") == "G") & (pl.col("alt") == "A") & (pl.col("context").str.slice(0, 2) == "CG"))
            | ((pl.col("ref") == "C") & (pl.col("alt") == "T") & (pl.col("context").str.slice(1, 2) == "CG")),
            in_par=in_par,
        )
    )
    meth = pl.scan_parquet(f"{args.raw}/methylation/*.parquet")
    out = sites.join(meth, on=["chrom", "pos"], how="left").collect()
    out.write_parquet(args.out)
    print(out.group_by("chrom", "in_par", "csq").agg(pl.len(), cpg=pl.sum("cpg"),
                                               meth_def=pl.col("meth_raw").is_not_null().sum()))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--raw", default=f"{INPUTS}/sex_chroms_raw")
    p.add_argument("--out", default=f"{INPUTS}/sex_chroms_mane.parquet")
    main(p.parse_args())
