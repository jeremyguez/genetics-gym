"""Convert everything_with_uniprot.tsv.bgz to a slim Parquet of MANE Select sites.

Keeps one row per (site, MANE transcript) with the fields needed by the
expected model; the transcript consequence is parsed out of the JSON column.
"""

import sys

import polars as pl

src, dst = sys.argv[1], sys.argv[2]

lf = pl.scan_csv(
    src,
    separator="\t",
    null_values="NA",
    quote_char=None,
    infer_schema=False,
)
tc = pl.col("tc_filtered")
lf = lf.select(
    chrom=pl.col("locus").str.split_exact(":", 1).struct.field("field_0"),
    pos=pl.col("locus").str.split_exact(":", 1).struct.field("field_1").cast(pl.Int32),
    ref_orig=pl.col("alleles").str.extract(r'^\["([ACGT]+)"', 1),
    alt_orig=pl.col("alleles").str.extract(r',"([ACGT]+)"\]$', 1),
    context=pl.col("context"),
    ref=pl.col("ref"),
    alt=pl.col("alt"),
    cpg=pl.col("cpg") == "true",
    methylation_level=pl.col("methylation_level").cast(pl.Int32),
    mu_snp_v40=pl.col("mu_snp").cast(pl.Float64),
    transcript=tc.str.extract(r'"transcript_id":"(ENST\d+)"', 1),
    gene=tc.str.extract(r'"gene_symbol":"([^"]*)"', 1),
    csq=tc.str.extract(r'"most_severe_consequence":"([^"]*)"', 1),
)
lf.sink_parquet(dst, row_group_size=1_000_000)
print("done", dst)
