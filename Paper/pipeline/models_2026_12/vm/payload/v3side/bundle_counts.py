"""Counts of Supplementary Note 2 on a bundle: missing share of every method over the variant-gene rows of the full
universe (Supplementary Table 2), rows scored by all the methods, those with a positive expected count in the
gnomAD new cohort and their distinct variants (Section 2.3.1), and the M-CAP rows filled from gnomAD v2 AF.
Usage: python bundle_counts.py BUNDLE_DIR OUT_JSON
"""
import json
import sys
from pathlib import Path

import polars as pl

bundle, out = Path(sys.argv[1]), Path(sys.argv[2])
METHODS = ["AM", "popEVE", "mpc", "MisFit_S", "MisFit_D", "gmvp", "mcap", "PAI3D", "cpt", "esm1b", "ESM_1v", "EVE",
           "gpn_msa", "cadd", "polyphen", "sift", "phylop", "REVEL"]
U = pl.scan_parquet(sorted((bundle / "full" / "universe").glob("*.parquet")))
res = {}
row = U.select(pl.len().alias("rows"), *(pl.col(m).is_null().mean().alias(m) for m in METHODS),
               (pl.col("gnomad_v2_af") > 0.01).sum().alias("af_gt_1pct"),
               ((pl.col("gnomad_v2_af") > 0.01) & (pl.col("mcap") == 0)).sum().alias("mcap_zero_common"),
               pl.col("gnomad_v2_af").is_not_null().sum().alias("with_gnomad_v2_af")).collect().row(0, named=True)
res["rows"] = row.pop("rows")
res["missing_share"] = {m: row.pop(m) for m in METHODS}
res |= row
inner = U.filter(pl.all_horizontal(pl.col(m).is_not_null() for m in METHODS))
res["rows_all_methods"] = inner.select(pl.len()).collect().item()
pos = inner.filter(pl.col("gnomad_exp") > 0)
res["rows_all_methods_expected"] = pos.select(pl.len()).collect().item()
res["variants_all_methods_expected"] = pos.select("chrom", "pos", "ref", "alt").unique().select(pl.len()).collect().item()
out.write_text(json.dumps(res, indent=1))
print(json.dumps(res, indent=1))
