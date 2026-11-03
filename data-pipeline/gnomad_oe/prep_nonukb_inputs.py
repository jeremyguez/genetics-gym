"""Build model input folders for the non-UKB cohort and gnomad_new v2 (non-UKB minus gnomAD v2).

Each folder follows the layout read by model_polars.build_sites (exomes_an/, exomes_sites/,
an_denominator.txt, everything_mane.parquet, sex_chroms_mane.parquet) plus model_params.json.
  - non_ukb:            v4.1 exome 'non_ukb' AC/AF/PASS and all-sites AN, with gnomAD's own
                        non-UKB plateau and coverage models in model_params.json
  - new_v2:             AC_new = max(0, AC_non_ukb - AC_v2); AF_new = AC_new / AN_new with
                        AN_new = AN_non_ukb * N_new / N_non_ukb (no all-sites AN exists for v2);
                        AN% (coverage) taken from the non_ukb subset; every site stays possible
  - new_v2_gnomadrule:  new_v2 plus the site rule of gnomAD's subset runs (below)
  - new_v2s, new_v2s_gnomadrule: same, subtracting only the expected AC of the v2 samples
                        in the non-UKB subset, round(AC_v2 * N_V2_IN_NON_UKB / N_V2), instead of
                        the full AC_v2
  - old_v2:             complement of new_v2s in v4 (UKB + v2 samples in v4): AC_old = AC_v4 - AC_new,
                        AN_old = AN_v4 - AN_non_ukb * N_new / N_non_ukb (all sites); the XX/XY split
                        of the new samples is assumed to follow the non_ukb one
new_v2s is the manuscript's new cohort (exported as gnomad_new_v2, the depletion benchmark) and
old_v2 its old cohort (gnomad_old_v2, the CHIVES training target); the other folders are checks.

gnomAD's non_ukb run drops from `possible` the PASS variants with full-release AC > 0 but
subset AC == 0 (reproduces its per-transcript possible counts exactly). model_polars removes
PASS variants with AF > max_af from possible, so these variants get AF = 1.0 to be dropped.
N_new counts non-UKB v4 release samples not released in gnomAD v2 (v4 sample metadata).
"""

import argparse
import json
import os
import re

import polars as pl
from paths import INPUTS, NONUKB_RAW, WORK

# sample counts: v4.1 exome 'non_ukb' adj strata (freq_meta_sample_count), v4 exome sample metadata
# (non-UKB release samples also in a gnomAD v2 release), gnomAD v2.1.1 exomes, v4.1 exomes
# (constraint an_sample_counts)
N_NON_UKB, N_XX, N_XY = 314392, 143125, 171267
N_V2_IN_NON_UKB = 83645
N_NEW = N_NON_UKB - N_V2_IN_NON_UKB
N_V2 = 125748
N_TOTAL, N_TOTAL_XX, N_TOTAL_XY = 730947, 367323, 363624
KEY = ["chrom", "pos", "ref", "alt"]
MODEL_RE = r"Struct\(cpg=(True|False), genomic_region='(\w+)'\): \[\[([-\d.e]+), ([-\d.e]+)\]"


def gnomad_nonukb_models(path):
    raw = json.load(open(path))
    plateau = {}
    for cpg, region, a, b in re.findall(MODEL_RE, raw["plateau"]):
        plateau.setdefault(region, {})["cpg" if cpg == "True" else "non_cpg"] = [float(a), float(b)]
    return plateau, json.loads(raw["coverage"])


def setup(folder, args, params, sites, an=None, n_total=N_NON_UKB):
    """Write a model input folder; `an` is an all-sites AN frame, default the non_ukb one."""
    os.makedirs(f"{folder}/exomes_sites", exist_ok=True)
    for name in ("everything_mane.parquet", "sex_chroms_mane.parquet"):
        if not os.path.exists(f"{folder}/{name}"):
            os.symlink(f"{args.base}/{name}", f"{folder}/{name}")
    if an is not None:
        os.makedirs(f"{folder}/exomes_an", exist_ok=True)
        an.write_parquet(f"{folder}/exomes_an/part-0.parquet")
    elif not os.path.exists(f"{folder}/exomes_an"):
        os.symlink(f"{args.raw}/nonukb_an", f"{folder}/exomes_an")
    with open(f"{folder}/an_denominator.txt", "w") as fh:
        fh.write(str(2 * n_total))
    json.dump(params, open(f"{folder}/model_params.json", "w"), indent=1)
    sites.select(KEY + ["ac", "af", "pass"]).write_parquet(f"{folder}/exomes_sites/part-0.parquet")


def gnomad_rule(df, ac):
    absent = (pl.col("ac_full") > 0) & (pl.col(ac) == 0) & pl.col("pass")
    return df.with_columns(af=pl.when(absent.fill_null(False)).then(1.0).otherwise(pl.col("af")))


def main(args):
    params = json.load(open(f"{args.base}/model_params_v4.1.1.json"))
    params["an_sample_counts"] = {"total": N_NON_UKB, "XX": N_XX, "XY": N_XY}
    plateau, cov = gnomad_nonukb_models(f"{args.raw}/gnomad_nonukb_models.json")
    params_gnomad = dict(params, plateau=plateau, cov_model=cov,
                         source="gnomAD v4.1.1 non_ukb models (gs://gnomad/v4.1.1/constraint/models)")

    # variants with full-release AC == 0 are neither observed nor dropped in any version
    full = pl.scan_parquet(f"{args.base}/exomes_sites/*.parquet").filter(pl.col("ac") > 0).select(
        KEY + [pl.col("ac").alias("ac_full")])
    nu = pl.scan_parquet(f"{args.raw}/nonukb_sites/*.parquet").join(full, on=KEY, how="inner").collect()
    print(f"variants with full-release AC > 0: {nu.height:,}")
    setup(f"{args.out}/non_ukb", args, params_gnomad, gnomad_rule(nu, "ac"))

    v2 = pl.read_parquet(f"{args.raw}/v2_ac/*.parquet").unique(KEY).select(KEY + ["ac_v2"])
    nu = nu.join(v2, on=KEY, how="left").with_columns(pl.col("ac_v2").fill_null(0))
    for name, ac_v2 in (("new_v2", pl.col("ac_v2")),
                        ("new_v2s", (pl.col("ac_v2") * N_V2_IN_NON_UKB / N_V2).round().cast(pl.Int64))):
        new = nu.with_columns(raw_new=pl.col("ac") - ac_v2).with_columns(
            ac_new=pl.col("raw_new").clip(lower_bound=0),
            an_new=pl.col("an") * N_NEW / N_NON_UKB,
        ).with_columns(af_new=pl.when(pl.col("an_new") > 0).then(pl.col("ac_new") / pl.col("an_new")).otherwise(0.0))
        carried = new.filter(pl.col("ac") > 0)
        print(f"{name}: non-UKB variants with AC > 0: {carried.height:,}, "
              f"also in v2: {(carried['ac_v2'] > 0).sum():,}, "
              f"negative set to 0: {(carried['raw_new'] < 0).sum():,}, AC_new == 0: {(carried['ac_new'] == 0).sum():,}")
        new = new.drop("ac", "af").rename({"ac_new": "ac", "af_new": "af"})
        setup(f"{args.out}/{name}", args, params, new)
        setup(f"{args.out}/{name}_gnomadrule", args, params, gnomad_rule(new, "ac"))

    # old_v2: every v4 sample outside new_v2s (UKB + v2 samples released in v4)
    f = N_NEW / N_NON_UKB
    an_old = pl.scan_parquet(f"{args.base}/exomes_an/*.parquet").join(
        pl.scan_parquet(f"{args.raw}/nonukb_an/*.parquet").rename({"an": "an_nu"}), on=["chrom", "pos"], how="left"
    ).select("chrom", "pos", an=(pl.col("an") - (pl.col("an_nu").fill_null(0) * f).round()).clip(lower_bound=0)
             .cast(pl.Int32)).collect()
    old = new.select(KEY + ["pass", "ac_full", pl.col("ac").alias("ac_new")]).join(
        an_old, on=["chrom", "pos"], how="left")
    old = old.with_columns(ac=pl.col("ac_full") - pl.col("ac_new")).with_columns(
        af=pl.when(pl.col("an") > 0).then(pl.col("ac") / pl.col("an")).otherwise(0.0))
    print(f"old_v2: variants with AC_old > 0: {(old['ac'] > 0).sum():,}, AC_old == 0: {(old['ac'] == 0).sum():,}")
    counts = {"total": N_TOTAL - N_NEW, "XX": N_TOTAL_XX - round(N_XX * f), "XY": N_TOTAL_XY - round(N_XY * f)}
    setup(f"{args.out}/old_v2", args, dict(params, an_sample_counts=counts), old, an=an_old,
          n_total=counts["total"])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default=NONUKB_RAW)
    ap.add_argument("--base", default=INPUTS)
    ap.add_argument("--out", default=f"{WORK}/gw")
    main(ap.parse_args())
