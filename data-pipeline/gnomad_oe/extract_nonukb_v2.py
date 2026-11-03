"""Hail export of the non-UKB v4.1 exome frequencies, gnomAD v2 AC and gnomAD's own non-UKB models.

Only raw field selection (see extract_sex_chroms.py). Outputs under <out>/:
  - nonukb_sites/: chrom, pos, ref, alt, ac, an, af, pass  (v4.1 exomes, freq 'non_ukb' adj)
  - nonukb_an/:    chrom, pos, an                          (all-sites AN, 'non_ukb' adj)
  - v2_ac/:        chrom, pos, ref, alt, ac_v2, an_v2      (v2.1.1 exomes liftover, adj)
  - gnomad_nonukb_models.json: gnomAD v4.1.1 non-UKB plateau and coverage models
"""

import argparse
import json

import hail as hl
from gnomad.resources.grch38 import gnomad as g38
from paths import NONUKB_RAW, hail_init

V4 = "gs://gcp-public-data--gnomad/release/4.1/ht/exomes/gnomad.exomes.v4.1.sites.ht"
V2 = "gs://gcp-public-data--gnomad/release/2.1.1/liftover_grch38/ht/exomes/gnomad.exomes.r2.1.1.sites.liftover_grch38.ht"
MODELS = "gs://gnomad/v4.1.1/constraint/models/gnomad.v4.1.1.{}.non_ukb.he"
NON_UKB = {"group": "adj", "subset": "non_ukb"}


def write(ht, path):
    ht.key_by().drop(*[k for k in ("locus", "alleles") if k in ht.row]).to_spark().write.mode(
        "overwrite").parquet(path)


def main(args):
    hail_init(args.cores, "nonukb", "100g")
    if args.regions == "all":
        args.regions = ",".join([f"chr{c}" for c in range(1, 23)] + ["chrX", "chrY"])
    intervals = [hl.parse_locus_interval(r, "GRCh38") for r in args.regions.split(",")]

    v4 = hl.filter_intervals(hl.read_table(V4), intervals)
    i = hl.eval(v4.freq_meta).index(NON_UKB)
    f = v4.freq[i]
    write(v4.select(chrom=v4.locus.contig, pos=v4.locus.position, ref=v4.alleles[0], alt=v4.alleles[1],
                    ac=f.AC, an=f.AN, af=f.AF, **{"pass": hl.len(v4.filters) == 0}),
          f"{args.out}/nonukb_sites")

    an = g38.all_sites_an("exomes").ht()
    j = hl.eval(an.strata_meta).index(NON_UKB)
    an = hl.filter_intervals(an, intervals)
    write(an.select(chrom=an.locus.contig, pos=an.locus.position, an=hl.int32(an.AN[j])), f"{args.out}/nonukb_an")

    v2 = hl.filter_intervals(hl.read_table(V2), intervals)
    v2 = v2.filter(hl.len(v2.alleles) == 2)
    write(v2.select(chrom=v2.locus.contig, pos=v2.locus.position, ref=v2.alleles[0], alt=v2.alleles[1],
                    ac_v2=v2.freq[0].AC, an_v2=v2.freq[0].AN), f"{args.out}/v2_ac")

    models = {}
    for name in ("plateau", "coverage"):
        m = hl.eval(hl.experimental.read_expression(MODELS.format(name)))
        models[name] = str(m)
    with open(f"{args.out}/gnomad_nonukb_models.json", "w") as fh:
        json.dump(models, fh, indent=1)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--regions", default="all")
    p.add_argument("--out", default=NONUKB_RAW)
    p.add_argument("--cores", type=int, default=64)
    main(p.parse_args())
