"""Hail export of two tables of the gnomAD v4.1.1 constraint run (gs://gnomad, gnomAD team access).

Outputs under <out>/:
  - mane_transcript_gene_id.tsv: transcript, gene_id of the MANE Select ENST transcripts
    (gene of each per-variant row in export_v2_targets.py)
  - gnomad_nonukb_mis_tx.tsv:    transcript, possible, obs, exp of gnomAD's own non-UKB missense run
    (reference of validate_nonukb.py)
"""

import argparse

import hail as hl
from paths import RESULTS, hail_init

APPLY = "gs://gnomad/v4.1.1/constraint/apply_models/transcript_consequences"
MISSENSE_GROUP = 1


def mane(ht):
    return ht.filter(ht.mane_select & ht.transcript.startswith("ENST"))


def main(args):
    hail_init(args.cores, "constraint_tables", "32g")

    ht = mane(hl.read_table(f"{APPLY}/gnomad.v4.1.1.constraint_group.ht"))
    ht.key_by().select("transcript", "gene_id").export(f"{args.out}/mane_transcript_gene_id.tsv")

    ht = mane(hl.read_table(f"{APPLY}/gnomad.v4.1.1.constraint_group.non_ukb.ht"))
    m = ht.constraint_groups[MISSENSE_GROUP]
    ht.key_by().select(
        "transcript",
        possible=m.possible_variants,
        obs=m.oe_info[0].observed_variants,
        exp=m.oe_info[0].expected_variants,
    ).export(f"{args.out}/gnomad_nonukb_mis_tx.tsv")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", default=RESULTS)
    p.add_argument("--cores", type=int, default=16)
    main(p.parse_args())
