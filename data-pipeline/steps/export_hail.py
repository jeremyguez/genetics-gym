"""Export the Hail-only inputs to parquet (the only step that needs Hail).

mpc_liftover: Ruchit's GRCh37 -> GRCh38 liftover of gnomAD v2.1.1 MPC, one row per (locus, alleles, transcript);
kept as is (biallelic), the per-variant max is taken in assemble.py like for every score source.
"""

from __future__ import annotations

import sys

import hail as hl
from common import config, local, log


def export_mpc_liftover(cfg: dict) -> None:
    out = local(cfg, "hail:mpc_liftover")
    if out.exists():
        log(f"{out} exists, skipped")
        return
    ht = hl.read_table(cfg["hail"]["mpc_liftover"])
    ht = ht.filter(hl.len(ht.alleles) == 2)
    ht = ht.key_by().select(chrom=ht.locus.contig, pos=ht.locus.position, ref=ht.alleles[0], alt=ht.alleles[1],
                            mpc=ht.mpc, transcript_grch37=ht.transcript_grch37,
                            ref_allele_mismatch=ht.ref_allele_mismatch)
    ht.to_spark().write.mode("overwrite").parquet(str(out))
    log(f"wrote {out}")


def main() -> None:
    cfg = config(sys.argv[1] if len(sys.argv) > 1 else None)
    work = cfg["work_dir"]
    hl.init(master=f"local[{int(cfg['duckdb']['threads'])}]", quiet=True, log=str(work / "logs" / "hail.log"),
            tmp_dir=str(work / "hail_tmp"))
    export_mpc_liftover(cfg)


if __name__ == "__main__":
    main()
