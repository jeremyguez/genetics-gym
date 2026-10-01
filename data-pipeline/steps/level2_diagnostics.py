"""Counts quoted in ISSUES.md, computed from the level-2 inputs (not needed to build the table).

- ENST-joined scores (mpc, polyphen, PAI3D, MisFit): score rows whose (variant, transcript) is not in the missense
  ENST linker, variants scored only from such rows, and variants whose value changes if such rows are dropped
- CPT, popEVE: protein-level predictions that cannot be placed on a variant (no accession, no linker match)
"""

from __future__ import annotations

import argparse

from common import KEYS, config, connect, log, q, s, stage
from level2_scores import coalesce_vsm, enst_rows, linker

KEY_SQL = ", ".join(KEYS)


def enst_fallback(cfg: dict, con) -> None:
    for table, col in [("mpc", "mpc_score"), ("polyphen", "polyphen_score"), ("PAI3D", "score_PAI3D"),
                       ("MisFit", "MisFit_D_score")]:
        con.execute(f"CREATE OR REPLACE TEMP TABLE vsm AS {enst_rows(cfg, con, table)}")
        con.execute(f"""CREATE OR REPLACE TEMP TABLE joined AS
            SELECT v.*, l.mane_select, l.canonical FROM vsm v
            LEFT JOIN (SELECT chrom, pos, ref, alt, enst, mane_select, canonical FROM {linker(cfg, 'enst')}) l
            USING (chrom, pos, ref, alt, enst)""")
        con.execute(f"CREATE OR REPLACE TEMP TABLE c_all AS {coalesce_vsm('joined', [col])}")
        con.execute(f"CREATE OR REPLACE TEMP TABLE c_matched AS "
                    f"{coalesce_vsm('(SELECT * FROM joined WHERE mane_select IS NOT NULL)', [col])}")
        r = con.execute(f"""
            WITH a AS (SELECT * FROM c_all SEMI JOIN {linker(cfg, 'only_snp')} USING ({KEY_SQL})),
                 j AS (SELECT a.{q(col)} AS v_all, m.{q(col)} AS v_m, m.chrom IS NULL AS no_match
                       FROM a LEFT JOIN c_matched m USING ({KEY_SQL}))
            SELECT (SELECT count(*) FROM joined), (SELECT count(*) FROM joined WHERE mane_select IS NULL),
                   count(*), count(*) FILTER (WHERE no_match OR v_m IS NULL),
                   count(*) FILTER (WHERE NOT no_match AND v_m IS NOT NULL AND v_all <> v_m)
            FROM j""").fetchone()
        log(f"{table}: {r[0]:,} score rows, {r[1]:,} not in the ENST missense linker; of {r[2]:,} variants in the "
            f"missense linker, {r[3]:,} are scored only from unmatched rows and {r[4]:,} change value when "
            f"unmatched rows are dropped")


def protein_unplaced(cfg: dict, con) -> None:
    raw = cfg["level2"]["raw"]
    folder, mapping = stage(cfg, raw["cpt"]), stage(cfg, raw["cpt_entry_to_accession"])
    r = con.execute(f"""
        WITH c AS (SELECT split_part(regexp_extract(filename, '[^/]*$'), '.', 1) AS entry, mutant
                   FROM read_csv({s(str(folder) + '/*.csv.gz')}, delim=',', header=true, quote='', nullstr='NA',
                                 all_varchar=true, filename=true)),
             m AS (SELECT * FROM read_csv({s(str(mapping))}, delim='\\t', header=true, all_varchar=true)),
             v AS (SELECT c.*, m.accession,
                          CAST(substr(mutant, 2, length(mutant) - 2) AS INTEGER) AS aa_pos,
                          substr(mutant, 1, 1) AS aa_ref, right(mutant, 1) AS aa_alt
                   FROM c LEFT JOIN m ON c.entry = m.entry_name),
             l AS (SELECT DISTINCT uniprot_id, aa_pos, aa_ref, aa_alt FROM {linker(cfg, 'enst_uniprot')})
        SELECT count(*), count(DISTINCT entry), count(DISTINCT entry) FILTER (WHERE accession IS NULL),
               count(*) FILTER (WHERE accession IS NULL),
               count(*) FILTER (WHERE l.uniprot_id IS NULL)
        FROM v LEFT JOIN l ON v.accession = l.uniprot_id AND v.aa_pos = l.aa_pos AND v.aa_ref = l.aa_ref
                           AND v.aa_alt = l.aa_alt""").fetchone()
    log(f"cpt: {r[0]:,} predictions in {r[1]:,} proteins; {r[2]:,} proteins ({r[3]:,} predictions) without an "
        f"accession; {r[4]:,} predictions not placed on any missense variant")
    folder = stage(cfg, raw["popeve"])
    r = con.execute(f"""
        WITH v AS (SELECT regexp_extract(filename, '([^/]*)\\.csv$', 1) AS NP,
                          CAST(substr(mutant, 2, length(mutant) - 2) AS INTEGER) AS aa_pos,
                          substr(mutant, 1, 1) AS aa_ref, right(mutant, 1) AS aa_alt
                   FROM read_csv({s(str(folder) + '/*.csv')}, delim=',', header=true, quote='', nullstr='',
                                 all_varchar=true, filename=true)),
             l AS (SELECT DISTINCT NP, aa_pos, aa_ref, aa_alt FROM {linker(cfg, 'refseq')})
        SELECT count(*), count(DISTINCT v.NP), count(*) FILTER (WHERE l.NP IS NULL),
               count(DISTINCT v.NP) FILTER (WHERE v.NP NOT IN (SELECT DISTINCT NP FROM l))
        FROM v LEFT JOIN l USING (NP, aa_pos, aa_ref, aa_alt)""").fetchone()
    log(f"popeve: {r[0]:,} predictions in {r[1]:,} NP files; {r[2]:,} predictions not placed on any missense "
        f"variant; {r[3]:,} NP absent from the RefSeq linker (version mismatch or not missense)")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config")
    args = ap.parse_args()
    cfg = config(args.config, level=2)
    con = connect(cfg)
    enst_fallback(cfg, con)
    protein_unplaced(cfg, con)


if __name__ == "__main__":
    main()
