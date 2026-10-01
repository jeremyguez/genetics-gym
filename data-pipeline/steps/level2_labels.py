"""Level 2: validate the DD / ASD / CHD labels rebuilt by `export_hail.py denovo` (pull_denovos.py) against the
stage-A `*-with-combined-controls-distinct.tsv.bgz` files that stage B reads.

Both sides are read as stage B reads them (key columns, is_pos -> TRUE / FALSE); rows are compared as multisets,
then per variant after the bool_or reduction of stage B.
"""

from __future__ import annotations

import argparse

from common import KEYS, bool_expr, config, connect, key_exprs, log, reader, stage

KEY_SQL = ", ".join(KEYS)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config")
    args = ap.parse_args()
    cfg = config(args.config, level=2)
    con = connect(cfg)
    for name in ("is_pos_dd", "is_pos_asd", "is_pos_chd"):
        rels = []
        for spec in (cfg["level1"]["labels"][name], cfg["labels"][name]):
            rel = reader(stage(cfg, spec["path"]))
            rels.append(f"(SELECT {', '.join(key_exprs(con, rel))}, {bool_expr(spec['column'])} AS v FROM {rel})")
        theirs, ours = rels
        n = [con.execute(f"SELECT count(*) FROM {r}").fetchone()[0] for r in (ours, theirs)]
        diff = [con.execute(f"SELECT count(*) FROM (SELECT * FROM {a} EXCEPT ALL SELECT * FROM {b})").fetchone()[0]
                for a, b in ((ours, theirs), (theirs, ours))]
        per_variant = con.execute(f"""
            WITH o AS (SELECT {KEY_SQL}, bool_or(v) AS v FROM {ours} GROUP BY ALL),
                 t AS (SELECT {KEY_SQL}, bool_or(v) AS v FROM {theirs} GROUP BY ALL)
            SELECT count(*) FILTER (WHERE o.v IS DISTINCT FROM t.v) FROM o FULL JOIN t USING ({KEY_SQL})""").fetchone()[0]
        log(f"{name}: {n[0]:,} rows rebuilt vs {n[1]:,} stage A; only rebuilt {diff[0]:,}, only stage A {diff[1]:,}; "
            f"variants with a different label {per_variant:,}")


if __name__ == "__main__":
    main()
