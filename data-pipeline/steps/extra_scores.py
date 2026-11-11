"""Supplementary predictors, kept out of the analysis table: one score per GRCh38 missense SNV for the clinically
trained methods of the supplementary comparison, with a ggym sidecar so that each file can be used as a method.

  REVEL                   Julia's combined_vsm/revel_only.ht -> coalesce_VSM (as the julia family of level2_scores.py)
  VEST4                   dbNSFP 4.0a GRCh38 (Hail datasets): one value per Ensembl transcript, MANE / canonical flags
                          of Julia's AlphaMissense rows (same transcripts) -> coalesce_VSM
  BayesDel_noAF, BayesDel_addAF, ClinPred, MetaRNN
                          GenixRL extract of dbNSFP 5.2a GRCh38 (Zenodo 17151994), one value per variant
  VARITY_R, VARITY_R_LOO  varity_all_predictions (GRCh37, one row per variant and UniProt protein) -> GRCh38
                          liftover (positive strand only), max per variant

Outputs, restricted to the variants of the analysis table (linker_all), in work_dir/extra:
  {name}.parquet (chrom, pos, ref, alt, score) and {name}.yaml (ggym sidecar), extra_scores.parquet (every method,
  one row per variant, outer join) and coverage.tsv.

Usage: python extra_scores.py hail     Hail exports of REVEL, VEST4 and VARITY (Hail environment)
       python extra_scores.py scores   downloads, coalescing and outputs (DuckDB)
"""

from __future__ import annotations

import argparse
import subprocess
import sys

from common import KEYS, config, connect, local, log, q, reader, s, stage
from level2_scores import coalesce_vsm

KEY_SQL = ", ".join(KEYS)
# in the order of the file's columns (after chr, pos, ref, alt)
GENIXRL = {"ClinPred": "ClinPred_score", "BayesDel_addAF": "BayesDel_addAF_score",
           "BayesDel_noAF": "BayesDel_noAF_score", "MetaRNN": "MetaRNN_score"}
VARITY = {"VARITY_R": "VARITY_R", "VARITY_R_LOO": "VARITY_R_LOO"}
NAMES = ["REVEL", "VEST4", "BayesDel_noAF", "BayesDel_addAF", "ClinPred", "MetaRNN", *VARITY]
# ggym sidecars; training tokens: af = trained or tuned on population allele frequencies,
# clinvar / hgmd / clinical = clinical labels
META = {
    "REVEL": ("REVEL", "Ioannidis et al. 2016, AJHG", ["af", "hgmd"]),
    "VEST4": ("VEST4", "Carter et al. 2013, BMC Genomics", ["af", "hgmd"]),
    "BayesDel_noAF": ("BayesDel (noAF)", "Feng 2017, Human Mutation", ["clinical"]),
    "BayesDel_addAF": ("BayesDel (addAF)", "Feng 2017, Human Mutation", ["af", "clinical"]),
    "ClinPred": ("ClinPred", "Alirezaie et al. 2018, AJHG", ["af", "clinvar"]),
    "MetaRNN": ("MetaRNN", "Li et al. 2022, Genome Medicine", ["af", "clinvar"]),
    "VARITY_R": ("VARITY_R", "Wu et al. 2021, AJHG", ["af", "clinvar"]),
    "VARITY_R_LOO": ("VARITY_R (LOO)", "Wu et al. 2021, AJHG", ["af", "clinvar"]),
}


# ---------------------------------------------------------------------------------------------- Hail

def export_hail(cfg: dict) -> None:
    import hail as hl
    from export_hail import _done, _keys, _write

    ex = cfg["extra"]
    work = cfg["work_dir"]
    hl.init(master=f"local[{int(cfg['hail_threads'])}]", quiet=True, log=str(work / "logs" / "hail_extra.log"),
            tmp_dir=str(work / "hail_tmp"), local_tmpdir=str(work / "hail_tmp"),
            gcs_requester_pays_configuration=ex["requester_pays_project"],
            spark_conf={"spark.driver.memory": cfg["hail_driver_memory"], "spark.ui.showConsoleProgress": "false"})

    out = local(cfg, "hail:extra_revel")
    if not _done(out):
        ht = hl.read_table(ex["revel"]).key_by()
        _write(ht.select(**_keys(ht), n_alleles=hl.len(ht.alleles), enst=ht.enst, mane_select=ht.mane_select,
                         canonical=ht.canonical, revel=ht.revel), out)

    out = local(cfg, "hail:extra_vest4")
    if not _done(out):
        ht = hl.read_table(ex["dbnsfp"])
        ht = ht.filter(hl.is_defined(ht.VEST4_score) & (ht.VEST4_score != ".")).key_by()
        _write(ht.select(**_keys(ht), enst=ht.Ensembl_transcriptid, vest4=ht.VEST4_score), out)

    out = local(cfg, "hail:extra_varity")
    if not _done(out):
        txt = varity_text(cfg)
        rg37, rg38 = hl.get_reference("GRCh37"), hl.get_reference("GRCh38")
        if not rg37.has_liftover("GRCh38"):
            rg37.add_liftover(cfg["level2"]["denovo"]["chain"], rg38)
        # read as text: the archive members are concatenated, so header lines can repeat
        ht = hl.import_table(str(txt), min_partitions=512)
        ht = ht.filter(hl.literal(set(rg37.contigs)).contains(ht.chr))
        ht = ht.annotate(lifted=hl.liftover(hl.locus(ht.chr, hl.int32(ht.nt_pos), reference_genome="GRCh37"),
                                            "GRCh38", include_strand=True))
        ht = ht.filter(hl.is_defined(ht.lifted) & ~ht.lifted.is_negative_strand)
        ht = ht.select(chrom=ht.lifted.result.contig, pos=ht.lifted.result.position, ref=ht.nt_ref, alt=ht.nt_alt,
                       VARITY_R=hl.float64(ht.VARITY_R), VARITY_R_LOO=hl.float64(ht.VARITY_R_LOO))
        _write(ht, out)


def download(cfg: dict, url_key: str, name: str, decompress: str):
    """work_dir/inputs/extra_raw/name, downloaded and decompressed once (`decompress` reads stdin)."""
    d = cfg["work_dir"] / "inputs" / "extra_raw"
    txt = d / name
    if not txt.exists():
        d.mkdir(parents=True, exist_ok=True)
        log(f"downloading {cfg['extra'][url_key]}")
        subprocess.run(f"curl -sSfL {s(cfg['extra'][url_key])} | {decompress} > {s(str(txt))}.partial", shell=True,
                       check=True)
        (d / f"{name}.partial").rename(txt)
    return txt


def varity_text(cfg: dict):
    return download(cfg, "varity", "varity_all_predictions.txt", "tar -xzO")


# ---------------------------------------------------------------------------------------------- DuckDB

def genixrl_text(cfg: dict):
    return download(cfg, "genixrl", "genixrl_scores_db.tsv", "gzip -dc")


def max_per_variant(rel: str, cols: dict[str, str]) -> str:
    """One row per variant, max of each column (sources with one value per variant and protein or row)."""
    aggs = ", ".join(f"max({src}) FILTER (WHERE NOT isnan({src})) AS {q(name)}" for name, src in cols.items())
    return f"SELECT {KEY_SQL}, {aggs} FROM {rel} GROUP BY {KEY_SQL}"


def build_scores(cfg: dict) -> None:
    con = connect(cfg)
    out = cfg["work_dir"] / "extra"
    out.mkdir(parents=True, exist_ok=True)
    universe = reader(stage(cfg, cfg["linker"]))
    con.execute(f"CREATE OR REPLACE TEMP TABLE universe AS SELECT DISTINCT {KEY_SQL} FROM {universe}")
    n_universe = con.execute("SELECT count(*) FROM universe").fetchone()[0]
    log(f"universe: {n_universe:,} variants")

    log("REVEL: coalesce_VSM over Julia's transcripts")
    con.execute(f"CREATE OR REPLACE TEMP TABLE s_revel AS "
                f"{coalesce_vsm(reader(local(cfg, 'hail:extra_revel')), ['revel'])}")

    log("VEST4: per transcript, flags of Julia's rows, coalesce_VSM")
    flags = reader(local(cfg, "hail:julia_AM"))
    con.execute(f"""CREATE OR REPLACE TEMP TABLE vest_rows AS
        SELECT {KEY_SQL}, trim(e) AS enst, TRY_CAST(trim(v) AS DOUBLE) AS vest4
        FROM (SELECT {KEY_SQL}, unnest(string_split(enst, ';')) AS e, unnest(string_split(vest4, ';')) AS v
              FROM {reader(local(cfg, 'hail:extra_vest4'))})""")
    con.execute(f"""CREATE OR REPLACE TEMP VIEW vest_flagged AS
        SELECT r.chrom, r.pos, r.ref, r.alt, f.mane_select, f.canonical, r.vest4
        FROM vest_rows r LEFT JOIN (SELECT DISTINCT {KEY_SQL}, enst, mane_select, canonical FROM {flags}) f
        USING ({KEY_SQL}, enst)""")
    con.execute(f"CREATE OR REPLACE TEMP TABLE s_vest4 AS {coalesce_vsm('vest_flagged', ['vest4'])}")

    log("GenixRL: BayesDel, ClinPred, MetaRNN")
    g = (f"read_csv({s(str(genixrl_text(cfg)))}, delim='\\t', header=true, nullstr='.', "
         "columns={'chrom': 'VARCHAR', 'pos': 'BIGINT', 'ref': 'VARCHAR', 'alt': 'VARCHAR', "
         + ", ".join(f"{s(c)}: 'DOUBLE'" for c in GENIXRL.values()) + "})")
    con.execute(f"""CREATE OR REPLACE TEMP VIEW genixrl AS
        SELECT 'chr' || chrom AS chrom, pos, ref, alt, {', '.join(q(c) for c in GENIXRL.values())} FROM {g}""")
    con.execute(f"CREATE OR REPLACE TEMP TABLE s_genixrl AS "
                f"{max_per_variant('genixrl', {n: q(c) for n, c in GENIXRL.items()})}")

    log("VARITY: lifted rows, max per variant")
    con.execute(f"CREATE OR REPLACE TEMP TABLE s_varity AS "
                f"{max_per_variant(reader(local(cfg, 'hail:extra_varity')), {n: q(c) for n, c in VARITY.items()})}")

    # method -> (table, column)
    sources = {"REVEL": ("s_revel", "revel"), "VEST4": ("s_vest4", "vest4"),
               **{n: ("s_genixrl", n) for n in GENIXRL}, **{n: ("s_varity", n) for n in VARITY}}
    rows = []
    for name in NAMES:
        path = out / f"{name}.parquet"
        table, col = sources[name]
        con.execute(f"""COPY (SELECT u.chrom, u.pos, u.ref, u.alt, x.{q(col)} AS score
                              FROM universe u JOIN {table} x USING ({KEY_SQL})
                              WHERE x.{q(col)} IS NOT NULL ORDER BY {KEY_SQL})
                        TO {s(str(path))} (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 512000)""")
        n_src = con.execute(f"SELECT count({q(col)}) FROM {table}").fetchone()[0]
        n = con.execute(f"SELECT count(*) FROM read_parquet({s(str(path))})").fetchone()[0]
        rows.append((name, n_src, n, n / n_universe))
        label, citation, training = META[name]
        (out / f"{name}.yaml").write_text(f"name: {name}\nlabel: {label}\ndirection: higher\n"
                                          f"citation: {citation}\ntraining: [{', '.join(training)}]\n")
        log(f"{name}: {n_src:,} source variants, {n:,} in the universe ({100 * n / n_universe:.2f}%)")

    cols = ", ".join(f"{q(n)}.score AS {q(n)}" for n in NAMES)
    joins = " ".join(f"LEFT JOIN read_parquet({s(str(out / f'{n}.parquet'))}) {q(n)} USING ({KEY_SQL})" for n in NAMES)
    con.execute(f"""COPY (SELECT * FROM (SELECT u.chrom, u.pos, u.ref, u.alt, {cols} FROM universe u {joins})
                          WHERE {' OR '.join(f'{q(n)} IS NOT NULL' for n in NAMES)} ORDER BY {KEY_SQL})
                    TO {s(str(out / 'extra_scores.parquet'))} (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 512000)""")
    with open(out / "coverage.tsv", "w") as fh:
        fh.write("method\tsource_variants\tuniverse_variants\tuniverse_fraction\n")
        for name, n_src, n, frac in rows:
            fh.write(f"{name}\t{n_src}\t{n}\t{frac:.5f}\n")
    log(f"wrote {out}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config")
    ap.add_argument("step", choices=["hail", "scores"])
    args = ap.parse_args()
    cfg = config(args.config)
    (cfg["work_dir"] / "logs").mkdir(parents=True, exist_ok=True)
    if args.step == "hail":
        export_hail(cfg)
    else:
        build_scores(cfg)


if __name__ == "__main__":
    sys.exit(main())
