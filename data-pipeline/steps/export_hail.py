"""Export the Hail-only inputs to parquet (the only step that needs Hail).

Level 1
  mpc_liftover   Ruchit's GRCh37 -> GRCh38 liftover of gnomAD v2.1.1 MPC, one row per (locus, alleles, transcript);
                 the per-variant max is taken in assemble.py like for every score source.
Level 2
  julia          Julia's per-(variant, transcript) tables `combined_vsm/*_only.ht`: keys, enst, MANE / canonical
                 flags and the score fields (coalesced in level2_scores.py)
  transcripts    `everything_raw.ht` exploded to one row per (variant, transcript consequence), restricted to the
                 rows any linker or polyphen needs (transcript-level missense, or ENST with a PolyPhen score)
  context_coding step1 of 1_extract_base_from_context.py: the gnomAD context HT variants with a coding consequence,
                 their heptamer context and missense-bearing transcript consequences (everything_raw.ht is rebuilt
                 from it in level2_linkers.py)
  polyphen       PolyPhen-2 scores of every ENST consequence of the gnomAD context HT (import_polyphen.py)
  mpc_v4         gnomAD v4.1.1 MPC (`gnomad_v4.1.1_mpc.ht`), one row per (locus, alleles, transcript)
  denovo         DD / ASD / CHD labels: pull_denovos.py run as is (GRCh37 -> GRCh38 liftover, union, distinct),
                 written locally instead of to gs://genetics-gym
  stage_a        stage-A linkers and the ENST -> UniProt mapping, only to validate the DuckDB rebuild

Usage: python export_hail.py [--config C] [name ...]   (default: every export of the configured level)
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path

import hail as hl
from common import CSQ_CODING, config, local, log

LEVEL1 = ["mpc_liftover"]
CONTEXT_PARTS = [["chr1", "chr2"], ["chr3", "chr4", "chr5"], ["chr6", "chr7", "chr8", "chr9"],
                 ["chr10", "chr11", "chr12", "chr13"], ["chr14", "chr15", "chr16", "chr17"],
                 ["chr18", "chr19", "chr20", "chr21", "chr22", "chrX", "chrY", "chrM"]]
LEVEL2 = ["julia", "context_coding", "transcripts", "polyphen", "mpc_v4", "denovo"]


def _keys(ht) -> dict:
    return dict(chrom=ht.locus.contig, pos=ht.locus.position, ref=ht.alleles[0], alt=ht.alleles[1])


def _write(ht, out: Path) -> None:
    """Spark parquet folder, written next to `out` and renamed when complete."""
    tmp = out.with_name(out.name + ".partial")
    shutil.rmtree(tmp, ignore_errors=True)
    out.parent.mkdir(parents=True, exist_ok=True)
    ht.to_spark().write.mode("overwrite").parquet(str(tmp))
    tmp.rename(out)
    log(f"wrote {out}")


def _done(out: Path) -> bool:
    if out.exists():
        log(f"{out} exists, skipped")
    return out.exists()


def export_mpc_liftover(cfg: dict) -> None:
    out = local(cfg, "hail:mpc_liftover")
    if _done(out):
        return
    ht = hl.read_table(cfg["hail"]["mpc_liftover"])
    ht = ht.filter(hl.len(ht.alleles) == 2).key_by()
    ht = ht.select(**_keys(ht), mpc=ht.mpc, transcript_grch37=ht.transcript_grch37,
                            ref_allele_mismatch=ht.ref_allele_mismatch)
    _write(ht, out)


def export_julia(cfg: dict) -> None:
    for name, spec in cfg["level2"]["julia"].items():
        out = local(cfg, f"hail:julia_{name}")
        if _done(out):
            continue
        ht = hl.read_table(spec["ht"]).key_by()
        ht = ht.select(**_keys(ht), n_alleles=hl.len(ht.alleles), enst=ht.enst,
                                mane_select=ht.mane_select, canonical=ht.canonical,
                                **{f: ht[f] for f in spec["fields"]})
        _write(ht, out)


def export_transcripts(cfg: dict) -> None:
    out = local(cfg, "hail:transcripts")
    if _done(out):
        return
    ht = hl.read_table(cfg["level2"]["everything_raw"])
    ht = ht.select(tc=ht.vep.transcript_consequences)
    ht = ht.explode(ht.tc)
    tc = ht.tc
    keep = hl.coalesce(tc.most_severe_consequence == "missense_variant", False) | hl.coalesce(
        tc.transcript_id.startswith("ENST") & hl.is_defined(tc.polyphen_score), False)
    ht = ht.filter(keep).key_by()
    tc = ht.tc
    ht = ht.select(**_keys(ht), n_alleles=hl.len(ht.alleles), transcript_id=tc.transcript_id,
                            gene_id=tc.gene_id, gene_symbol=tc.gene_symbol, protein_id=tc.protein_id,
                            mane_select=tc.mane_select, canonical=tc.canonical, hgvsp=tc.hgvsp,
                            most_severe_consequence=tc.most_severe_consequence,
                            polyphen_score=tc.polyphen_score)
    _write(ht, out)


def export_polyphen(cfg: dict) -> None:
    """import_polyphen.py reads the whole gnomAD context HT (chrY and chrM included), not everything_raw.ht."""
    out = local(cfg, "hail:polyphen")
    if _done(out):
        return
    ht = hl.read_table(cfg["level2"]["context"])
    ht = ht.select(tc=ht.vep.transcript_consequences)
    ht = ht.explode(ht.tc)
    ht = ht.filter(ht.tc.transcript_id.startswith("ENST") & hl.is_defined(ht.tc.polyphen_score)).key_by()
    ht = ht.select(**_keys(ht), n_alleles=hl.len(ht.alleles), enst=ht.tc.transcript_id,
                   polyphen_score=ht.tc.polyphen_score)
    _write(ht, out)


def export_context_coding(cfg: dict, part: int) -> None:
    """Input of step1 of 1_extract_base_from_context.py, cut to what the linkers need: the context HT variants
    whose `worst_consequence_term` is coding (step1 :87-88; with gnomAD's CSQ_ORDER, coding terms come first, so
    this is "some transcript has a coding term"): one row per transcript consequence with a coding term, with the
    heptamer context (consequence terms joined with '&'). Contig, SNV and trinucleotide filters and the most
    severe consequence of each transcript are computed in DuckDB (level2_linkers.py)."""
    out = local(cfg, f"hail:context_coding/part{part}")
    if _done(out):
        return
    coding = hl.literal(set(CSQ_CODING))
    ht = hl.read_table(cfg["level2"]["context"])
    ht = hl.filter_intervals(ht, [hl.parse_locus_interval(c, "GRCh38") for c in CONTEXT_PARTS[part]])
    ht = ht.select(context=ht.context, tc=ht.vep.transcript_consequences)
    ht = ht.explode(ht.tc)
    ht = ht.filter(ht.tc.consequence_terms.any(lambda t: coding.contains(t))).key_by()
    tc = ht.tc
    ht = ht.select(**_keys(ht), n_alleles=hl.len(ht.alleles), context=ht.context, transcript_id=tc.transcript_id,
                   gene_id=tc.gene_id, gene_symbol=tc.gene_symbol, protein_id=tc.protein_id,
                   mane_select=tc.mane_select, canonical=tc.canonical, hgvsp=tc.hgvsp,
                   consequence_terms=hl.delimit(tc.consequence_terms, "&"))
    _write(ht, out)


def export_mpc_v4(cfg: dict) -> None:
    out = local(cfg, "hail:mpc_v4")
    if _done(out):
        return
    ht = hl.read_table(cfg["level2"]["mpc_v4"]).key_by()
    ht = ht.select(**_keys(ht), n_alleles=hl.len(ht.alleles), transcript=ht.transcript, mpc=ht.mpc)
    _write(ht, out)


def export_stage_a(cfg: dict) -> None:
    """Stage-A artifacts, exported only to compare them with their DuckDB rebuild."""
    for name, uri in cfg["level2"]["validation"]["hail"].items():
        out = local(cfg, f"hail:stage_a_{name}")
        if _done(out):
            continue
        ht = hl.read_table(uri).key_by()
        fields = {k: ht[k] for k in ht.row if k not in ("locus", "alleles")}
        if "locus" in ht.row:
            fields = {**_keys(ht), **fields}
        _write(ht.select(**fields), out)


def _liftover_37_38(ht):
    # pull_denovos.py / resources/functions.py liftover_37_38: negative-strand liftovers are dropped
    ht = ht.annotate(new_locus=hl.liftover(ht.locus, "GRCh38", include_strand=True), old_locus=ht.locus)
    ht = ht.filter(hl.is_defined(ht.new_locus) & ~ht.new_locus.is_negative_strand)
    ht = ht.key_by()
    ht = ht.annotate(locus=ht.new_locus.result)
    return ht.drop("new_locus", "old_locus")


def export_denovo(cfg: dict) -> None:
    """evaluation/VLE/pull_denovos.py, statement by statement (Hail is needed for the liftover and for the row
    that `distinct()` keeps when a variant is both a case and a control)."""
    spec = cfg["level2"]["denovo"]
    outs = {n: local(cfg, f"hail:denovo_{n}") for n in ("dd", "asd", "chd")}
    if all(_done(o) for o in outs.values()):
        return
    work = cfg["work_dir"] / "level2" / "denovo_ht"
    rg37, rg38 = hl.get_reference("GRCh37"), hl.get_reference("GRCh38")
    if not rg37.has_liftover("GRCh38"):
        rg37.add_liftover(spec["chain"], rg38)

    ht_dd = hl.import_table(spec["dd"])
    ht_dd = ht_dd.filter(ht_dd.Consequence == "missense_variant")
    ht_dd = ht_dd.annotate(**hl.parse_variant(ht_dd.Variant, reference_genome="GRCh37"))
    ht_dd = _liftover_37_38(ht_dd)
    ht_dd = ht_dd.key_by("locus", "alleles")
    ht_dd = ht_dd.annotate(is_pos=True)
    ht_dd = ht_dd.select("is_pos")

    ht_asd = hl.import_table(spec["asd"])
    ht_asd = ht_asd.filter(ht_asd.Consequence == "missense_variant")
    ht_asd = ht_asd.key_by(**hl.parse_variant("chr" + ht_asd.Variant, reference_genome="GRCh38"))
    ht_asd = ht_asd.annotate(is_pos=ht_asd.Role == "Proband")
    ht_asd = ht_asd.select("is_pos")

    # CHD: no consequence filter (indels and non-missense variants are kept)
    ht_chd = hl.import_table([spec["chd_cases"], spec["chd_controls"]], source_file_field="case-control",
                             delimiter=",")
    ht_chd = ht_chd.annotate(locus=hl.locus(ht_chd.CHROM, hl.int(ht_chd.POS), reference_genome="GRCh37"))
    ht_chd = ht_chd.annotate(alleles=[ht_chd.REF, ht_chd.ALT])
    ht_chd = _liftover_37_38(ht_chd)
    ht_chd = ht_chd.key_by("locus", "alleles")
    ht_chd = ht_chd.annotate(is_pos=hl.if_else(ht_chd["case-control"].contains("case"), True, False))
    ht_chd = ht_chd.select("is_pos")

    ht_controls_from_asd = ht_asd.filter(~ht_asd.is_pos).select("is_pos")
    ht_dd = ht_dd.union(ht_controls_from_asd)
    ht_controls_from_chd = ht_chd.filter(~ht_chd.is_pos).select("is_pos")
    ht_dd = ht_dd.union(ht_controls_from_chd)
    ht_asd = ht_asd.union(ht_controls_from_chd)
    ht_chd = ht_chd.union(ht_controls_from_asd)

    tables = {"asd": ht_asd, "dd": ht_dd, "chd": ht_chd}
    for n, ht in tables.items():
        ht = ht.checkpoint(str(work / f"{n}-with-combined-controls.ht"), overwrite=True)
        # one arbitrary row per (locus, alleles) when a variant is both a case and a control
        ht = ht.distinct()
        ht = ht.checkpoint(str(work / f"{n}-with-combined-controls-distinct.ht"), overwrite=True)
        if not outs[n].exists():
            ht = ht.key_by()
            _write(ht.select(**_keys(ht), is_pos=ht.is_pos), outs[n])


EXPORTS = {"mpc_liftover": export_mpc_liftover, "julia": export_julia, "transcripts": export_transcripts,
           "context_coding": export_context_coding, "polyphen": export_polyphen, "mpc_v4": export_mpc_v4,
           "denovo": export_denovo, "stage_a": export_stage_a}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config")
    ap.add_argument("--threads", type=int, help="Spark local threads (default: hail_threads of config.yaml)")
    ap.add_argument("--part", type=int, help=argparse.SUPPRESS)
    ap.add_argument("names", nargs="*", help=f"exports to run, among {', '.join(EXPORTS)} (default: the level's)")
    args = ap.parse_args()
    if unknown := set(args.names) - set(EXPORTS):
        ap.error(f"unknown export(s): {', '.join(sorted(unknown))}")
    cfg = config(args.config)
    names = args.names or (LEVEL1 + LEVEL2 if cfg["level"] == 2 else LEVEL1)
    work = cfg["work_dir"]
    (work / "logs").mkdir(parents=True, exist_ok=True)
    if "context_coding" in names and args.part is None:
        # one JVM per chromosome group: a single pass exceeds the kernel's 65,530 memory maps per process
        extra = [*(["--config", args.config] if args.config else []),
                 *(["--threads", str(args.threads)] if args.threads else [])]
        for k in range(len(CONTEXT_PARTS)):
            if not _done(local(cfg, f"hail:context_coding/part{k}")):
                subprocess.run([sys.executable, __file__, *extra, "--part", str(k)], check=True)
        names = [n for n in names if n != "context_coding"]
        if not names:
            return
    hl.init(master=f"local[{args.threads or int(cfg['hail_threads'])}]", quiet=True, log=str(work / "logs" / "hail.log"),
            tmp_dir=str(work / "hail_tmp"), local_tmpdir=str(work / "hail_tmp"),
            spark_conf={"spark.driver.memory": cfg["hail_driver_memory"], "spark.ui.showConsoleProgress": "false"})
    if args.part is not None:
        log(f"export context_coding part {args.part}")
        export_context_coding(cfg, args.part)
        return
    for name in names:
        log(f"export {name}")
        EXPORTS[name](cfg)


if __name__ == "__main__":
    main()
