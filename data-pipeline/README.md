# data-pipeline: rebuild of the GeneticsGym analysis table

Rebuilds, from its inputs, the 55 columns that `ggym` reads from Greg Rohlicek's analysis table
`gs://grohlicek/genetics_gym_vsm_all_content/full_analysis_tables/2026_09_11_updated_tables/variant_scores_all_outer_ensg_stats_eval.parquet`
(79,862,787 rows: one per missense SNV x Ensembl gene). Not part of the `ggym` package.

The goal is the same table, built in as few and as cheap steps as possible; the original pipelines (Trisha Karani's
Hail preprocessing in `tkarani1/genetics-gym-final`, Greg's `merge_v2` on its `analysis-table-creation-pipeline`
branch) are the specification, not a template. Errors found on the way are reproduced, not fixed, and listed in
[ISSUES.md](ISSUES.md).

## Run

On a GCP VM in `us-central1` (inputs are copied in-region; 400 GB of disk, ~400 GB of RAM used by DuckDB):

```bash
pip install -r requirements.txt               # duckdb, polars, pyarrow, pyyaml; hail for export_hail.py
sudo apt-get install -y tabix openjdk-17-jre-headless
cd steps
python export_hail.py mpc_liftover            # Hail tables -> parquet (MPC v2 liftover)
python assemble.py                            # -> work_dir/output/analysis_table.parquet
python compare.py ~/dp/output/analysis_table.parquet <target.parquet> --report compare.tsv
```

`config.yaml` lists every input. On an n2d-standard-224 VM, `assemble.py` takes ~7 min (staging included).

## What assemble.py does

| Columns | Rule |
|---|---|
| rows, `chrom pos ref alt ensg` | the variant -> gene linker `linker_all.parquet` (missense in >= 1 Ensembl transcript, VEP 105; no chrY) |
| 17 scores + `mpc_liftover` | one value per variant per source (max), as FLOAT, broadcast to every gene of the variant |
| `{score}_mean` | per-gene mean over the gene's rows with a value, computed in DOUBLE, stored as FLOAT |
| `is_pos_*` (10) | TRUE / FALSE normalisation, one value per variant (`bool_or`) |
| `observed_*`, `expected_*` (gnomAD new, v2 + UKB) | Ruchit Panchal's per-variant counts, canonical MANE Ensembl missense annotation, max per variant |

## Status

| Level | Inputs | Result vs Greg's table |
|---|---|---|
| 1 | the files Greg's `merge_v2` reads (Trisha's / Julia's per-score tables, label tables), Ruchit's raw count and MPC v2 tables | **identical**: 50 / 50 columns, 79,862,787 rows, max difference 0 |
| 2 | the highest inputs the provided code reaches (raw score files, Hail tables) | **identical**: 50 / 50 columns, 79,862,787 rows, max difference 0 |

The provenance of every column (inputs, transformations, file:line references to the original code) is in
[PROVENANCE.md](PROVENANCE.md).

## Level 2

Goes back as far as the provided code goes, and no further, then rebuilds every stage-A table from there. Hail is
only used to export Hail tables to parquet (and for the GRCh37 -> GRCh38 liftover of the de novo labels); every
transformation is DuckDB / Polars. Errors are reproduced on purpose (they are listed in [ISSUES.md](ISSUES.md)).

```bash
cd steps
python export_hail.py julia context_coding polyphen mpc_v4 denovo   # Hail tables -> parquet
python export_hail.py transcripts stage_a      # optional: everything_raw.ht and stage-A linkers, for the checks
python level2_linkers.py          # step1 + 2_vsm_linkers_from_base.py + run_slim -> linkers, linker_all.parquet
python level2_scores.py           # 17 stage-A score tables (families: julia, plain, enst, cpt, popeve)
python level2_labels.py           # checks the DD / ASD / CHD labels
python assemble.py --level 2      # -> work_dir/output/analysis_table_level2.parquet
python compare.py ~/dp/output/analysis_table_level2.parquet <target.parquet>
```

The context-HT export needs more memory maps than the Linux default (`sudo sysctl -w vm.max_map_count=1048576`),
otherwise the JVM dies with "Native memory allocation (mmap) failed". `level2.linker_source: everything_raw` builds
the linkers from `everything_raw.ht` instead of the context HT (same result).

`level: 2` in `config.yaml` (or `--level 2`) makes `assemble.py` read the `linker`, `scores` and `labels` of
section `level2` instead of the stage-B files; the other inputs stay at level 1. Each level-2 script also checks
its outputs against the stage-A artifact (`--validate` to only check); `export_hail.py stage_a` exports the stage-A
linkers for that. `level2_diagnostics.py` computes the counts quoted in ISSUES.md.

| Columns | Input reached (no code goes further) | Method (stage-A code reproduced) | vs stage-A file |
|---|---|---|---|
| rows (`linker_all`) and the stage-A transcript linkers | gnomAD context HT `grch38_context_vep_annotated.v105.ht` (step1 of `1_extract_base_from_context.py`) | Hail export of the transcript consequences with a coding term (step1 keeps variants whose worst consequence is coding); DuckDB: autosomes + chrX, SNVs, ACGT trinucleotide, most severe consequence per transcript (gnomAD 0.8.2 `CSQ_ORDER`): 137,421,810 variants, as in `everything_raw.ht`, then the linkers of `2_vsm_linkers_from_base.py` (ENST, ENST + UniProt from the 23 ENST -> UniProt TSVs, RefSeq, missense SNVs) and `run_slim` (ENSG, unique) | identical, all columns (5 linkers, `linker_all.parquet` and the per-chromosome slim files); same 775,910,182 missense transcript rows as `everything_raw.ht` |
| AM, mcap, esm1b, gmvp, phylop, sift | Julia's `combined_vsm/*_only.ht` (documented inputs) | Hail export (keys, enst, flags, score); DuckDB `coalesce_VSM` | identical in DOUBLE, 78,447,898 variants |
| cadd, gpn_msa | raw `whole_genome_SNVs.tsv.gz` (CADD v1.7), `GPN-MSA/scores.tsv.bgz` | BGZF blocks read in parallel (`bgzf.py`, 8.8 billion lines each), inner join with the missense SNVs, negate GPN-MSA, max | identical |
| mpc | `gnomad_v4.1.1_mpc.ht` | Hail export; right join with the ENST linker; `coalesce_VSM`; Java `%.4e` text of the Hail TSV export | identical text |
| polyphen | gnomAD context HT (`import_polyphen.py`) | Hail export of every ENST consequence with a PolyPhen score; as mpc | identical text |
| PAI3D, MisFit_D, MisFit_S | raw `PrimateAI-3D_scores.csv.bgz`, `MisFit_V1.5_SNV.txt.gz` | DuckDB import as in `import_pai3d.py` / `import_misfit.py`; as mpc | identical text |
| cpt | raw `cpt_all/*.csv.gz` + `CPT_uniprot_entry_to_accession.tsv` | entry -> accession, right join with the ENST + UniProt linker on (base accession, aa); `coalesce_VSM` | identical |
| popEVE, EVE, ESM_1v | raw `popEVE_ukbb_20250312/*.csv` | NP from the file name, right join with the RefSeq linker on (NP, aa); `coalesce_VSM` | identical |
| is_pos_dd, is_pos_asd, is_pos_chd | raw de novo files (`pull_denovos.py`) | `pull_denovos.py` in Hail (liftover, union, `distinct()`) | identical rows, incl. the arbitrary row `distinct()` keeps |
| mpc_liftover, the 7 other labels, counts | documented inputs (no code), as in level 1 | as in level 1 | — |

Where the committed stage-A code and the artifacts disagree (ISSUES.md #10), the artifacts are matched: CPT is
joined with the ENST + UniProt linker, and the TSV text is Java `String.format("%.4e")` (half-up on the shortest
decimal form). The per-gene means, the labels and the counts are computed by `assemble.py` as in level 1.

Run times on the n2d-standard-224 VM (inputs staged in-region):

| Step | Time |
|---|---|
| `export_hail.py` (Julia 6 tables 1.2 min, context HT for the linkers 10 min, context HT for PolyPhen 6.3 min, MPC v4 7 s, de novo 14 s) | ~18 min |
| `level2_linkers.py` (step1 from the context HT, linkers, checks) | ~9 min |
| `level2_scores.py` (julia 0.7 min, enst 1.5 min, cpt 2.5 min, popeve 5.5 min, plain 30 min of which 23 min copying the 124 GB CADD / GPN-MSA files) | ~40 min |
| `assemble.py --level 2` (inputs staged) | 2 min |
