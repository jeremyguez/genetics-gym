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
python export_hail.py                         # Hail tables -> parquet (MPC v2 liftover)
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
| 2 | the highest inputs the provided code reaches (raw score files, Hail tables) | in progress |

The provenance of every column (inputs, transformations, file:line references to the original code) is in
[PROVENANCE.md](PROVENANCE.md).
