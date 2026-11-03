# Provenance inventory — 55 columns of `variant_scores_all_outer_ensg_stats_eval.parquet`

Target: `gs://grohlicek/genetics_gym_vsm_all_content/full_analysis_tables/2026_09_11_updated_tables/variant_scores_all_outer_ensg_stats_eval.parquet`
(79,862,787 rows × 192 cols, written by DuckDB v1.5.2, uploaded 2026-09-14 19:23 UTC).
Local copy `~/.gg-eval-data/mpcv2/..._mpcv2rw.parquet` (rewritten by Polars, 80 row groups, unsorted): `mpc` there = target `mpc_liftover`, `mpc_v4` there = target `mpc`.
**All column names below are the target (GCS) names.**

Code references:
- `A/` = `repos_ref/genetics-gym-final-main/` (Trisha, Hail, last commit 2026-07-01)
- `B/` = `repos_ref/genetics-gym-final-merge_v2/merge_v2/` (Greg, DuckDB, commit 419f2e5 2026-08-11) + one unpushed change (mpc_liftover)

Verification method: parquet footers (remote, HTTP range) + DuckDB on the local copy filtered to `chr22` or to the genomic range of one source part (peak RSS ≤ 1.3 GB). Hail table schemas/row counts from `metadata.json.gz`.

---

## 0. Executive summary

1. **Row set = `linker_all.parquet`, exactly.** The linker has 79,862,787 unique `(chrom,pos,ref,alt,ensg)` rows, identical to the target row count; every linker row got ≥1 score (CADD/GPN-MSA cover ~all linker variants). So the target is "linker_all LEFT JOIN every score source and every eval source on (chrom,pos,ref,alt)".
2. **All 18 scores are variant-level** (one value per (chrom,pos,ref,alt)), broadcast to every gene the variant maps to (5.1 % of chr22 rows are multi-gene variants; scores, labels and counts are identical across genes in 100 % of them).
3. **Per-gene means reproduce bit-exactly** as `CAST(avg(score) FILTER (score IS NOT NULL AND NOT isnan(score)) OVER gene AS FLOAT)` (11 scores × 496 chr22 genes, max |diff| = 0).
4. **Five scores were truncated to 5 significant digits** (mpc, MisFit_D, MisFit_S, PAI3D, polyphen) because they went through Hail `.tsv.bgz` export (`8.8102e-01`). Exact reproduction requires the same rounding.
5. **Stage-A (Trisha) code is not runnable as committed** (KeyErrors, missing `resources/files.py`, undefined names); the stage-A artifacts on GCS were produced by other (older) versions. The real exact-reproduction starting points are the stage-A coalesced outputs, listed in §3.
6. **Level 2 (README.md) re-runs the stage-A logic from the highest inputs the code reaches** and reproduces every stage-A artifact exactly: the 17 score tables (DOUBLE or TSV text), the 5 transcript linkers, `linker_all.parquet` and the DD / ASD / CHD label tables. It confirms that `join_cpt.py` was run with the ENST + UniProt linker, that `import_polyphen.py` read the whole context HT (chrY and chrM included), and that the older coalesce that wrote the PAI3D / MisFit / mpc / polyphen TSVs gives the values of the committed `coalesce_VSM`.

---

## 1. Row set and key columns (`chrom`, `pos`, `ref`, `alt`, `ensg`)

### 1.1 How `linker_all.parquet` rows are produced

| Step | Code | What happens |
|---|---|---|
| 1 | `A/data_preprocessing_hail/linkers/1_extract_base_from_context.py:52-90` (`step1`) | Reads gnomAD `grch38_context_vep_annotated.v105.ht`; keeps autosomes + chrX (`:58`); SNVs with ACGT trinucleotide context (`:66`); annotates coverage (gnomAD v4.0 exomes), methylation, mutation rate from `gs://missense-scoring/mutation/gnomad.v4.0.mutation_rate.ht` (`:85`, errors if missing); `process_consequences` and keeps variants whose `worst_consequence_term ∈ CSQ_CODING` (`:87-88`). Writes `gs://missense-scoring/mutation/everything_raw.ht`. |
| 2 | `A/.../linkers/linker_to_tsv.py:8-19` (**commented out**) | `everything_raw.ht` → explode `vep.transcript_consequences` → keep rows where the **transcript-level** `most_severe_consequence == "missense_variant"` (no ENST filter here) → per-chrom `.tsv.bgz` (`chrom`=`locus.contig` → `chr`-prefixed, via `resources/functions.py:4-18`). Output `gs://genetics-gym/linkers/everything_raw_by_chrom_tsv/everything_raw_by_chrom_{1..22,X,Y}.tsv.bgz`. |
| 3 | `A/.../linkers/3_vsm_to_gene_linkers.py:47-91` (`run_slim`) | Polars: decode `transcript_consequences.gene_id`; keep only `gene_id LIKE 'ENSG%'` (drops RefSeq/Entrez rows) → `(chrom,pos,ref,alt,ensg)` → `.unique()` per chromosome file → `gs://genetics-gym/linkers/linker_SNP_ensg_only_parquet/everything_raw_by_chrom_*.slim.parquet` (2026-03-23; chrY file empty). Sum of rows = 79,862,787. |
| 4 | **no code** | The 24 slim files were concatenated into `gs://genetics-gym/linkers/linker_missense_only_snp.parquet` (2026-03-26, Polars), copied to `gs://grohlicek/genetics_gym_vsm_all_content/linker/linker_all.parquet` (**same MD5** `CPJkt6y2r0N76GBbTc/16w==`). |

Footer of `linker_all.parquet`: 79,862,787 rows; `chrom` large_string `chr1`…`chrX` (no chrY), `pos` int64, `ref`/`alt` single bases, `ensg` `ENSG…`, no nulls. A variant is in the linker for gene G iff it is missense in ≥1 Ensembl transcript of G (VEP 105).

### 1.2 How the target rows are formed (stage B)

| Step | Code | Rule |
|---|---|---|
| a | `B/src/create_variant_scores_all_table.py:304-331` | Each score source: cast keys (`pos` BIGINT, others VARCHAR), drop rows with any NULL key, `GROUP BY (chrom,pos,ref,alt)` with `max(score)`. |
| b | `…:334-380` | Sequential `FULL JOIN … USING (chrom,pos,ref,alt)` of all sources → `variant_scores_all_outer.parquet`. |
| c | `B/src/create_variant_scores_gene_aggregation.py:207-222` | **INNER JOIN** with `linker_all.parquet` on the 4 keys (linker read raw, no type/chrom normalisation in default profile, `:184-204`). One row per (variant, gene). Variants absent from the linker (e.g. popEVE/PAI3D/polyphen/mpc_liftover variants not missense in an Ensembl transcript, chrY) are dropped. |
| d | `B/src/create_analysis_tables.py:262-278, 367-380` | LEFT JOIN `variant_evals_all.parquet` on the 4 keys and `ensg_evals_all.parquet` on `ensg`. Row count preserved. |

`chrom` normalisation: score sources get `'chr' ||` prepended if not already `chr…` (`create_variant_scores_all_table.py:273-284`; no-op, all sources already `chr`-prefixed). Eval sources are **not** normalised (`create_variant_eval_all_table.py:77-82`) but all are `chr`-prefixed (Hail `locus.contig` or `split_part(locus, ':', 1)`). Linker not normalised. Types in target: `chrom` string, `pos` int64, `ref`/`alt` string, `ensg` string.

**Simplification:** final rows = `linker_all` rows. Re-implement as `linker_all LEFT JOIN source_i` for each source (equivalent here because every linker row has ≥1 score; keep an assertion `count(*) = 79,862,787`).

---

## 2. Stage-A coalescing rule (shared by 16 of the 18 scores)

`A/data_preprocessing_hail/VSMs/3_coalesce_each_VSM/coalesce_each_VSM_functions.py:9-42` (`coalesce_VSM`):
1. Input = a per-(variant, transcript) table with `mane_select`, `canonical` (Booleans from the linker, possibly missing).
2. If direction is `HIGHER_IS_LESS_DELETERIOUS`, `s_neg = -1 * s` (`:13-15`), computed from the raw column (precomputed `*_neg` fields in Julia's tables are ignored → **no double negation**).
3. Group by `(locus, alleles)` (all transcripts of all genes together):
   `score = coalesce(max over rows with mane_select, max over rows with canonical, max over all rows)` (`:24-28`). Rows whose flags are missing (VSM row not matched to the linker) are excluded from the MANE/canonical tiers (Hail `agg.filter` treats missing as false; confirmed empirically: PAI3D rows with null flags have `mane_max = canon_max = NA`) but **are included in the `any` tier**.
4. Output keeps `{s}`, `{s}_mane_max`, `{s}_canon_max`, `{s}_any_max`; `chrom/pos/ref/alt` added at export (`resources/functions.py:4-12`).

Verified on sampled parts: `score == coalesce(mane, canon, any)` for 100 % of rows (AM, esm1b, sift, popEVE, mpc, MisFit_D/S, PAI3D, polyphen). The hierarchy matters: `mane_max ≠ any_max` for 63 % (AM), 9 % (esm1b), 18 % (sift) of sampled variants → cannot be replaced by a plain max.

Variant (`coalesce_VSM_no_hierarchy`, `:44-61`): INNER JOIN with `linker_missense_only_snp.ht` (missense SNVs), negate if needed, plain max per (locus, alleles). Used for CADD and GPN-MSA (call site commented, `coalesce_each_VSM.py:84-91`).

Directions (`A/resources/constants.py:10-27, 36-58`): negated = esm1b, sift, gpn_msa, popEVE, ESM_1v. Not negated = AM, mcap, gmvp, phylop, cadd, cpt, EVE, PAI3D, MisFit_D/S, mpc, polyphen, mpc_liftover. Footer/mean signs confirm (sift ∈ [−1, −0]; esm1b_mean, popEVE_mean, gpn_msa_mean all > 0).

---

## 3. The 18 scores

All: stage B reads the column listed, `TRY_CAST(… AS FLOAT)` (`create_variant_scores_all_table.py:290-299`, `variant_dtypes.py:128-130`), max-dedup (no-op: sampled sources have 0 duplicate keys), FULL JOIN, INNER JOIN linker. TSV sources are read `all_varchar`, `quote=''`, `nullstr` incl. `NA` (`:194-209`, `:105`), column `chr` → `chrom`.

### 3.1 Per-score provenance

| Target col | Stage-B input (manifest `B/data_config/score_input_data.json`, URIs in `input_data_locations.json:39-60`) | Format, produced by | Stage-A chain (highest input reached by code → …) | Join key to transcript linker | Neg. | Null % in target |
|---|---|---|---|---|---|---|
| AM | `gs://genetics-gym-not-public/Trisha/Julia_tables/AM_AM_score.parquet/` col `AM_score` | Spark parquet (980 parts), 2026-04-14, by `coalesce_each_VSM.py` (per-column naming, see issue S9) | **Documented input** `gs://genetics-gym-not-public/Julia/combined_vsm/alphamissense_only.ht` (Julia, 272,742,702 rows, key locus,alleles,aa_pos,aa_ref,aa_alt,enst, has `mane_select`,`canonical`, `AM_score`) → `coalesce_VSM` (`JULIA_SCORE_FIELDS_ALL['AM']`, constants.py:57) | already in Julia's linker | no | 3.0 |
| mcap | `…/Julia_tables/dbnsfp4_variant.parquet/` col `mcap_score` | 2026-04-16, `coalesce_each_VSM.py:49-61` | **Documented** `Julia/combined_vsm/dbnsfp4_variant_only.ht` (`mcap_score`, also `primateai_score`) | Julia | no | 6.9 |
| esm1b | `…/Julia_tables/esm1b_esm1b.parquet/` col `esm1b` | 2026-04-14 | **Documented** `Julia/combined_vsm/esm1b_only.ht` (`esm1b`, `uniprot_match_by_seq`) | Julia (sequence-matched UniProt) | yes | 8.7 |
| gmvp | `…/Julia_tables/gmvp.parquet/` col `gmvp_score` | 2026-04-16 | **Documented** `Julia/combined_vsm/gmvp_only.ht` | Julia | no | 16.7 |
| phylop | `…/Julia_tables/phylop.parquet/` col `phylop` | 2026-04-16 | **Documented** `Julia/combined_vsm/phylop_only.ht` | Julia | no | 0.3 |
| sift | `…/Julia_tables/sift.parquet/` col `sift_score` | 2026-04-16 | **Documented** `Julia/combined_vsm/sift_only.ht` | Julia | yes | 1.8 |
| cadd | `gs://genetics-gym/vsm-tables/coalesced/coalesced_snp_cadd.parquet/` col `cadd_score` | Spark parquet, 2026-04-02 (78,447,895 rows) | **Raw** `gs://genetics-gym-not-public/Trisha/whole_genome_SNVs.tsv.gz` (CADD RawScore, version unknown) → `import_cadd.py:6-23` → `vsm-tables/ht/cadd.ht` → `coalesce_VSM_no_hierarchy` inner join `linker_missense_only_snp.ht` | locus,alleles | no | 0.0 |
| gpn_msa | `…/coalesced/coalesced_snp_gpn_msa.parquet/` col `gpn_msa_score` | 2026-04-01 (78,447,459 rows) | **Raw** `gs://missense-scoring/GPN-MSA/scores.tsv.bgz` → `import_gpn-msa.py:7-19` → `vsm-tables/ht/gpn_msa.ht` → no-hierarchy + linker | locus,alleles | yes | 0.0005 |
| cpt | `…/coalesced/coalesced_snp_cpt_cpt_score.parquet/` col `cpt_score` | 2026-04-02 (67,273,616) | **Raw** `gs://missense-scoring/cpt_all/*.csv.gz` + **documented** `gs://genetics-gym/linkers/CPT_uniprot_entry_to_accession.tsv` → `import_cpt.py:7-22` (`vsm-tables/ht/cpt.ht`) → `join_cpt.py` → `vsm-tables/linker_and_vsm/linker_cpt.ht` (267.9M rows) → `coalesce_VSM` | **uniprot_id (base accession)** + aa_pos, aa_ref, aa_alt vs `linker_missense_enst_transcript_aa_uniprot` | no | 14.1 |
| popEVE | `…/coalesced/coalesced_snp_popeve_popEVE.parquet/` col `popEVE` | 2026-04-01 (62,964,267) | **Raw** `gs://missense-scoring/popEVE_ukbb_20250312/*.csv` → `import_popeve.py:7-34` (`NP` from filename) → `join_popeve.py:8-18` → `linker_and_vsm/linker_popeve.ht` (191.6M) → `coalesce_VSM` | **NP (RefSeq protein)** + aa vs `linker_missense_refseq_transcript_aa` (flags = RefSeq MANE/canonical) | yes | 19.7 |
| EVE | `…/coalesced_snp_popeve_EVE.parquet/` col `EVE` | same | same | same | no | 19.7 |
| ESM_1v | `…/coalesced_snp_popeve_ESM_1v.parquet/` col `ESM_1v` | same | same | same | yes | 20.8 |
| PAI3D | `…/coalesced/coalesced_snp_PAI3D.tsv.bgz` col `score_PAI3D` | **Hail TSV** (5 sig. digits), 2026-03-09, older coalesce version with `values` array (not in repo) | **Raw** `gs://missense-scoring/primate_ai3d/PrimateAI-3D_scores.csv.bgz` → `import_pai3d.py:8-14` (enst = `gene_name` without version) → `join_pai3d.py` → `linker_PAI3D.ht` (69.8M) → coalesce | locus,alleles,enst | no | 11.3 |
| MisFit_D, MisFit_S | `…/coalesced_snp_misfit.tsv.bgz` cols `MisFit_D_score`, `MisFit_S_score` | Hail TSV, 2026-03-10 | **Raw** `gs://missense-scoring/misfit_2025/MisFit_V1.5_SNV.txt.gz` → `import_misfit.py:9-23` → `join_misfit.py` → `linker_misfit.ht` (70.2M) → coalesce | locus,alleles,enst | no | 10.6 / 10.6 |
| mpc | `…/coalesced_snp_mpc.tsv.bgz` col `mpc_score` | Hail TSV, 2026-03-10 | **Raw (public)** `gs://gcp-public-data--gnomad/papers/2026-rmc/gnomad_v4.1.1_mpc.ht` → `import_mpc.py:8-11` → `join_mpc.py` → `linker_mpc.ht` (70.3M) → coalesce | locus,alleles,enst | no | 10.7 |
| polyphen | `…/coalesced_snp_polyphen.tsv.bgz` col `polyphen_score` | Hail TSV, 2026-03-10 (78,777,994 variants) | **Raw (public)** `grch38_context_vep_annotated.v105.ht` → `import_polyphen.py:7-17` (explode transcripts, ENST only, defined polyphen) → `join_polyphen.py` → `linker_polyphen.ht` (273.3M) → coalesce | locus,alleles,enst | no | 0.1 |
| mpc_liftover | `gs://grohlicek/genetics_gym_vsm_all_content/parquet_files/scores/gnomad_v2_mpc_liftover_GRCh38_variant.parquet` col `mpc_liftover` (inferred; **unpushed code**) | DuckDB parquet 2026-09-14, 67,902,079 rows, `pos` int32 | **Documented** `gs://grohlicek/.../from_ruchit/gnomad_v2.1.1_mpc_liftover_GRCh38.ht/gnomad_v2.1.1_mpc_liftover_GRCh38.ht` (nested path; Hail 2024-04-09; 67,996,604 rows; `mpc`, `transcript_grch37`, `ref_allele_mismatch`) → Spark export `parquet_files/scores/gnomad_v2_mpc_liftover_GRCh38.parquet/` → (unknown script) one row per variant | none (no MANE/canonical tier) | no | 14.4 |

Linkers used in stage A (all from `everything_raw.ht`, filter transcript `most_severe_consequence == missense_variant` and `transcript_id LIKE 'ENST%'`, `2_vsm_linkers_from_base.py:32-37`; creation code commented):
`linker_missense_only_snp.ht` (`:40-42`, 78,447,895 variants), `linker_missense_enst_transcript.ht` (`:46-56`, 272,742,699 rows, `mane_select = is_defined(vep mane_select)`, `canonical = is_defined(canonical)`), `linker_missense_enst_transcript_aa_uniprot.ht` (`:80-86`, left join with `enst_to_uniprot_mapping.ht` built by `make_uniprot_linker/*.py` from **documented** `gs://genetics-gym/linkers/ensembl_tid_to_uniprot_11_2025/chr*_ensembl_tid_to_uniprot.tsv`; `uniprot_isoform = coalesce(uniprot_isoform, swissprot, trembl)`, `uniprot_id = isoform.split('-')[0]`), `linker_missense_refseq_transcript_aa.ht` (`:96-116`, NM transcripts, 233.8M rows). Julia's own linker (inside her `*_only.ht`) has 272,742,702 rows / 78,447,898 variants.

Verification against the target (one source part each, joined on the 4 keys, `CAST(source AS FLOAT)` vs target): AM 75,556/75,556 equal; esm1b 88,745/88,745; sift 122,885/122,885; popEVE 1,040,860/1,040,860 (977 source variants absent from linker); cadd 3,629/3,629; gpn_msa 14,504/14,504; cpt 7,810/7,810; mcap 74,624/74,624; TSV heads parsed as text then FLOAT: mpc 168,924/168,924, MisFit_D/S 135,044/135,044, PAI3D 161,603/161,603 (2,042 not in linker), polyphen 136,240/136,240 (387 not in linker).

### 3.2 Per-gene means `{score}_mean` (18 columns)

`B/src/create_variant_scores_gene_aggregation.py`:
- Input = the `_ensg` table (score table INNER JOIN linker, one row per (variant, gene)).
- `:276-282`: per `ensg`, `avg(score)` over rows where `score IS NOT NULL AND NOT isnan(score)` (`notna`, `:244-247`). Computed in DOUBLE over the FLOAT values.
- `:309-318, 382-385`: broadcast to every row of the gene by LEFT JOIN on `ensg` (rows with NULL own score still get the mean; 45,867 such AM rows on chr22).
- `:340-348`: stored as `CAST(mean AS FLOAT)`. Gene with no non-null value → NULL (12 of 496 chr22 genes for AM).
- No NaN found in any score on chr22 (TSV `NaN` strings become NULL via `nullstr`).
- Variants shared by several genes contribute to each gene's mean with the same (variant-level) value.

Verified: recomputing on chr22 for AM, popEVE, mpc, mpc_liftover, cadd, sift, esm1b, polyphen, EVE, gpn_msa, phylop → 0 mismatches after FLOAT cast, NULL pattern identical, one distinct mean per gene.

---

## 4. Variant labels `is_pos_*` (10 columns)

Stage B, `B/src/create_variant_eval_all_table.py`: key = `chrom/pos/ref/alt` columns when present, else derived from `locus` (`split_part(':')`) and `alleles` (strip `[ ] " space`, split `,`) (`:209-236, 296-316`). Label → BOOLEAN via `lower(text) IN (true,t,1,yes,y)` → TRUE, `IN (false,f,0,no,n)` → FALSE, else NULL (`:239-251`, `:91-92`). Per source: drop NULL keys, `GROUP BY` 4 keys with **`bool_or`** (`:336-360`), FULL JOIN all sources (`:363-404`). Then LEFT JOIN onto the score/linker rows (`create_analysis_tables.py:262-278`): labels are variant-level, broadcast to all genes; eval variants not in the linker are lost.

| Target col | Input (manifest `evals_input_data.json`, URIs `input_data_locations.json:66-78`) | Source column | Produced by provided code? | Source shape (streamed) | Non-null rows in target |
|---|---|---|---|---|---|
| is_pos_gnomad | `gs://genetics-gym/eval-tables-final/missense_variant/gnomad_independent_mis.tsv.bgz` (2026-03-31) | `is_pos` | **No** — closest is `evaluation/VLE/pull_gnomad.py` (writes `gs://nnf-parsa/gnomad-independent-set.ht` from `everything.ht`, `is_pos = not new in v4`, i.e. TRUE = absent from gnomAD v2/v4 and UKB). Documented input. | locus, alleles, is_pos, chrom, pos, ref, alt | 70.5 M (88.2 %) |
| is_pos_clinvar | `gs://grohlicek/genetics_gym_vsm_all_content/clinvar.tsv.bgz` (2026-06-04) | `is_pos` | **No**. Documented input. | 565,230 rows / 314,695 variants, has `gene`; **110 variants with conflicting labels across genes** → TRUE by bool_or | 317 k |
| is_pos_dd | `gs://genetics-gym/eval-tables-final/dd-with-combined-controls-distinct.tsv.bgz` | `is_pos` | **Yes**: `pull_denovos.py:25-98` (raw: `gs://genetics-gym/raw_data/kaplanis_variants_annotated_2024-05-15.txt` missense, GRCh37→38 liftover dropping negative-strand; all TRUE; + ASD non-proband and CHD controls as FALSE; Hail `distinct()` keeps one arbitrary row per key) | 30,039 variants; 16 had both labels before distinct | 29.9 k |
| is_pos_asd | `…/asd-with-combined-controls-distinct.tsv.bgz` | `is_pos` | **Yes** (`pull_denovos.py:38-42, 76-98`; raw `gs://genetics-gym/raw_data/Nat_Gen_published_autosomal_and_updated_XY_de_novo_calls_2024-05-13_no_cohort.txt`, TRUE = Role == Proband; + CHD controls) | 15,557; 54 had both labels | 15.2 k |
| is_pos_chd | `…/chd-with-combined-controls-distinct.tsv.bgz` | `is_pos` | **Yes** (`pull_denovos.py:49-62, 77-98`; raw `gs://genetics-gym/temp/NIHMS906719-chd-dnm-cases-processed.csv` (made by commented pandas code from `raw_data/NIHMS906719-chd-dnm-cases.csv`) + `raw_data/NIHMS906719-chd-dnm-controls.csv`; **no missense filter**, includes indels) | 7,568 | 6.0 k |
| is_pos_schema | `gs://genetics-gym/hail_evaluation_tables/schema_no_dup.tsv` (2026-01-29) | `is_pos` (key from `locus`/`alleles`) | **No** (`pull_schema.py`/`pull_rvas.py` write `gs://missense-scoring/mutation/{name}_evaluation_table.ht`, a different object, and are not runnable: `final_linker`, `paths` undefined) | 2,840,097 rows, 1 per variant, all `to_keep=true`, no conflicts | 2.90 M |
| is_pos_epi25 | `…/hail_evaluation_tables/epi25_evaluation_filtered.tsv` | `is_pos` | **No** | 2,188,319, 1 per variant | 2.23 M |
| is_pos_asc | `…/hail_evaluation_tables/asc_evaluation_table_no_dup.tsv` | `is_pos` | **No** | 270,012, 1 per variant | 275 k |
| is_pos_fine_mapped | `gs://genetics-gym/eval-tables-final/missense_variant/fine_mapped_mis_distinct.tsv.bgz` | `is_pos_fine_mapped` | **No** | 50,996 | 52.1 k |
| is_pos_genebass | `…/missense_variant/genebass_mis_distinct.tsv.bgz` | `is_pos` | **No** (`pull_genebass.py` builds matched sets with unseeded `hl.rand_bool` and never writes) | 13,515 | 13.8 k |

---

## 5. Counts `observed_*` / `expected_*` (4 columns)

| Target cols | Stage-B input | Produced by | Highest input reached by code |
|---|---|---|---|
| observed_gnomad_new, expected_gnomad_new | `gs://grohlicek/genetics_gym_vsm_all_content/eval_obs_exp/gnomad_new_obs_exp_mis.parquet` (2026-07-22, 61,142,947 rows) | `B/preprocess/preprocess_gnomad_obs_exp.py` (+ `bootstrap_gnomad_obs_exp.sh`) | **Documented input** `gs://grohlicek/.../parquet_files/scores/gnomad.new.genetics_gym.per_variant.expected.parquet/` (Spark export of Ruchit's per-(variant, transcript, annotation) HT; no code produces it) |
| observed_gnomad_v2_ukb, expected_gnomad_v2_ukb | `…/eval_obs_exp/gnomad_v2_ukb_obs_exp_mis.parquet` (60,179,170 rows) | same | **Documented** `…/parquet_files/scores/gnomad.v2.ukb.genetics_gym.per_variant.expected.parquet/` |

Transformations:
1. `preprocess_gnomad_obs_exp.py:147-160`: read only top-level `part-*.parquet` (skips stale Spark `_temporary` files).
2. `:163-191`: `WHERE canonical AND mane_select AND annotation = 'missense_variant' AND transcript LIKE 'ENST%'`; `chrom = locus.contig`, `pos = locus.position`, `ref = alleles[1]`, `alt = alleles[2]`; rename `observed/expected → *_<cohort>`.
3. `create_variant_eval_all_table.py:330`: `TRY_CAST(… AS FLOAT)`, `max()` per variant (multi-gene duplicates have identical values), FULL JOIN, then LEFT JOIN onto linker rows.

Facts: raw `observed` is **1 or NULL (never 0)** — confirmed in raw part and target (`min = max = 1`). `expected` is variant-level (same on every transcript row). In the target, `observed` is never non-NULL where `expected` is NULL. `expected_gnomad_new` NULL in 22.1 % of rows (no canonical+MANE Ensembl missense annotation for that variant, or variant absent).

These four columns are the site-level (v1) counts of Greg's table. The manuscript's depletion benchmark and the
CHIVES training target use the sample-level cohorts instead (`observed_` / `expected_` `gnomad_new_v2` and
`gnomad_old_v2`, read by `ggym data build --gnomad-v2`): they are not in Greg's table and are built from the gnomAD
release by [`gnomad_oe/`](gnomad_oe/README.md).

---

## 6. Documented inputs (not produced by the provided code)

**Scores**
- `gs://genetics-gym-not-public/Julia/combined_vsm/{alphamissense,dbnsfp4_variant,esm1b,gmvp,phylop,sift}_only.ht` (Julia, 2026-03-30/04-01).
- Raw score files read by stage-A import scripts: `gs://genetics-gym-not-public/Trisha/whole_genome_SNVs.tsv.gz` (CADD), `gs://missense-scoring/GPN-MSA/scores.tsv.bgz`, `gs://missense-scoring/cpt_all/*.csv.gz`, `gs://missense-scoring/popEVE_ukbb_20250312/*.csv`, `gs://missense-scoring/primate_ai3d/PrimateAI-3D_scores.csv.bgz`, `gs://missense-scoring/misfit_2025/MisFit_V1.5_SNV.txt.gz`, `gs://gcp-public-data--gnomad/papers/2026-rmc/gnomad_v4.1.1_mpc.ht`, `gs://gcp-public-data--gnomad/resources/context/grch38_context_vep_annotated.v105.ht/`.
- Mapping tables: `gs://genetics-gym/linkers/CPT_uniprot_entry_to_accession.tsv`, `gs://genetics-gym/linkers/ensembl_tid_to_uniprot_11_2025/`.
- `gs://grohlicek/.../from_ruchit/gnomad_v2.1.1_mpc_liftover_GRCh38.ht/gnomad_v2.1.1_mpc_liftover_GRCh38.ht`.

**Linker**: gnomAD context VEP v105 HT, `gnomad.exomes.v4.0.coverage.ht`, `methylation.ht`, `gs://missense-scoring/mutation/gnomad.v4.0.mutation_rate.ht` (→ `everything_raw.ht`). Practical input: `linker_all.parquet` itself (concatenation step has no code).

**Evals**: `gnomad_independent_mis.tsv.bgz`, `clinvar.tsv.bgz`, `schema_no_dup.tsv`, `epi25_evaluation_filtered.tsv`, `asc_evaluation_table_no_dup.tsv`, `fine_mapped_mis_distinct.tsv.bgz`, `genebass_mis_distinct.tsv.bgz`; raw de novo files for dd/asd/chd (code exists).

**Counts**: `parquet_files/scores/gnomad.{new,v2.ukb}.genetics_gym.per_variant.expected.parquet/`.

**Recommended inputs for an exact re-implementation** (because stage-A code is not runnable and TSV rounding must be preserved): the 18 stage-B score files of §3.1, `linker_all.parquet`, the 10 label files, the 2 raw obs/exp parquets. Hail only needed if one wants to regenerate from the `.ht` level.

---

## 7. Suspected issues (evidence; nothing fixed)

| # | Issue | Evidence |
|---|---|---|
| S1 | **Transcript max mixes genes; score broadcast to all genes.** The coalesce groups by (locus, alleles) over all transcripts of all genes; the single value is attached to every gene in the linker. Gene B can receive gene A's MANE score; per-gene means are contaminated for overlapping genes. | `coalesce_each_VSM_functions.py:17-28`; chr22: 87,298 / 1,704,466 rows (5.1 %) are multi-gene variants; 0 of them differ in any score/label/count across genes. |
| S2 | **5-significant-digit truncation** of mpc, MisFit_D, MisFit_S, PAI3D, polyphen (Hail TSV export). | TSV shows `8.8102e-01` while the `values` JSON has full precision; target equals FLOAT(text) for 100 % of sampled rows; MisFit_S min = 1.0002e-4. |
| S3 | **Tier fallback when the transcript join fails.** Unmatched VSM rows (right join) have NULL flags and only enter the `any` tier, so the score becomes the max over all transcripts (including obsolete or non-missense ones). | `join_*.py` use `linker.join(vsm, how='right')`; sampled variants with only `any_max`: PAI3D 32 %, MisFit 20 %, polyphen 9 %, mpc 0 % (e.g. PAI3D uses old ENST00000335137). |
| S4 | **Inconsistent UniProt isoform handling.** CPT joined on base accession `uniprot_id` + aa → canonical-sequence scores applied to every isoform transcript where aa_ref happens to match; ESM1b uses Julia's sequence matching; popEVE uses RefSeq NP (versioned NP from filename); MisFit/PAI3D/MPC/polyphen by ENST. | `linker_cpt.ht` 267.9M rows vs `cpt.ht` 210.6M; schemas in §3.1; Trisha notes ("this rule is inconsistently followed"). |
| S5 | **popEVE/EVE/ESM_1v MANE/canonical tiers are RefSeq flags**, not Ensembl; variants missense only in RefSeq are dropped at the linker join. | `linker_popeve.ht` schema (NM, NP, mane_ENST); 977/1.04M sampled popEVE variants absent from target. |
| S6 | **mpc_liftover bypasses the hierarchy** (one row per variant, presumably max over GRCh37 transcripts), unlike mpc v4; handling of `ref_allele_mismatch` unknown; code unpushed. | HT 67,996,604 rows → variant parquet 67,902,079; 253,987 NULL scores. |
| S7 | **Labels collapsed per variant with bool_or** and broadcast to all genes (ClinVar label of gene A applied to gene B). | 110 ClinVar variants with conflicting labels across genes. |
| S8 | **DD/ASD `distinct()` keeps an arbitrary label** for variants seen as both case and control; CHD not missense-filtered. | `pull_denovos.py:88-90`; 16 (DD) and 54 (ASD) such variants in the non-distinct files. |
| S9 | **Stage-A code ≠ artifacts.** KeyErrors (`FORMATTED_VSM_HT_PATHS['AM_ISOFORMS_PATH']`, `MISSENSE_SCORE_RESOURCE_PATHS['CPT_UNIPROT…']`, `['PAI3D']`), `resources/files.py` missing (only a .pyc), `write_raw_and_collected_counts` commented out but imported, `ht.ranscript_consequences` typo, `join_cpt.py` keys on `uniprot_id` from a linker that lacks it, `JULIA_SCORE_FIELDS_ALL['GMVP']` asks for `mvp_score` absent from `gmvp_only.ht`; `AM_AM_score`/`esm1b_esm1b` names come from the commented per-column loop, while the active loop writes `alphamissense`/`esm1b` (both exist); PAI3D/misfit/mpc/polyphen were coalesced by a version producing a `values` array. | file:lines in §3; GCS listings. |
| S10 | **observed = NULL, not 0.** Downstream must treat NULL observed with non-NULL expected as 0. **expected NULL for 22 %** because of the `canonical AND mane_select` filter (variant-level `expected` exists on other transcript rows). | raw part: 5,201 NULL / 58 ones; `preprocess_gnomad_obs_exp.py:186-190`. |
| S11 | **Manifest drift.** `msa_pairformer_variant.parquet` is in the pushed manifest and not excluded in `config.json:62`, yet absent from the target; mpc_liftover added without pushed code; `create_ensg_eval_all_table` disabled (`config.json:73-79`) though gene evals are joined (stale file). | target schema (192 cols). |
| S12 | **float32 storage** of scores and means (and labels from non-reproducible sampling in genebass: unseeded `rand_bool`). | `variant_dtypes.py:128-130`; `pull_genebass.py:14-17`. |
| S13 | Coverage restrictions inherited from `everything_raw.ht`: no chrY, SNVs only, requires mutation rate and coding worst consequence. | `1_extract_base_from_context.py:58,66,49,88`. |

Not an issue (checked): no double negation; chrom formats consistent; no duplicate (variant, gene) rows; LEFT joins onto unique-keyed eval tables do not fan out; no NaN in scores (chr22).

---

## 8. Simplification opportunities

1. **Start from `linker_all`** and LEFT JOIN each source on (chrom,pos,ref,alt); skip the 18-way FULL JOIN + INNER JOIN (same result here; assert row count).
2. **Drop the max-dedup** for scores (sources are already unique per key; just drop NULL-key rows). Keep `max`/`bool_or` only where duplicates exist (ClinVar, obs/exp multi-gene rows).
3. **Read Julia `*_only.ht` once** (Hail export of `locus, alleles, enst, mane_select, canonical, score`) and do the 3-tier coalesce in DuckDB/polars, if regenerating rather than reusing stage-A parquet.
4. For the 5 TSV-derived scores, reproduce exactly by rounding to 5 significant digits (`float(f"{x:.4e}")`) before the FLOAT cast, or read the stage-A `.tsv.bgz` columns as text.
5. **Per-gene means**: one `GROUP BY ensg` pass computing all 18 `avg()` at once (instead of 18 passes × 7 stats), then `CAST AS FLOAT`, join back.
6. **obs/exp**: read the raw per-variant-expected parquets directly with the 4-condition filter and `max()` per variant (the preprocessed `eval_obs_exp` files are a pure projection of them).
7. **Labels**: read the 10 eval files directly with the same boolean normalisation; no need for the other 20 eval fields.
8. Skip median/max/p90/p95/zscore/modified_zscore, percentile, pairwise and filter steps (not part of the 55 columns).

---

## 9. Open questions

**Greg**
1. Exact manifest/config of the 2026-09-11 build (msa_pairformer absent; position of mpc_liftover)? Please push the mpc_liftover change.
2. How was `gnomad_v2_mpc_liftover_GRCh38_variant.parquet` made from the HT (filter on `ref_allele_mismatch`? `max` over transcripts? why 94,525 fewer rows)? Should it follow the MANE/canonical rule like `mpc`?
3. Who concatenated the slim per-chromosome linker files into `linker_missense_only_snp.parquet` / `linker_all.parquet`, with any extra filter?
4. Is broadcasting variant-level scores/labels to every gene of a multi-gene variant intended for per-gene analyses?
5. Which `ensg_evals_all.parquet` was used (step disabled)?

**Trisha (and Julia)**
6. Which code version produced `coalesced_snp_{PAI3D,misfit,mpc,polyphen}` (with `values`)? Can they be re-exported as parquet at full precision?
7. `AM_AM_score`/`esm1b_esm1b` (04-14) vs `alphamissense`/`esm1b` (04-16): which is canonical, and are they identical?
8. Provenance of Julia's `combined_vsm/*_only.ht`: AM source file (canonical vs isoforms), ESM1b sequence matching, dbNSFP version (M-CAP), gMVP release, phyloP track (100-way? 470-way?), SIFT source.
9. Is the `any` fallback acceptable when transcript IDs don't match (PAI3D 32 %)? Should unmatched rows be excluded (inner join)?
10. CPT on base UniProt accession for all isoforms, and popEVE via versioned RefSeq NP: intended?
11. Provenance of `gnomad_independent_mis`, `clinvar.tsv.bgz`, `fine_mapped_mis_distinct`, `genebass_mis_distinct` (random negatives, seed?) and the `hail_evaluation_tables` (schema/epi25/asc).
12. DD/ASD variants seen as both case and control: which label should win?

**Ruchit**
13. Which HTs produced `gnomad.{new,v2.ukb}.genetics_gym.per_variant.expected.parquet` (is `new` = v4.1.1?), and is `observed = NULL` always "not observed"? Is the canonical+MANE filter the intended way to collapse transcripts?
