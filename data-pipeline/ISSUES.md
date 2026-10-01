# Issues found in the original pipelines

Reproduced as is in the rebuilt table (nothing is fixed); each entry says what to change. Evidence and file:line
references are in [PROVENANCE.md](PROVENANCE.md) §7. The numbering is the one of the report
"GeneticsGym analysis table: errors found during the rebuild" (Google Doc).

Transcript modes (README.md, "Transcript modes"): `original` reproduces every issue; `mane` and `all` fix issues 1 and
2; `all` also fixes the transcript part of issue 3. The other issues are open in every mode. Each fix is marked
**[mane / all]** below.

## Major issues

| # | Issue | Columns | What to change |
|---|---|---|---|
| 1 | Scores are coalesced per variant over the transcripts of all genes (MANE > canonical > any), then broadcast to every gene of the variant: gene B can carry gene A's score, and per-gene means of overlapping genes are mixed. 5.1 % of rows are multi-gene variants. | 17 scores, 18 means | coalesce per (variant, gene): MANE / canonical / any among the gene's own transcripts. **[mane / all]** fixed: values and means per (variant, gene) from the gene's own transcripts |
| 2 | When the score's transcript is not a missense ENST transcript of the variant in VEP 105, the row has no MANE / canonical flag and only enters the `any` tier (the max over all transcripts). Exact counts (level 2): unmatched score rows PAI3D 861,114, MisFit 136,108, polyphen 1,390,777, mpc 53,236; linker variants whose value comes only from unmatched rows: PAI3D 571,698 (e.g. retired ENST00000335137), MisFit 4,734, polyphen 18, mpc 0; polyphen variants whose `any` max is changed by unmatched rows: 4,545. | PAI3D, MisFit_D, MisFit_S, polyphen | drop or flag rows whose transcript is not matched, instead of the `any` fallback. **[mane / all]** fixed: unmatched rows are dropped |
| 3 | gnomAD counts: `observed` is 1 or NULL, never 0; `expected` is NULL for 22 % of rows because only the canonical + MANE Ensembl transcript row is kept, although the variant-level expected exists on other transcript rows. | observed_*, expected_* | read NULL observed with a defined expected as 0; take expected from any transcript row of the variant. **[all]** partly fixed: MANE > canonical > any missense row of the gene fills `expected` on only 667,526 more rows (0.84 %); the other 16,951,361 NULL rows (21.2 %) are variants absent from Ruchit's table, so most of the 22 % is not caused by the filter. NULL `observed` is still not 0 |

## Other scientific issues

| # | Issue | Columns | What to change |
|---|---|---|---|
| 4 | UniProt isoforms handled differently per score: CPT joined on the base accession (canonical-sequence scores applied to every isoform where the reference residue matches), ESM-1b on Julia's sequence match, popEVE / EVE / ESM-1v on RefSeq NP with RefSeq MANE / canonical flags. | cpt, popEVE, EVE, ESM_1v | one isoform rule for all protein-indexed scores (sequence match, as for ESM-1b) |
| 5 | popEVE / EVE / ESM-1v are joined on the versioned RefSeq protein id taken from the file name (`NP_000005.3`): 50 of the 18,313 popEVE proteins have an NP id (version) that VEP 105 does not report for any missense transcript, so all their predictions are lost. | popEVE, EVE, ESM_1v | join on the unversioned NP id after checking the sequence, or map through UniProt |
| 6 | MPC v2 (`mpc_liftover`): 68,580 variants appear several times in the liftover table (several GRCh37 transcripts or positions), 68,539 with different values; the max is kept, without the MANE / canonical rule used for MPC v4. 1,412 rows flagged `ref_allele_mismatch` are kept. | mpc_liftover, mpc_liftover_mean | apply the transcript hierarchy; drop `ref_allele_mismatch` rows. In mane / all the hierarchy is applied per gene (GRCh37 transcript mapped to the GRCh38 ENST); the 1,412 `ref_allele_mismatch` rows are not filtered but none maps to an ENST at its variant, so they drop out with the 5.0 M unmapped rows |
| 7 | Labels reduced per variant with `bool_or` and broadcast to every gene: 110 ClinVar variants are pathogenic for one gene and benign for another and become pathogenic for both. | is_pos_clinvar | keep labels per (variant, gene) when the source is gene-specific |
| 8 | De novo sets: a variant seen in both a case and a control keeps an arbitrary label (Hail `distinct()`): 16 DD and 54 ASD variants. The CHD set is not filtered to missense. | is_pos_dd, is_pos_asd, is_pos_chd | decide a rule (drop, or case wins); filter CHD to missense |

## Technical issues

| # | Issue | Columns | What to change |
|---|---|---|---|
| 9 | Five scores went through a Hail TSV export and were truncated to 5 significant digits. The text is Java `String.format("%.4e")`, which rounds the shortest decimal form half-up (0.881025 -> `8.8103e-01`, where C / Python give `8.8102e-01`); reproduced exactly in level 2. | mpc, MisFit_D, MisFit_S, PAI3D, polyphen | export as parquet at full precision |
| 10 | The committed stage-A code (Hail) does not run as is (missing `resources/files.py`, KeyErrors, a typo, keys absent from the linker); the files on GCS were produced by other versions. Level 2 shows what was actually run: `join_cpt.py` joined the ENST + UniProt linker (`linker_missense_enst_transcript_aa_uniprot`, the committed one has no `uniprot_id`); the PAI3D / MisFit / mpc / polyphen TSVs, made by an older coalesce with a `values` column, have exactly the values of the committed `coalesce_VSM`. | all stage-A scores | commit the code that produced the files, or regenerate them with this pipeline |
| 11 | Manifest drift: `msa_pairformer` is in the pushed manifest but absent from the table; the `mpc_liftover` source was added without pushing the code. | — | push the September configuration |
| 12 | The variant -> gene linker was assembled by hand (concatenation of per-chromosome files, no code); no chrY. | rows | script the concatenation |
| 13 | Genebass negatives drawn with an unseeded `hl.rand_bool`: not reproducible. | is_pos_genebass | seed the draw |
| 14 | Scores and means stored as float32. | scores, means | keep float32 (enough for ranks) or document it |
| 15 | PolyPhen is imported from the whole gnomAD context HT (`import_polyphen.py`), the other scores through the `everything_raw.ht` linkers: the stage-A polyphen table has 178,196 variants outside the linker (154,062 chrY, 24,131 chrM, 3 others). They are dropped at the linker join, so the analysis table is not affected. | polyphen | import from `everything_raw.ht`, like the linkers |
| 16 | `gs://genetics-gym/linkers/ensembl_tid_to_uniprot_11_2025/` also holds a nested copy of itself and Jupyter checkpoints (114 objects for 23 files): a folder-level read would duplicate the ENST -> UniProt mapping. The code reads the 23 files by name, so the stage-A linker is not affected. | cpt | keep only the 23 files |

## Questions for Greg, Trisha, Julia and Ruchit

1. Greg: confirm `mpc_liftover` was added from Ruchit's liftover table with the max-per-variant dedup (reproduced exactly here), and push the September configuration.
2. Greg: who concatenated the per-chromosome linker files into `linker_all.parquet`, with any extra filter?
3. Greg: is broadcasting variant-level scores and labels to every gene intended?
4. Trisha: which code version produced the `coalesced_snp_{PAI3D,misfit,mpc,polyphen}` TSVs? Can they be re-exported as parquet at full precision?
5. Trisha / Julia: provenance of Julia's `combined_vsm/*_only.ht` (AlphaMissense file, ESM-1b sequence matching, dbNSFP version for M-CAP, gMVP release, phyloP track, SIFT source); which of the April 14 / April 16 AM and ESM-1b tables is canonical.
6. Trisha: is the `any` fallback intended when transcripts do not match? Are CPT on the base UniProt accession and popEVE on RefSeq NP intended?
7. Trisha: provenance of `gnomad_independent_mis`, `clinvar.tsv.bgz`, `fine_mapped_mis_distinct`, `genebass_mis_distinct` and the SCHEMA / Epi25 / ASC tables.
8. Ruchit: which gnomAD release is `new`? Is `observed = NULL` always "not observed"? Is the canonical + MANE filter the intended way to collapse transcripts?
