# Issues found in the original pipelines

Reproduced as is in the rebuilt table (nothing is fixed); each entry says what to change. Evidence and file:line
references are in [PROVENANCE.md](PROVENANCE.md) §7.

## Scientific

| # | Issue | Columns | What to change |
|---|---|---|---|
| 1 | Scores are coalesced per variant over the transcripts of all genes (MANE > canonical > any), then broadcast to every gene of the variant: gene B can carry gene A's score, and per-gene means of overlapping genes are mixed. 5.1 % of rows are multi-gene variants. | 17 scores, 18 means | coalesce per (variant, gene): MANE / canonical / any among the gene's own transcripts |
| 2 | When the score's transcript is not found in the linker, the value falls back to the max over all transcripts (PAI3D 32 %, MisFit 20 %, polyphen 9 % of sampled variants). | PAI3D, MisFit_D, MisFit_S, polyphen | drop or flag rows whose transcript is not matched, instead of the `any` fallback |
| 3 | UniProt isoforms handled differently per score: CPT joined on the base accession (canonical-sequence scores applied to every isoform where the reference residue matches), ESM-1b on Julia's sequence match, popEVE / EVE / ESM-1v on RefSeq NP with RefSeq MANE / canonical flags. | cpt, popEVE, EVE, ESM_1v | one isoform rule for all protein-indexed scores (sequence match, as for ESM-1b) |
| 4 | MPC v2 (`mpc_liftover`): 68,580 variants appear several times in the liftover table (several GRCh37 transcripts or positions), 68,539 with different values; the max is kept, without the MANE / canonical rule used for MPC v4. 1,412 rows flagged `ref_allele_mismatch` are kept. | mpc_liftover, mpc_liftover_mean | apply the transcript hierarchy; drop `ref_allele_mismatch` rows |
| 5 | Labels reduced per variant with `bool_or` and broadcast to every gene: 110 ClinVar variants are pathogenic for one gene and benign for another and become pathogenic for both. | is_pos_clinvar | keep labels per (variant, gene) when the source is gene-specific |
| 6 | De novo sets: a variant seen in both a case and a control keeps an arbitrary label (Hail `distinct()`): 16 DD and 54 ASD variants. The CHD set is not filtered to missense. | is_pos_dd, is_pos_asd, is_pos_chd | decide a rule (drop, or case wins); filter CHD to missense |
| 7 | gnomAD counts: `observed` is 1 or NULL, never 0; `expected` is NULL for 22 % of rows because only the canonical + MANE Ensembl transcript row is kept, although the variant-level expected exists on other transcript rows. | observed_*, expected_* | read NULL observed with a defined expected as 0; take expected from any transcript row of the variant |

## Technical

| # | Issue | Columns | What to change |
|---|---|---|---|
| 8 | Five scores went through a Hail TSV export and were truncated to 5 significant digits. | mpc, MisFit_D, MisFit_S, PAI3D, polyphen | export as parquet at full precision |
| 9 | The committed stage-A code (Hail) does not run as is (missing `resources/files.py`, KeyErrors, a typo, keys absent from the linker); the files on GCS were produced by other versions. | all stage-A scores | commit the code that produced the files, or regenerate them with this pipeline |
| 10 | Manifest drift: `msa_pairformer` is in the pushed manifest but absent from the table; the `mpc_liftover` source was added without pushing the code. | — | push the September configuration |
| 11 | The variant -> gene linker was assembled by hand (concatenation of per-chromosome files, no code); no chrY. | rows | script the concatenation |
| 12 | Genebass negatives drawn with an unseeded `hl.rand_bool`: not reproducible. | is_pos_genebass | seed the draw |
| 13 | Scores and means stored as float32. | scores, means | keep float32 (enough for ranks) or document it |

## Questions for Greg, Trisha, Julia and Ruchit

1. Greg: confirm `mpc_liftover` was added from Ruchit's liftover table with the max-per-variant dedup (reproduced exactly here), and push the September configuration.
2. Greg: who concatenated the per-chromosome linker files into `linker_all.parquet`, with any extra filter?
3. Greg: is broadcasting variant-level scores and labels to every gene intended?
4. Trisha: which code version produced the `coalesced_snp_{PAI3D,misfit,mpc,polyphen}` TSVs? Can they be re-exported as parquet at full precision?
5. Trisha / Julia: provenance of Julia's `combined_vsm/*_only.ht` (AlphaMissense file, ESM-1b sequence matching, dbNSFP version for M-CAP, gMVP release, phyloP track, SIFT source); which of the April 14 / April 16 AM and ESM-1b tables is canonical.
6. Trisha: is the `any` fallback intended when transcripts do not match? Are CPT on the base UniProt accession and popEVE on RefSeq NP intended?
7. Trisha: provenance of `gnomad_independent_mis`, `clinvar.tsv.bgz`, `fine_mapped_mis_distinct`, `genebass_mis_distinct` and the SCHEMA / Epi25 / ASC tables.
8. Ruchit: which gnomAD release is `new`? Is `observed = NULL` always "not observed"? Is the canonical + MANE filter the intended way to collapse transcripts?
