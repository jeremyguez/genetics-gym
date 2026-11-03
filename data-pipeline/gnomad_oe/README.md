# gnomad_oe: gnomAD new / old cohort observed and expected missense counts

Builds the per-variant observed (O) and expected (E) rare missense counts of the two gnomAD v4 cohorts used by
GeneticsGym:

- **new cohort** (`gnomad_new_v2`): the 230,747 gnomAD v4 exomes of individuals in neither gnomAD v2 nor UK
  Biobank. Its O / E counts are the gnomAD depletion benchmark of the manuscript.
- **old cohort** (`gnomad_old_v2`): the 500,200 other v4 exomes (gnomAD v2 or UK Biobank). Training target of
  `ggym chives train`.

Outputs, under `$GNOMAD_OE_WORK/results/`:

| File | Content |
|---|---|
| `gnomad_v2_targets_by_variant.parquet` | chrom, pos, ref, alt, ensg, `observed_` / `expected_` `gnomad_new_v2` and `gnomad_old_v2` (the `--gnomad-v2` input of `ggym data build`) |
| `gnomad_new_observed_expected_missense.parquet` | the new cohort only, as `observed` / `expected` (69,983,982 rows, 69,435,606 variants with an expected count, 6,969,516 observed) |
| `models_gw_{new_v2s,old_v2}.tsv` | refitted plateau and coverage models |
| `mis_tx_gw_{new_v2s,old_v2}.tsv` | per-transcript possible / observed / expected |

A null `expected` means the variant is outside the cohort's possible set: drop it, do not count it as unobserved.

## Method

1. **Cohort counts.** Allele counts are additive over individuals, so the new cohort's counts are obtained by
   subtraction: AC_new = max(0, AC_nonUKB − round(AC_v2 × 83,645 / 125,748)), where AC_nonUKB is the v4.1 exome
   `non_ukb` adj count, AC_v2 the gnomAD v2.1.1 exome count (GRCh38 liftover) and 83,645 / 125,748 the fraction
   of the v2 exomes included in the non-UKB subset. AN_new = AN_nonUKB × 230,747 / 314,392 (no per-site AN exists
   for v2); coverage (AN%) comes from the non-UKB all-sites AN. The old cohort is the complement:
   AC_old = AC_v4 − AC_new, AN_old = AN_v4 − AN_nonUKB × 230,747 / 314,392 (`prep_nonukb_inputs.py`, folders
   `new_v2s` and `old_v2`).
2. **Sites.** MANE Select missense and synonymous SNVs of the gnomAD VEP 105 context, with exome AN% > 19; PASS
   variants with AF > 0.001 are removed from the possible sites (`model_polars.py`).
3. **Observed.** AC > 0, PASS and AF ≤ 0.001 in the cohort.
4. **Expected.** gnomAD v4.1.1 mutation rates (trinucleotide context × substitution × methylation level) through
   the gnomad-constraint models, refitted on each cohort's MANE Select synonymous sites (`model_gnomad.py`):
   - plateau: linear regression of the proportion observed on μ over (context, ref, alt, methylation level)
     groups of sites with AN% ≥ 90, per CpG status and region (autosomes + PAR, chrX non-PAR);
   - coverage correction: linear regression of O / (scale × Σμ) on AN% between 20 and 89, applied below AN% 90;
   - E = plateau(μ) × coverage correction. chrY is left out of the exported tables.

The other `prep_nonukb_inputs.py` folders are checks: `non_ukb` (gnomAD's own non-UKB subset), `new_v2`
(subtracting the full AC_v2) and the `_gnomadrule` variants (gnomAD's possible-site rule for subsets).

**Validation** (step 2 of `run.sh`): with the release models, `model_polars.py` reproduces the per-transcript
possible / observed / expected counts of the gnomAD v4.1.1 constraint release; refitted on the non-UKB subset,
`model_gnomad.py` is compared with gnomAD's own non-UKB constraint run (`validate_nonukb.py`).

## Run

On a GCP VM in a US region (the gnomAD public bucket is US multi-region), ~96 vCPUs and 500 GB of disk, created with
`vm_setup.sh` as startup script (Hail 0.2.139 on Java 11, gnomad_methods, polars):

```bash
GNOMAD_OE_WORK=/data ./run.sh
```

| Step | Script | Reads |
|---|---|---|
| mutation rates, release metrics | `run.sh` | `gs://gcp-public-data--gnomad/release/4.1.1/constraint/` |
| MANE sites (autosomes) | `convert_everything.py` | `gs://missense-scoring/mutation/everything_with_uniprot.tsv.bgz` |
| v4.1.1 exome AC / AF / AN | `extract_inputs.py` | gnomAD v4.1.1 exome sites and all-sites AN |
| MANE sites (chrX, chrY) | `extract_sex_chroms.py`, `build_sex_chroms.py` | gnomAD VEP 105 context, methylation |
| non-UKB and v2 counts | `extract_nonukb_v2.py` | v4.1 exome sites (`non_ukb`), v2.1.1 exome liftover, gnomAD non-UKB models |
| MANE transcript → gene, gnomAD non-UKB counts | `extract_constraint_tables.py` | `gs://gnomad/v4.1.1/constraint/apply_models/` |
| cohort folders | `prep_nonukb_inputs.py` | the above |
| models and expected counts | `model_gnomad.py` (site rules in `model_polars.py`) | cohort folders |
| per-variant tables | `export_v2_targets.py`, `export_gnomad_new_oe.py` | model outputs |

`model_params_v4.1.1.json` holds the release parameters (`max_af`, coverage cutoffs, sample counts, plateau and
coverage models) read from the globals of `gnomad.v4.1.1.constraint_metrics.ht`.

Access: `gs://gnomad/` (non-UKB models and constraint tables) needs gnomAD team access and
`gs://missense-scoring/` lab access; everything else is public.
