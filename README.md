# GeneticsGym

Benchmark, compare, decompose and explain **missense variant effect predictors** (VEPs) on human genetic data.

GeneticsGym ships the benchmarks of the GeneticsGym manuscript (de novo, case-control, clinical, association and
population-depletion datasets) together with the scores of 18 published predictors. You bring a file with your
method's scores; the tool tells you how it compares, where its signal comes from (gene ranking vs variant ranking)
and which residue properties it tracks.

```bash
ggym bench my_scores.parquet                       # how good is my method? (vs 4 strong comparators)
ggym compare my_scores.parquet all -d dd           # does it beat each published method, with tests?
ggym decompose my_scores.parquet -d dd             # is the signal between genes or within genes?
ggym explain my_scores.parquet                     # which residue features does it track? (full bundle)
ggym report my_scores.parquet                      # all of the above in one HTML page
```

Everything is also available from Python (`import geneticsgym as gg`).

---

## Contents

1. [Installation](#1-installation)
2. [Data bundles](#2-data-bundles)
3. [Your method: input format](#3-your-method-input-format)
4. [Commands](#4-commands)
5. [Metrics, merges and statistical tests](#5-metrics-merges-and-statistical-tests)
6. [Your own benchmark and your own statistic](#6-your-own-benchmark-and-your-own-statistic)
7. [CPU and memory](#7-cpu-and-memory)
8. [Outputs](#8-outputs)
9. [Python API](#9-python-api)
10. [Reproducing the manuscript](#10-reproducing-the-manuscript) (the figures: [`Paper/`](Paper/README.md))
11. [Worked example: an ad-hoc method](#11-worked-example-an-ad-hoc-method)
12. [Configuration reference](#12-configuration-reference)
13. [Troubleshooting](#13-troubleshooting)
14. [Development](#14-development)

---

## 1. Installation

Python ≥ 3.10. No R, Spark or Hail needed.

```bash
git clone https://github.com/jeremyguez/genetics-gym.git && cd genetics-gym
python -m venv .venv && source .venv/bin/activate
pip install -e ".[all]"          # core + scikit-learn (CHIVES, Shapley) + numba
# pip install -e .               # minimal: bench / compare / decompose / explain
```

| Extra | Adds | Needed for |
|---|---|---|
| (none) | polars, numpy, scipy, pyarrow, pyyaml, matplotlib | everything except model fitting |
| `chives` | scikit-learn, threadpoolctl | `ggym chives train`, `ggym explain --shapley` |
| `fast` | numba | faster bootstrap kernels |
| `all` | all of the above | |
| `dev` | pytest, ruff | running the tests |

Check the installation and your machine:

```bash
ggym config show        # data folder, cache, CPUs, RAM, budget of this run
ggym data info          # installed bundles
```

## 2. Data bundles

Data are versioned separately from the code (current data version: `2026.12.2`).

| Bundle | Size (open + internal) | Content | Needed for |
|---|---|---|---|
| `core` | 0.6 + 0.2 GB | labelled variants of the 10 labelled benchmarks, the published scores on them, their genome-wide cutoffs, per-gene means and within-gene percentiles, gene constraint (LOEUF, s_het), ProteinGym | `bench`, `compare`, `decompose` on labelled benchmarks |
| `full` | 3.5 + 1.6 GB | every possible missense (variant, gene) row of the genome (~80 M) with the scores, gnomAD observed / expected counts (current and manuscript v2.2 definitions) and residue / site features | gnomAD depletion benchmark, `explain`, `chives train`, gene statistics of user methods without an `ensg` column |

Each bundle comes in two parts:

- **open** (Zenodo, [doi:10.5281/zenodo.25025010](https://doi.org/10.5281/zenodo.25025010), CC BY 4.0): 14 of the
  18 predictors, 43 of the 49 residue features, the observed counts and the mutation rates. `ggym data download`
  installs it.
- **internal**: CADD, M-CAP, PrimateAI-3D, REVEL, FoldX ΔΔG and the five PhosphoSitePlus modification sites
  (acetylation, methylation, phosphorylation, SUMOylation, ubiquitination), whose licenses do not allow open
  redistribution, and the expected counts, which will be released with a later version of gnomAD. It sits in
  a bucket readable by Broad Institute accounts (`gcloud auth login` with your `@broadinstitute.org` account) and
  `--internal` adds it to the installed bundles. PrimateAI-3D is under an Illumina academic license held by
  Konrad Karczewski: the first `--internal` download asks whether you contacted him (konradk@broadinstitute.org)
  about its reuse, and leaves PrimateAI-3D out until you did.

```bash
ggym data download                          # core, open part
ggym data download --bundle all             # core + full
ggym data download --bundle all --internal  # + restricted scores and features, expected counts (Broad accounts)
ggym data download --url /path/or/url       # from a mirror or a local folder with the archives
```

Without the internal part every analysis runs on the methods and features installed: `all` means the 14 open
methods, the CHIVES feature preset drops FoldX, and the manuscript figures leave CADD, M-CAP, PrimateAI-3D, REVEL (and
FoldX) out with a caption saying so. The analyses that read the expected counts (the `gnomad` and de novo O/E
benchmarks, `explain`, `chives train`) need the internal part until these counts are released; `bench` skips these
benchmarks with a note when other benchmarks are requested. `ggym data info` tells which part is installed. The
sources and licenses of every value are in [`src/geneticsgym/data/LICENSES.md`](src/geneticsgym/data/LICENSES.md).

Bundles go to `~/.cache/geneticsgym/data/<version>/` by default. Change it with `GGYM_DATA=/big/disk/ggym`, `--data`
on any command, or `ggym config set data_dir /big/disk/ggym`. Downloads are checked against their SHA-256.

### Built-in benchmarks

| Name | Kind | Description |
|---|---|---|
| `dd` | binary | de novo missense in developmental disorders (cases) vs controls |
| `chd` | binary | de novo missense in congenital heart disease vs controls |
| `asd` | binary | de novo missense in autism vs controls |
| `schema` | binary | rare missense in schizophrenia cases vs controls |
| `epi25` | binary | rare missense in epilepsy cases vs controls |
| `schema_unseen`, `epi25_unseen` | binary | `schema` / `epi25` restricted to variants not observed in the gnomAD old cohort (gnomAD v2 exomes + UK Biobank), whose individuals overlap the controls more than the cases |
| `asc` | binary | rare missense in autism cases vs controls (ASC) |
| `clinvar` | binary | ClinVar pathogenic / likely pathogenic vs benign / likely benign |
| `clinvar_balanced` | binary | ClinVar downsampled per gene to equal pathogenic and benign counts |
| `genebass` | binary | UK Biobank associated missense (Genebass) vs tested non-associated |
| `fine_mapped` | binary | fine-mapped causal GWAS missense vs non-causal |
| `gnomad` | counts | gnomAD v4 newly observed rare missense, observed vs expected (full bundle) |

`-d core` (the default of `bench`) selects the nine labelled sets (all of the above except the `_unseen` sets,
`clinvar_balanced` and `gnomad`). On bundles built before the `_unseen` sets, they are derived from the full
bundle. `ggym datasets` lists them with their sizes.

### Built-in methods

AlphaMissense (`AM`), popEVE, MPC (`mpc`), MisFit-S / MisFit-D, gMVP, M-CAP, PrimateAI-3D (`PAI3D`), CPT, ESM-1b,
ESM-1v, EVE, GPN-MSA, CADD, PolyPhen-2, SIFT, phyloP and REVEL (CADD, M-CAP, PrimateAI-3D and REVEL come with the
internal part).
`ggym methods list` shows the installed ones and their training flags.
All bundled scores are oriented so that **higher = more deleterious**.

## 3. Your method: input format

A **Parquet, TSV or CSV** file (optionally `.gz`), GRCh38, one row per variant or per (variant, gene):

| Column | Required | Notes |
|---|---|---|
| `chrom`, `pos`, `ref`, `alt` | yes (or `variant`) | `chr` prefix optional; common aliases accepted (`chr`, `position`, `reference`, `alt_allele`, ...) |
| `variant` | alternative to the four keys | `1-12345-A-G`, `chr1:12345:A:G`, `1_12345_A/G` |
| `ensg` | recommended | Ensembl gene id (version suffix dropped); enables gene-level statistics without the full bundle |
| score | yes | the column named `score`, the only numeric column, or the one you name with `file:column` |

Lines starting with `##` at the top of text files are ignored. Only SNVs are used.

Ways to pass a method on the command line (every command accepts them, mixed with built-in names):

```bash
ggym bench my_scores.parquet                   # column `score` (or the only numeric column)
ggym bench my_scores.tsv.gz:raw_score          # a named column; the method is called `raw_score`
ggym bench MyVEP=my_scores.parquet:raw_score   # a named column with a custom method name
ggym bench my_scores.parquet --direction lower # lower = more deleterious (e.g. SIFT-like)
ggym bench my_scores.parquet --trained-on clinvar,gnomad   # leakage notes (see below)
```

**First use.** The file is read in batches (only the key, gene and score columns), aligned to the bundle once and
cached in `~/.cache/geneticsgym/cache/` (keyed on path, size, modification time, column and direction), so later
commands on the same file start instantly and an edited file is re-aligned.
Duplicates of the same (variant, gene) keep the maximum score. Coverage of each benchmark and of the universe is
reported; a partial method (e.g. one chromosome) works, but its genome-wide cutoffs then come from what it scores.

**Register a method** to refer to it by name:

```bash
ggym methods add MyVEP /data/my_scores.parquet --column raw_score --trained-on clinvar
ggym bench MyVEP
ggym methods check /data/my_scores.parquet     # coverage, duplicates, cutoffs, without running a benchmark
ggym methods remove MyVEP
```

**Leakage notes.** `--trained-on` (or `methods add --trained-on`) declares what the method was trained or tuned on.
Results tables then carry a `leakage` column and a `leakage.tsv`:

| Declared | Note on |
|---|---|
| `gnomad`, `ukb`, `af` | population depletion benchmark |
| `clinvar` | ClinVar benchmarks |
| `hgmd`, `humsavar`, `clinical` | clinical benchmarks |
| `ddd` | DDD |

## 4. Commands

Common options of every analysis command:

| Option | Meaning |
|---|---|
| `-o, --out DIR` | output folder (default `ggym_out/<command>-<time>/`) |
| `--no-figures` | tables only |
| `--formats png,pdf,svg` | figure formats (default `png,pdf`) |
| `-t, --threads N` | CPU threads (see [§ 7](#7-cpu-and-memory)) |
| `--max-memory 12G` | memory budget (see [§ 7](#7-cpu-and-memory)) |
| `--data DIR` | data folder |
| `-q, --quiet` | no progress messages |

Methods can be given as files, registered names or built-in names (`AM`, `AlphaMissense`, ...). `all` means the 18
published methods, `default` the default comparators (AM, popEVE, MPC, MisFit-S; change with
`ggym config set default_vs AM,cadd`), `-X` removes a method (`all,-sift`).

### 4.1 `ggym bench` — how does my method do?

Each method is evaluated on every variant it scores (outer merge) with the default metrics of each benchmark kind:
enrichment at the genome-wide top 5%, AUROC and AUPRC for binary benchmarks; genome-wide and within-gene depletion
for `gnomad`; Spearman for continuous benchmarks.

```bash
ggym bench my_scores.parquet                               # core benchmarks, vs default comparators
ggym bench my_scores.parquet -d dd,clinvar_balanced,gnomad --vs all
ggym bench my_scores.parquet -m enrichment@0.99,pauc@0.05 --merge inner
ggym bench --vs all -d core                                # the published methods only
```

| Option | Default | |
|---|---|---|
| `-d, --datasets` | `core` | comma-separated names, `core`, or benchmark files ([§ 6](#6-your-own-benchmark-and-your-own-statistic)) |
| `-m, --metrics` | by kind | see [§ 5](#5-metrics-merges-and-statistical-tests) |
| `--vs` | `default` | comparators: `default`, `all`, `none` or names |
| `--merge` | `outer` | `outer` (each method on its own variants) or `inner` (variants scored by all methods) |
| `--per-variant` | `none` | `max`: count each variant once ([§ 5](#variants-mapped-to-several-genes---per-variant)) |
| `--boot` | 200 | bootstrap replicates for AUPRC / pAUC confidence intervals |

Figures: one bar panel per benchmark and metric (95% CI, your methods highlighted), "% of best" heatmaps, and for
`gnomad` the within-gene vs genome-wide depletion scatter.

### 4.2 `ggym compare` — does it beat the others?

Head-to-head (default): every pair of methods is compared on the variants **both** score, with a one-sided paired
test in each direction; methods are ranked by Copeland score (significant wins minus losses).

```bash
ggym compare my_scores.parquet all -d dd                        # vs the 18 published methods
ggym compare my_scores.parquet AM popEVE -d dd,clinvar_balanced -m enrichment@0.95,auroc
ggym compare all -d gnomad -m depletion@0.95                    # full bundle
ggym compare my_scores.parquet all --merge inner -m auroc       # rank by value on a common set
```

| Option | Default | |
|---|---|---|
| `-d` | `dd` | benchmarks |
| `-m` | `enrichment@0.95` | metrics |
| `--merge` | `h2h` | `h2h` (pairwise), `outer`, `inner` (rank by value, no tests) |
| `--alpha` | 0.05 | significance level for a win |
| `--boot` | 200 | replicates of the paired bootstrap |
| `--per-variant` | `none` | `max`: count each variant once ([§ 5](#variants-mapped-to-several-genes---per-variant)) |

Outputs: `pairs.tsv` (each pair, both values, p-values, winner), `ranking.tsv` (rank, wins, losses, ties) and a win
matrix figure per benchmark and metric.

### 4.3 `ggym decompose` — gene ranking or variant ranking?

At the genome-wide top-q operating point, each method's selection is split along two axes: is the variant in one of
the top-q **genes** by the method's gene-mean score (between-gene axis), and is it in the top-q **of its own gene**
(within-gene axis)?

```bash
ggym decompose my_scores.parquet -d dd,clinvar_balanced         # vs all published methods
ggym decompose my_scores.parquet -d gnomad --vs AM,popEVE       # depletion split (full bundle)
ggym decompose my_scores.parquet --q 0.99
```

Outputs:

- `levels.tsv`: enrichment of the raw score (variant level), of the gene mean (between genes) and of the within-gene
  percentile (within genes), with 95% CIs.
- `partition.tsv`: the TPR and FPR of the top-q set split exactly into `gene_only`, `within_only`, `both` and
  `neither` (the four cells add up to the total).
- `depletion_partition.tsv` (for `gnomad`): the depletion of the top-q set split additively over the same cells.
- Figures: variant-level vs between / within scatters, stacked partition bars.

Gene statistics of a user method come from its `ensg` column, or from the full bundle when the file has none.

### 4.4 `ggym explain` — which residue features does it track? (full bundle)

```bash
ggym explain my_scores.parquet                                  # vs all published methods, 2,000 genes
ggym explain my_scores.parquet --vs AM,popEVE -f rsasa,foldx_ddg,plddt --genes 5000
ggym explain my_scores.parquet --shapley --shapley-features rsasa,foldx_ddg,plddt,delta_hydropathy   # needs [chives]
```

Outputs:

- `tracking.tsv`: mean within-gene |Spearman| between each method and each feature, on a random sample of genes.
- `utility.tsv`: within-gene depletion reached by each feature used alone (`utility`), and how strongly tracking a
  feature goes with a method's within-gene depletion across methods (`relevance`).
- `performance.tsv`: gnomAD depletion (genome-wide and within-gene) of each method.
- `shapley.tsv` (with `--shapley`): exact Shapley attribution of each method's within-gene depletion to the features,
  from Poisson gradient-boosting fits on every coalition. The cost doubles with each feature (5 features = 32 fits).

Default features: relative solvent accessibility, FoldX ΔΔG, pLDDT, MobiDB disorder, Δ hydropathy, Δ molar mass,
reference hydropathy and molar mass. `-f fig4` selects the 44 residue and site features of the manuscript's Fig. 4d.

### 4.5 `ggym report` — one HTML page

```bash
ggym report my_scores.parquet                         # bench + compare + decompose on core data
ggym report my_scores.parquet --full --vs all         # + gnomAD analyses
```

Writes `report.html`, a self-contained page (figures embedded) with the results tables, the rankings, the
decomposition and the leakage notes, plus the individual run folders.

### 4.6 `ggym chives train` — a constraint model on your terms (full bundle, `[chives]`)

Trains a CHIVES-style Poisson gradient-boosting model of observed / expected missense counts from method scores and
residue features, scores the whole universe, registers the result as a method and evaluates it.

```bash
ggym chives train --name MyCHIVES                                  # default comparators + 8 features
ggym chives train --name CHIVES_nofeat --features none --methods AM,popEVE
ggym chives train --name CHIVES_mine --methods my_scores.parquet,AM --loeuf
ggym bench MyCHIVES -d gnomad,dd                                   # use it like any method
```

| Option | Default | |
|---|---|---|
| `--methods` | `default` | method scores used as features (`none` for residue features only; files accepted) |
| `--features` | `chives_v1` | `chives_v1` (8 residue features), `none` or a list |
| `--loeuf`, `--shet` | off | add gene constraint; `--loeuf v2` takes the gnomAD v2.1.1 LOEUF (no individual of the gnomAD v4 benchmark) instead of the v4 one |
| `--target` | `gnomad_v2_ukb` | training counts: gnomAD v2 + UK Biobank (disjoint from the gnomAD v4 benchmark) or `gnomad` (the benchmark counts, as in the manuscript; evaluation on `gnomad` is then in-sample) |
| `--mode` | `oof` | `oof`: each gene scored by a model that never saw it (`--folds`, default 3); `insample`: one fit on all genes |
| `--fit-cap` | 10,000,000 | training rows per fit (random subsample above that) |
| `--max-iter`, `--learning-rate`, `--max-leaf-nodes`, `--seed` | 60, 0.1, 31, 0 | model settings |
| `--no-eval`, `--no-register` | | skip the evaluation / the registration |

### 4.7 Other commands

| Command | |
|---|---|
| `ggym methods list / add / remove / check` | published and registered methods |
| `ggym datasets` | built-in benchmarks and their sizes |
| `ggym data info / download` | installed bundles |
| `ggym data build / pack` | build bundles from the source tables and pack them (maintainers) |
| `ggym config show / set KEY VALUE` | defaults (see [§ 12](#12-configuration-reference)) |

## 5. Metrics, merges and statistical tests

| Metric | Kinds | Definition | CI / test |
|---|---|---|---|
| `enrichment@q` | binary | positive likelihood ratio (TPR / FPR) of the variants at or above the method's **genome-wide** top-q cutoff | analytic CI on log LR+; one-sided Fisher (vs baseline); h2h: Fisher on the paired contingency |
| `auroc` | binary | area under the ROC curve | DeLong CI; h2h: paired DeLong |
| `auprc` | binary | average precision | bootstrap CI; h2h: paired bootstrap |
| `pauc@x` | binary | McClish-standardised partial AUROC up to FPR = x | bootstrap |
| `spearman` | continuous | Spearman ρ with the value | Fisher-z CI |
| `depletion@q` | counts | 1 − (O/E of the genome-wide top-q set) / (O/E of all evaluated variants) | delta method clustered on genes; h2h: paired delta method |
| `depletion_wg@q` | counts | same, top-q within each gene | same |
| `file.py:func` | binary, continuous | your statistic ([§ 6](#6-your-own-benchmark-and-your-own-statistic)) | h2h: paired bootstrap |

**Genome-wide cutoffs.** The top-q cutoff is the k-th largest score, `k = ceil((1 − q) n)`, over every (variant, gene)
row the method scores in the whole missense universe, not over the benchmark variants. A method's operating point is
therefore the same on every benchmark. Tied scores at the cutoff are all selected; for depletion the straddling tie
group gets a fractional weight so that every method selects exactly a fraction 1 − q.

**Merges.**

- `outer`: each method on all the benchmark variants it scores (default of `bench`).
- `inner`: only the variants scored by every compared method; cutoffs are recomputed on the universe rows scored by
  all of them.
- `h2h`: each pair on the variants both score, with pair-specific cutoffs (default of `compare`).

### Variants mapped to several genes (`--per-variant`)

The bundles hold one row per (variant, gene): a missense variant in overlapping genes appears once per gene
(about 5% of the rows), so by default (`--per-variant none`) it counts once per gene in every variant-level metric
and in the genome-wide cutoffs. `--per-variant max` (on `bench`, `compare`, `multiverse` and `report`; `per_variant=`
in the Python API) counts each variant (chrom, pos, ref, alt) once:

- each method's score of a variant is its maximum over the variant's rows (scores are oriented higher = more
  deleterious, user methods after `--direction`); a variant is scored by a method when any of its rows is, which
  defines the inner and head-to-head variant sets;
- labelled benchmarks keep one row per variant (per variant and assay for ProteinGym); a label is its maximum over
  the rows (positive if any row is), with a warning giving the number of variants whose rows disagree (user
  benchmarks with an `ensg` column);
- the gnomAD depletion benchmark and user count benchmarks keep, for each method, the observed / expected counts of
  the method's max-score row, so the score and the counts come from the same row;
- genome-wide, inner and pair cutoffs are recomputed on one value per variant and method; this needs the full
  bundle (without it the stored cutoffs, computed on (variant, gene) rows, are used and a warning says so);
- gene-level metrics (`enrichment_wg`, `depletion_wg`, `spearman_macro` over genes) and the gene-level commands
  (`decompose`, `explain`, `chives train`) are defined on (variant, gene) rows: the metrics are computed as with
  `none` (`per_variant` column of `results.tsv`), and the commands refuse `max`.

The results tables then have a `per_variant` column (`max`, or `none` for the gene-level metrics), and the summary
and `run.json` notes say so. Set it as a default with `ggym config set per_variant max`.

## 6. Your own benchmark and your own statistic

**Benchmark file.** Same keys as a method file (plus optional `ensg`), and one of:

| Column(s) | Kind | Default metrics |
|---|---|---|
| `is_pos` (or `label`, `y`: 1/0, true/false, case/control, pathogenic/benign) | binary | enrichment@0.95, AUROC, AUPRC |
| `value` | continuous | Spearman |
| `observed` + `expected` | counts | depletion@0.95, depletion_wg@0.95 |

```bash
ggym bench my_scores.parquet -d my_labels.tsv,dd
ggym compare my_scores.parquet all -d my_labels.tsv -m auroc
```

**Statistic.** A Python function `f(score, label) -> float` (numpy arrays; higher score = more deleterious):

```python
# my_stats.py
import numpy as np

def precision_top1pct(score, label):
    label = np.asarray(label, bool)
    return float(label[score >= np.quantile(score, 0.99)].mean())
```

```bash
ggym bench my_scores.parquet -d dd -m auroc,my_stats.py:precision_top1pct
ggym compare my_scores.parquet all -d dd -m my_stats.py:precision_top1pct   # paired bootstrap tests
```

More examples in [`examples/my_stats.py`](examples/my_stats.py).

## 7. CPU and memory

GeneticsGym sizes its parallelism to your machine and never starts more concurrent work than fits in a memory budget.

**Defaults.** Threads = all CPUs available to the process but one. Memory budget = 80% of the currently available
RAM (at most 70% of the total). Each parallel step estimates the memory of one worker and runs
`min(threads, budget left / memory per worker)` workers, so a small machine runs fewer tasks at once instead of
swapping. Large arrays (the 80 M-row universe) are loaded once and shared between threads; within-gene rankings are
processed in gene chunks of bounded size.

**Containers and clusters.** "Available" means what the process is actually allowed to use: the CPU affinity set
(SLURM `--cpus-per-task`, `taskset`) and cgroup limits (Docker `--cpus`/`--memory`, Kubernetes limits, SLURM or
systemd memory caps, cgroup v1 and v2). Inside `docker run --cpus=4 --memory=6g`, the defaults become 3 threads and
a budget of ~4 GB, not the host's totals.

**Changing them** (first match wins):

| Where | Example |
|---|---|
| command line | `ggym compare ... --threads 4 --max-memory 12G` |
| environment | `export GGYM_THREADS=4 GGYM_MAX_MEMORY=12G` |
| user config | `ggym config set threads 4` ; `ggym config set max_memory 12G` |
| Python | `gg.configure(threads=4, max_memory="12G")` before the first analysis |

The thread count is also applied to polars, BLAS / OpenMP, numba and scikit-learn. `ggym config show` prints the
machine and the resolved budget; every `run.json` records the budget used.

**What to expect.**

| Use | RAM | Time (8 cores) |
|---|---|---|
| `bench` / `compare` / `decompose` on `core` benchmarks, built-in methods | < 2 GB | seconds |
| first use of a genome-wide user file (~80 M rows) | 4–6 GB | 1–3 min, once (cached) |
| `compare` of a user method vs all 18 on labelled benchmarks | ~10 GB | ~10 s after caching |
| gnomAD depletion benchmark (`-d gnomad`) | 8–16 GB | ~1 min per few methods |
| `explain` (2,000 genes) | 8–16 GB | minutes |
| `chives train` (oof, 3 folds) | 16–32 GB | 10–30 min |
| `explain --shapley` (5 features) | 16–32 GB | ~30 min to hours |

With less RAM, lower `--max-memory`: runs get slower (fewer parallel workers) but stay within the budget. For
`chives train`, `--fit-cap` bounds the training set.

## 8. Outputs

Each run writes one folder (`--out`, or `ggym_out/<command>-<time>/`):

```
results.tsv / pairs.tsv / ranking.tsv / levels.tsv / ...   the result tables (tab-separated)
leakage.tsv                                                leakage notes, when any
summary.txt                                                the text summary printed on screen
run.json                                                   parameters, code and data versions, budget, notes
figures/*.png, *.pdf                                       figures
```

Main columns of `results.tsv`: `dataset`, `method`, `metric`, `value`, `ci_low`, `ci_high`, `p_value`, `n`, `n_pos`,
`n_neg`, `tp`, `fp`, `tpr`, `fpr`, `cutoff`, `merge`, `coverage` (share of the benchmark the method scores),
`leakage`.

## 9. Python API

Every command has a function with the same options; each returns a `Result` whose tables are polars DataFrames.

```python
import geneticsgym as gg

gg.configure(threads=8, max_memory="16G")        # optional

res = gg.bench(["my_scores.parquet"], datasets=["dd", "clinvar_balanced"], vs="default")
res["results"]                     # polars DataFrame
print(res.summary)
res.outdir                         # folder with tables, figures and run.json

cmp = gg.compare(["my_scores.parquet", "AM", "popEVE"], datasets="dd", metrics=["enrichment@0.95", "auroc"])
cmp["ranking"], cmp["pairs"]

dec = gg.decompose(["my_scores.parquet"], datasets=["dd"], vs=["AM", "mpc"])
dec["levels"], dec["partition"]

exp = gg.explain(["my_scores.parquet"], vs="all", genes=2000)             # full bundle
chv = gg.chives_train(name="MyCHIVES", methods=["AM", "popEVE"])          # full bundle + [chives]
rep = gg.report(["my_scores.parquet"], vs="default")
```

Pass `figures=False` to skip figures and `out=...` to choose the folder. `bench`, `compare`, `multiverse` and
`report` take `per_variant="none" | "max"` ([§ 5](#variants-mapped-to-several-genes---per-variant)).

## 10. Reproducing the manuscript

The script and the input tables of every figure of the manuscript (main, Extended Data and Supplementary) are in
[`Paper/`](Paper/README.md), one folder per figure: `Paper/render.sh fig4` produces Fig. 4 from them, without the
data bundles.

`ggym paper` recomputes the manuscript's analyses and draws its figures with the manuscript's own R scripts:

```bash
ggym paper                 # every figure (about 13 min on a 224-core machine; resumable)
ggym paper fig4            # Fig. 4 only: its steps, then the whole figure
ggym paper fig4b ed5c      # single panels, at their size in the figure
ggym paper --quick         # every figure, gnomAD analyses on fewer variants (installation check, minutes)
ggym paper --list          # the figures and their panels
ggym paper --per-variant max   # bench / compare / multiverse steps counting each variant once
```

Figures are written to `ggym_paper/<version>/figures/` (`fig1.png`, `fig4b.pdf`, …); each step keeps its own run
folder beside them, and finished steps are reused. `--version v2.2` reproduces manuscript v2.2 instead of the current
datasets. Fig. 4, Fig. 5, Extended Data Figs. 3 and 9 need the full bundle. `--per-variant max` writes to
`ggym_paper/<version>-per-variant-max/`: the `bench`, `compare` and `multiverse` steps (and the steps reading them)
count each variant once; the gene-level steps (decompositions, feature tracking, Shapley, CHIVES fits) run unchanged,
and are linked from the `none` run when it has them.

The pixels depend on the R environment: the manuscript was drawn with the Ubuntu 26.04 R 4.5.2 packages. Build
`docker/figures.Dockerfile` and point the tool at it:

```bash
docker build -f docker/figures.Dockerfile -t ggym-figures docker
export GGYM_RSCRIPT='docker run --rm -u $(id -u):$(id -g) -e HOME={dir} -v {dir}:{dir} -w {dir} ggym-figures Rscript'
```

Fed the manuscript's own input tables in that image, 12 of the 15 figures come out pixel-identical to the published
ones; the other three (Fig. 3, Extended Data Figs. 6 and 7) placed their labels at random, and now use a fixed seed.
Drawn from the tool's tables, the figures whose numbers are identical to the manuscript's (Fig. 2, 3, Extended Data
Figs. 2, 4, 5, Supplementary Fig. 2) match it up to the placement of a few labels; the others differ where the numbers do (gnomAD models
and bootstraps are refitted on other random draws; see `scratch/v03/validate.py` for the comparison, number by number).

The gnomAD analyses use the inner merge (the variants scored by all 18 methods). The manuscript's tables were
computed by research scripts; `ggym paper` computes them from the bundles. The manuscript's numbers need the
internal part (`ggym data download --bundle all --internal`); on the open part alone, every figure is drawn without
CADD, M-CAP, PrimateAI-3D, REVEL and FoldX, the inner merge is the variants scored by the 14 open methods, and the
panels that need the expected counts or the PhosphoSitePlus features cannot be computed.

## 11. Worked example: an ad-hoc method

`examples/make_demo_inputs.py` builds three demo inputs from an installed bundle: a new "method" averaging the
genome-wide percentile ranks of AlphaMissense and popEVE (`avg_am_popeve.parquet`), a partial lower-is-better method
in another format (`noisy_am_chr22.tsv.gz`) and a custom benchmark (`clinvar_constrained.tsv`).

```bash
python examples/make_demo_inputs.py --out demo_inputs

ggym bench demo_inputs/avg_am_popeve.parquet -d dd,clinvar_balanced,gnomad
ggym compare demo_inputs/avg_am_popeve.parquet all -d dd,clinvar_balanced -m enrichment@0.95,auroc
ggym decompose demo_inputs/avg_am_popeve.parquet -d dd,gnomad --vs AM,popEVE
ggym explain demo_inputs/avg_am_popeve.parquet --vs AM,popEVE,gpn_msa,esm1b
ggym bench demo_inputs/noisy_am_chr22.tsv.gz --direction lower -d demo_inputs/clinvar_constrained.tsv \
    -m auroc,examples/my_stats.py:precision_top1pct
ggym report demo_inputs/avg_am_popeve.parquet --full
```

## 12. Configuration reference

`~/.config/geneticsgym/config.yaml` (edit with `ggym config set`):

| Key | Example | |
|---|---|---|
| `threads` | `8` | default thread count |
| `max_memory` | `24G` | default memory budget |
| `data_dir` | `/big/disk/ggym` | data folder |
| `default_vs` | `AM,popEVE,mpc,MisFit_S` | comparators of `--vs default` |
| `figure_formats` | `png,svg` | default figure formats |
| `per_variant` | `max` | default `--per-variant` of the CLI (`none` or `max`) |

Environment variables: `GGYM_DATA` (data folder), `GGYM_CACHE` (aligned-file cache), `GGYM_CONFIG_DIR` (config and
method registry), `GGYM_THREADS`, `GGYM_MAX_MEMORY`, `GGYM_DATA_URL` (download mirror of the open part),
`GGYM_INTERNAL_URL` (location of the internal part), `GGYM_GCS_TOKEN` (Google access token, instead of `gcloud`).

## 13. Troubleshooting

| Message / symptom | Fix |
|---|---|
| `No GeneticsGym data found` | `ggym data download`, or point `GGYM_DATA` / `--data` to the folder holding `2026.12.2/` |
| `... needs the full data bundle` | `ggym data download --bundle full` |
| `cadd is in the internal part of the data` (or `mcap`, `PAI3D`) | `ggym data download --internal` (Broad accounts) |
| `The open data do not hold the expected counts` | they will be released with a later version of gnomAD; until then `ggym data download --internal` (Broad accounts) |
| `Access denied to gs://genetics-gym-internal/...` | log in with your Broad account: `gcloud auth login`, check `gcloud auth list` |
| `need columns chrom, pos, ref, alt` | rename your key columns or provide a `variant` column |
| `cannot tell which column holds the score` | name it `score` or pass `file:column` |
| low coverage warning | check the genome build (GRCh38) and that alleles are on the forward strand |
| `<method>: no gene assignment` in `decompose` | add an `ensg` column, or install the full bundle |
| the machine swaps | lower `--max-memory` (fewer parallel workers) or `--threads` |
| cache taking disk space | `rm -r ~/.cache/geneticsgym/cache` (aligned files are rebuilt on next use) |

## 14. Development

```bash
pip install -e ".[all,dev]"
pytest                    # unit tests + end-to-end runs of every command on a synthetic bundle (~15 s)
ruff check src tests
```

The integration tests build a small synthetic bundle with the real bundle builder (`tests/synthetic.py`) and run every
command on it, including a user method given as a gzipped TSV. Test runs are isolated from your configuration, data
and cache (everything goes to `.pytest_tmp/`).

Layout:

```
src/geneticsgym/
  cli/main.py         the ggym command
  api.py              Python API
  resources.py        thread / memory budget
  config.py           user configuration and paths
  data/               bundle reader, builder, downloader, open / internal parts (split.py), LICENSES.md
  methods/            built-in registry, user files (reading, keys, alignment, cache)
  datasets/           built-in and user benchmarks
  metrics/            cutoffs, enrichment, curves (AUROC / AUPRC / pAUC, DeLong, bootstrap), depletion
  engine/             benchmark frames, cutoff resolution
  analyses/           bench, compare, decompose, explain, shapley, population (gnomAD)
  chives/             CHIVES training
  figures/            manuscript-style matplotlib panels
  report/             HTML report
```

`DESIGN.md` describes the design and the roadmap.

## License

MIT (code). Bundled scores and labels keep the licenses of their sources; cite the original publications listed by
`ggym methods list` and in `datasets.yaml`.
