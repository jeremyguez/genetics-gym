# GeneticsGym toolkit — design document

Status: draft v2, 2026-09-25. This document is the target design; `README.md` documents what is implemented.

**Implemented in v0.1:** `bench`, `compare` (outer / inner / h2h, Copeland), `decompose` (labelled and gnomAD),
`explain` (tracking, utility, relevance, Shapley), `chives train` (oof / insample, gnomAD v2 + UKB or v4 target),
`report` (single HTML page), user methods (files or registry, cached alignment), user benchmarks, user statistics
(`-m file.py:func`), CPU / memory budget, bundle build / pack / download, matplotlib figures, unit and integration
tests on a synthetic bundle.

**Not implemented yet:** `multiverse`, the R figure backend and `figures render`, `--config` specs and `rerun`,
sidecar YAML metadata for methods and benchmarks, `methods info`, `datasets add`, `--stat-needs-cutoffs`, Docker
image, public release of the Zenodo record (deposited as an embargoed draft). Differences with this document: the benchmark and cutoff files of the
bundles are `core/benchmarks.parquet` and `core/cutoffs.tsv`; run folders hold the tables at the top level with a
`run.json`.

## 1. Philosophy

GeneticsGym is a tool for people who **develop or study a variant effect predictor (VEP)** and want to know, quickly and honestly:

- how their method performs on a given benchmark;
- whether it beats other methods, and whether the difference is significant;
- where its performance comes from (ranking genes vs ranking variants within a gene, which residue features it captures or misses).

Design principles:

1. **User-centred, not paper-centred.** Commands answer a user's question about *their* method. The paper is one particular use of the tool, not its structure.
2. **Fast and simple for the common case.** One file in, a table in the terminal plus figures, sensible defaults, no configuration, seconds on a laptop.
3. **Powerful when needed.** Custom benchmarks, custom statistics, custom CHIVES, large-scale analyses, spec files and a Python API are available and documented in the manual, but never required.
4. **Every command gives a table and figures, in the style of the manuscript.** Run with the manuscript's parameters, a command produces the manuscript's figure panel exactly; run naturally, it produces the same kind of figure adapted to the user's case (their methods, their dataset, their method highlighted).
5. **One engine.** The manuscript is reproduced by a separate guide repository (`genetics-gym-paper-guide`) that only calls this tool with the paper's parameters and assembles the panels. The tool contains no paper-specific code.

## 2. Naming

| Item | Name |
|---|---|
| Repository | `genetics-gym` (`github.com/jeremyguez/genetics-gym`) |
| PyPI distribution | `ggym` |
| Python import | `geneticsgym` |
| CLI | `ggym` |
| Data cache | `$GGYM_DATA`, default `~/.cache/geneticsgym/<data_version>/` |
| User config and method registry | `~/.config/geneticsgym/` |

## 3. Quick tier — what most users run

Every quick command:

- accepts a score file directly (`my_vep.parquet`), a registered method name, or a built-in method name;
- runs on the `core` data bundle (a few seconds to a minute), except where noted;
- prints a readable table in the terminal;
- writes `tables/` and `figures/` into `--out` (default `./ggym_out/<command>_<timestamp>/`).

Data are stored as an outer table (every variant, nulls where a method does not score it); each command builds its merging scheme at run time. Defaults:

| Command | Default merge | Rationale |
|---|---|---|
| `bench` | outer | the method as it is, on every variant it scores; coverage shown alongside |
| `compare` | head-to-head | each pair on the variants both score: fair, paired test, no penalty for broader coverage |
| `decompose` | outer | as in the manuscript's between/within analysis |
| `explain`, gnomAD analyses | outer | an inner merge would let a low-coverage user method shrink the variant set of every other method |

`--merge outer|inner|h2h` overrides the default; an inner merge warns when it drops a large share of the variants.

### 3.1 `ggym bench` — how does my method do on this benchmark?

```bash
ggym bench my_vep.parquet --dataset dd
```

- Default metrics: enrichment at the top 5%, AUROC, AUPRC, each with a 95% CI; coverage of positives and negatives; head-to-head (Copeland) rank among the 18 published methods, consistent with `compare`; leakage warnings (§ 6.4).
- Figure: metric bars with CIs, the user method highlighted among the published methods.

### 3.2 `ggym compare` — do I beat the others?

```bash
ggym compare my_vep.parquet --dataset dd --vs AM,popEVE,MPC
ggym compare my_vep.parquet --dataset dd,chd,clinvar_balanced      # --vs defaults to the strongest methods
ggym compare my_vep.parquet --dataset dd --vs all                   # all 18 published methods
```

- Default `--vs`: a short list of strong published methods (AlphaMissense, popEVE, MPC, MisFit-S), flagged `default_vs: true` in `methods/builtin.yaml` and overridable in the user config (`default_vs: [...]`). The list is revised with each data version.

- Default: head-to-head on the variants each pair scores, enrichment at the top 5%, one-sided paired test, Copeland ranking.
- Table: leaderboard, pairwise P values, coverage.
- Figures: head-to-head win matrix; "% of best method" heatmap across datasets; performance vs coverage.

### 3.3 `ggym decompose` — gene ranking or variant ranking?

```bash
ggym decompose my_vep.parquet --dataset dd --vs AM,popEVE
```

- Splits the score into a between-gene component (gene mean) and a within-gene component (within-gene percentile), and measures the metric on each.
- At the genome-wide top-5% operating point, partitions the selected variants into between-only, within-only, both and interaction, for true and false positives (labelled datasets) or as an exact additive partition of depletion (gnomAD, needs `full`).
- Figures: overall vs component scatter across methods; stacked four-category bars.

### 3.4 `ggym explain` — which residue properties does my method use? *(needs `full`)*

```bash
ggym explain my_vep.parquet
```

- Tracking: within-gene association between the score and each residue feature (solvent accessibility, FoldX ΔΔG, pLDDT, hydropathy change, secondary structure, ...).
- Compared with each feature's utility (how well it predicts gnomAD depletion alone), to show informative features the method under-uses.
- Figures: tracking vs utility scatter, the user method's under-used features labelled; tracking of the method vs the median of published methods.

### 3.5 `ggym report` — everything about my method in one page

```bash
ggym report my_vep.parquet --vs all
```

Runs `bench` on every available dataset, `compare`, `decompose` on DDD and balanced ClinVar (plus gnomAD with `full`), `explain` when `full` is installed, and writes one `report.html` with all tables and figures, leakage warnings and data/code versions.

## 4. Manual tier — advanced use

Documented in the manual; used less often.

| Feature | Command / option |
|---|---|
| Register a method once, use its name everywhere | `ggym methods add/list/info/remove` |
| Choose metrics, thresholds, merging schemes | `--metrics enrichment@0.99,auroc,pauc@0.05 --merge outer,inner,h2h` |
| Bring your own benchmark | `--dataset file:my_labels.parquet` (§ 7) |
| Bring your own statistic | `--stat my_stats.py:my_metric` (§ 8) |
| All datasets × metrics × merges, rank sensitivity | `ggym multiverse` |
| Shapley attribution of within-gene depletion to features | `ggym explain --shapley` |
| Train a custom CHIVES | `ggym chives train` (§ 9) |
| Reproducible configuration | `--config spec.yaml`, `ggym rerun` |
| Scripting | Python API (§ 11) |
| Exact manuscript rendering of figures | `--figures r` (§ 10) |

## 5. Installation and data

### 5.1 Installation

```bash
pip install ggym                    # quick tier on core data
pip install "ggym[all]"             # + CHIVES, Shapley, HTML report, numba
ggym data download                  # core bundle, 0.6 GB (open part)
ggym data download --bundle full    # 3.6 GB: gnomAD benchmark, features, CHIVES
ggym data download --internal       # + CADD, M-CAP, PrimateAI-3D, REVEL, FoldX (Broad accounts)
```

- Pure Python, `requires-python >= 3.10`; no R, Hail or Spark required.
- Extras: `[chives]` (scikit-learn), `[report]` (jinja2), `[fast]` (numba kernels), `[gcs]` (read bundles from a bucket), `[all]`.
- Optional R figure backend (§ 10): `ggym figures install-r` installs the R packages into the user's R library.
- Docker image with pinned dependencies and the `core` bundle.

Hardware:

| Use | RAM | Disk | Time (8 cores) |
|---|---|---|---|
| Quick tier on `core` | 8 GB | 1 GB | seconds to minutes |
| gnomAD benchmark, `explain` | 32 GB | 20 GB | minutes to tens of minutes |
| `chives train` | 32–64 GB | 20 GB | 10–30 min per fit |
| `explain --shapley` (9 features) | 64 GB | 20 GB | hours |

### 5.2 Data bundles

Versioned independently of the code. Each bundle has an open part, published on Zenodo (one DOI per data version,
CC BY 4.0), and an internal part holding the sources whose licenses forbid open redistribution (CADD, M-CAP,
PrimateAI-3D, REVEL, FoldX), in a bucket readable by Broad Institute accounts; `--internal` merges it into the installed
bundle (`data/split.py`). The complete archives and the source tables of each version are kept in a private
reference bucket. Each bundle has a `manifest.json` with checksums, its part (`open`, `partial`, `complete`) and
what it lacks.

**`core`** — the established benchmarks:

| File | Content |
|---|---|
| `benchmarks/labels.parquet` | Labelled variants of DDD, CHD, ASD, SCHEMA, Epi25, ASC, ClinVar, balanced ClinVar, Genebass, fine-mapped GWAS |
| `benchmarks/datasets.yaml` | Name, citation, license, type, selection regime, leakage notes |
| `scores/builtin_at_labels.parquet` | The 18 published scores on the labelled variants |
| `scores/builtin_cutoffs.tsv`, `scores/builtin_gene_stats.parquet` | Genome-wide cutoffs and per-gene statistics of the 18 methods |
| `genes/constraint.parquet` | LOEUF, s_het |
| `methods/builtin.yaml` | The 18 methods: name, direction, citation, license, flags |

**`full`** — the ~80 M possible missense variants, partitioned by chromosome: the 18 scores, gnomAD v4 new-variant O/E (benchmark) and gnomAD v2 + UK Biobank O/E (CHIVES training), the residue and site features (44 of them in Fig. 4), the published CHIVES model and scores.

All scores and labels are redistributed; each bundle ships `DATA_LICENSES.md` with the license and citation of every entry, and every report lists the citations of what it used.

### 5.3 Conventions

GRCh38; `chrom` without `chr`; one row per (variant, `ensg`); nulls for missing values; all scores oriented so that higher = more deleterious once loaded. Variant-level analyses count a multi-gene variant once per gene by default; `per_variant: max` collapses it to one row (each method's maximum score, the counts of its max-score row), see README § 5.

## 6. Bringing your own method

### 6.1 Format

A Parquet, TSV or TSV.gz file with `chrom, pos, ref, alt`, optionally `ensg`, and one or more numeric score columns (each becomes a method). Metadata by flags or a sidecar YAML:

```yaml
name: MyVEP
direction: higher_is_deleterious
flags:
  population_sources: [gnomad_v2]     # gnomad_v2, gnomad_v3, gnomad_v4, ukb
  trained_on_clinical_labels: false
```

### 6.2 Use without registration

Any command accepts the file directly. The first time, the file is validated and aligned; the aligned column is cached by file hash, so the next command on the same file is instant.

### 6.3 Validation and alignment

Checks key columns, prefixes, alleles, duplicates, non-finite values and REF against GRCh38; reports coverage of the universe, of each benchmark and of genes; warns when coverage is not genome-wide (gene means and genome-wide cutoffs then come from a biased subset). The aligned cache also stores the method's cutoffs and gene statistics.

### 6.4 Leakage warnings

| Declared | Warning |
|---|---|
| `gnomad_v4` in `population_sources` | gnomAD depletion benchmark contaminated |
| `trained_on_clinical_labels` | ClinVar results may be inflated |
| `uses_ddd_gene_labels` | DDD results may be inflated |

### 6.5 On-the-fly merge

Methods from files, the user registry and the built-in set are joined lazily (Polars, per chromosome) at run time. They enter every analysis and every CHIVES training the same way as built-in methods.

## 7. Bringing your own benchmark

```bash
ggym bench my_vep.parquet --dataset file:my_cohort.parquet --vs all
```

Three benchmark types, detected from the columns:

| Type | Columns | Default metrics |
|---|---|---|
| Binary | `chrom, pos, ref, alt, is_pos` | enrichment@0.95, AUROC, AUPRC |
| Continuous | `chrom, pos, ref, alt, value` | Spearman ρ |
| Counts | `chrom, pos, ref, alt, observed, expected` | depletion@0.95 |

- Optional `ensg` column; otherwise genes come from the linker.
- Works with every command: `bench`, `compare`, `decompose` (between/within), `report`.
- Optional sidecar YAML: name, description, citation, gene-level filter.
- `ggym datasets add` registers it like a method.
- Coverage of the benchmark by each compared method is always shown, since user benchmarks often contain variants outside the scored universe.

## 8. Bringing your own statistic

```python
# my_stats.py
import numpy as np

def precision_top1pct(score: np.ndarray, label: np.ndarray) -> float:
    cutoff = np.quantile(score, 0.99)
    return label[score >= cutoff].mean()
```

```bash
ggym compare my_vep.parquet --dataset dd --stat my_stats.py:precision_top1pct
```

- Contract: a function `(score, label) -> float`, higher is better unless declared otherwise (`--stat-lower-is-better`). `label` is the benchmark column (`is_pos`, `value`, or `observed`/`expected` passed as a 2-column array).
- The engine provides, for free: confidence interval by bootstrap, head-to-head test by paired bootstrap, Copeland ranking, figures.
- Slower than native metrics (bootstrap in Python); a warning gives the expected run time. Numba-compiled functions are accepted and run much faster.
- Genome-wide cutoffs: the function receives only the evaluated variants. For thresholds on the genome-wide score distribution, use `--stat-needs-cutoffs`; the function then receives a third argument with the method's genome-wide quantiles.
- Can be packaged as a plugin (entry point `geneticsgym.stats`) to be shared.

## 9. Custom CHIVES

```bash
ggym chives train --methods all,my_vep.parquet --features chives_v1 --lof loeuf,shet \
                  --gene-holdout 3 --name my_chives
```

- Choose the published methods (or none), user methods, residue features (presets `chives_v1` = 8 features, `default42`, or an explicit list; `ggym chives features` lists them) and whether to add LOEUF and/or s_het.
- Model: scikit-learn `HistGradientBoostingRegressor`, Poisson loss, target O/E weighted by E on gnomAD v2 + UK Biobank; score = −predicted O/E. Hyper-parameters exposed with the published defaults (60 iterations, 31 leaves, learning rate 0.1, 10 M row cap, seed 0).
- `--gene-holdout K`: out-of-fold scores on genes, used for evaluation on clinical benchmarks.
- Output: model, genome-wide scores, and the model registered as a method, so `ggym bench my_chives --dataset dd` works immediately. `--evaluate` runs `report` on it.

## 10. Figures

### 10.1 Principle

Each command maps to a set of figure types, which are the generic versions of the manuscript panels:

| Command | Figure types | Manuscript counterpart |
|---|---|---|
| `bench` | metric bars with CI | ED Fig. 4a,b |
| `compare` | % of best heatmap, win matrix, performance vs coverage | Fig. 2a, 2b, 2d, ED Fig. 5 |
| `multiverse` | best/median/worst rank, axis sensitivity, PCoA biplot | Fig. 1c, ED Fig. 1b,c |
| `decompose` | overall vs component scatter, four-category bars | Fig. 3a–d, 4b, ED Fig. 6, 8 |
| `explain` | tracking vs utility, utility on two targets, Shapley bars | Fig. 4c–f |
| `chives train --evaluate` | within-gene vs genome-wide depletion, benchmark scatters, leave-one-method-out | Fig. 5a–d |

Figures take their content from the run (methods, datasets, metrics) and their look from one shared style: method families and colours, fonts, ordering, labels. User methods are highlighted. Running a command with the manuscript's parameters yields the manuscript panel.

### 10.2 Backends

- **Python (default):** matplotlib, with the manuscript style ported (`geneticsgym/figures/style.py`). No extra dependency. Very close to the manuscript, not pixel-identical.
- **R (optional):** `--figures r`, or `figures: r` in the user config. Uses ggplot2 scripts that read the run's tables; this is the exact manuscript rendering. Requires R ≥ 4.3 and `ggym figures install-r` (ggplot2, patchwork, ggrepel, ggnewscale, data.table, scales). Built from the existing `gg_eval/figures_r` framework and the manuscript's R figure scripts.
- Both backends read the same tables (`tables/*.tsv`) and a `figures.json` describing which panels to draw; a figure can be re-rendered without recomputing: `ggym figures render runs/<name> --backend r`.
- If R is requested but unavailable, the tool falls back to Python with a warning.

## 11. Run folder, specs and Python API

```
ggym_out/<command>_<timestamp>/
  tables/*.tsv              # + .parquet for large tables
  figures/*.png|pdf
  figures.json              # panel descriptions, used by both backends
  spec.resolved.yaml        # every option made explicit
  manifest.json             # code and data versions, file hashes, threads, seed
  report.html               # report and chives --evaluate
```

`ggym rerun spec.resolved.yaml` repeats a run. Python API mirrors the CLI:

```python
import geneticsgym as gg
res = gg.compare("my_vep.parquet", dataset="dd", vs=["AM", "popEVE"])
res.table          # polars DataFrame
res.figures        # paths
```

## 12. Architecture

```
genetics-gym/
  pyproject.toml, README.md, CHANGELOG.md, LICENSE
  src/geneticsgym/
    config.py
    data/        bundles.py, manifest.py, download.py
    methods/     registry.py, validate.py, align.py, flags.py, builtin.yaml
    datasets/    registry.py, custom.py            # built-in and user benchmarks
    merge/       lazy.py, views.py                 # outer / inner / head-to-head views
    metrics/     binary.py, curves.py, delong.py, bootstrap.py, cutoff.py, depletion.py, custom.py
    analyses/    bench.py, compare.py, decompose.py, explain.py, shapley.py, multiverse.py
    chives/      features.py, train.py, presets.yaml
    figures/     style.py, panels/*.py, r/ (R scripts), render.py
    report/      html.py, templates/
    cli/         main.py + one module per command
    api.py
  tests/
    unit/          # metrics against closed-form values
    integration/   # every command on a small synthetic bundle shipped in the repo
  docs/            # quick start (quick tier), manual (manual tier), formats, FAQ
  examples/        # toy method, toy benchmark, toy statistic
  docker/
  .github/workflows/
```

The engine is extracted from existing code, not rewritten:

| Module | Source |
|---|---|
| `metrics/` | `gg_eval/stats/` (binary, curves, analytic CI, versus, bootstrap with numba), `gg_eval/data/cutoff.py`, `_oe_load.py` |
| `merge/` | `genetics-gym-paper/merge/` (join logic) |
| `analyses/decompose.py` | Fig. 3 code, `panelB_between_within.py` |
| `analyses/explain.py`, `shapley.py` | feature-effect code, `oe_shapley.py` |
| `chives/` | `featmodel_score.py` |
| `figures/r/` | `gg_eval/figures_r`, manuscript R scripts (`narrative_fig4.R`, `narrative_fig5.R`, ...) |

Environment-variable configuration (`OE_*`, `FM_*`) is replaced by explicit arguments.

## 13. Testing

- Unit tests of every metric on toy data with known values.
- Integration tests of every command on a synthetic bundle (~10k variants) in CI, with both figure backends (R job optional).
- Injection test: a built-in method passed as a user file gives identical results.
- Custom benchmark and custom statistic round trips (a native metric re-implemented as a custom statistic gives the same value).
- Checks against the manuscript numbers live in the guide repository, not here.

## 14. The manuscript guide (separate repository)

`genetics-gym-paper-guide` depends on a pinned `genetics-gym` version and contains:

- one script per figure, calling `ggym` with the manuscript's parameters (18 methods, datasets, metrics, merges, seeds) and `--figures r`, e.g. `--merge inner` for the gnomAD analyses on the 42.0 M variants scored by all methods;
- the panel assembly (patchwork) into the final multi-panel figures;
- regression tests against the published numbers;
- a README that walks through the reproduction.

The manuscript's Code availability cites both repositories and the data DOI.

## 15. Roadmap

| Version | Content |
|---|---|
| v0.1 | `core` bundle, user methods (file or registered), `bench`, `compare`, `decompose` on labelled datasets, custom benchmarks, Python figures, PyPI release |
| v0.2 | `full` bundle, gnomAD benchmark, `explain`, `report`, custom statistics, R figure backend |
| v0.3 | `chives train`, `multiverse`, `explain --shapley`; guide repository reproduces the manuscript |
| v1.0 | Frozen data version, documentation site, Docker image, Zenodo DOIs |

## 16. Documentation in the manuscript

**Main text** (one paragraph): GeneticsGym is released as an installable tool with which developers can benchmark a new predictor against published ones on any of these datasets or their own, decompose its performance into between- and within-gene components and residue features, and train custom CHIVES models; a companion repository reproduces every figure of this study with it.

**Supplementary Note 5 | The GeneticsGym toolkit**:

1. Purpose and design principles.
2. Installation and data.
3. Quick start: benchmarking a new method in three commands.
4. Comparing methods: metrics, merging schemes, statistical tests.
5. Decomposing a method: between/within, residue features.
6. Bringing your own benchmark and statistic.
7. Custom CHIVES.
8. Figures, reports and reproducibility.
9. Limitations: GRCh38 and missense only, memory for gnomAD-based analyses, self-declared leakage flags.

## 17. Open questions

- Code license (MIT proposed).
- Default gene-matched variants of SCHEMA, Epi25 and Genebass.
- Whether the bundled CHIVES is the in-sample or the gene-held-out fit.
- Whether `core` also ships low-precision genome-wide scores of the 18 methods, to allow inner merges and gene-level analyses of user methods without `full`.