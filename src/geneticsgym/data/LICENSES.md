# GeneticsGym data bundles: sources and licenses

The GeneticsGym data bundles gather values from the sources below. The open part (`ggym-<version>-core.tar`,
`ggym-<version>-full.tar`) is released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); each
source keeps its own license, and using the bundles means citing the sources you use.

The internal part (`ggym-<version>-core-internal.tar`, `ggym-<version>-full-internal.tar`) holds the sources whose
licenses do not allow open redistribution, and the expected counts, which are not released yet. It is available to
Broad Institute accounts only (`ggym data download --internal`) and is not covered by CC BY 4.0.

## Internal part (restricted)

| Source | Terms |
|---|---|
| CADD (Schubach et al. 2024) | Free for non-commercial use; commercial use needs a license from the University of Washington ([cadd.gs.washington.edu](https://cadd.gs.washington.edu/download)) |
| M-CAP (Jagadeesh et al. 2016) | CC BY-NC 4.0 |
| PrimateAI-3D (Gao et al. 2023) | Illumina academic license, held for this project by Konrad Karczewski. We are bound by a reuse restriction: contact Konrad Karczewski <konradk@broadinstitute.org> with any questions about reuse |
| REVEL (Ioannidis et al. 2016) | Free for non-commercial use; other uses need the authors' agreement ([sites.google.com/site/revelgenomics](https://sites.google.com/site/revelgenomics/downloads)). The authors' copy on [Zenodo 7072866](https://zenodo.org/records/7072866) is under ODbL 1.0 |
| FoldX ΔΔG | Values computed with FoldX under its academic license ([foldxsuite.crg.eu](https://foldxsuite.crg.eu/foldx4-academic-licence)) |
| PhosphoSitePlus (Hornbeck et al. 2015): acetylation, methylation, phosphorylation, SUMOylation and ubiquitination sites, obtained through the Genomics 2 Proteins portal | Free for non-commercial use; redistribution needs the agreement of Cell Signaling Technology ([phosphosite.org](https://www.phosphosite.org)) |
| Expected counts (gnomAD cohorts and de novo cohorts) | Not released yet: they will be released with a later version of gnomAD. The observed counts and the mutation rates are in the open part |

## Open part

### Variant effect predictors

| Source | License |
|---|---|
| AlphaMissense (Cheng et al. 2023) | CC BY 4.0 ([Zenodo 10813168](https://zenodo.org/records/10813168)) |
| popEVE (Orenbuch et al. 2025) | No license stated for the precomputed scores; cite the paper |
| MPC (Samocha et al. 2017) | No license stated for the precomputed scores; cite the paper |
| MisFit-S, MisFit-D (Zhao et al. 2025) | CC BY 4.0 ([Zenodo 15230898](https://zenodo.org/records/15230898)) |
| gMVP (Zhang et al. 2022) | MIT (code); no license stated for the precomputed scores; cite the paper |
| CPT-1 (Jagota et al. 2023) | CC BY 4.0 ([Zenodo 8140323](https://zenodo.org/records/8140323)) |
| ESM-1b (Brandes et al. 2023) | CC BY-NC 4.0 |
| ESM-1v (Meier et al. 2021) | MIT |
| EVE (Frazer et al. 2021) | MIT ([evemodel.org](https://evemodel.org/download/bulk)) |
| GPN-MSA (Benegas et al. 2025) | MIT |
| PolyPhen-2 (Adzhubei et al. 2010) | Free for academic research use ([Harvard Dataverse](https://dataverse.harvard.edu/dataset.xhtml?persistentId=doi:10.7910/DVN/1VAZ6P)) |
| SIFT (Ng and Henikoff 2003) | GPL-3.0 (code); no license stated for the precomputed scores; cite the paper |
| phyloP (Pollard et al. 2010) | UCSC Genome Browser, freely usable for any purpose |

### Benchmarks and counts

| Source | License |
|---|---|
| ClinVar (NCBI) | Public domain |
| gnomAD (observed counts, mutation rates, LOEUF) | CC0 ([gnomAD terms](https://gnomad.broadinstitute.org/policies)) |
| UK Biobank (counts combined with gnomAD v2) | Aggregate counts (UK Biobank Access Procedures) |
| Genebass (Karczewski et al. 2022) | CC BY 4.0 |
| ASC browser (Autism Sequencing Consortium) | CC BY 4.0 |
| SCHEMA, Epi25 | Variant-level results from the consortium browsers; cite the consortia |
| DDD (Kaplanis et al. 2020), CHD (Jin et al. 2017), ASD (Fu et al. 2022) | De novo variants from the papers' supplementary tables; cite the papers |
| Fine-mapped GWAS | Public fine-mapping results; cite the original studies |
| ProteinGym (Notin et al. 2023) | MIT; each deep mutational scan keeps the terms of its publication |

### Residue and gene annotations

| Source | License |
|---|---|
| AlphaFold Protein Structure Database (pLDDT, solvent accessibility, secondary structure) | CC BY 4.0 |
| UniProtKB (sites, domains, regions, glycosylation, lipidation, disulfide bonds, cross-links) | CC BY 4.0 |
| MobiDB (disorder) | CC BY 4.0 |
| AF2BIND (binding pockets) | MIT |
| s_het (Zeng et al. 2024) | CC BY 4.0 ([Zenodo 10403680](https://zenodo.org/records/10403680)) |
