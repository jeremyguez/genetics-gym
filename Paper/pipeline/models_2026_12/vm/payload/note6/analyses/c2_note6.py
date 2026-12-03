"""Supplementary Note 6 analyses, on the main-text correlation matrix written by c1_main_corr.py.

Gene x feature matrix: within-gene Spearman correlations (44 Fig. 4 features), averaged over the 18 methods.
A feature that does not vary within a gene has no contrast to track and is set to 0; a correlation that cannot be
computed (fewer than 10 rows with the feature, mostly genes without a structure or MobiDB entry) is filled with the
feature mean. Sections:
  1 matrix and missingness         5 GO terms (Bonferroni, covariate-adjusted)
  2 consensus PCA                  6 performance along the axes (gnomAD depletion, balanced ClinVar)
  3 agreement between methods      7 structure vs amino-acid composition, VEP-free contrast
  4 robustness                     8 GO terms and performance
Writes c2_report.txt and the figure tables fig61_*.tsv, fig62_*.tsv in results/.
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import LinearRegression

from common import CORR, OUT, gene_properties, go_names, go_z, load_go, match, pca, subspace_similarity

NAMES = {"AM": "AlphaMissense", "popEVE": "popEVE", "mpc": "MPC", "MisFit_S": "MisFit-S", "MisFit_D": "MisFit-D",
         "gmvp": "gMVP", "mcap": "M-CAP", "PAI3D": "PrimateAI-3D", "cpt": "CPT", "esm1b": "ESM-1b",
         "ESM_1v": "ESM-1v", "EVE": "EVE", "gpn_msa": "GPN-MSA", "cadd": "CADD", "polyphen": "PolyPhen-2",
         "sift": "SIFT", "REVEL": "REVEL", "phylop": "phyloP"}
VEPS = list(NAMES.values())
FAMILY = {
    "Structure": ["plddt", "rsasa", "foldx_ddg", "mobidb_score", "ss_helix", "ss_loop_coil", "ss_undefined",
                  "intra_chain_hydrogen_bond", "intra_chain_nonbonded_interaction", "intra_chain_salt_bridge",
                  "disulfide_bond", "af2bind_pocket", "druggability_score"],
    "Amino acid": ["nonpolar_neutral", "polar_neutral", "charged", "aromatic", "hydropathy", "molar_mass",
                   "delta_hydropathy", "delta_molar_mass"],
    "Domains and regions": ["domain", "region", "repeat", "motif", "zinc_finger", "compositional_bias",
                            "transmembrane", "intramembrane", "topological_domain", "signal", "transit_peptide",
                            "propeptide", "peptide", "chain"],
    "Sites and modifications": ["all_uniprot_sites", "acetylation", "methylation", "phosphorylation",
                                "SUMOylation", "ubiquitination", "glycosylation", "lipidation", "cross_link"],
}
FAM_OF = {f: k for k, v in FAMILY.items() for f in v}
NBIN = 5
rng = np.random.default_rng(6)
report = []


def say(s=""):
    print(s, flush=True)
    report.append(str(s))


# ---------------------------------------------------------------- 1. matrix
corr = pd.read_parquet(OUT / "c1_corr.parquet")
status = pd.read_parquet(OUT / "c1_status.parquet")
props = pd.read_parquet(OUT / "c1_gene_props.parquet").drop_duplicates("gene").set_index("gene")
FEATS = [c for c in corr.columns if c not in ("gene", "vsm")]
assert set(FEATS) == set(FAM_OF), set(FEATS) ^ set(FAM_OF)
corr["vsm"] = corr.vsm.map({**NAMES, "Random": "Random"})
corr = corr.drop_duplicates(["gene", "vsm"])
status = status.drop_duplicates(["gene", "feature"])
const = status.pivot(index="gene", columns="feature", values="constant")[FEATS].astype(bool)
genes = pd.Index(sorted(props.index[props.n >= 10].intersection(const.index)))
const = const.reindex(genes)


def vep_matrix(v):
    m = corr[corr.vsm == v].set_index("gene")[FEATS].reindex(genes)
    return m.mask(const & m.isna(), 0.0)


M = {v: vep_matrix(v) for v in VEPS + ["Random"]}
stack = np.stack([M[v].to_numpy() for v in VEPS])
undefined = np.isnan(stack).mean()
avg_raw = pd.DataFrame(np.nanmean(stack, axis=0), index=genes, columns=FEATS)


def fill_mean(df):
    return df.fillna(df.mean())


X0 = fill_mean(avg_raw)
say(f"== 1. Matrix: {len(genes):,} genes x {len(FEATS)} features x {len(VEPS)} methods")
say(f"   cells with a constant feature (set to 0): {const.to_numpy().mean():.1%}; "
    f"cells undefined after that (fewer than 10 rows with the feature): {undefined:.1%}")
und_f = pd.Series(np.isnan(stack).mean(axis=(0, 1)), FEATS).sort_values(ascending=False)
say("   most undefined features: " + ", ".join(f"{f} {x:.1%}" for f, x in und_f.head(5).items()))
const_f = const.mean().sort_values(ascending=False)
say("   most often constant: " + ", ".join(f"{f} {x:.0%}" for f, x in const_f.head(6).items()))

# ---------------------------------------------------------------- 2. consensus PCA
L0, S0, ev = pca(X0)
for p, anchor in [("PC1", "plddt"), ("PC2", "foldx_ddg")]:
    if L0.loc[anchor, p] < 0:
        L0[p] *= -1
        S0[p] *= -1
say("\n== 2. Consensus PCA")
say("   explained variance PC1-PC5: " + ", ".join(f"{x:.1%}" for x in ev.iloc[:5]))
for p in ["PC1", "PC2", "PC3", "PC4", "PC5"]:
    top = L0[p].abs().sort_values(ascending=False).index[:6]
    say(f"   {p}: " + ", ".join(f"{f} {L0.loc[f, p]:+.2f}" for f in top))
fam_load = pd.DataFrame({p: (L0[p] ** 2).groupby(FAM_OF).sum() for p in ["PC1", "PC2"]})
say("   share of squared loadings by family:\n" + fam_load.round(2).to_string())

# ---------------------------------------------------------------- 3. agreement between methods
say("\n== 3. Agreement between methods")
per_vep, sims = {}, {}
for v in VEPS + ["Random"]:
    Lv, _, _ = pca(fill_mean(M[v]))
    per_vep[v] = Lv
    mt = match(L0, Lv)
    sims[v] = {"sub5": subspace_similarity(L0, Lv, 5), "sub2": subspace_similarity(L0, Lv, 2),
               **{f"cos_{p}": mt.loc[p, "abs_cos"] for p in mt.index}}
sims = pd.DataFrame(sims).T
say(sims.round(2).to_string())
real = sims.loc[VEPS]
say(f"   {len(VEPS)} methods: 5-PC subspace similarity to consensus {real.sub5.min():.2f}-{real.sub5.max():.2f} "
    f"(median {real.sub5.median():.2f}); random score {sims.loc['Random', 'sub5']:.2f}")
say(f"   PC1 |cos| {real.cos_PC1.min():.2f}-{real.cos_PC1.max():.2f}, PC2 {real.cos_PC2.min():.2f}-"
    f"{real.cos_PC2.max():.2f}; random PC1 {sims.loc['Random', 'cos_PC1']:.2f}, PC2 {sims.loc['Random', 'cos_PC2']:.2f}")
pair = pd.DataFrame([[subspace_similarity(per_vep[a], per_vep[b], 5) for b in VEPS] for a in VEPS],
                    index=VEPS, columns=VEPS)
off = pair.to_numpy()[~np.eye(len(VEPS), dtype=bool)]
say(f"   pairwise 5-PC subspace similarity between methods: median {np.median(off):.2f}, range "
    f"{off.min():.2f}-{off.max():.2f}; mean per method, lowest: "
    + ", ".join(f"{v} {x:.2f}" for v, x in pair.where(~np.eye(len(VEPS), dtype=bool)).mean().nsmallest(3).items()))
rand_pair = [subspace_similarity(per_vep["Random"], per_vep[v], 5) for v in VEPS]
say(f"   random score vs each method: median {np.median(rand_pair):.2f}")

# variance decomposition on genes defined for every method and feature
ok = ~np.isnan(stack).any(axis=(0, 2))
Z = stack[:, ok, :]
Z = (Z - Z.mean(axis=(0, 1))) / Z.std(axis=(0, 1))
gene_eff = Z.mean(axis=0, keepdims=True)
meth_eff = Z.mean(axis=1, keepdims=True)
inter = Z - gene_eff - meth_eff
tot = (Z ** 2).sum()
say(f"   variance decomposition ({ok.sum():,} complete genes): shared gene x feature "
    f"{(gene_eff ** 2).sum() * len(VEPS) / tot:.1%}, method x feature {(meth_eff ** 2).sum() * ok.sum() / tot:.1%}, "
    f"method x gene x feature {(inter ** 2).sum() / tot:.1%}")

# ---------------------------------------------------------------- 4. robustness
say("\n== 4. Robustness of PC1 and PC2 (Hungarian |cos| to the baseline; 2-PC subspace similarity)")
rare = [f for f in FEATS if (~const[f] & avg_raw[f].notna()).mean() < 0.25]
variants = {
    "zero fill": avg_raw.fillna(0.0),
    "complete genes only": avg_raw.dropna(),
    f"without the {len(rare)} rare features": fill_mean(avg_raw.drop(columns=rare)),
    "without phyloP": fill_mean(pd.DataFrame(np.nanmean(stack[:-1], axis=0), index=genes, columns=FEATS)),
    "missingness mask added": pd.concat([X0, avg_raw.isna().astype(float).add_suffix("_na")
                                         .loc[:, lambda d: d.std() > 0]], axis=1),
}
rob = {}
for name, df in variants.items():
    L, _, _ = pca(df)
    mt = match(L0, L)
    rob[name] = {"PC1": mt.loc["PC1", "abs_cos"], "PC2": mt.loc["PC2", "abs_cos"],
                 "sub2": subspace_similarity(L0, L, 2), "n_genes": len(df)}
boot = []
for _ in range(100):
    L, _, _ = pca(X0.iloc[rng.integers(0, len(X0), len(X0))])
    mt = match(L0, L)
    boot.append((mt.loc["PC1", "abs_cos"], mt.loc["PC2", "abs_cos"], subspace_similarity(L0, L, 2)))
boot = np.array(boot)
rob["bootstrap genes (5th percentile, 100)"] = {"PC1": np.quantile(boot[:, 0], 0.05),
                                                 "PC2": np.quantile(boot[:, 1], 0.05),
                                                 "sub2": np.quantile(boot[:, 2], 0.05), "n_genes": len(X0)}
if CORR.exists():
    from common import gene_matrix, load_raw
    old = load_raw()
    old.columns = [c.lower() if c.lower() in FAM_OF else c for c in old.columns]
    Lold, _, _ = pca(gene_matrix(old))
    mt = match(L0, Lold)
    rob["previous version (43 features, 16 methods)"] = {"PC1": mt.loc["PC1", "abs_cos"],
                                                         "PC2": mt.loc["PC2", "abs_cos"],
                                                         "sub2": subspace_similarity(L0, Lold, 2), "n_genes": np.nan}
rob = pd.DataFrame(rob).T
say(f"   rare features: {', '.join(rare)}")
say(rob.round(3).to_string())
rob.to_csv(OUT / "c2_robustness.tsv", sep="\t")
boot345 = []
for _ in range(50):
    L, _, _ = pca(X0.iloc[rng.integers(0, len(X0), len(X0))])
    boot345.append(match(L0, L).abs_cos.to_numpy())
say("   bootstrap median |cos| PC1-PC5: " + ", ".join(f"{x:.2f}" for x in np.median(boot345, axis=0))
    + "; 5th percentile: " + ", ".join(f"{x:.2f}" for x in np.quantile(boot345, 0.05, axis=0)))
rare_L, _, _ = pca(variants[f"without the {len(rare)} rare features"])
say("   without rare features, |cos| PC1-PC5: " + ", ".join(f"{x:.2f}" for x in match(L0, rare_L).abs_cos))

# ---------------------------------------------------------------- 5. GO terms
say("\n== 5. GO terms (BP + MF, >= 100 genes)")
gp = gene_properties(genes)
core_genes = Path(os.environ.get("GGYM_BUNDLE", OUT.parents[3] / "ggym_data/2026.10.2")) / "core/genes.parquet"
core = pd.read_parquet(core_genes).set_index("ensg") if core_genes.exists() else None
cov = pd.DataFrame({"disorder_prop": gp.disorder_prop, "length_q": gp.length_q, "neff_q": gp.neff_q,
                    "frac_plddt_lt50": props.frac_disordered.reindex(genes),
                    "log_n_variants": np.log(props.n.reindex(genes))}, index=genes)
if core is not None:
    cov["loeuf"] = core.loeuf.reindex(genes)
    cov["shet"] = np.log(core.shet.reindex(genes))
miss = cov.isna()
covX = pd.concat([cov.fillna(cov.median()), miss.loc[:, miss.any()].astype(float).add_suffix("_missing")], axis=1)
terms = load_go(genes)
names = go_names()
pcs = S0[["PC1", "PC2"]]
resid = pd.DataFrame({p: pcs[p] - LinearRegression().fit(covX, pcs[p]).predict(covX) for p in pcs}, index=genes)
for p in pcs:
    say(f"   R2 of {p} on covariates: {LinearRegression().fit(covX, pcs[p]).score(covX, pcs[p]):.2f}")
z, auc = go_z(pcs, terms)
za, auca = go_z(resid, terms)
ntest = len(terms) * 2
from scipy.stats import norm  # noqa: E402

pcrit = 0.05 / ntest
zcrit = norm.isf(pcrit / 2)
say(f"   {len(terms)} terms; Bonferroni over {ntest} tests: |z| > {zcrit:.2f}")
for p in pcs:
    say(f"   {p}: significant {int((z[p].abs() > zcrit).sum())} raw, {int((za[p].abs() > zcrit).sum())} after "
        f"adjustment; |AUC - 0.5| > 0.1 in {int(((auca[p] - 0.5).abs() > 0.1).sum())} adjusted terms")
say(f"   terms significant on PC1 or PC2 after adjustment: {int(((za.abs() > zcrit).any(axis=1)).sum())} "
    f"of {len(terms)}")
go_tab = pd.DataFrame({"term": names.reindex(z.index), "n_genes": [terms[t].size for t in z.index],
                       "auc_PC1": auc.PC1, "auc_PC1_adj": auca.PC1, "z_PC1_adj": za.PC1,
                       "auc_PC2": auc.PC2, "auc_PC2_adj": auca.PC2, "z_PC2_adj": za.PC2})
for p in pcs:
    s = go_tab.sort_values(f"auc_{p}_adj")
    say(f"   {p} low: " + "; ".join(f"{r.term} ({r[f'auc_{p}_adj']:.2f})" for _, r in s.head(5).iterrows()))
    say(f"   {p} high: " + "; ".join(f"{r.term} ({r[f'auc_{p}_adj']:.2f})" for _, r in s.tail(5).iloc[::-1].iterrows()))

# ---------------------------------------------------------------- 6. performance along the axes
say("\n== 6. Performance along the axes")
cnt = pd.read_parquet(OUT / "c1_counts.parquet").drop_duplicates(["gene", "score"])


def cube(col, scores):
    return cnt.pivot(index="gene", columns="score", values=col).reindex(index=genes, columns=scores).to_numpy(float)


codes = list(NAMES)
O, E = cube("obs", ["AM"])[:, 0], cube("exp", ["AM"])[:, 0]
NP, NN = cube("n_pos", ["AM"])[:, 0], cube("n_neg", ["AM"])[:, 0]
OT, ET, PT, NT = (cube(c, codes) for c in ["obs_top", "exp_top", "pos_top", "neg_top"])


def dep_of(m):
    return 1 - (OT[m].sum(0) / ET[m].sum(0)) / (O[m].sum() / E[m].sum())


def enr_of(m):
    return (PT[m].sum(0) / NP[m].sum()) / (NT[m].sum(0) / NN[m].sum())


def bins(x, n=NBIN):
    return pd.qcut(pd.Series(x).rank(method="first"), n, labels=False).to_numpy()


all_dep = dep_of(np.ones(len(genes), bool))
say("   within-gene depletion, all genes: " + ", ".join(f"{v} {d:.3f}" for v, d in
                                                     sorted(zip(VEPS, all_dep), key=lambda t: -t[1])))
say(f"   balanced ClinVar variants on these genes: {int(NP.sum())} P/LP, {int(NN.sum())} B/LB")


def interaction(x):
    r = x - x.mean(0, keepdims=True) - x.mean(1, keepdims=True) + x.mean()
    return float((r ** 2).mean())


quint_rows = []
for axis, x in [("PC1", S0.PC1.to_numpy()), ("PC2", S0.PC2.to_numpy()),
                ("pLDDT SD", props.plddt_sd.reindex(genes).to_numpy())]:
    okx = np.isfinite(x)
    b = np.full(len(genes), -1)
    b[okx] = bins(x[okx])
    dep = np.array([dep_of(b == k) for k in range(NBIN)])
    enr = np.array([enr_of(b == k) for k in range(NBIN)])
    grad = dep.mean(1)[-1] - dep.mean(1)[0]
    null = []
    for _ in range(500):
        bp = b.copy()
        bp[okx] = b[okx][rng.permutation(okx.sum())]
        dp = np.array([dep_of(bp == k) for k in range(NBIN)])
        null.append((abs(dp.mean(1)[-1] - dp.mean(1)[0]), interaction(dp)))
    null = np.array(null)
    ranks = pd.DataFrame(dep, columns=VEPS).rank(axis=1, ascending=False)
    say(f"   {axis} quintiles: mean depletion " + " ".join(f"{v:.3f}" for v in dep.mean(1))
        + f" (q5/q1 {dep.mean(1)[-1] / dep.mean(1)[0]:.2f}x, permutation p = "
          f"{(1 + (null[:, 0] >= abs(grad)).sum()) / 501:.3f})")
    say(f"      rank correlation q1 vs q5 {spearmanr(dep[0], dep[-1]).statistic:+.2f}; min over quintile pairs "
        f"{min(spearmanr(dep[i], dep[j]).statistic for i in range(NBIN) for j in range(i + 1, NBIN)):+.2f}; "
        f"interaction ratio to null {interaction(dep) / np.median(null[:, 1]):.1f} "
        f"(p = {(1 + (null[:, 1] >= interaction(dep)).sum()) / 501:.3f})")
    say("      best method per quintile: " + ", ".join(ranks.idxmin(axis=1)) + "; AlphaMissense rank: "
        + " ".join(str(int(r)) for r in ranks["AlphaMissense"]))
    say("      top-3 per quintile: " + " | ".join(", ".join(ranks.iloc[k].nsmallest(3).index) for k in range(NBIN)))
    say("      balanced ClinVar mean enrichment " + " ".join(f"{v:.1f}" for v in np.nanmean(enr, 1))
        + "; P/LP per quintile " + " ".join(str(int(NP[b == k].sum())) for k in range(NBIN))
        + f"; rank correlation q1 vs q5 {spearmanr(enr[0], enr[-1], nan_policy='omit').statistic:+.2f}")
    for k in range(NBIN):
        for j, v in enumerate(VEPS):
            quint_rows.append({"axis": axis, "quintile": k + 1, "vep": v, "depletion": dep[k, j],
                               "clinvar_enrichment": enr[k, j]})
pd.DataFrame(quint_rows).to_csv(OUT / "fig62_quintiles.tsv", sep="\t", index=False)

b1 = bins(S0.PC1.to_numpy())
dep1 = np.array([dep_of(b1 == k) for k in range(NBIN)])
say(f"   feature utility (|Spearman| over the {len(VEPS)} methods of tracking vs depletion), all genes and per PC1 quintile:")
for f in ["rsasa", "plddt", "foldx_ddg", "delta_hydropathy", "delta_molar_mass", "mobidb_score", "hydropathy",
          "molar_mass"]:
    T = pd.DataFrame({v: M[v][f] for v in VEPS})
    vals = [abs(spearmanr(T.mean().to_numpy(), all_dep).statistic)]
    vals += [abs(spearmanr(T[b1 == k].mean().to_numpy(), dep1[k]).statistic) for k in range(NBIN)]
    say(f"      {f:<18} all {vals[0]:.2f} | " + " ".join(f"{v:.2f}" for v in vals[1:]))

# within disorder quartiles
dq = bins(props.frac_disordered.reindex(genes).to_numpy(), 4)
say("   PC1 gradient within quartiles of the fraction of residues with pLDDT < 50 (mean depletion, PC1 quartiles):")
for k in range(4):
    sel = np.flatnonzero(dq == k)
    pb = bins(S0.PC1.to_numpy()[sel], 4)
    say(f"      disorder q{k + 1}: " + " ".join(f"{dep_of(np.isin(np.arange(len(genes)), sel[pb == j])).mean():.3f}"
                                             for j in range(4)))

# ---------------------------------------------------------------- 7. structure vs composition
say("\n== 7. Structure vs amino-acid composition (PC1 quintiles)")
comp = [f"frac_{k}" for k in ["nonpolar_neutral", "polar_neutral", "charged", "aromatic"]]
pg = props.reindex(genes)
say("   composition by PC1 quintile:\n" + pg[comp].groupby(b1).mean().rename(index=lambda k: f"q{k + 1}")
    .round(3).to_string())
say("   Spearman with PC1: " + ", ".join(f"{c} {spearmanr(pg[c], S0.PC1).statistic:+.2f}" for c in comp)
    + f", pLDDT SD {spearmanr(pg.plddt_sd, S0.PC1, nan_policy='omit').statistic:+.2f}")


def feat_dep(f, m):
    sub = cnt[cnt.score == f"feat:{f}"].set_index("gene").reindex(genes)
    s = sub[m]
    return 1 - (s.obs_top.sum() / s.exp_top.sum()) / (s.obs_cov.sum() / s.exp_cov.sum())


feat_rows = []
for f, kind in [("delta_hydropathy", "amino acid"), ("delta_molar_mass", "amino acid"), ("charged", "amino acid"),
                ("rsasa", "structure"), ("plddt", "structure"), ("foldx_ddg", "structure")]:
    vals = [feat_dep(f, b1 == k) for k in range(NBIN)]
    say(f"   {f:<18} ({kind:<10}) " + " ".join(f"{v:.3f}" for v in vals) + f"   q5-q1 {vals[-1] - vals[0]:+.3f}")
    feat_rows += [{"feature": f, "kind": kind, "quintile": k + 1, "depletion": v} for k, v in enumerate(vals)]
feat_rows += [{"feature": "methods (mean)", "kind": "methods", "quintile": k + 1, "depletion": v}
              for k, v in enumerate(dep1.mean(1))]
pd.DataFrame(feat_rows).to_csv(OUT / "fig62_features.tsv", sep="\t", index=False)
say("   methods (mean)                 " + " ".join(f"{v:.3f}" for v in dep1.mean(1))
    + f"   q5-q1 {dep1.mean(1)[-1] - dep1.mean(1)[0]:+.3f}")
y = np.log(np.clip((OT.sum(1) / ET.sum(1)) / (O / E), 1e-3, None))
w = ET.mean(1)
okr = np.isfinite(y) & (O > 0) & pg.plddt_sd.notna().to_numpy()
Xc = pg[comp].fillna(pg[comp].median()).to_numpy()
for nm, Xr in [("composition", Xc), ("PC1", S0[["PC1"]].to_numpy()),
               ("pLDDT SD", pg[["plddt_sd"]].to_numpy()), ("composition + PC1", np.column_stack([Xc, S0.PC1]))]:
    r2 = LinearRegression().fit(Xr[okr], y[okr], sample_weight=w[okr]).score(Xr[okr], y[okr], sample_weight=w[okr])
    say(f"   weighted R2 of gene-level relative O/E in the top 5% on {nm}: {r2:.3f}")

# ---------------------------------------------------------------- 8. GO terms and performance
say("\n== 8. GO terms and performance")
rows = []
for t, idx in terms.items():
    m = np.zeros(len(genes), bool)
    m[idx] = True
    d = dep_of(m)
    r = pd.Series(d, VEPS).rank(ascending=False)
    rows.append({"go_id": t, "term": names.get(t, t), "n_genes": idx.size, "mean_depletion": d.mean(),
                 "best": r.idxmin(), "am_rank": int(r["AlphaMissense"]), "auc_PC1": auc.loc[t, "PC1"],
                 **{f"dep_{v}": x for v, x in zip(VEPS, d)}})
gt = pd.DataFrame(rows).sort_values("mean_depletion")
gt.to_csv(OUT / "fig62_go.tsv", sep="\t", index=False)
say(f"   {len(gt)} terms; mean depletion {gt.mean_depletion.min():.3f}-{gt.mean_depletion.max():.3f}; "
    f"Spearman with PC1 AUC {spearmanr(gt.mean_depletion, gt.auc_PC1).statistic:+.2f}")
say("   best method: " + ", ".join(f"{k} {v}" for k, v in gt.best.value_counts().items())
    + f"; AlphaMissense in the top 3 in {(gt.am_rank <= 3).mean():.0%}")
say("   hardest: " + "; ".join(f"{r.term} {r.mean_depletion:.2f}" for _, r in gt.head(6).iterrows()))
say("   easiest: " + "; ".join(f"{r.term} {r.mean_depletion:.2f}" for _, r in gt.tail(6).iloc[::-1].iterrows()))
rk = gt[[f"dep_{v}" for v in VEPS]].rank(axis=1, ascending=False)
say("   median rank per method across terms: " + ", ".join(f"{v} {rk[f'dep_{v}'].median():.0f}" for v in VEPS))

# ---------------------------------------------------------------- figure tables
pd.DataFrame({"feature": FEATS, "family": [FAM_OF[f] for f in FEATS], "PC1": L0.PC1.reindex(FEATS),
              "PC2": L0.PC2.reindex(FEATS), "mean_corr": X0.mean().reindex(FEATS)}).to_csv(
    OUT / "fig61_loadings.tsv", sep="\t", index=False)
pair.to_csv(OUT / "fig61_similarity.tsv", sep="\t")
sims.to_csv(OUT / "fig61_matched.tsv", sep="\t")
pd.DataFrame({v: per_vep[v][["PC1", "PC2"]].stack() for v in VEPS}).to_csv(OUT / "c2_per_method_loadings.tsv",
                                                                         sep="\t")
S0[["PC1", "PC2"]].to_csv(OUT / "c2_gene_scores.tsv", sep="\t")
go_tab.to_csv(OUT / "c2_go_axes.tsv", sep="\t")
(OUT / "c2_report.txt").write_text("\n".join(report))
