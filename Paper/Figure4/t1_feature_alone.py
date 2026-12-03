"""Test 1: each feature used alone as a score (within-gene top 5%), against how much the methods track it."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

# Folder holding c1_counts.parquet and c1_corr.parquet, the per-gene tables written by
# ../pipeline/models_2026_12/vm/payload/note6/analyses/c1_main_corr.py (too large for this repository).
R = "note6_results/"
cnt = pd.read_parquet(R + "c1_counts.parquet").drop_duplicates(["gene", "score"])
corr = pd.read_parquet(R + "c1_corr.parquet")

g = cnt.groupby("score")[["obs_top", "exp_top", "obs_cov", "exp_cov", "pos_top", "neg_top"]].sum()
am = cnt[cnt.score == "AM"]
NP, NN = am.n_pos.sum(), am.n_neg.sum()
dep = 1 - (g.obs_top / g.exp_top) / (g.obs_cov / g.exp_cov)
enr = (g.pos_top / NP) / (g.neg_top / NN)

feats = [c for c in corr.columns if c not in ("gene", "vsm")]
meths = [m for m in corr.vsm.unique() if m != "Random"]
track = corr[corr.vsm.isin(meths)].groupby("vsm")[feats].mean().abs()   # method x feature, |mean within-gene rho|
med_track = track.median()

# utility as in Fig. 4D/E (|Spearman over methods of tracking vs method depletion|)
mdep = dep.reindex([s for s in g.index if not s.startswith("feat:") and s != "Random"])
print("methods in counts:", list(mdep.index))
print("methods in corr:", meths)

util = pd.Series({f: abs(spearmanr(track.loc[meths, f], mdep[meths]).statistic) for f in feats})
signed_track = corr[corr.vsm.isin(meths)].groupby("vsm")[feats].mean()
t = pd.DataFrame({"dep_alone": dep.reindex([f"feat:{f}" for f in feats]).to_numpy(),
                  "cv_enr_alone": enr.reindex([f"feat:{f}" for f in feats]).to_numpy(),
                  "med_track": med_track[feats].to_numpy(), "max_track": track[feats].max().to_numpy(),
                  "utility": util[feats].to_numpy()}, index=feats)
pd.set_option("display.width", 200)
print(t.sort_values("dep_alone", ascending=False).round(3).to_string())
print("\nmethods: within-gene depletion", mdep.sort_values().round(3).to_dict())
print("\nSpearman over features:")
for a, b in [("dep_alone", "utility"), ("dep_alone", "med_track"), ("utility", "med_track"), ("dep_alone", "cv_enr_alone")]:
    print(f"  {a} vs {b}: {spearmanr(t[a], t[b], nan_policy='omit').statistic:+.2f}")
t.to_csv("t1_features.tsv", sep="\t")
