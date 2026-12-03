"""Summarise test 3 and add the DDD and new balanced ClinVar enrichments to t1_features.tsv as t3_features.tsv."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

c = pd.read_parquet("t3_counts.parquet").groupby(["label", "score"])[["pos_top", "neg_top", "n_pos", "n_neg"]].sum()
enr = (c.pos_top / c.n_pos) / (c.neg_top / c.n_neg)
se = np.sqrt(1 / c.pos_top - 1 / c.n_pos + 1 / c.neg_top - 1 / c.n_neg)
lo, hi = np.exp(np.log(enr) - 1.96 * se), np.exp(np.log(enr) + 1.96 * se)
tab = pd.DataFrame({"enr": enr, "lo": lo, "hi": hi, "pos_top": c.pos_top, "neg_top": c.neg_top}).reset_index()
print("totals:", c.groupby(level=0)[["n_pos", "n_neg"]].max().to_dict())

t = pd.read_csv("t1_features.tsv", sep="\t", index_col=0)
for L, col in [("y__dd", "ddd_enr_alone"), ("y__clinvar_balanced", "cv_enr_alone_v11")]:
    s = tab[tab.label == L].set_index("score")
    t[col] = s.enr.reindex([f"feat:{f}" for f in t.index]).to_numpy()
    t[col + "_lo"] = s.lo.reindex([f"feat:{f}" for f in t.index]).to_numpy()
    t[col + "_hi"] = s.hi.reindex([f"feat:{f}" for f in t.index]).to_numpy()
    m = s[~s.index.str.startswith("feat:")]
    print(f"\n{L} methods:", m.enr.sort_values(ascending=False).round(2).to_dict())
t.to_csv("t3_features.tsv", sep="\t")
pd.set_option("display.width", 200)
cols = ["dep_alone", "cv_enr_alone", "cv_enr_alone_v11", "ddd_enr_alone", "ddd_enr_alone_lo", "ddd_enr_alone_hi",
        "med_track"]
print("\n", t.sort_values("ddd_enr_alone", ascending=False)[cols].head(16).round(2).to_string())
for a, b in [("dep_alone", "ddd_enr_alone"), ("cv_enr_alone_v11", "ddd_enr_alone"), ("cv_enr_alone", "cv_enr_alone_v11"),
             ("med_track", "ddd_enr_alone")]:
    print(f"Spearman {a} vs {b}: {spearmanr(t[a], t[b], nan_policy='omit').statistic:+.2f}")
print("ranks of delta_hydropathy:", {k: int(t[k].rank(ascending=False)["delta_hydropathy"])
                                     for k in ["dep_alone", "cv_enr_alone_v11", "ddd_enr_alone"]})
