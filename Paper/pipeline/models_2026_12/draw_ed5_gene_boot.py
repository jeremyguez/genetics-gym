"""Extended Data Fig. 5 of manuscript v3: panel c with the bootstrap of genes (results/MODEL/gene_boot/decompose,
10,000 replicates) instead of the bootstrap of variants of v2.3. The other panels are unchanged.

The script and the tables of the v2.3 figure (main_2026_11/reorg_check/figures/ed5) are copied into
figures/MODEL/v23/_work/ed5, data/correlations.tsv is rewritten from the gene-level results, and the P labels are
adapted to 10,000 replicates. No file of manuscript v2.3 is modified.

Usage: python draw_ed5_gene_boot.py MODEL
"""

import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "main_2026_11/reorg_check/figures/ed5"
DATASETS = ["dd", "asd", "chd", "asc", "schema", "epi25", "clinvar", "fine_mapped"]  # the eight of the figure
OLD_LABEL = 'p_lab = ifelse(p_boot <= 2 / 1001 + 1e-9, "P < 0.002", sprintf("P = %s", signif(p_boot, 2))))'
NEW_LABEL = ('p_lab = ifelse(p_boot < 0.001, "P < 0.001", '
             'ifelse(p_boot < 0.1, sprintf("P = %.3f", p_boot), sprintf("P = %.2f", p_boot))))')


def main(model: str):
    res = HERE / "results" / model / "gene_boot/decompose"
    work = HERE / "figures" / model / "v23/_work/ed5"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    for f in SRC.glob("*.R"):
        shutil.copy(f, work / f.name)
    shutil.copytree(SRC / "data", work / "data")

    old = pd.read_csv(SRC / "data/correlations.tsv", sep="\t")
    new = pd.concat([pd.read_csv(res / f"correlations_{d}_gene.tsv", sep="\t") for d in DATASETS])
    assert (new["n_boot"] == 10000).all() and (new["unit"] == "gene").all()
    both = old.merge(new, on=["dataset", "component"], suffixes=("_old", ""))
    assert len(both) == len(old) == len(new) == 24
    assert (both["pearson_r"] - both["pearson_r_old"]).abs().max() < 1e-6, "observed correlations differ from v2.3"
    new.to_csv(work / "data/correlations.tsv", sep="\t", index=False)

    script = work / "ed5_compact.R"
    text = script.read_text()
    assert text.count(OLD_LABEL) == 1
    script.write_text(text.replace(OLD_LABEL, NEW_LABEL))
    subprocess.run(["Rscript", str(script)], check=True, cwd=work)
    out = HERE / "figures" / model / "v23/ed5.png"
    shutil.copy(work / "ed5_compact.png", out)
    print("wrote", out)


if __name__ == "__main__":
    main(sys.argv[1])
