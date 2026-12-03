"""A model's view of data 2026.12.1: the same bundle with the expected counts of one model in the columns that
`ggym` reads, so that the manuscript's pipeline runs unchanged on it.

  gnomad_exp   <- gnomad{SUFFIX}_exp    (new cohort: the gnomAD depletion benchmark)
  train_exp    <- train{SUFFIX}_exp     (old cohort: the CHIVES training target)
  {dd,asd,chd}_oe_exp <- {..}_oe{DENOVO}_exp   (de novo observed / expected)
The alternative count columns are dropped; observed counts and every other column are unchanged. With empty SUFFIX
and DENOVO the view holds the data of 2026.11.1 (the manuscript's).

Usage: python make_view.py BASE_VERSION_DIR DST_DIR MODEL SUFFIX DENOVO
"""

import hashlib
import json
import shutil
import sys
import time
from pathlib import Path

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

ORIGINAL = ["gnomad_obs", "gnomad_exp", "train_obs", "train_exp", "gnomad_v1_obs", "gnomad_v1_exp", "train_v1_obs",
            "train_v1_exp", "dd_oe_obs", "dd_oe_exp", "asd_oe_obs", "asd_oe_exp", "chd_oe_obs", "chd_oe_exp"]


def md5(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def main(base: Path, dst: Path, model: str, suffix: str, denovo: str) -> None:
    t0 = time.time()
    if dst.exists():
        shutil.rmtree(dst)  # an unfinished view of this script
    shutil.copytree(base / "core", dst / "core")
    (dst / "full/universe").mkdir(parents=True)
    for f in (base / "full").iterdir():
        if f.is_file():
            shutil.copy2(f, dst / "full" / f.name)
    man = json.loads((base / "full/manifest.json").read_text())
    swap = {"gnomad_exp": f"gnomad{suffix}_exp", "train_exp": f"train{suffix}_exp",
            **{f"{d}_oe_exp": f"{d}_oe{denovo}_exp" for d in ("dd", "asd", "chd")}}
    extra = [c for c in man["counts"] if c not in ORIGINAL]
    rows = []
    for p in man["partitions"]:
        tbl = pq.read_table(base / "full" / p["file"])
        for col, src in swap.items():
            old, new = tbl[col], tbl[src]
            assert pc.all(pc.equal(pc.is_valid(old), pc.is_valid(new))).as_py(), (p["file"], col)
            if src != col:
                o = tbl[col.replace("_exp", "_obs")]
                assert pc.all(pc.equal(pc.fill_null(o, -1), pc.fill_null(tbl[src.replace("_exp", "_obs")], -1))).as_py()
            rows.append({"chrom": p["chrom"], "column": col, "source": src, "rows": tbl.num_rows,
                         "with_value": tbl.num_rows - new.null_count, "sum_before": pc.sum(old).as_py(),
                         "sum_view": pc.sum(new).as_py(),
                         "max_abs_log_ratio": pc.max(pc.abs(pc.ln(pc.divide(pc.cast(new, pa.float64()),
                                                                           pc.cast(old, pa.float64()))))).as_py()})
            tbl = tbl.set_column(tbl.schema.get_field_index(col), col, pc.cast(new, old.type))
        tbl = tbl.drop_columns(extra)
        pq.write_table(tbl, dst / "full" / p["file"], compression="zstd", row_group_size=500_000)
        print(f"  {p['chrom']}: {tbl.num_rows:,} rows, {tbl.num_columns} columns ({time.time() - t0:.0f}s)", flush=True)
    view = {"model": model, "base": man["data_version"], "columns": swap, "written": time.strftime("%Y-%m-%d %H:%M:%S")}
    for part in ("core", "full"):
        m = json.loads((dst / part / "manifest.json").read_text())
        m["view"] = view
        if part == "full":
            m["counts"] = ORIGINAL
        m["files"] = {str(f.relative_to(dst / part)): {"bytes": f.stat().st_size, "md5": md5(f)}
                      for f in sorted((dst / part).rglob("*")) if f.is_file() and f.name != "manifest.json"}
        (dst / part / "manifest.json").write_text(json.dumps(m, indent=2))
    (dst / "view.json").write_text(json.dumps(view, indent=2))
    cols = list(rows[0])
    (dst / "view_checks.tsv").write_text("\n".join(["\t".join(cols)] + ["\t".join(str(r[c]) for c in cols)
                                                                       for r in rows]) + "\n")
    tot = {}
    for r in rows:
        a = tot.setdefault(r["column"], [0.0, 0.0])
        a[0] += r["sum_before"] or 0.0
        a[1] += r["sum_view"] or 0.0
    for c, (a, b) in tot.items():
        print(f"{c} <- {swap[c]}: total expected {a:,.0f} -> {b:,.0f} (x{b / a:.4f})")
    print(f"view written ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), *sys.argv[3:6])
