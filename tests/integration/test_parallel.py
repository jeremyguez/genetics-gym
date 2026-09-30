"""Model fits spread over worker processes give the numbers of a single in-process run."""

from __future__ import annotations

import numpy as np
import polars as pl
import pytest

import geneticsgym as gg
from geneticsgym import parallel, resources

pytestmark = pytest.mark.slow


def _budget(monkeypatch, threads: int) -> None:
    monkeypatch.setattr(resources, "_BUDGET", resources.Budget(threads=threads, max_memory=8 * 1024**3))


def _square(i: int) -> float:
    return float(parallel.ARRAYS["x"][i] ** 2 + parallel.PARAMS["k"])


def test_run_shares_arrays_and_params(monkeypatch):
    x = np.arange(10, dtype=np.float64)
    for threads in (1, 8):
        _budget(monkeypatch, threads)
        out = list(parallel.run(_square, range(10), {"x": x}, 1 << 20, {"k": 1.0}, ordered=True))
        assert out == [v * v + 1.0 for v in x]
    assert not parallel.ARRAYS and not parallel.PARAMS


def test_fits_match_across_worker_counts(bundle_root, outdir, monkeypatch):
    runs = {}
    for threads in (1, 8):
        _budget(monkeypatch, threads)
        sh = gg.explain(["AM", "popEVE"], vs=[], genes=60, shapley=True,
                        shapley_features=["rsasa", "foldx_ddg", "plddt"], out=outdir / f"explain{threads}",
                        figures=False)["shapley"]
        lo = gg.chives_lomo(methods=["AM", "popEVE", "sift"], seeds=[0, 1], fit_cap=30_000, max_iter=10,
                            out=outdir / f"lomo{threads}", figures=False)["lomo"]
        tr = gg.chives_train(name=f"C{threads}", methods=["AM", "popEVE"], max_iter=10, folds=3, fit_cap=30_000,
                             mode="oof", out=outdir / f"train{threads}", figures=False)
        scores = pl.read_parquet(tr.params["score_file"])["score"].to_numpy()
        runs[threads] = (sh.sort("method", "feature")["value"].to_numpy(),
                         lo.sort("method").select("alone", "without", "complete").to_numpy(), scores)
    for a, b in zip(runs[1], runs[8]):
        np.testing.assert_allclose(a, b, rtol=1e-6, atol=1e-9)
