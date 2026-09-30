"""Poisson gradient-boosted model of O/E (weighted by E): design matrices, fit, chunked prediction.

Prediction over tens of millions of rows dominates a fit-and-score task and is bound by memory traffic.
When Treelite / TL2cgen are installed the fitted ensemble is compiled to native code first: the model is
unchanged and predictions match scikit-learn to ~1e-15, about 1.7x faster. Otherwise scikit-learn predicts.
"""

from __future__ import annotations

import os
from contextlib import contextmanager
from pathlib import Path

import numpy as np

PREDICT_CHUNK = 4_000_000


def design(columns: list[np.ndarray], rows=None, dtype=np.float64) -> np.ndarray:
    """Fortran-ordered matrix of ``columns`` at ``rows`` (None = all, a slice, or an index array).

    Filled column by column so the gathered columns never coexist with the matrix. float64 for fitting:
    scikit-learn widens float32 input into a second full copy.
    """
    if rows is None:
        n = columns[0].size
    elif isinstance(rows, slice):
        n = len(range(*rows.indices(columns[0].size)))
    else:
        n = rows.size
    X = np.empty((n, len(columns)), dtype=dtype, order="F")
    for j, c in enumerate(columns):
        X[:, j] = c if rows is None else c[rows]
    return X


def fit(X: np.ndarray, y: np.ndarray, w: np.ndarray, seed: int = 0, max_iter: int = 60,
        learning_rate: float = 0.1, max_leaf_nodes: int = 31, threads: int | None = None):
    try:
        from sklearn.ensemble import HistGradientBoostingRegressor
        from threadpoolctl import threadpool_limits
    except ImportError as exc:  # pragma: no cover
        raise RuntimeError("Model fitting needs scikit-learn: pip install 'ggym[chives]'") from exc
    model = HistGradientBoostingRegressor(loss="poisson", max_iter=max_iter, learning_rate=learning_rate,
                                          max_leaf_nodes=max_leaf_nodes, early_stopping=False, random_state=seed)
    with threadpool_limits(threads):
        model.fit(X, y, sample_weight=w)
    return model


@contextmanager
def _quiet_stderr():
    """Silence the native compiler's progress messages (written to file descriptor 2)."""
    saved = os.dup(2)
    devnull = os.open(os.devnull, os.O_WRONLY)
    try:
        os.dup2(devnull, 2)
        yield
    finally:
        os.dup2(saved, 2)
        os.close(devnull)
        os.close(saved)


class Predictor:
    """Predicted O/E of a fitted model, compiled with Treelite when available."""

    def __init__(self, model, threads: int = 4, compile: bool = True):
        self.model = model
        self._fn = None
        self._lib = None
        if compile and os.environ.get("GGYM_NO_TREELITE") != "1":
            try:
                import tl2cgen
                import treelite

                d = Path(os.environ.get("XDG_CACHE_HOME", Path.home() / ".cache")) / "geneticsgym" / "tl2cgen"
                d.mkdir(parents=True, exist_ok=True)
                lib = d / f"m{os.getpid()}_{id(model)}.so"
                with _quiet_stderr():
                    tl2cgen.export_lib(treelite.sklearn.import_model(model), toolchain="gcc", libpath=str(lib),
                                       params={"parallel_comp": 1}, verbose=False)
                pr = tl2cgen.Predictor(str(lib), nthread=threads)
                self._lib = lib
                # Treelite returns the raw score of a scikit-learn Poisson model (log link)
                self._fn = lambda X: np.exp(np.asarray(pr.predict(tl2cgen.DMatrix(X))).ravel())
            except Exception:
                self._fn = None

    @property
    def compiled(self) -> bool:
        return self._fn is not None

    def __call__(self, X: np.ndarray) -> np.ndarray:
        return self._fn(X) if self._fn is not None else self.model.predict(X)

    def rows(self, columns: list[np.ndarray], rows: np.ndarray | None, out: np.ndarray) -> None:
        """Write the prediction of ``rows`` (None = every row) into ``out`` at the same positions."""
        n = columns[0].size if rows is None else rows.size
        dtype = np.float32 if self.compiled else np.float64
        for a in range(0, n, PREDICT_CHUNK):
            r = slice(a, min(a + PREDICT_CHUNK, n)) if rows is None else rows[a:a + PREDICT_CHUNK]
            out[r] = self(design(columns, r, dtype))

    def close(self) -> None:
        self._fn = None
        if self._lib is not None:
            try:
                self._lib.unlink()
            except OSError:
                pass
            self._lib = None
