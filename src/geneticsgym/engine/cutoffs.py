"""Operating points for each merge scheme.

* outer : each method's own genome-wide cutoff (all rows it scores)
* inner : cutoff over the universe rows scored by every compared method
* h2h   : cutoff over the universe rows scored by both methods of the pair

Exact inner / head-to-head cutoffs for arbitrary method sets need the full
bundle. The core bundle stores them for the published predictors (all 18 for
inner, every pair for h2h at q = 0.90, 0.95, 0.99); otherwise the method's own
genome-wide cutoff is used and a warning says so.

With ``per_variant="max"`` every cutoff is computed on the collapsed universe
(one value per variant and method; inner / pair sets are the variants scored on
any of their rows), which needs the full bundle; without it the stored cutoffs,
computed on (variant, gene) rows, are used with a warning.

Cutoff scope: the cutoffs above are ``genome`` cutoffs. A benchmark with ``cutoff_scope: dataset``
(Genebass, fine-mapped GWAS: variants far more common than the missense background, so that few pass
a genome-wide top 5%) takes them over its own variants instead, cases and controls together, on the
same rows as each merge scheme: the variants the method scores (outer), those every compared method
scores (inner), those both methods of the pair score (h2h).
"""

from __future__ import annotations

import threading
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from geneticsgym import resources
from geneticsgym.engine import pervariant
from geneticsgym.log import info, warn
from geneticsgym.methods.aligned import BuiltinData, MethodData
from geneticsgym.metrics.cutoffs import cutoffs_from_values

SCOPES = ("genome", "dataset")


def cutoff_scope(ds, override: str | None = None) -> str:
    """Scope of the top-q cutoffs on dataset ``ds``: ``override`` when given, else the dataset's own."""
    scope = override or ds.meta.get("cutoff_scope") or "genome"
    if scope not in SCOPES:
        raise ValueError(f"cutoff_scope must be one of {', '.join(SCOPES)} (got {scope!r} for {ds.name})")
    return scope


def dataset_cutoff(values: np.ndarray, q: float) -> float:
    """The top-q cutoff over the benchmark rows given (``cutoff_scope: dataset``)."""
    return cutoffs_from_values(values, [q])[q]


class CutoffResolver:
    def __init__(self, mdatas: list[MethodData], bundle, per_variant: str = "none"):
        self.mdatas = {md.name: md for md in mdatas}
        self.bundle = bundle
        self.collapse = pervariant.check(per_variant) == "max"
        self._arrays: dict[str, np.ndarray] = {}
        self._scored: dict[str, np.ndarray] = {}
        self._outer: dict[tuple, float] = {}
        self._inner: dict[tuple, float] = {}
        self._pair: dict[tuple, float] = {}
        self._lock = threading.Lock()

    @property
    def _stored_ok(self) -> bool:
        """Stored cutoffs are on (variant, gene) rows: exact unless they must be recomputed per variant."""
        if self.collapse and not self.bundle.has_full:
            warn("per_variant=max: cutoffs on one value per variant need the full bundle; using the stored "
                 "cutoffs, computed on (variant, gene) rows.")
        return not (self.collapse and self.bundle.has_full)

    def _universe(self, name: str) -> np.ndarray:
        with self._lock:
            if name not in self._arrays:
                md = self.mdatas[name]
                self._arrays[name] = pervariant.collapsed_universe(md) if self.collapse else md.universe()
            return self._arrays[name]

    def _mask(self, name: str) -> np.ndarray:
        """Universe rows a method scores (with ``per_variant="max"``: every row of the variants it scores)."""
        u = self._universe(name)
        if not self.collapse:
            return np.isfinite(u)
        with self._lock:
            if name not in self._scored:
                self._scored[name] = pervariant.scored_rows(u, pervariant.universe_groups(self.bundle))
            return self._scored[name]

    def _values(self, name: str, mask: np.ndarray) -> np.ndarray:
        u = self._universe(name)
        return u[mask & np.isfinite(u)] if self.collapse else u[mask]

    def prepare_pairs(self, pairs: list[tuple[str, str]], qs: list[float]) -> None:
        """Compute, before any threaded evaluation, the pair cutoffs the bundle does not store."""
        todo = []
        for a, b in pairs:
            ma, mb = self.mdatas[a], self.mdatas[b]
            for q in qs:
                if (a, b, q) in self._pair:
                    continue
                if isinstance(ma, BuiltinData) and isinstance(mb, BuiltinData) and self._stored_ok:
                    ca, cb = ma.stored_pair_cutoff(b, q), mb.stored_pair_cutoff(a, q)
                    if ca is not None and cb is not None:
                        self._pair[(a, b, q)], self._pair[(b, a, q)] = ca, cb
                        continue
                todo.append((a, b))
                break
        if not todo:
            return
        if not self.bundle.has_full:
            warn("Head-to-head cutoffs involving user methods need the full bundle for the exact pair "
                 "intersection; using each method's own genome-wide cutoff instead.")
            for a, b in todo:
                for q in qs:
                    self._pair[(a, b, q)], self._pair[(b, a, q)] = self.mdatas[a].cutoff(q), self.mdatas[b].cutoff(q)
            return
        for n in dict.fromkeys(x for ab in todo for x in ab):
            if self.collapse:
                self._mask(n)
            else:
                self._universe(n)
        n_rows = self.bundle.universe_rows

        def task(ab):
            a, b = ab
            mask = self._mask(a) & self._mask(b)
            va, vb = self._values(a, mask), self._values(b, mask)
            return a, b, cutoffs_from_values(va, qs), cutoffs_from_values(vb, qs)

        workers = resources.budget().workers_for(n_rows * 20, cap=len(todo))
        info(f"  pair cutoffs on the universe: {len(todo)} pairs, {workers} worker(s)")
        with ThreadPoolExecutor(max_workers=workers) as ex:
            for a, b, ca, cb in ex.map(task, todo):
                for q in qs:
                    self._pair[(a, b, q)], self._pair[(b, a, q)] = ca[q], cb[q]

    def prepare_inner(self, names: list[str], qs: list[float]) -> None:
        for n in names:
            for q in qs:
                self.inner(n, q, names)

    def prepare_outer(self, names: list[str], qs: list[float]) -> None:
        if not (self.collapse and not self._stored_ok):
            return
        for n in names:
            for q, v in pervariant.variant_cutoffs(self.mdatas[n], qs).items():
                self._outer[(n, q)] = v

    def release(self) -> None:
        self._arrays.clear()
        self._scored.clear()

    def outer(self, name: str, q: float, kind: str = "s") -> float:
        if kind == "s" and self.collapse and not self._stored_ok:
            key = (name, q)
            if key not in self._outer:
                self._outer[key] = pervariant.variant_cutoffs(self.mdatas[name], [q])[q]
            return self._outer[key]
        return self.mdatas[name].cutoff(q, kind)

    def inner(self, name: str, q: float, names: list[str]) -> float:
        key = (name, q, tuple(sorted(names)))
        if key in self._inner:
            return self._inner[key]
        md = self.mdatas[name]
        builtin_names = set(self.bundle.core_manifest.get("methods", []))
        val = None
        if isinstance(md, BuiltinData) and set(names) == builtin_names and self._stored_ok:
            val = md.stored_inner_cutoff(q)
        if val is None and self.bundle.has_full:
            mask = np.logical_and.reduce([self._mask(n) for n in names])
            for n in names:
                self._inner[(n, q, tuple(sorted(names)))] = cutoffs_from_values(self._values(n, mask), [q])[q]
            val = self._inner[key]
        if val is None:
            warn("Inner-merge cutoffs for this method set need the full bundle; using each method's own "
                 "genome-wide cutoff instead.")
            val = md.cutoff(q)
        self._inner[key] = val
        return val

    def pair(self, a: str, b: str, q: float) -> tuple[float, float]:
        key = (a, b, q)
        if key in self._pair:
            return self._pair[key], self._pair[(b, a, q)]
        ma, mb = self.mdatas[a], self.mdatas[b]
        ca = cb = None
        if isinstance(ma, BuiltinData) and isinstance(mb, BuiltinData) and self._stored_ok:
            ca, cb = ma.stored_pair_cutoff(b, q), mb.stored_pair_cutoff(a, q)
        if (ca is None or cb is None) and self.bundle.has_full:
            mask = self._mask(a) & self._mask(b)
            ca = cutoffs_from_values(self._values(a, mask), [q])[q]
            cb = cutoffs_from_values(self._values(b, mask), [q])[q]
        if ca is None or cb is None:
            warn("Head-to-head cutoffs involving user methods need the full bundle for the exact pair "
                 "intersection; using each method's own genome-wide cutoff instead.")
            ca, cb = ma.cutoff(q), mb.cutoff(q)
        self._pair[key], self._pair[(b, a, q)] = ca, cb
        return ca, cb
