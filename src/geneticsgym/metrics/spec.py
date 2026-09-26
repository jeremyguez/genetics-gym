"""Metric names used on the command line and in the API.

``enrichment@0.95``  positive likelihood ratio at the genome-wide top 5%
``auroc``            area under the ROC curve (DeLong CI)
``auprc``            average precision (bootstrap CI)
``pauc@0.05``        McClish-standardised partial AUROC up to FPR 0.05
``spearman``         Spearman rho (continuous benchmarks)
``depletion@0.95``   depletion of the genome-wide top 5% (count benchmarks)
``depletion_wg@0.95`` depletion of the top 5% within each gene
``file.py:func``     a user statistic ``func(score, label) -> float``
"""

from __future__ import annotations

import importlib.util
import inspect
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path

KINDS = {"binary", "continuous", "counts"}
_NATIVE = {
    "enrichment": ("binary", 0.95),
    "auroc": ("binary", None),
    "auprc": ("binary", None),
    "pauc": ("binary", 0.05),
    "spearman": ("continuous", None),
    "depletion": ("counts", 0.95),
    "depletion_wg": ("counts", 0.95),
}


@dataclass(frozen=True)
class Metric:
    name: str
    param: float | None = None
    kind: str = "binary"
    func: Callable | None = field(default=None, compare=False, hash=False)
    lower_is_better: bool = False
    needs_cutoffs: bool = False

    @property
    def key(self) -> str:
        if self.func is not None:
            return self.name
        return self.name if self.param is None else f"{self.name}@{self.param:g}"

    @property
    def label(self) -> str:
        if self.name == "enrichment":
            return f"Enrichment @ top {100 * (1 - self.param):g}%"
        if self.name == "depletion":
            return f"Depletion, top {100 * (1 - self.param):g}% genome-wide"
        if self.name == "depletion_wg":
            return f"Depletion, top {100 * (1 - self.param):g}% within gene"
        if self.name == "pauc":
            return f"Partial AUROC (FPR ≤ {self.param:g})"
        return {"auroc": "AUROC", "auprc": "AUPRC", "spearman": "Spearman ρ"}.get(self.name, self.name)

    @property
    def is_custom(self) -> bool:
        return self.func is not None


def parse_metric(text: str, lower_is_better: bool = False, needs_cutoffs: bool = False) -> Metric:
    text = text.strip()
    if ":" in text and (text.split(":", 1)[0].endswith(".py") or Path(text.split(":", 1)[0]).exists()):
        return load_custom(text, lower_is_better=lower_is_better, needs_cutoffs=needs_cutoffs)
    name, _, param = text.partition("@")
    name = name.lower()
    if name not in _NATIVE:
        raise ValueError(f"Unknown metric {text!r}. Known: {', '.join(_NATIVE)} or file.py:function.")
    kind, default = _NATIVE[name]
    value = float(param) if param else default
    if name in ("enrichment", "depletion", "depletion_wg") and value is not None and value > 1:
        value = 1 - value / 100.0
    return Metric(name=name, param=value, kind=kind)


def parse_metrics(items: list[str] | str | None, **kw) -> list[Metric]:
    if not items:
        return []
    if isinstance(items, str):
        items = [x for x in items.split(",") if x.strip()]
    return [parse_metric(x, **kw) for x in items]


def load_custom(ref: str, lower_is_better: bool = False, needs_cutoffs: bool = False) -> Metric:
    """Load ``path/to/file.py:function`` as a custom metric."""
    path, _, fname = ref.rpartition(":")
    p = Path(path).expanduser().resolve()
    if not p.exists():
        raise FileNotFoundError(f"Custom statistic file not found: {p}")
    spec = importlib.util.spec_from_file_location(f"ggym_custom_{p.stem}", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    func = getattr(mod, fname, None)
    if func is None or not callable(func):
        raise AttributeError(f"{p} has no function {fname!r}")
    n_args = len(inspect.signature(func).parameters)
    needs = needs_cutoffs or n_args >= 3
    lower = lower_is_better or bool(getattr(func, "lower_is_better", False))
    kind = getattr(func, "kind", "binary")
    if kind not in KINDS:
        raise ValueError(f"{fname}.kind must be one of {sorted(KINDS)}")
    return Metric(name=fname, param=None, kind=kind, func=func, lower_is_better=lower, needs_cutoffs=needs)
