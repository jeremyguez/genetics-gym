"""Metric names used on the command line and in the API.

``enrichment@0.95``   positive likelihood ratio at the genome-wide top 5%
``enrichment_wg@0.95`` enrichment of the top 5% within each gene (the within-gene percentile)
``rate_ratio@0.95``   case rate / control rate of the top 5%, per individual (needs the
                      dataset's ``n_cases`` / ``n_controls``)
``auroc``             area under the ROC curve (DeLong CI)
``auprc``             average precision (bootstrap CI)
``pauc@0.05``         McClish-standardised partial AUROC up to FPR 0.05
``spearman``          Spearman rho between score and label or value
``spearman_macro``    mean over groups (the ``group`` column, else genes) of |Spearman rho|
``depletion@0.95``    depletion of the genome-wide top 5% (count benchmarks)
``depletion_wg@0.95`` depletion of the top 5% within each gene
``oe@0.95``           relative observed / expected of the genome-wide top 5% (count benchmarks;
                      1 - depletion, for excess benchmarks such as de novo variants in cases)
``oe_wg@0.95``        relative observed / expected of the top 5% within each gene
``file.py:func``      a user statistic ``func(score, label) -> float``
``plugin:name``       a statistic registered by an installed package (entry point
                      group ``geneticsgym.stats``)
"""

from __future__ import annotations

import importlib.util
import inspect
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path

KINDS = {"binary", "continuous", "counts"}
_NATIVE = {
    "enrichment": ({"binary"}, 0.95),
    "enrichment_wg": ({"binary"}, 0.95),
    "rate_ratio": ({"binary"}, 0.95),
    "auroc": ({"binary"}, None),
    "auprc": ({"binary"}, None),
    "pauc": ({"binary"}, 0.05),
    "spearman": ({"continuous", "binary"}, None),
    "spearman_macro": ({"continuous", "binary"}, None),
    "depletion": ({"counts"}, 0.95),
    "depletion_wg": ({"counts"}, 0.95),
    "oe": ({"counts"}, 0.95),
    "oe_wg": ({"counts"}, 0.95),
}
THRESHOLD_METRICS = ("enrichment", "enrichment_wg", "rate_ratio", "depletion", "depletion_wg", "oe", "oe_wg")
PLUGIN_GROUP = "geneticsgym.stats"


@dataclass(frozen=True)
class Metric:
    name: str
    param: float | None = None
    kind: str = "binary"
    func: Callable | None = field(default=None, compare=False, hash=False)
    lower_is_better: bool = False
    needs_cutoffs: bool = False
    kinds: frozenset = field(default=frozenset(), compare=False, hash=False)

    @property
    def key(self) -> str:
        if self.func is not None:
            return self.name
        return self.name if self.param is None else f"{self.name}@{self.param:g}"

    def applies_to(self, dataset_kind: str) -> bool:
        return dataset_kind in (self.kinds or {self.kind})

    @property
    def uses_cutoff(self) -> bool:
        return self.name in ("enrichment", "rate_ratio") or self.needs_cutoffs

    @property
    def label(self) -> str:
        if self.name == "enrichment":
            return f"Enrichment @ top {100 * (1 - self.param):g}%"
        if self.name == "rate_ratio":
            return f"Rate ratio @ top {100 * (1 - self.param):g}%"
        if self.name == "depletion":
            return f"Depletion, top {100 * (1 - self.param):g}% genome-wide"
        if self.name == "depletion_wg":
            return f"Depletion, top {100 * (1 - self.param):g}% within gene"
        if self.name == "oe":
            return f"Relative O/E, top {100 * (1 - self.param):g}% genome-wide"
        if self.name == "oe_wg":
            return f"Relative O/E, top {100 * (1 - self.param):g}% within gene"
        if self.name == "pauc":
            return f"Partial AUROC (FPR ≤ {self.param:g})"
        return {"auroc": "AUROC", "auprc": "AUPRC", "spearman": "Spearman ρ",
                "spearman_macro": "|Spearman ρ|, mean over groups"}.get(self.name, self.name)

    @property
    def is_custom(self) -> bool:
        return self.func is not None


def parse_metric(text: str, lower_is_better: bool = False, needs_cutoffs: bool = False) -> Metric:
    text = text.strip()
    if text.startswith("plugin:"):
        return load_plugin(text.split(":", 1)[1], lower_is_better=lower_is_better, needs_cutoffs=needs_cutoffs)
    if ":" in text and (text.split(":", 1)[0].endswith(".py") or Path(text.split(":", 1)[0]).exists()):
        return load_custom(text, lower_is_better=lower_is_better, needs_cutoffs=needs_cutoffs)
    name, _, param = text.partition("@")
    name = name.lower()
    if name not in _NATIVE:
        if not param and name in plugin_names():
            return load_plugin(name, lower_is_better=lower_is_better, needs_cutoffs=needs_cutoffs)
        raise ValueError(f"Unknown metric {text!r}. Known: {', '.join(_NATIVE)}, file.py:function or plugin:name.")
    kinds, default = _NATIVE[name]
    value = float(param) if param else default
    if name in THRESHOLD_METRICS and value is not None and value > 1:
        value = 1 - value / 100.0
    kind = "binary" if "binary" in kinds else next(iter(kinds))
    return Metric(name=name, param=value, kind=kind, kinds=frozenset(kinds))


def parse_metrics(items: list[str] | str | None, **kw) -> list[Metric]:
    if not items:
        return []
    if isinstance(items, str):
        items = [x for x in items.split(",") if x.strip()]
    return [parse_metric(x, **kw) for x in items]


def _from_function(func: Callable, name: str, lower_is_better: bool, needs_cutoffs: bool) -> Metric:
    n_args = len(inspect.signature(func).parameters)
    needs = needs_cutoffs or bool(getattr(func, "needs_cutoffs", False)) or n_args >= 3
    lower = lower_is_better or bool(getattr(func, "lower_is_better", False))
    kind = getattr(func, "kind", "binary")
    if kind not in KINDS:
        raise ValueError(f"{name}.kind must be one of {sorted(KINDS)}")
    return Metric(name=name, param=getattr(func, "quantile", None) if needs else None, kind=kind, func=func,
                  lower_is_better=lower, needs_cutoffs=needs)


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
    return _from_function(func, fname, lower_is_better, needs_cutoffs)


def _entry_points():
    from importlib.metadata import entry_points

    return entry_points(group=PLUGIN_GROUP)


def plugin_names() -> list[str]:
    try:
        return sorted(ep.name for ep in _entry_points())
    except Exception:  # pragma: no cover - broken environments must not break metric parsing
        return []


def load_plugin(name: str, lower_is_better: bool = False, needs_cutoffs: bool = False) -> Metric:
    """A statistic exposed by an installed package under the ``geneticsgym.stats`` entry point group."""
    eps = {ep.name: ep for ep in _entry_points()}
    if name not in eps:
        raise ValueError(f"No installed statistic plugin named {name!r}. Installed: {', '.join(eps) or 'none'}.")
    func = eps[name].load()
    if not callable(func):
        raise TypeError(f"Plugin {name!r} does not point to a function.")
    return _from_function(func, name, lower_is_better, needs_cutoffs)
