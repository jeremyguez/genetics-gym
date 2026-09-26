"""Shared pieces of the analyses: results container, leakage notes, output folder."""

from __future__ import annotations

import json
import platform
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

import polars as pl

from geneticsgym import __version__, config, resources
from geneticsgym.data.bundle import Bundle
from geneticsgym.datasets.registry import Dataset
from geneticsgym.methods.registry import Method

MERGES = ("outer", "inner", "h2h")


@dataclass
class Result:
    """Tables, figures and notes produced by one analysis."""

    kind: str
    tables: dict[str, pl.DataFrame] = field(default_factory=dict)
    figures: dict[str, list[Path]] = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)
    summary: str = ""
    params: dict = field(default_factory=dict)
    outdir: Path | None = None

    def __getitem__(self, key: str) -> pl.DataFrame:
        return self.tables[key]

    def save_tables(self, outdir: Path) -> None:
        outdir.mkdir(parents=True, exist_ok=True)
        for name, df in self.tables.items():
            df.write_csv(outdir / f"{name}.tsv", separator="\t", float_precision=6)

    def write_run_info(self, outdir: Path, bundle: Bundle) -> None:
        info = {
            "analysis": self.kind,
            "geneticsgym_version": __version__,
            "data_version": config.DATA_VERSION,
            "data_root": str(bundle.root),
            "full_bundle": bundle.has_full,
            "command": " ".join(sys.argv) if sys.argv and sys.argv[0].endswith("ggym") else None,
            "params": self.params,
            "budget": resources.budget().describe(),
            "python": platform.python_version(),
            "polars": pl.__version__,
            "time": time.strftime("%Y-%m-%d %H:%M:%S"),
            "notes": self.notes,
        }
        (outdir / "run.json").write_text(json.dumps(info, indent=2, default=str))
        (outdir / "summary.txt").write_text(self.summary + "\n")


def leakage_note(method: Method, dataset: Dataset) -> str:
    d = dataset.name
    if d in ("clinvar", "clinvar_balanced"):
        if method.clinical_labels == "clinvar":
            return "trained or calibrated on ClinVar labels"
        if method.clinical_labels == "other_clinical":
            return "trained on other clinical labels that overlap ClinVar"
    if d == "gnomad" and method.population_af:
        return "trained or tuned on human allele frequencies"
    if d == "dd" and method.ddd_gene_labels:
        return "uses DDD-derived gene labels"
    if d == "genebass" and method.population_af:
        return "trained on population data that includes UK Biobank"
    return ""


def leakage_table(methods: list[Method], datasets: list[Dataset]) -> pl.DataFrame:
    rows = []
    for ds in datasets:
        for m in methods:
            note = leakage_note(m, ds)
            if note:
                rows.append({"dataset": ds.name, "method": m.name, "note": note})
    return pl.DataFrame(rows, schema={"dataset": pl.Utf8, "method": pl.Utf8, "note": pl.Utf8})


def default_outdir(kind: str, tag: str = "") -> Path:
    stamp = time.strftime("%Y%m%d-%H%M%S")
    return Path("ggym_out") / f"{kind}{'-' + tag if tag else ''}-{stamp}"


def fmt(v: float, digits: int = 3) -> str:
    if v is None or v != v:
        return "NA"
    return f"{v:.{digits}g}" if abs(v) < 1000 else f"{v:,.0f}"


def text_table(df: pl.DataFrame, max_rows: int = 40) -> str:
    """Plain-text table for the terminal summary."""
    if df.height == 0:
        return "(empty)"
    cols = df.columns
    rows = [[_cell(v) for v in r] for r in df.head(max_rows).iter_rows()]
    widths = [max(len(c), *(len(r[i]) for r in rows)) for i, c in enumerate(cols)]
    line = "  ".join(c.ljust(w) for c, w in zip(cols, widths))
    out = [line, "  ".join("-" * w for w in widths)]
    out += ["  ".join(v.ljust(w) for v, w in zip(r, widths)) for r in rows]
    if df.height > max_rows:
        out.append(f"... {df.height - max_rows} more rows")
    return "\n".join(out)


def _cell(v) -> str:
    if isinstance(v, float):
        return fmt(v)
    return "" if v is None else str(v)
