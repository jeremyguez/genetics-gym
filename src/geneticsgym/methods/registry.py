"""Method resolution: published predictors, registered user methods and ad-hoc files.

A method token on the command line can be:
  * a published predictor id or label (``AM``, ``AlphaMissense``, ``popEVE`` ...)
  * ``all`` (the 17 published predictors) or ``default`` (the short comparator list)
  * a name registered with ``ggym methods add``
  * a file path, optionally ``path.parquet:column`` or ``name=path.tsv:column``
  * ``-name`` to remove a method from the list built so far
"""

from __future__ import annotations

import hashlib
import json
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path

from geneticsgym import config
from geneticsgym.data.bundle import Bundle, get_bundle

FILE_SUFFIXES = (".parquet", ".pq", ".tsv", ".csv", ".txt", ".gz", ".bgz", ".tsv.gz", ".csv.gz")


@dataclass
class Method:
    name: str
    label: str
    source: str = "builtin"              # builtin | user
    path: str | None = None
    column: str | None = None
    direction: str = "higher"            # higher | lower  (which end is deleterious)
    population_af: bool = False
    clinical_labels: str = "none"
    ddd_gene_labels: bool = False
    citation: str = ""
    training: list[str] = field(default_factory=list)

    @property
    def is_builtin(self) -> bool:
        return self.source == "builtin"

    def fingerprint(self) -> str:
        """Identity of the method content, used as its cache key."""
        if self.is_builtin:
            return f"builtin-{self.name}"
        p = Path(self.path)
        st = p.stat()
        raw = f"{p.resolve()}|{st.st_size}|{int(st.st_mtime)}|{self.column}|{self.direction}"
        return hashlib.sha1(raw.encode()).hexdigest()[:12]


def _registry_file() -> Path:
    return config.config_dir() / "methods.json"


def load_registry() -> dict[str, dict]:
    p = _registry_file()
    return json.loads(p.read_text()) if p.exists() else {}


def save_registry(reg: dict[str, dict]) -> None:
    p = _registry_file()
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(reg, indent=2, sort_keys=True))


def register(name: str, path: str, column: str | None = None, direction: str = "higher",
             label: str | None = None, training: list[str] | None = None) -> Method:
    if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_.\-]*", name):
        raise ValueError("Method names must start with a letter and use letters, digits, '_', '-' or '.'.")
    if direction not in ("higher", "lower"):
        raise ValueError("direction must be 'higher' or 'lower'")
    p = Path(path).expanduser().resolve()
    if not p.exists():
        raise FileNotFoundError(p)
    m = Method(name=name, label=label or name, source="user", path=str(p), column=column,
               direction=direction, training=list(training or []))
    _apply_training_flags(m)
    reg = load_registry()
    reg[name] = asdict(m)
    save_registry(reg)
    return m


def unregister(name: str) -> bool:
    reg = load_registry()
    if name in reg:
        del reg[name]
        save_registry(reg)
        return True
    return False


def _apply_training_flags(m: Method) -> None:
    t = {x.lower() for x in m.training}
    if t & {"gnomad", "ukb", "ukbiobank", "population_af", "af"}:
        m.population_af = True
    if "clinvar" in t:
        m.clinical_labels = "clinvar"
    elif t & {"hgmd", "humsavar", "clinical"}:
        m.clinical_labels = "other_clinical"
    if "ddd" in t:
        m.ddd_gene_labels = True


def builtin_methods(bundle: Bundle | None = None) -> dict[str, Method]:
    b = bundle or get_bundle()
    out = {}
    for name, meta in b.builtin_methods.items():
        out[name] = Method(name=name, label=meta.get("label", name), source="builtin",
                           population_af=bool(meta.get("population_af", False)),
                           clinical_labels=meta.get("clinical_labels", "none"),
                           ddd_gene_labels=bool(meta.get("ddd_gene_labels", False)),
                           citation=meta.get("citation", ""))
    return out


def _looks_like_file(token: str) -> bool:
    base = token.split("=", 1)[-1]
    base = base.rsplit(":", 1)[0] if not Path(base).exists() else base
    return base.lower().endswith(FILE_SUFFIXES) or Path(base).exists()


def method_from_file(token: str, direction: str = "higher", training: list[str] | None = None) -> Method:
    name = None
    ref = token
    if "=" in token and not Path(token).exists():
        name, ref = token.split("=", 1)
    column = None
    path = ref
    if not Path(ref).exists() and ":" in ref:
        path, column = ref.rsplit(":", 1)
    p = Path(path).expanduser()
    if not p.exists():
        raise FileNotFoundError(f"Method file not found: {p}")
    stem = p.name.split(".")[0]
    name = name or (column if column and column != "score" else stem)
    m = Method(name=name, label=name, source="user", path=str(p.resolve()), column=column,
               direction=direction, training=list(training or []))
    _apply_training_flags(m)
    return m


def resolve(tokens: list[str] | str | None, bundle: Bundle | None = None,
            direction: str = "higher", training: list[str] | None = None) -> list[Method]:
    if tokens is None:
        return []
    if isinstance(tokens, str):
        tokens = [t for t in re.split(r"[,\s]+", tokens) if t]
    builtin = builtin_methods(bundle)
    by_label = {m.label.lower(): m for m in builtin.values()}
    by_label.update({k.lower(): m for k, m in builtin.items()})
    reg = load_registry()
    out: list[Method] = []

    def add(m: Method) -> None:
        if all(x.name != m.name for x in out):
            out.append(m)

    for tok in tokens:
        if tok.startswith("-") and len(tok) > 1 and not Path(tok).exists():
            drop = tok[1:].lower()
            out = [m for m in out if m.name.lower() != drop and m.label.lower() != drop]
            continue
        low = tok.lower()
        if low == "all":
            for m in builtin.values():
                add(m)
        elif low == "default":
            for n in config.default_vs():
                add(builtin[n])
        elif low in by_label:
            add(by_label[low])
        elif tok in reg:
            add(Method(**reg[tok]))
        elif _looks_like_file(tok):
            add(method_from_file(tok, direction=direction, training=training))
        else:
            raise ValueError(
                f"Unknown method {tok!r}. Use a published id ({', '.join(builtin)}), "
                "a registered name (`ggym methods list`) or a file path."
            )
    return out
