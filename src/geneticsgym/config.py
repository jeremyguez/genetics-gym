"""User configuration and filesystem locations."""

from __future__ import annotations

import os
from functools import lru_cache
from pathlib import Path

import yaml

DATA_VERSION = "2026.11.1"
# open part: Zenodo record of this data version; internal part: bucket readable by Broad Institute accounts
ZENODO_RECORD = "23072078"
INTERNAL_BUCKET = "genetics-gym-internal"
DEFAULT_VS = ["AM", "popEVE", "mpc", "MisFit_S"]


def config_dir() -> Path:
    return Path(os.environ.get("GGYM_CONFIG_DIR", Path.home() / ".config" / "geneticsgym"))


def config_file() -> Path:
    return config_dir() / "config.yaml"


@lru_cache(maxsize=1)
def user_config() -> dict:
    path = config_file()
    if not path.exists():
        return {}
    with open(path) as fh:
        return yaml.safe_load(fh) or {}


def data_root() -> Path:
    env = os.environ.get("GGYM_DATA")
    if env:
        return Path(env)
    cfg = user_config().get("data_dir")
    if cfg:
        return Path(cfg).expanduser()
    return Path.home() / ".cache" / "geneticsgym" / "data"


def cache_root() -> Path:
    env = os.environ.get("GGYM_CACHE")
    if env:
        return Path(env)
    return Path.home() / ".cache" / "geneticsgym" / "cache"


def default_vs() -> list[str]:
    return list(user_config().get("default_vs") or DEFAULT_VS)


def figure_formats() -> list[str]:
    fmt = user_config().get("figure_formats") or ["png", "pdf"]
    return [fmt] if isinstance(fmt, str) else list(fmt)


def figure_backend() -> str:
    """Default figure backend: ``py`` (matplotlib), ``r`` (ggplot2) or ``both``; env GGYM_FIGURES."""
    return os.environ.get("GGYM_FIGURES") or user_config().get("figures") or "py"


def per_variant() -> str:
    """Default ``--per-variant`` of the CLI: ``none`` (every (variant, gene) row) or ``max``."""
    return str(user_config().get("per_variant") or "none")


def save_user_config(updates: dict) -> Path:
    cfg = dict(user_config())
    cfg.update(updates)
    path = config_file()
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        yaml.safe_dump(cfg, fh, sort_keys=True)
    user_config.cache_clear()
    return path
