"""Shared fixtures: an isolated config / cache and a synthetic data bundle built once per session."""

from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

# Isolate every test run from the user's config, registry, caches and data.
_ROOT = Path(__file__).resolve().parent.parent / ".pytest_tmp" / "env"
os.environ["GGYM_CONFIG_DIR"] = str(_ROOT / "config")
os.environ["GGYM_CACHE"] = str(_ROOT / "cache")
os.environ["GGYM_DATA"] = str(_ROOT / "data")
os.environ.setdefault("GGYM_THREADS", "2")
os.environ.setdefault("GGYM_MAX_MEMORY", "2G")
os.environ.setdefault("MPLBACKEND", "Agg")


@pytest.fixture(scope="session")
def sources(tmp_path_factory) -> dict[str, Path]:
    from synthetic import make_sources

    return make_sources(tmp_path_factory.mktemp("sources"))


@pytest.fixture(scope="session")
def bundle_root(sources) -> Path:
    from geneticsgym.data.build import build

    out = build(sources["scores"], Path(os.environ["GGYM_DATA"]), oe=sources["oe"],
                features=sources["features"], genes=sources["genes"], gnomad_v2=sources["gnomad_v2"],
                clinvar=sources["clinvar"], proteingym=sources["proteingym"])
    return out


@pytest.fixture(scope="session")
def user_file(bundle_root, tmp_path_factory) -> Path:
    from synthetic import user_method

    return user_method(bundle_root, tmp_path_factory.mktemp("user"))


@pytest.fixture
def outdir(tmp_path) -> Path:
    return tmp_path / "out"
