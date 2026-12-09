"""Download and pack data bundles.

A published data version is a folder (HTTP URL, ``gs://`` URL or local path) with::

    ggym-<version>-core.tar      ggym-<version>-core.tar.sha256
    ggym-<version>-full.tar      ggym-<version>-full.tar.sha256

Archives are plain tar (parquet is already compressed) and hold ``core/`` or ``full/``. They are the open
part of the bundles; the internal part (``ggym-<version>-core-internal.tar``, ``...-full-internal.tar``:
CADD, M-CAP, REVEL, FoldX and PrimateAI-3D, see ``data/split.py``) sits in a bucket readable by Broad Institute
accounts and is merged into the installed bundles by ``download(..., internal=True)``.
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
import tarfile
import time
import urllib.error
import urllib.parse
import urllib.request
from functools import lru_cache
from pathlib import Path

from geneticsgym import config
from geneticsgym.data import split
from geneticsgym.log import info, warn

DEFAULT_URL = os.environ.get("GGYM_DATA_URL", f"https://zenodo.org/records/{config.ZENODO_RECORD}/files")
INTERNAL_URL = os.environ.get("GGYM_INTERNAL_URL", f"gs://{config.INTERNAL_BUCKET}/{config.DATA_VERSION}")
CHUNK = 8 * 1024 * 1024
LICENSES = Path(__file__).resolve().parent / "LICENSES.md"
TAR_FILTERS = hasattr(tarfile, "data_filter")  # extraction filters: Python 3.10.12, 3.11.4 and later


def archive_name(bundle: str, version: str = config.DATA_VERSION) -> str:
    return f"ggym-{version}-{bundle}.tar"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while chunk := fh.read(CHUNK):
            h.update(chunk)
    return h.hexdigest()


@lru_cache(maxsize=1)
def _gcs_token() -> str:
    if os.environ.get("GGYM_GCS_TOKEN"):
        return os.environ["GGYM_GCS_TOKEN"]
    try:
        run = subprocess.run(["gcloud", "auth", "print-access-token"], check=True, capture_output=True, text=True)
    except (OSError, subprocess.CalledProcessError) as exc:
        raise RuntimeError("The internal data need a Google login with your @broadinstitute.org account: install "
                           "the Google Cloud CLI and run `gcloud auth login`.") from exc
    return run.stdout.strip()


def _http(src: str) -> tuple[str, dict]:
    if src.startswith("gs://"):
        bucket, _, obj = src[5:].partition("/")
        return (f"https://storage.googleapis.com/{bucket}/{urllib.parse.quote(obj)}",
                {"Authorization": f"Bearer {_gcs_token()}"})
    return src, {}


def _fetch(src: str, dest: Path) -> None:
    if not src.startswith(("http://", "https://", "gs://")):
        shutil.copyfile(src, dest)
        return
    url, headers = _http(src)
    tmp = dest.with_suffix(dest.suffix + ".part")
    done = tmp.stat().st_size if tmp.exists() else 0
    req = urllib.request.Request(url, headers={**headers, **({"Range": f"bytes={done}-"} if done else {})})
    try:
        resp = urllib.request.urlopen(req)
    except urllib.error.HTTPError as exc:
        if exc.code in (401, 403) and src.startswith("gs://"):
            raise RuntimeError(f"Access denied to {src}: the internal bucket is readable by @broadinstitute.org "
                               "accounts; check `gcloud auth list`.") from exc
        raise RuntimeError(f"Could not download {src}: HTTP {exc.code} {exc.reason}") from exc
    with resp:
        if done and resp.status != 206:
            done = 0
        total = int(resp.headers.get("Content-Length", 0)) + done
        with open(tmp, "ab" if done else "wb") as out:
            got = done
            while chunk := resp.read(CHUNK):
                out.write(chunk)
                got += len(chunk)
                if total and sys.stderr.isatty():
                    sys.stderr.write(f"\r  {got / 1e9:.2f} / {total / 1e9:.2f} GB")
        if sys.stderr.isatty():
            sys.stderr.write("\n")
    tmp.rename(dest)


def _extract(arch: Path, into: Path) -> None:
    """Extract a bundle archive (folders and regular files only, all inside ``into``).

    Without the tarfile extraction filters (older Python releases), the same checks are done here."""
    with tarfile.open(arch) as tf:
        if TAR_FILTERS:
            tf.extractall(into, filter="data")
            return
        base = into.resolve()
        for m in tf.getmembers():
            if not (m.isfile() or m.isdir()) or not (base / m.name).resolve().is_relative_to(base):
                raise RuntimeError(f"{arch.name}: unexpected member {m.name!r}; nothing was extracted.")
        tf.extractall(into)


def _fetch_archive(base: str, name: str, into: Path) -> None:
    """Download ``base/name`` and its sha256, check it and extract it into ``into``."""
    into.mkdir(parents=True, exist_ok=True)
    arch = into / name
    info(f"Downloading {base}/{name}")
    _fetch(f"{base}/{name}", arch)
    sha_file = into / (name + ".sha256")
    _fetch(f"{base}/{name}.sha256", sha_file)
    expected = sha_file.read_text().split()[0]
    info("Checking integrity")
    if _sha256(arch) != expected:
        arch.unlink()
        raise RuntimeError(f"Checksum mismatch for {name}; the file was removed, please retry.")
    info(f"Extracting into {into}")
    _extract(arch, into)
    arch.unlink()
    sha_file.unlink()


def _pai3d_skip(pai3d_contacted: bool | None) -> set[str]:
    """PrimateAI-3D is merged only once the user says they contacted Konrad (asked once, then remembered)."""
    print(split.INTERNAL_NOTE, file=sys.stderr)
    if pai3d_contacted is None and config.user_config().get("pai3d_contacted"):
        return set()
    if pai3d_contacted is None:
        if not sys.stdin.isatty():
            pai3d_contacted = False
        else:
            ans = input(f"Have you contacted {split.PAI3D_CONTACT} about reusing PrimateAI-3D? [y/N] ")
            pai3d_contacted = ans.strip().lower() in ("y", "yes")
    if pai3d_contacted:
        config.save_user_config({"pai3d_contacted": time.strftime("%Y-%m-%d")})
        return set()
    warn(f"PrimateAI-3D left out: contact {split.PAI3D_CONTACT}, then run "
         "`ggym data download --internal --pai3d-contacted`.")
    return {"PAI3D"}


def download(bundle: str = "core", url: str | None = None, data: str | None = None, internal: bool = False,
             internal_url: str | None = None, pai3d_contacted: bool | None = None) -> Path:
    base = (url or DEFAULT_URL).rstrip("/")
    root = (Path(data) if data else config.data_root()) / config.DATA_VERSION
    root.mkdir(parents=True, exist_ok=True)
    bundles = ["core", "full"] if bundle == "all" else [bundle]
    for b in bundles:
        if (root / b / "manifest.json").exists():
            info(f"{b} bundle already installed in {root / b}")
            continue
        _fetch_archive(base, archive_name(b), root)
        info(f"{b} bundle ready")
    if not internal:
        return root
    skip = _pai3d_skip(pai3d_contacted)
    ibase = (internal_url or INTERNAL_URL).rstrip("/")
    work = root / "_internal"
    for b in bundles:
        man = json.loads((root / b / "manifest.json").read_text())
        held = man.get("restricted") or {}
        wanted = [n for kind in ("methods", "features", "counts") for n in held.get(kind, []) if n not in skip]
        if not wanted:
            info(f"{b} bundle: nothing to add from the internal data")
            continue
        _fetch_archive(ibase, archive_name(f"{b}-internal"), work)
        added = split.merge(root, work, skip)
        shutil.rmtree(work / b, ignore_errors=True)
        names = [split.LABELS.get(n, n) for n in added if not split.is_expected(n)]
        names += [split.EXPECTED_LABEL] if any(split.is_expected(n) for n in added) else []
        info(f"{b} bundle: added {', '.join(names)}")
    shutil.rmtree(work, ignore_errors=True)
    return root


def pack(data: str, out: str) -> list[Path]:
    """Write one tar + sha256 per bundle found under ``data`` (maintainers).

    A complete bundle is written as its open part (``core``, ``full``) and its internal part (``core-internal``,
    ``full-internal``), labelled with the current data version; LICENSES.md is copied beside the archives.
    """
    src = Path(data)
    if not (src / "core").exists() and (src / config.DATA_VERSION).exists():
        src = src / config.DATA_VERSION
    dst = Path(out)
    dst.mkdir(parents=True, exist_ok=True)
    parts = {"": src}
    work = None
    mans = [json.loads((src / b / "manifest.json").read_text()) for b in ("core", "full")
            if (src / b / "manifest.json").exists()]
    if any(m.get("part", "complete") == "complete" for m in mans):
        work = dst / "_split"
        info(f"Splitting {src} into its open and internal parts")
        s = split.split(src, work)
        parts = {"": s["open"], "-internal": s["internal"]}
    written = []
    for suffix, root in parts.items():
        for b in ("core", "full"):
            if not (root / b / "manifest.json").exists():
                continue
            arch = dst / archive_name(b + suffix)
            info(f"Packing {root / b} -> {arch}")
            with tarfile.open(arch, "w") as tf:
                tf.add(root / b, arcname=b)
            (dst / (arch.name + ".sha256")).write_text(f"{_sha256(arch)}  {arch.name}\n")
            written.append(arch)
    if work is not None:
        shutil.rmtree(work)
    shutil.copy(LICENSES, dst / "LICENSES.md")
    return written
