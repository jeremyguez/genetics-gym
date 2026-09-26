"""Download and pack data bundles.

A published data version is a folder (HTTP URL or local path) with::

    ggym-<version>-core.tar      ggym-<version>-core.tar.sha256
    ggym-<version>-full.tar      ggym-<version>-full.tar.sha256

Archives are plain tar (parquet is already compressed) and hold ``core/`` or ``full/``.
"""

from __future__ import annotations

import hashlib
import os
import shutil
import sys
import tarfile
import urllib.request
from pathlib import Path

from geneticsgym import config
from geneticsgym.log import info

DEFAULT_URL = os.environ.get("GGYM_DATA_URL", "https://storage.googleapis.com/genetics-gym-data")
CHUNK = 8 * 1024 * 1024


def archive_name(bundle: str, version: str = config.DATA_VERSION) -> str:
    return f"ggym-{version}-{bundle}.tar"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while chunk := fh.read(CHUNK):
            h.update(chunk)
    return h.hexdigest()


def _fetch(src: str, dest: Path) -> None:
    if not src.startswith(("http://", "https://")):
        shutil.copyfile(src, dest)
        return
    tmp = dest.with_suffix(dest.suffix + ".part")
    done = tmp.stat().st_size if tmp.exists() else 0
    req = urllib.request.Request(src, headers={"Range": f"bytes={done}-"} if done else {})
    with urllib.request.urlopen(req) as resp:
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


def download(bundle: str = "core", url: str | None = None, data: str | None = None) -> Path:
    base = (url or DEFAULT_URL).rstrip("/")
    root = (Path(data) if data else config.data_root()) / config.DATA_VERSION
    root.mkdir(parents=True, exist_ok=True)
    for b in (["core", "full"] if bundle == "all" else [bundle]):
        if (root / b / "manifest.json").exists():
            info(f"{b} bundle already installed in {root / b}")
            continue
        name = archive_name(b)
        arch = root / name
        info(f"Downloading {base}/{name}")
        _fetch(f"{base}/{name}", arch)
        sha_file = root / (name + ".sha256")
        _fetch(f"{base}/{name}.sha256", sha_file)
        expected = sha_file.read_text().split()[0]
        info("Checking integrity")
        if _sha256(arch) != expected:
            arch.unlink()
            raise RuntimeError(f"Checksum mismatch for {name}; the file was removed, please retry.")
        info(f"Extracting into {root}")
        with tarfile.open(arch) as tf:
            tf.extractall(root, filter="data")
        arch.unlink()
        sha_file.unlink()
        info(f"{b} bundle ready")
    return root


def pack(data: str, out: str) -> list[Path]:
    """Write one tar + sha256 per bundle found under ``data`` (maintainers)."""
    src = Path(data)
    if not (src / "core").exists() and (src / config.DATA_VERSION).exists():
        src = src / config.DATA_VERSION
    dst = Path(out)
    dst.mkdir(parents=True, exist_ok=True)
    written = []
    for b in ("core", "full"):
        if not (src / b / "manifest.json").exists():
            continue
        arch = dst / archive_name(b)
        info(f"Packing {src / b} -> {arch}")
        with tarfile.open(arch, "w") as tf:
            tf.add(src / b, arcname=b)
        (dst / (arch.name + ".sha256")).write_text(f"{_sha256(arch)}  {arch.name}\n")
        written.append(arch)
    return written
