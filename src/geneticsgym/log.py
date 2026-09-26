"""Minimal console logging shared by the CLI and the API."""

from __future__ import annotations

import sys
import time

_T0 = time.time()
_QUIET = False
_WARNED: set[str] = set()


def set_quiet(quiet: bool) -> None:
    global _QUIET
    _QUIET = quiet


def info(msg: str) -> None:
    if not _QUIET:
        print(f"[{time.time() - _T0:6.1f}s] {msg}", file=sys.stderr, flush=True)


def warn(msg: str, once: bool = True) -> None:
    if once:
        if msg in _WARNED:
            return
        _WARNED.add(msg)
    print(f"WARNING: {msg}", file=sys.stderr, flush=True)
