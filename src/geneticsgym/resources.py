"""CPU and memory budget for a run.

The budget is resolved once, before polars / numba / scikit-learn are imported,
because those libraries read their thread settings at import time. Resolution
order: explicit argument > environment (``GGYM_THREADS``, ``GGYM_MAX_MEMORY``) >
user config (``~/.config/geneticsgym/config.yaml``) > machine defaults.
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass

_THREAD_ENV_VARS = (
    "POLARS_MAX_THREADS",
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMBA_NUM_THREADS",
)


def available_cpus() -> int:
    try:
        return len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        return os.cpu_count() or 1


def _meminfo() -> dict[str, int]:
    out: dict[str, int] = {}
    try:
        with open("/proc/meminfo") as fh:
            for line in fh:
                key, rest = line.split(":", 1)
                out[key] = int(rest.strip().split()[0]) * 1024
    except OSError:
        pass
    return out


def total_memory() -> int:
    info = _meminfo()
    if "MemTotal" in info:
        return info["MemTotal"]
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    except (ValueError, OSError, AttributeError):
        return 8 * 1024**3


def available_memory() -> int:
    info = _meminfo()
    return info.get("MemAvailable", total_memory() // 2)


def current_rss() -> int:
    """Resident memory of this process, in bytes (0 if unknown)."""
    try:
        with open("/proc/self/statm") as fh:
            return int(fh.read().split()[1]) * os.sysconf("SC_PAGE_SIZE")
    except (OSError, ValueError, IndexError, AttributeError):
        return 0


def parse_size(text: str | int | float | None) -> int | None:
    """Parse ``"16G"``, ``"512M"``, ``"0.5T"`` or a byte count."""
    if text is None or text == "":
        return None
    if isinstance(text, (int, float)):
        return int(text)
    m = re.fullmatch(r"\s*([0-9]*\.?[0-9]+)\s*([kKmMgGtT]?)[bB]?\s*", str(text))
    if not m:
        raise ValueError(f"Cannot parse memory size {text!r} (use e.g. 16G, 512M).")
    mult = {"": 1, "k": 1024, "m": 1024**2, "g": 1024**3, "t": 1024**4}[m.group(2).lower()]
    return int(float(m.group(1)) * mult)


def format_size(n: int) -> str:
    for unit, div in (("T", 1024**4), ("G", 1024**3), ("M", 1024**2)):
        if n >= div:
            return f"{n / div:.1f}{unit}"
    return f"{n}B"


@dataclass(frozen=True)
class Budget:
    threads: int
    max_memory: int

    def workers_for(self, bytes_per_worker: int, cap: int | None = None) -> int:
        """Number of concurrent workers that fit in what is left of the memory budget."""
        left = self.max_memory - current_rss()
        by_mem = max(1, int(left // max(1, bytes_per_worker)))
        n = min(self.threads, by_mem)
        if cap is not None:
            n = min(n, cap)
        return max(1, n)

    def describe(self) -> str:
        return f"{self.threads} threads, memory budget {format_size(self.max_memory)}"


_BUDGET: Budget | None = None


def default_budget() -> Budget:
    cpus = available_cpus()
    threads = max(1, cpus - 1) if cpus > 2 else cpus
    mem = int(min(available_memory() * 0.8, total_memory() * 0.7))
    return Budget(threads=threads, max_memory=max(mem, 1024**3))


def configure(threads: int | None = None, max_memory: str | int | None = None,
              user_config: dict | None = None) -> Budget:
    """Resolve and apply the run budget. Safe to call once per process."""
    global _BUDGET
    base = default_budget()
    cfg = user_config or {}
    t = threads or _env_int("GGYM_THREADS") or cfg.get("threads") or base.threads
    m = (parse_size(max_memory) or parse_size(os.environ.get("GGYM_MAX_MEMORY"))
         or parse_size(cfg.get("max_memory")) or base.max_memory)
    t = max(1, min(int(t), available_cpus()))
    _BUDGET = Budget(threads=t, max_memory=int(m))
    for var in _THREAD_ENV_VARS:
        os.environ[var] = str(t)
    _apply_to_loaded_libraries(t)
    return _BUDGET


def budget() -> Budget:
    return _BUDGET or configure()


def _env_int(name: str) -> int | None:
    v = os.environ.get(name)
    try:
        return int(v) if v else None
    except ValueError:
        return None


def _apply_to_loaded_libraries(threads: int) -> None:
    import sys

    if "numba" in sys.modules:
        try:
            import numba

            numba.set_num_threads(min(threads, numba.config.NUMBA_NUM_THREADS))
        except Exception:
            pass
    if "threadpoolctl" in sys.modules:
        try:
            from threadpoolctl import threadpool_limits

            threadpool_limits(threads)
        except Exception:
            pass
