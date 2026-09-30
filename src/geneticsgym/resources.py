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


_CGROUP_ROOT = "/sys/fs/cgroup"


def _read(path: str) -> str | None:
    try:
        with open(path) as fh:
            return fh.read().strip()
    except OSError:
        return None


def _cgroup_v2_dirs(root: str) -> list[str]:
    """This process's cgroup v2 directory and its ancestors (limits can sit on a parent)."""
    rel = None
    for line in (_read("/proc/self/cgroup") or "").splitlines():
        if line.startswith("0::"):
            rel = line[3:].strip("/")
    if rel is None or not os.path.exists(os.path.join(root, "cgroup.controllers")):
        return []
    parts = [p for p in rel.split("/") if p]
    return [os.path.join(root, *parts[:i]) for i in range(len(parts), -1, -1)]


def cgroup_cpu_limit(root: str | None = None) -> float | None:
    """CPU quota imposed by a container or job scheduler, in CPUs (None if unlimited)."""
    root = root or _CGROUP_ROOT
    limits = []
    for d in _cgroup_v2_dirs(root):
        fields = (_read(os.path.join(d, "cpu.max")) or "").split()
        if len(fields) == 2 and fields[0] != "max":
            limits.append(int(fields[0]) / int(fields[1]))
    quota = _read(os.path.join(root, "cpu", "cpu.cfs_quota_us"))
    period = _read(os.path.join(root, "cpu", "cpu.cfs_period_us"))
    if quota and period and int(quota) > 0:
        limits.append(int(quota) / int(period))
    return min(limits) if limits else None


def cgroup_memory(root: str | None = None) -> tuple[int, int] | None:
    """(limit, currently used) bytes of the tightest cgroup memory limit, or None."""
    root = root or _CGROUP_ROOT
    best = None
    for d in _cgroup_v2_dirs(root):
        limit = _read(os.path.join(d, "memory.max"))
        if limit and limit != "max":
            used = int(_read(os.path.join(d, "memory.current")) or 0)
            if best is None or int(limit) - used < best[0] - best[1]:
                best = (int(limit), used)
    if best is None:
        limit = _read(os.path.join(root, "memory", "memory.limit_in_bytes"))
        if limit and int(limit) < 1 << 60:
            used = int(_read(os.path.join(root, "memory", "memory.usage_in_bytes")) or 0)
            best = (int(limit), used)
    return best


def available_cpus() -> int:
    try:
        n = len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        n = os.cpu_count() or 1
    quota = cgroup_cpu_limit()
    if quota is not None:
        n = min(n, max(1, int(quota)))
    return n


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


def _host_total_memory() -> int:
    info = _meminfo()
    if "MemTotal" in info:
        return info["MemTotal"]
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    except (ValueError, OSError, AttributeError):
        return 8 * 1024**3


def total_memory() -> int:
    host = _host_total_memory()
    cg = cgroup_memory()
    return min(host, cg[0]) if cg else host


def available_memory() -> int:
    avail = _meminfo().get("MemAvailable", _host_total_memory() // 2)
    cg = cgroup_memory()
    return min(avail, max(0, cg[0] - cg[1])) if cg else avail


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
    import sys

    for var in _THREAD_ENV_VARS:
        # numba rejects a new NUMBA_NUM_THREADS once its threads run; it is limited by set_num_threads below
        if not (var == "NUMBA_NUM_THREADS" and "numba" in sys.modules):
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
