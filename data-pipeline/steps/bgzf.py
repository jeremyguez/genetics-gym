"""Parallel reading of large block-gzipped text files (CADD, GPN-MSA: 8.8 billion lines each).

The file is cut into byte ranges at BGZF block boundaries; each worker inflates its blocks, drops the partial first
line (the previous worker reads it to its end) and hands complete lines to a callback. No index is needed.
"""

from __future__ import annotations

import os
import struct
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

MAGIC = b"\x1f\x8b\x08\x04"
BC_HEADER = 18  # gzip header (12) + 'BC' extra subfield (6); BSIZE = total block size - 1


def _block_size(head: bytes) -> int:
    if head[:4] != MAGIC or head[12:14] != b"BC":
        raise ValueError("not a BGZF block")
    return struct.unpack("<H", head[16:18])[0] + 1


def _next_block(f, offset: int) -> int:
    """Offset of the first BGZF block starting at or after `offset` (checked by chaining two blocks)."""
    size = os.fstat(f.fileno()).st_size
    while offset < size:
        f.seek(offset)
        buf = f.read(1 << 18)
        i = buf.find(MAGIC)
        while i >= 0:
            cand = offset + i
            f.seek(cand)
            try:
                nxt = cand + _block_size(f.read(BC_HEADER))
                f.seek(nxt)
                head = f.read(BC_HEADER)
                if nxt == size or (len(head) == BC_HEADER and _block_size(head)):
                    return cand
            except ValueError:
                pass
            i = buf.find(MAGIC, i + 1)
        offset += len(buf) - 3
    return size


def ranges(path: Path, n: int) -> list[tuple[int, int]]:
    size = path.stat().st_size
    with open(path, "rb") as f:
        starts = sorted({_next_block(f, size * k // n) for k in range(n)} | {0})
    starts = [x for x in starts if x < size]
    return list(zip(starts, starts[1:] + [size]))


def _inflate(f, offset: int) -> tuple[bytes, int]:
    f.seek(offset)
    head = f.read(BC_HEADER)
    bsize = _block_size(head)
    body = f.read(bsize - BC_HEADER)
    return zlib.decompress(body[:-8], -15), offset + bsize


def read_lines(path: Path, start: int, end: int, batch: int = 1 << 28):
    """Yield chunks of complete lines (bytes) of the blocks in [start, end)."""
    size = path.stat().st_size
    with open(path, "rb") as f:
        off, buf, first = start, bytearray(), False
        if start > 0:
            # the first line belongs to the previous range unless the previous block ends with a newline
            prev = cur = _next_block(f, max(0, start - (1 << 16) - BC_HEADER))
            while cur < start:
                prev, (_, cur) = cur, _inflate(f, cur)
            if cur != start:
                raise ValueError(f"block chain does not reach {start}")
            first = not _inflate(f, prev)[0].endswith(b"\n")
        ends_line = True
        while off < end:
            data, off = _inflate(f, off)
            if data:
                ends_line = data.endswith(b"\n")
            buf += data
            if first:
                cut = buf.find(b"\n")
                if cut < 0:
                    continue
                del buf[:cut + 1]
                first = False
            if len(buf) >= batch:
                cut = buf.rfind(b"\n") + 1
                yield bytes(buf[:cut])
                del buf[:cut]
        # finish the last line, which may continue in the next worker's blocks
        while off < size and not ends_line:
            data, off = _inflate(f, off)
            cut = data.find(b"\n")
            if cut >= 0:
                buf += data[:cut + 1]
                break
            buf += data
        if buf:
            yield bytes(buf)


def parallel(path: Path, worker, n_chunks: int, n_procs: int, *args) -> list:
    """Run worker(path, start, end, index, *args) on every byte range; returns the workers' results in order."""
    rs = ranges(path, n_chunks)
    with ProcessPoolExecutor(n_procs) as ex:
        futs = [ex.submit(worker, path, a, b, i, *args) for i, (a, b) in enumerate(rs)]
        return [fu.result() for fu in futs]
