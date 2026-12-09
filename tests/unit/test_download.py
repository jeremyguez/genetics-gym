"""Extraction of the bundle archives, with and without the tarfile extraction filters (Python < 3.11.4)."""

from __future__ import annotations

import io
import tarfile

import pytest

from geneticsgym.data import download


def _archive(path, members: dict[str, bytes], link: str | None = None):
    with tarfile.open(path, "w") as tf:
        for name, data in members.items():
            ti = tarfile.TarInfo(name)
            ti.size = len(data)
            tf.addfile(ti, io.BytesIO(data))
        if link:
            ti = tarfile.TarInfo("core/link")
            ti.type, ti.linkname = tarfile.SYMTYPE, link
            tf.addfile(ti)
    return path


@pytest.fixture(params=["filters", "no_filters"])
def tar_filters(request, monkeypatch):
    if request.param == "no_filters":
        monkeypatch.setattr(download, "TAR_FILTERS", False)
    return request.param


def test_extract_bundle_archive(tmp_path, tar_filters):
    arch = _archive(tmp_path / "a.tar", {"core/manifest.json": b"{}", "core/universe/x.parquet": b"abc"})
    download._extract(arch, tmp_path / "out")
    assert (tmp_path / "out" / "core" / "manifest.json").read_bytes() == b"{}"
    assert (tmp_path / "out" / "core" / "universe" / "x.parquet").read_bytes() == b"abc"


@pytest.mark.parametrize("members, link", [({"../evil": b"x"}, None), ({"core/ok": b"x"}, "/etc/passwd")])
def test_extract_refuses_members_outside_the_bundle(tmp_path, tar_filters, members, link):
    arch = _archive(tmp_path / "a.tar", members, link)
    with pytest.raises(tarfile.TarError if tar_filters == "filters" else RuntimeError):
        download._extract(arch, tmp_path / "out")
    assert not (tmp_path / "evil").exists()
