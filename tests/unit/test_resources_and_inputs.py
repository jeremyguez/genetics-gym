import numpy as np
import polars as pl
import pytest

from geneticsgym import resources
from geneticsgym.methods.userfile import InputError, normalize_keys, pick_score_column, variant_key


# ------------------------------------------------------------------ resources
@pytest.mark.parametrize("text,expected", [
    ("16G", 16 * 1024**3), ("512M", 512 * 1024**2), ("0.5T", 1024**4 // 2), ("2gb", 2 * 1024**3),
    (1000, 1000), (None, None),
])
def test_parse_size(text, expected):
    assert resources.parse_size(text) == expected


def test_parse_size_rejects_garbage():
    with pytest.raises(ValueError):
        resources.parse_size("lots")


def test_workers_bounded_by_threads_and_memory(monkeypatch):
    monkeypatch.setattr(resources, "current_rss", lambda: 1 * 1024**3)
    b = resources.Budget(threads=8, max_memory=5 * 1024**3)
    assert b.workers_for(1 * 1024**3) == 4          # 4 GB left
    assert b.workers_for(100 * 1024**2) == 8        # thread-bound
    assert b.workers_for(10 * 1024**3) == 1         # never zero
    assert b.workers_for(1, cap=3) == 3


def _fake_cgroup(monkeypatch, tmp_path, proc_cgroup, files):
    for rel, content in files.items():
        p = tmp_path / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(content)
    real_read = resources._read
    monkeypatch.setattr(resources, "_read",
                        lambda path: proc_cgroup if path == "/proc/self/cgroup" else real_read(path))
    monkeypatch.setattr(resources, "_CGROUP_ROOT", str(tmp_path))


def test_cgroup_v2_limits_use_tightest_ancestor(monkeypatch, tmp_path):
    _fake_cgroup(monkeypatch, tmp_path, "0::/job/step\n", {
        "cgroup.controllers": "cpu memory",
        "cpu.max": "max 100000",
        "job/cpu.max": "400000 100000",
        "job/step/cpu.max": "max 100000",
        "job/memory.max": str(8 * 1024**3),
        "job/memory.current": str(3 * 1024**3),
        "job/step/memory.max": "max",
    })
    assert resources.cgroup_cpu_limit() == 4.0
    assert resources.cgroup_memory() == (8 * 1024**3, 3 * 1024**3)
    assert resources.available_cpus() <= 4
    assert resources.total_memory() <= 8 * 1024**3
    assert resources.available_memory() <= 5 * 1024**3


def test_cgroup_v1_limits_and_unlimited(monkeypatch, tmp_path):
    _fake_cgroup(monkeypatch, tmp_path, "4:memory:/docker/x\n", {
        "cpu/cpu.cfs_quota_us": "150000",
        "cpu/cpu.cfs_period_us": "100000",
        "memory/memory.limit_in_bytes": str(2 * 1024**3),
        "memory/memory.usage_in_bytes": str(1024**3),
    })
    assert resources.cgroup_cpu_limit() == 1.5
    assert resources.cgroup_memory() == (2 * 1024**3, 1024**3)
    assert resources.available_cpus() == 1

    _fake_cgroup(monkeypatch, tmp_path / "none", "0::/\n", {
        "cgroup.controllers": "", "cpu.max": "max 100000", "memory.max": "max",
    })
    assert resources.cgroup_cpu_limit() is None and resources.cgroup_memory() is None


def test_configure_precedence(monkeypatch):
    for var in resources._THREAD_ENV_VARS:
        monkeypatch.setenv(var, "1")
    monkeypatch.setattr(resources, "_BUDGET", None)
    monkeypatch.setenv("GGYM_THREADS", "3")
    monkeypatch.setenv("GGYM_MAX_MEMORY", "2G")
    monkeypatch.setattr(resources, "available_cpus", lambda: 16)
    b = resources.configure(user_config={"threads": 5, "max_memory": "8G"})
    assert b.threads == 3 and b.max_memory == 2 * 1024**3            # env beats config
    b = resources.configure(threads=2, max_memory="1G")
    assert b.threads == 2 and b.max_memory == 1024**3                # argument beats env
    import os
    assert os.environ["POLARS_MAX_THREADS"] == "2"
    monkeypatch.delenv("GGYM_THREADS")
    monkeypatch.delenv("GGYM_MAX_MEMORY")
    b = resources.configure(threads=99)
    assert b.threads == 16                                          # capped at the CPU count


# ------------------------------------------------------------------ user file keys
def test_normalize_four_columns_with_aliases():
    df = pl.DataFrame({"CHR": ["chr1", "X"], "Position": [10, 20], "REF": ["a", "C"], "ALT": ["g", "T"],
                       "gene_id": ["ENSG0001.5", "ENSG0002"], "score": [0.1, 0.2]})
    out, has_gene = normalize_keys(df)
    assert has_gene
    assert out["chrom"].to_list() == ["chr1", "chrX"]
    assert out["ref"].to_list() == ["A", "C"]
    assert out["ensg"].to_list() == ["ENSG0001", "ENSG0002"]


@pytest.mark.parametrize("v", ["1-12345-A-G", "chr1:12345:A:G", "1_12345_A/G", "chr1:12345:A>G"])
def test_normalize_variant_column(v):
    out, has_gene = normalize_keys(pl.DataFrame({"variant": [v], "score": [1.0]}))
    assert not has_gene
    assert out.select("chrom", "pos", "ref", "alt").row(0) == ("chr1", 12345, "A", "G")


def test_normalize_rejects_missing_keys():
    with pytest.raises(InputError):
        normalize_keys(pl.DataFrame({"foo": [1], "score": [1.0]}))


def test_pick_score_column():
    df = pl.DataFrame({"chrom": ["1"], "pos": [1], "ref": ["A"], "alt": ["G"], "my_vep": [0.3]})
    assert pick_score_column(df, None, "x") == "my_vep"
    df2 = df.with_columns(other=pl.lit(1.0))
    with pytest.raises(InputError):
        pick_score_column(df2, None, "x")
    assert pick_score_column(df2, "other", "x") == "other"


@pytest.mark.parametrize("name", ["scores.tsv", "scores.tsv.gz", "scores.csv.gz"])
def test_load_scores_text_formats_with_comments(tmp_path, name):
    import gzip

    from geneticsgym.methods.userfile import load_scores

    sep = "," if ".csv" in name else "\t"
    text = "## produced by my tool\n## GRCh38\n" + sep.join(["variant", "ensg", "my_score"]) + "\n" + "".join(
        sep.join([f"chr1:{100 + i}:A:G", "ENSG00000000001", str(i / 10)]) + "\n" for i in range(5))
    path = tmp_path / name
    if name.endswith(".gz"):
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    else:
        path.write_text(text)
    df, stats = load_scores(path)
    assert df.height == 5
    np.testing.assert_allclose(np.sort(df["s"].to_numpy()), [0, 0.1, 0.2, 0.3, 0.4], rtol=1e-6)


def test_variant_key_is_unique_and_null_for_indels():
    df = pl.DataFrame({"chrom": ["chr1", "chr1", "chr1", "chrX", "chr1"],
                       "pos": [100, 100, 101, 100, 100], "ref": ["A", "A", "A", "A", "AT"],
                       "alt": ["G", "T", "G", "G", "A"]})
    k = df.select(variant_key())["k"].to_list()
    assert k[4] is None
    assert len(set(k[:4])) == 4
    assert np.all(np.diff(np.array(k[:3], dtype=np.uint64).astype(np.int64)) != 0)
