"""GIAB stratification BED files -> lake tables `hard_to_map` and `tandem_repeats` (synthetic files only)."""

from __future__ import annotations

import gzip
import json

import duckdb
import synthetic_lake

from genomemo.ingest import regions


def _bed(path, lines):
    with gzip.open(path, "wt") as f:
        f.write("".join(line + "\n" for line in lines))


def test_bed_intervals_become_one_based_closed_rows_per_kind(tmp_path, monkeypatch):
    root = synthetic_lake.use(synthetic_lake.build(tmp_path / "data"), monkeypatch)
    monkeypatch.setattr(regions, "LAKE", root / "lake")
    monkeypatch.setattr(regions, "SOURCES", root / "sources")
    assert regions.ingest_regions()["missing_sources"] == {"hard_to_map": "genomemo fetch giab_strat",
                                                            "tandem_repeats": "genomemo fetch giab_strat"}  # nothing downloaded

    src = root / "sources" / "giab_strat" / "v0"
    src.mkdir(parents=True)
    _bed(src / regions.KINDS["segdup"], ["chr1\t99\t200", "chrUn_KI270742v1\t0\t50", "chrX\t0\t10"])
    _bed(src / regions.KINDS["nonunique_100"], ["chr1\t150\t151"])
    _bed(src / regions.KINDS["nonunique_250"], ["chr2\t10\t20"])
    out = regions.ingest_regions()
    assert out["hard_to_map"]["n_intervals"] == 4  # the unplaced contig is left out
    # a release downloaded before the tandem-repeat file was added to the catalogue: that table alone is missing
    assert out["tandem_repeats"] is None and out["missing_sources"] == {"tandem_repeats": "genomemo fetch giab_strat"}
    rows = duckdb.connect().execute(
        f"SELECT chrom, start_pos, end_pos, kind FROM read_parquet('{root}/lake/hard_to_map/*.parquet') ORDER BY ALL").fetchall()
    # BED is 0-based and half-open: 99-200 covers bases 100 to 200, and 150-151 is the single base 151
    assert rows == [("chr1", 100, 200, "segdup"), ("chr1", 151, 151, "nonunique_100"), ("chr2", 11, 20, "nonunique_250"),
                    ("chrX", 1, 10, "segdup")]  # fmt: skip
    meta = json.loads((root / "lake" / "_meta" / "giab_strat.json").read_text())
    assert meta["n_rows"] == 4 and "v0" in meta["version"] and meta["details"]["kinds"]["segdup"]["intervals"] == 2


def test_a_release_missing_a_file_is_not_used(tmp_path, monkeypatch):
    monkeypatch.setattr(regions, "SOURCES", tmp_path)
    d = tmp_path / "giab_strat" / "v9"
    d.mkdir(parents=True)
    _bed(d / regions.KINDS["segdup"], ["chr1\t0\t5"])
    assert regions.latest_dir() is None


def test_tandem_repeats_are_a_table_of_their_own(tmp_path, monkeypatch):
    """The repeat stretches never become a kind of `hard_to_map`: every reader of that table demotes on any kind."""
    root = synthetic_lake.use(synthetic_lake.build(tmp_path / "data"), monkeypatch)
    monkeypatch.setattr(regions, "LAKE", root / "lake")
    monkeypatch.setattr(regions, "SOURCES", root / "sources")
    src = root / "sources" / "giab_strat" / "v0"
    src.mkdir(parents=True)
    for name in regions.KINDS.values():
        _bed(src / name, ["chr1\t99\t200"])
    _bed(src / regions.TR_FILE, ["chr1\t9\t20", "chr1_KI270706v1_random\t0\t50", "chrY\t0\t7"])
    out = regions.ingest_regions()
    assert "missing_sources" not in out and out["tandem_repeats"]["n_intervals"] == 2
    con = duckdb.connect()
    assert con.execute(f"SELECT chrom, start_pos, end_pos FROM read_parquet('{root}/lake/tandem_repeats/*.parquet') "
                       "ORDER BY ALL").fetchall() == [("chr1", 10, 20), ("chrY", 1, 7)]  # fmt: skip
    kinds = con.execute(f"SELECT DISTINCT kind FROM read_parquet('{root}/lake/hard_to_map/*.parquet') ORDER BY 1").fetchall()
    assert [k[0] for k in kinds] == sorted(regions.KINDS)
    meta = json.loads((root / "lake" / "_meta" / "tandem_repeats.json").read_text())
    assert meta["n_rows"] == 2 and "v0" in meta["version"] and meta["details"]["file"] == regions.TR_FILE
