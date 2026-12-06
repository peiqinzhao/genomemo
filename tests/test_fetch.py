"""The download catalog, without the network: where files go, digests, the PharmCAT layout."""

from __future__ import annotations

import datetime as dt
import hashlib
import io
import json
import tarfile

import pytest

from genomemo import fetch
from genomemo.fetch import Source


@pytest.fixture
def env(tmp_path, monkeypatch):
    monkeypatch.setattr(fetch, "DATA", tmp_path)
    monkeypatch.setattr(fetch, "SOURCES", tmp_path / "sources")
    served: dict[str, bytes] = {}

    def fetch_file(url, dest, segments=1):
        if dest.exists():
            return "cached"
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(served[url])
        return "downloaded"

    monkeypatch.setattr(fetch, "fetch_file", fetch_file)
    return tmp_path, served


def use(monkeypatch, source: Source) -> None:
    monkeypatch.setitem(fetch.CATALOG, source.name, source)


def test_every_catalog_entry_is_public_https_and_named_once():
    for s in fetch.CATALOG.values():
        assert s.files and s.licence and s.about, s.name
        assert all(url.startswith("https://") for url in s.files.values()), s.name
        assert set(s.sha256) <= set(s.files), s.name
    assert {"reference", "clinvar", "pharmcat", "giab_hg005"} <= set(fetch.CATALOG)  # a fresh clone needs these


def test_a_source_with_a_root_goes_under_data_not_sources(env, monkeypatch):
    tmp, served = env
    use(monkeypatch, Source("ref", "v1", "about", "licence", {"a.fa.gz": "https://x/a"}, root="ref/GRCh38"))
    served["https://x/a"] = b"ACGT"
    assert fetch.fetch("ref") == {"a.fa.gz": "downloaded"}
    assert (tmp / "ref/GRCh38/a.fa.gz").read_bytes() == b"ACGT"
    assert fetch.fetch("ref") == {"a.fa.gz": "cached"}


def test_a_dated_source_keeps_its_copy_until_asked_to_update(env, monkeypatch):
    tmp, served = env
    src = Source("weekly", "dated", "about", "licence", {"x.vcf.gz": "https://x/x"}, dated=True)
    use(monkeypatch, src)
    old = tmp / "sources/weekly/2020-01-01"
    old.mkdir(parents=True)
    (old / "x.vcf.gz").write_bytes(b"old")
    assert src.dir == old and fetch.fetch("weekly") == {"x.vcf.gz": "cached"}
    served["https://x/x"] = b"new"
    assert fetch.fetch("weekly", update=True) == {"x.vcf.gz": "downloaded"}
    today = tmp / "sources/weekly" / dt.date.today().isoformat()
    assert (today / "x.vcf.gz").read_bytes() == b"new" and (old / "x.vcf.gz").read_bytes() == b"old"
    assert src.dir == today  # the newest copy is the one in use


def test_a_wrong_digest_fails_the_fetch(env, monkeypatch):
    _, served = env
    good = hashlib.sha256(b"right").hexdigest()
    use(monkeypatch, Source("signed", "v1", "about", "licence", {"f": "https://x/f"}, sha256={"f": good}))
    served["https://x/f"] = b"tampered"
    assert fetch.fetch("signed")["f"].startswith("FAILED: sha256")


def test_pharmcat_is_unpacked_the_way_the_runner_expects(env, monkeypatch):
    tmp, served = env
    bundle = io.BytesIO()
    with tarfile.open(fileobj=bundle, mode="w:gz") as tar:
        for name, body in {"pharmcat_vcf_preprocessor": b"#!/bin/sh\n", "pcat/common.py": b"PHARMCAT_VERSION = '9.9.9'\n"}.items():
            info = tarfile.TarInfo(name)
            info.size = len(body)
            tar.addfile(info, io.BytesIO(body))
    files = {"pharmcat-pipeline-9.9.9.tar.gz": bundle.getvalue(), "pharmcat-9.9.9-all.jar": b"jar"}
    digests = {k: hashlib.sha256(v).hexdigest() for k, v in files.items()}
    use(monkeypatch, Source("pharmcat", "9.9.9", "about", "licence", {k: f"https://x/{k}" for k in files}, sha256=digests))
    served.update({f"https://x/{k}": v for k, v in files.items()})
    assert set(fetch.fetch("pharmcat").values()) == {"downloaded"}
    root = tmp / "sources/pharmcat/9.9.9"
    assert (root / "pipeline/pharmcat_vcf_preprocessor").exists() and (root / "pipeline/pcat/common.py").exists()
    assert json.loads((root / "release.json").read_text())["sha256"] == digests


def test_a_bundle_cannot_write_outside_its_folder(env, monkeypatch):
    tmp, served = env
    bundle = io.BytesIO()
    with tarfile.open(fileobj=bundle, mode="w:gz") as tar:
        info = tarfile.TarInfo("../../escaped.txt")
        info.size = 1
        tar.addfile(info, io.BytesIO(b"x"))
    name = "pharmcat-pipeline-9.9.9.tar.gz"
    use(monkeypatch, Source("pharmcat", "9.9.9", "about", "licence", {name: "https://x/b"},
                            sha256={name: hashlib.sha256(bundle.getvalue()).hexdigest()}))
    served["https://x/b"] = bundle.getvalue()
    with pytest.raises(tarfile.TarError):
        fetch.fetch("pharmcat")
    assert not (tmp / "sources/escaped.txt").exists() and not (tmp / "escaped.txt").exists()
