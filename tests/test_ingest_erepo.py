"""ClinGen Evidence Repository export -> lake table `panel_moi` (a synthetic export only)."""

from __future__ import annotations

import datetime as dt
import json

import duckdb
import pytest
import synthetic_lake

from genomemo.ingest import erepo

HEADER = ["#Variation", "ClinVar Variation Id", "Allele Registry Id", "HGVS Expressions", "HGNC Gene Symbol", "Disease",
          "Mondo Id", "Mode of Inheritance", "Assertion", "Applied Evidence Codes (Met)",
          "Applied Evidence Codes (Not Met)", "Summary of interpretation", "PubMed Articles", "Expert Panel",
          "Guideline", "Approval Date", "Published Date", "Retracted", "Evidence Repo Link", "Uuid"]  # fmt: skip

# Every mode text the export of 2026-12-10 holds, and a few it could hold, with the code the table stores.
MODES = [
    ("Autosomal dominant inheritance", "AD"),
    ("Autosomal recessive inheritance", "AR"),
    ("X-linked inheritance", "XL"),
    ("Semidominant inheritance", "SD"),
    ("Mitochondrial inheritance", "MT"),
    ("X-linked inheritance (recessive (HP:0001419))", "XL"),
    ("X-linked inheritance (dominant (HP:0001423))", "XL"),
    ("X-linked inheritance (primarily recessive with milder female expression)", "XL"),
    ("Autosomal dominant inheritance (mosaic)", "AD"),
    ("Autosomal dominant inheritance (with paternal imprinting (HP:0012274))", "AD"),
    ("Autosomal recessive inheritance (with genetic anticipation)", "AR"),
    ("Mitochondrial inheritance (primarily or exclusively heteroplasmic)", "MT"),
    ("Undetermined mode of inheritance", "other"),
    ("", "other"),
    ("  autosomal   RECESSIVE inheritance ", "AR"),  # case and spaces aside
    ("Autosomal dominant", "other"),  # not the whole base
    ("Autosomal dominant inheritance, X-linked inheritance", "other"),
    ("Autosomal dominant inheritance (unclosed", "other"),
    ("Digenic inheritance", "other"),
]


def _line(vid="1", moi="Autosomal recessive inheritance", assertion="Pathogenic", retracted="false", gene="GENEA",
          disease="synthetic disease", mondo="MONDO:0000001", panel="Synthetic VCEP", approved="2026-01-02",
          published="2026-02-03", uuid="00000000-0000-0000-0000-000000000001") -> str:
    fields = {"ClinVar Variation Id": vid, "HGNC Gene Symbol": gene, "Disease": disease, "Mondo Id": mondo,
              "Mode of Inheritance": moi, "Assertion": assertion, "Expert Panel": panel, "Approval Date": approved,
              "Published Date": published, "Retracted": retracted, "Uuid": uuid}  # fmt: skip
    return "\t".join(fields.get(h, "x") for h in HEADER)


def _export(path, lines, header=HEADER):
    path.write_text("\t".join(header) + "\n" + "".join(line + "\n" for line in lines), encoding="utf-8")
    return path


@pytest.mark.parametrize(("text", "code"), MODES)
def test_every_mode_text_maps_to_one_code(text, code):
    assert erepo.moi_code(text) == code


def test_kept_and_dropped_rows(tmp_path):
    lines = [
        _line(vid="10", moi=text, uuid=f"u{i}") for i, (text, _) in enumerate(MODES)
    ] + [
        _line(vid="20", assertion="Likely Pathogenic", uuid="lp"),
        _line(vid="21", assertion="Uncertain Significance"), _line(vid="22", assertion="Benign"),
        _line(vid="23", assertion="Likely Benign"),
        _line(vid="24", retracted="true"), _line(vid="25", retracted=""),
        _line(vid="-"), _line(vid=""), _line(vid="12a"), _line(vid="0"), _line(vid="1234567890123"),
        "too\tfew\tfields",
        _line(vid="26", mondo="not a mondo id", approved="02/01/2026", published="2026-13-40", uuid="odd",
              disease="a\x07 disease\twith a tab"),  # a tab inside a field: one field too many
        _line(vid="27", mondo="MONDO:0000002", disease="  spaced \x01 out  ", gene="", panel="P" * 600, uuid="w"),
    ]  # fmt: skip
    rows, stats = erepo.parse(_export(tmp_path / "erepo.tabbed.txt", lines))
    assert stats["rows_read"] == len(lines)
    assert stats["dropped"] == {"bad_variation_id": 3, "malformed": 2, "no_variation_id": 2, "not_plp": 3,
                                "retracted": 1, "retracted_unclear": 1}  # fmt: skip
    assert stats["dropped_assertions"] == {"Benign": 1, "Likely Benign": 1, "Uncertain Significance": 1}
    assert stats["rows_kept"] == len(rows) == len(MODES) + 2
    by_uuid = {r["uuid"]: r for r in rows}
    assert [by_uuid[f"u{i}"]["moi"] for i in range(len(MODES))] == [code for _, code in MODES]
    assert by_uuid["u0"]["moi_text"] == "Autosomal dominant inheritance" and by_uuid["u13"]["moi_text"] is None
    assert by_uuid["lp"]["assertion"] == "Likely Pathogenic" and by_uuid["lp"]["variation_id"] == 20
    assert by_uuid["u0"]["approval_date"] == dt.date(2026, 1, 2) and by_uuid["u0"]["mondo_id"] == "MONDO:0000001"
    w = by_uuid["w"]  # control characters and runs of spaces go, an empty field is None, long text is cut
    assert (w["disease"], w["gene"], len(w["panel"])) == ("spaced out", None, erepo.MAX_TEXT)
    assert stats["kept_by_moi"]["XL"] == 4 and stats["kept_by_moi"]["other"] == 6
    assert stats["variation_ids"] == 3 and stats["variation_ids_with_several_modes"] == 1


def test_a_bad_field_is_null_not_a_guess(tmp_path):
    rows, _ = erepo.parse(_export(tmp_path / "e.txt", [
        _line(vid="26", mondo="not a mondo id", approved="02/01/2026", published="2026-13-40")]))
    assert (rows[0]["mondo_id"], rows[0]["approval_date"], rows[0]["published_date"]) == (None, None, None)


def test_an_export_without_a_column_it_reads_is_refused(tmp_path):
    path = _export(tmp_path / "e.txt", [_line()], header=[h for h in HEADER if h != "Mode of Inheritance"])
    with pytest.raises(erepo.ExportError, match="Mode of Inheritance"):
        erepo.parse(path)


def test_the_table_is_written_through_staging_with_its_provenance(tmp_path, monkeypatch):
    root = synthetic_lake.use(synthetic_lake.build(tmp_path / "data"), monkeypatch)
    monkeypatch.setattr(erepo, "LAKE", root / "lake")
    monkeypatch.setattr(erepo, "SOURCES", root / "sources")
    with pytest.raises(FileNotFoundError, match="genomemo fetch clingen_erepo"):
        erepo.ingest_erepo()
    src = root / "sources" / "clingen_erepo" / "2026-12-10"
    src.mkdir(parents=True)
    _export(src / erepo.FILENAME, [_line(vid="7"), _line(vid="8", moi="Autosomal dominant inheritance", uuid="b"),
                                   _line(vid="9", assertion="Benign")])  # fmt: skip
    (root / "lake" / "panel_moi").mkdir(parents=True)
    (root / "lake" / "panel_moi" / "stale.parquet").write_text("an older version's file")
    targets = []
    real = erepo.staging.replacing

    def spy(target):
        targets.append(target)
        return real(target)

    monkeypatch.setattr(erepo.staging, "replacing", spy)
    details = erepo.ingest_erepo()
    assert targets == [root / "lake" / "panel_moi"]
    assert sorted(p.name for p in (root / "lake" / "panel_moi").iterdir()) == ["panel_moi.parquet"]
    got = duckdb.connect().execute(f"""SELECT variation_id, moi, typeof(variation_id), typeof(approval_date)
        FROM read_parquet('{root}/lake/panel_moi/*.parquet') ORDER BY 1""").fetchall()  # fmt: skip
    assert got == [(7, "AR", "BIGINT", "DATE"), (8, "AD", "BIGINT", "DATE")]
    meta = json.loads((root / "lake" / "_meta" / "clingen_erepo.json").read_text())
    assert (meta["version"], meta["n_rows"], meta["url"]) == ("2026-12-10", 2, erepo.URL)
    assert meta["details"]["dropped"] == {"not_plp": 1} and details["rows_read"] == 3
    assert "CC0" in meta["details"]["licence"]


def test_the_fetch_catalog_and_setup_know_the_source():
    from genomemo import cli, fetch

    src = fetch.CATALOG["clingen_erepo"]
    assert src.dated and list(src.files) == [erepo.FILENAME] and src.files[erepo.FILENAME] == erepo.URL
    assert "CC0" in src.licence
    assert "clingen_erepo" in [name for name, _ in cli.SETUP_SOURCES]
    assert (["ingest", "erepo"], ["panel_moi"]) in [(args, done) for _, args, done in cli.SETUP_TABLES]
