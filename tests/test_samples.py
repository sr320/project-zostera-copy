"""metadata/samples.tsv: BioSample parsing, the per-study rules, and the committed table."""
from __future__ import annotations

import csv
from pathlib import Path

import pytest

from zostera import samples as S
from zostera.mirror import included_runs

REPO = Path(__file__).resolve().parents[1]

NCBI_XML = """<BioSampleSet>
<BioSample accession="SAMN1"><Ids><Id db="BioSample" is_primary="1">SAMN1</Id>
<Id db_label="Sample name">B_CC01</Id></Ids>
<Description><Title>Plant sample</Title></Description><Owner><Name>UC Merced</Name></Owner>
<Attributes><Attribute attribute_name="geo_loc_name" harmonized_name="geo_loc_name">USA: California, Sonoma County, Bodega Harbor, Campbell Cove</Attribute>
<Attribute attribute_name="lat_lon" harmonized_name="lat_lon">38.30966 N 123.05841 W</Attribute>
<Attribute attribute_name="isolation_source" harmonized_name="isolation_source">upper intertidal</Attribute>
<Attribute attribute_name="odd name">x</Attribute></Attributes></BioSample></BioSampleSet>"""

ENA_XML = """<SAMPLE_SET><SAMPLE accession="SAMEA9" alias="ZOS-112" center_name="CCR">
<TITLE>ZOS-112</TITLE><DESCRIPTION>Sogne</DESCRIPTION><SAMPLE_ATTRIBUTES>
<SAMPLE_ATTRIBUTE><TAG>geographic location (latitude)</TAG><VALUE>58.04882</VALUE></SAMPLE_ATTRIBUTE>
<SAMPLE_ATTRIBUTE><TAG>geographic location (longitude)</TAG><VALUE>7.828274</VALUE></SAMPLE_ATTRIBUTE>
<SAMPLE_ATTRIBUTE><TAG>geographic location (country and/or sea)</TAG><VALUE>Norway</VALUE></SAMPLE_ATTRIBUTE>
</SAMPLE_ATTRIBUTES></SAMPLE></SAMPLE_SET>"""


def _run(run, sample, project, bases="7815000000", alias=""):
    return {"run_accession": run, "sample_accession": sample, "study_accession": project,
            "scientific_name": "Zostera marina", "tax_id": "29655", "library_strategy": "WGS",
            "library_layout": "PAIRED", "instrument_model": "Illumina NovaSeq 6000",
            "base_count": bases, "sample_alias": alias, "collection_date": ""}


def test_parse_ncbi_biosamples_keeps_every_attribute():
    rec = S.parse_ncbi_biosamples(NCBI_XML)["SAMN1"]
    assert rec["sample_name"] == "B_CC01"
    assert rec["owner"] == "UC Merced"
    assert rec["lat_lon"] == "38.30966 N 123.05841 W"
    assert rec["odd name"] == "x"


def test_parse_ena_sample():
    rec = S.parse_ena_sample(ENA_XML)["SAMEA9"]
    assert rec["description"] == "Sogne"
    assert rec["geographic location (latitude)"] == "58.04882"


def test_fetch_sends_samea_to_ena_never_to_ncbi():
    asked = []

    def post(url, data):
        asked.append(data["id"])
        return NCBI_XML

    got = S.fetch_biosamples(["SAMN1", "SAMEA9"], post=post, get=lambda url: ENA_XML, sleep=lambda s: None)
    assert asked == ["SAMN1"]
    assert set(got) == {"SAMN1", "SAMEA9"}


def test_fetch_refuses_a_record_that_was_not_asked_for():
    with pytest.raises(S.SamplesError, match="unexpected"):
        S.fetch_biosamples(["SAMN2"], post=lambda url, data: NCBI_XML, sleep=lambda s: None)


def test_parse_lat_lon():
    assert S.parse_lat_lon("38.3197 N 123.0551 W") == ("38.3197", "-123.0551")
    assert S.parse_lat_lon("34.2978 N 132.9163 E") == ("34.2978", "132.9163")
    assert S.parse_lat_lon("missing") == ("", "")


def test_region_of():
    assert S.region_of("USA", "-123.05") == "NE Pacific"
    assert S.region_of("Canada", "-68.2") == "NW Atlantic"
    assert S.region_of("Canada", "", "Pacific") == "NE Pacific"
    assert S.region_of("Canada", "", "Gulf") == "NW Atlantic"
    assert S.region_of("USA", "", "", "Bodega Harbor") == "NE Pacific"
    assert S.region_of("USA", "") == ""
    assert S.region_of("Croatia", "15.5") == "Mediterranean"


def test_sample_ids_prefix_names_that_collide_ignoring_case():
    ids = S.sample_ids({"SAMN1": ("PRJA", "blue"), "SAMN2": ("PRJB", "BLUE"),
                        "SAMN3": ("PRJB", "98_"), "SAMN4": ("PRJB", "")})
    assert ids == {"SAMN1": "PRJA_blue", "SAMN2": "PRJB_BLUE", "SAMN3": "98", "SAMN4": "SAMN4"}


def test_build_rows_bodega_tomales_and_norway():
    bio = {**S.parse_ncbi_biosamples(NCBI_XML), **S.parse_ena_sample(ENA_XML)}
    rows = S.build_rows([_run("SRR1", "SAMN1", "PRJNA887384"), _run("SRR2", "SAMN1", "PRJNA887384"),
                         _run("ERR1", "SAMEA9", "PRJEB50028", bases="6300")], bio)
    a, b, n = rows
    assert (a["sample_id"], a["site"], a["site_name"], a["source_group"]) == ("B_CC01", "B_CC", "Campbell Cove", "Bodega Harbor")
    assert (a["lat"], a["lon"], a["region"], a["tidal_position"]) == ("38.30966", "-123.05841", "NE Pacific", "upper intertidal")
    assert (a["run_depth_x"], a["sample_depth_x"], b["sample_depth_x"]) == ("30.0", "60.0", "60.0")
    assert (n["site"], n["region"], n["lat"]) == ("Sogne", "NE Atlantic", "58.04882")
    assert n["include"] == "no" and "6,300 bases" in n["exclude_reason"]
    assert a["include"] == "yes"
    assert set(a) == set(S.COLUMNS)


def test_build_rows_marks_unusable_runs():
    bio = S.parse_ncbi_biosamples(NCBI_XML)
    run = next(iter(S.UNUSABLE_RUNS))
    kept, dropped = S.build_rows([_run("SRR1", "SAMN1", "PRJNA887384"), _run(run, "SAMN1", "PRJNA887384")], bio)
    assert kept["include"] == "yes"
    assert dropped["include"] == "no" and dropped["exclude_reason"] == S.UNUSABLE_RUNS[run]


def test_build_rows_needs_every_biosample():
    with pytest.raises(S.SamplesError, match="no BioSample record"):
        S.build_rows([_run("SRR1", "SAMN404", "PRJNA887384")], {})


# --- the committed table ---------------------------------------------------------

def _committed():
    with (REPO / S.SAMPLES).open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_committed_table_is_what_the_inputs_give():
    rows = S.build_rows(S.mirrored_runs(REPO), S.read_attributes(S.latest_attributes(REPO)))
    assert (REPO / S.SAMPLES).read_text() == S.render(rows)


def test_committed_table_lists_every_mirrored_run_once():
    rows = _committed()
    runs = [r["run_accession"] for r in rows]
    assert len(runs) == len(set(runs)) == 729
    assert len({r["sample_accession"] for r in rows}) == 615
    assert len({r["bioproject"] for r in rows}) == 214
    by_sample = {}
    for r in rows:
        by_sample.setdefault(r["sample_accession"], set()).add(r["sample_id"])
    assert all(len(v) == 1 for v in by_sample.values())
    assert len({next(iter(v)).lower() for v in by_sample.values()}) == 615
    assert all(r["region"] and r["site"] and r["dataset"] for r in rows)


def test_mirror_takes_exactly_the_included_runs():
    rows = _committed()
    dropped = [r for r in rows if r["include"] != "yes"]
    assert sorted(r["run_accession"] for r in dropped) == sorted(["SRR21814109", *S.UNUSABLE_RUNS])
    assert all(r["exclude_reason"] for r in dropped)
    keep = included_runs(REPO, "PRJNA887384")
    assert len(keep) == 239 and "SRR21814109" not in keep
    assert included_runs(REPO, "PRJNA463024") == {r["run_accession"] for r in rows if r["bioproject"] == "PRJNA463024"}


def test_committed_table_phase0_corrections():
    rows = _committed()
    zm15 = [r for r in rows if r["sample_alias"].startswith("ZM15")]
    assert len(zm15) == 10
    assert {(r["site"], r["site_name"], r["country"], r["region"], r["lon"]) for r in zm15} == {
        ("WN", "Wales-North", "United Kingdom", "NE Atlantic", "-4.4503")
    }
    zm16 = [r for r in rows if r["sample_alias"].startswith("ZM16")]
    assert len(zm16) == 11
    assert {(r["site"], r["site_name"], r["country"], r["region"], r["lon"]) for r in zm16} == {
        ("PO", "Portugal (Ria Formosa)", "Portugal", "NE Atlantic", "-7.4932")
    }
    was = [r for r in rows if r["sample_alias"].startswith("WAS")]
    assert was and {r["site_name"] for r in was} == {"Washington (Willapa Bay)"}
    pools = [r for r in rows if r["bioproject"] == "PRJNA891275"]
    assert len(pools) == 23
    assert all(r["role"] == "pool" and r["lat"] and r["lon"] and r["collection_date"] == "2021" for r in pools)
    assert {r["region"] for r in pools if r["sample_id"] == "TSW_23"} == {"NE Pacific"}
    assert {r["region"] for r in pools if r["sample_id"] != "TSW_23"} == {"NW Atlantic"}
