"""The identity crosswalk: conflicts found, nothing auto-confirmed, nothing inferred."""
import csv
import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]

COCAINE = "ZPUCINDJVBIVPJ-LJISPDSOSA-N"
SCOPOLAMINE = "STECJAGHUSJQJN-FWXGHANASA-N"


@pytest.fixture(scope="session")
def cw():
    spec = importlib.util.spec_from_file_location("make_crosswalk", ROOT / "benchmarks" / "make_crosswalk.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules["make_crosswalk"] = module
    spec.loader.exec_module(module)
    return module


def jcamp(tmp_path, *entries, name="lib.HPJ"):
    """entries are (entry_id, name, formula, cas)."""
    blocks = []
    for entry_id, compound, formula, cas in entries:
        blocks += [f"##TITLE=Mass spectrum of {compound}, SWGDRUG entry {entry_id}",
                   f"##CAS NAME={compound}", f"##MOLFORM={formula}", f"##CAS REGISTRY NO={cas}",
                   "##XYDATA=(XY..XY)", "82.0, 999", "182.0, 540", "##END="]
    path = tmp_path / name
    path.write_text("\n".join(blocks) + "\n", encoding="utf-8")
    return path


def sdf(tmp_path, *entries, name="r.sdf"):
    """entries are (name, inchikey, formula)."""
    chunks = []
    for compound, key, formula in entries:
        chunks.append(f"{compound}\n  fixture\n\n\n> <NAME>\n{compound} LOW\n> <INCHIKEY>\n{key}\n"
                      f"> <FORMULA>\n{formula}\n> <MASS SPECTRAL PEAKS>\n82.0 999\n182.0 540\n$$$$\n")
    path = tmp_path / name
    path.write_text("".join(chunks), encoding="utf-8")
    return path


# --- reading each library ---------------------------------------------------

def test_swgdrug_records_are_read_with_their_identifiers(cw, pt, tmp_path):
    rows = cw.swgdrug_rows(jcamp(tmp_path, (42, "Cocaine", "C17H21NO4", "50-36-2")), pt)
    assert len(rows) == 1
    assert rows[0]["original_library_name"] == "Cocaine"
    assert rows[0]["cas"] == "50-36-2"
    assert rows[0]["entry_id"] == 42
    assert rows[0]["source"] == "SWGDRUG"


def test_the_original_library_name_is_kept_verbatim(cw, pt, tmp_path):
    rows = cw.swgdrug_rows(jcamp(tmp_path, (1, "Cocaine hydrochloride", "C17H22ClNO4", "53-21-4")), pt)
    assert rows[0]["original_library_name"] == "Cocaine hydrochloride"
    assert rows[0]["normalised_name"] == "cocaine", "the normalised form sits beside it, not over it"


def test_dart_records_carry_connectivity(cw, pt, dp, tmp_path):
    rows = cw.dart_rows(sdf(tmp_path, ("Cocaine", COCAINE, "C17H21NO4")), dp, pt)
    assert rows[0]["inchikey"] == COCAINE
    assert rows[0]["connectivity"] == "ZPUCINDJVBIVPJ"
    assert rows[0]["source"] == "DART-MS"


# --- nothing is inferred ----------------------------------------------------

def test_a_missing_identifier_stays_blank(cw, pt, tmp_path):
    rows = cw.swgdrug_rows(jcamp(tmp_path, (1, "Unknown X9", "C10H15N", "")), pt)
    assert rows[0]["cas"] == ""
    assert rows[0]["inchikey"] == "" and rows[0]["smiles"] == ""


def test_swgdrug_records_never_gain_an_inchikey(cw, pt, dp, tmp_path):
    """A name match may propose a connectivity in notes; it must not fill the identifier column."""
    rows = cw.build(jcamp(tmp_path, (1, "Cocaine", "C17H21NO4", "50-36-2")),
                    sdf(tmp_path, ("Cocaine", COCAINE, "C17H21NO4")), pt, dp)
    swgdrug = next(r for r in rows if r["source"] == "SWGDRUG")
    assert swgdrug["inchikey"] == ""
    assert "candidate connectivity" in swgdrug["notes"]


# --- conflicts --------------------------------------------------------------

def test_one_cas_with_two_formulae_is_conflicting(cw, pt, tmp_path):
    rows = cw.build(jcamp(tmp_path, (1, "Cocaine", "C17H21NO4", "50-36-2"),
                                    (2, "Cocaine variant", "C17H22ClNO4", "50-36-2")), None, pt, None)
    assert all(r["identity_status"] == "conflicting" for r in rows)
    assert "also carries formula" in rows[0]["evidence"]


def test_one_name_and_formula_under_two_cas_numbers_is_conflicting(cw, pt, tmp_path):
    rows = cw.build(jcamp(tmp_path, (1, "Methcathinone", "C10H13NO", "5650-44-2"),
                                    (2, "Methcathinone", "C10H13NO", "1234-56-7")), None, pt, None)
    assert all(r["identity_status"] == "conflicting" for r in rows)
    assert "also deposited under CAS" in rows[0]["evidence"]


def test_consistent_duplicates_are_not_conflicting(cw, pt, tmp_path):
    rows = cw.build(jcamp(tmp_path, (1, "Cocaine", "C17H21NO4", "50-36-2"),
                                    (2, "Cocaine", "C17H21NO4", "50-36-2")), None, pt, None)
    assert not any(r["identity_status"] == "conflicting" for r in rows)


def test_two_different_compounds_are_not_conflicting(cw, pt, tmp_path):
    rows = cw.build(jcamp(tmp_path, (1, "Cocaine", "C17H21NO4", "50-36-2"),
                                    (2, "Heroin", "C21H23NO5", "561-27-3")), None, pt, None)
    assert not any(r["identity_status"] == "conflicting" for r in rows)


def test_an_isomer_is_not_a_conflict(cw, pt, tmp_path):
    """Same formula, different compound, different CAS: a real pair, not a data problem."""
    rows = cw.build(jcamp(tmp_path, (1, "Cocaine", "C17H21NO4", "50-36-2"),
                                    (2, "Scopolamine", "C17H21NO4", "51-34-3")), None, pt, None)
    assert not any(r["identity_status"] == "conflicting" for r in rows)


# --- cross-library links ----------------------------------------------------

def test_a_name_and_formula_match_across_libraries_is_only_probable(cw, pt, dp, tmp_path):
    rows = cw.build(jcamp(tmp_path, (1, "Cocaine", "C17H21NO4", "50-36-2")),
                    sdf(tmp_path, ("Cocaine", COCAINE, "C17H21NO4")), pt, dp)
    assert {r["identity_status"] for r in rows} == {"probable"}
    assert "no shared structure identifier" in rows[0]["evidence"]


def test_a_formula_match_without_a_name_match_is_not_linked(cw, pt, dp, tmp_path):
    """Same molecular formula alone must never link two records."""
    rows = cw.build(jcamp(tmp_path, (1, "Cocaine", "C17H21NO4", "50-36-2")),
                    sdf(tmp_path, ("Scopolamine", SCOPOLAMINE, "C17H21NO4")), pt, dp)
    assert not any(r["identity_status"] == "probable" for r in rows)


def test_a_name_match_with_a_different_formula_is_not_linked(cw, pt, dp, tmp_path):
    rows = cw.build(jcamp(tmp_path, (1, "Methcathinone", "C10H13NO", "5650-44-2")),
                    sdf(tmp_path, ("Methcathinone", COCAINE, "C11H15NO")), pt, dp)
    assert not any(r["identity_status"] == "probable" for r in rows)


def test_a_conflicting_record_is_not_upgraded_by_a_link(cw, pt, dp, tmp_path):
    rows = cw.build(jcamp(tmp_path, (1, "Cocaine", "C17H21NO4", "50-36-2"),
                                    (2, "Cocaine", "C17H21NO4", "99-99-9")),
                    sdf(tmp_path, ("Cocaine", COCAINE, "C17H21NO4")), pt, dp)
    swgdrug = [r for r in rows if r["source"] == "SWGDRUG"]
    assert all(r["identity_status"] == "conflicting" for r in swgdrug), \
        "a cross-library name match does not settle a conflict inside a library"


def test_an_ambiguous_link_says_so(cw, pt, dp, tmp_path):
    rows = cw.build(jcamp(tmp_path, (1, "Cocaine", "C17H21NO4", "50-36-2")),
                    sdf(tmp_path, ("Cocaine", COCAINE, "C17H21NO4"),
                                  ("Cocaine", SCOPOLAMINE, "C17H21NO4")), pt, dp)
    swgdrug = next(r for r in rows if r["source"] == "SWGDRUG")
    assert "one of several" in swgdrug["evidence"]


# --- statuses ---------------------------------------------------------------

def test_nothing_is_ever_marked_confirmed(cw, pt, dp, tmp_path):
    rows = cw.build(jcamp(tmp_path, (1, "Cocaine", "C17H21NO4", "50-36-2"),
                                    (2, "Heroin", "C21H23NO5", "561-27-3"),
                                    (3, "Unknown X9", "C10H15N", "")),
                    sdf(tmp_path, ("Cocaine", COCAINE, "C17H21NO4")), pt, dp)
    assert "confirmed" not in {r["identity_status"] for r in rows}


def test_the_adjudicator_column_is_left_empty(cw, pt, tmp_path):
    rows = cw.build(jcamp(tmp_path, (1, "Cocaine", "C17H21NO4", "50-36-2")), None, pt, None)
    assert all(r["adjudicator"] == "" for r in rows)


def test_a_record_with_no_identifier_is_unresolved(cw, pt, tmp_path):
    rows = cw.build(jcamp(tmp_path, (1, "Unknown X9", "C10H15N", "")), None, pt, None)
    assert rows[0]["identity_status"] == "unresolved"
    assert "nothing anchors" in rows[0]["evidence"]


def test_an_anchored_record_with_no_finding_is_unreviewed(cw, pt, tmp_path):
    rows = cw.build(jcamp(tmp_path, (1, "Cocaine", "C17H21NO4", "50-36-2")), None, pt, None)
    assert rows[0]["identity_status"] == "unreviewed"


def test_every_record_gets_a_status(cw, pt, dp, tmp_path):
    rows = cw.build(jcamp(tmp_path, (1, "Cocaine", "C17H21NO4", "50-36-2"),
                                    (2, "Unknown X9", "C10H15N", "")),
                    sdf(tmp_path, ("Heroin", "GVGLGOZIDCSQPN-PVHGPHFFSA-N", "C21H23NO5")), pt, dp)
    assert all(r["identity_status"] for r in rows)


# --- output -----------------------------------------------------------------

def test_the_file_has_the_documented_columns(cw, pt, tmp_path):
    out = tmp_path / "crosswalk.csv"
    cw.write(out, cw.build(jcamp(tmp_path, (1, "Cocaine", "C17H21NO4", "50-36-2")), None, pt, None))
    assert next(csv.reader(open(out, encoding="utf-8"))) == cw.FIELDS


def test_the_script_runs_from_the_command_line(cw, tmp_path, capsys):
    path = jcamp(tmp_path, (1, "Cocaine", "C17H21NO4", "50-36-2"), (2, "Unknown X9", "C10H15N", ""))
    out = tmp_path / "out" / "crosswalk.csv"
    cw.main(["--jcamp", str(path), "--out", str(out)])
    rows = list(csv.DictReader(open(out, encoding="utf-8")))
    assert len(rows) == 2
    assert "no record is marked confirmed" in capsys.readouterr().out


def test_a_missing_input_fails_with_a_clear_message(cw, tmp_path):
    with pytest.raises(SystemExit, match="not found"):
        cw.main(["--jcamp", str(tmp_path / "absent.HPJ")])


def test_no_input_at_all_fails(cw):
    with pytest.raises(SystemExit, match="--jcamp"):
        cw.main([])
