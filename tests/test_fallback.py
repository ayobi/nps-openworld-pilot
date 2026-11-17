"""Class-level fallback: input handling, score bands, denominators and expert labels.

The failure modes worth testing are the quiet ones. An empty band, an unrecognised
class or a renamed column should not crash the run or, worse, drop compounds from a
denominator and make the fallback look better than it is.
"""
import csv

import pytest

SWGDRUG_HEADER = ["status", "name", "top_hit_name", "top_mf", "same_formula"]
DART_HEADER = ["query", "top_hit", "similarity", "relation"]


def write(path, header, rows):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(rows)
    return path


def swgdrug(tmp_path, rows, header=SWGDRUG_HEADER, name="queries.csv"):
    return write(tmp_path / name, header, rows)


def dart(tmp_path, rows, header=DART_HEADER, name="dart_queries.csv"):
    return write(tmp_path / name, header, rows)


# --- input handling ---------------------------------------------------------

def test_known_queries_are_excluded(fb, classes, tmp_path):
    path = swgdrug(tmp_path, [["novel", "JWH-018", "JWH-073", 910, "False"],
                              ["known", "Cocaine", "Cocaine", 950, "True"]])
    rows, settings = fb.read_rows(path, {}, classes)
    assert len(rows) == 1
    assert settings["library"] == "SWGDRUG"


def test_dart_output_is_detected_from_its_columns(fb, classes, tmp_path):
    path = dart(tmp_path, [["JWH-018", "JWH-073", 0.97, "isomer"]])
    rows, settings = fb.read_rows(path, {}, classes)
    assert settings["library"] == "DART-MS"
    assert settings["confident"] == 0.80
    assert rows[0]["isomer"] is True


def test_a_dart_stereoisomer_counts_as_the_right_isomer_group(fb, classes, tmp_path):
    path = dart(tmp_path, [["Cocaine", "Cocaine epimer", 0.99, "stereoisomer"]])
    rows, _ = fb.read_rows(path, {}, classes)
    assert rows[0]["isomer"] is True


def test_a_dart_other_relation_is_not_an_isomer(fb, classes, tmp_path):
    path = dart(tmp_path, [["JWH-018", "Heroin", 0.81, "other"]])
    rows, _ = fb.read_rows(path, {}, classes)
    assert rows[0]["isomer"] is False


def test_a_missing_column_is_named_in_the_error(fb, classes, tmp_path):
    path = swgdrug(tmp_path, [["novel", "JWH-018", "JWH-073", 910]],
                   header=["status", "name", "top_hit_name", "top_mf"])
    with pytest.raises(SystemExit, match="same_formula"):
        fb.read_rows(path, {}, classes)


def test_a_missing_dart_column_is_named_in_the_error(fb, classes, tmp_path):
    path = dart(tmp_path, [["JWH-018", 0.97, "isomer"]], header=["query", "similarity", "relation"])
    with pytest.raises(SystemExit, match="top_hit"):
        fb.read_rows(path, {}, classes)


def test_an_empty_file_with_headers_yields_no_rows(fb, classes, tmp_path):
    rows, _ = fb.read_rows(swgdrug(tmp_path, []), {}, classes)
    assert rows == []


def test_a_blank_score_does_not_crash_the_run(fb, classes, tmp_path):
    path = swgdrug(tmp_path, [["novel", "JWH-018", "JWH-073", "", "False"]])
    rows, _ = fb.read_rows(path, {}, classes)
    assert rows[0]["score"] == 0.0


@pytest.mark.parametrize("value,expected", [("910", 910.0), ("", 0.0), (None, 0.0), ("n/a", 0.0)])
def test_to_float_is_defensive(fb, value, expected):
    assert fb.to_float(value) == expected


# --- score bands and denominators -------------------------------------------

def rows(*triples):
    """(score, isomer, q_class, hit_class) rows in the shape band_table expects."""
    return [{"score": s, "isomer": i, "q_class": q, "hit_class": h,
             "class_source": "provisional" if q else "none"} for s, i, q, h in triples]


def test_every_band_is_reported_even_when_empty(fb):
    table = fb.band_table(rows((950, True, "cathinone", "cathinone")), fb.SWGDRUG_BANDS)
    assert len(table) == len(fb.SWGDRUG_BANDS)
    assert [t["novel"] for t in table] == [1, 0, 0, 0, 0]


def test_an_empty_band_does_not_divide_by_zero(fb):
    table = fb.band_table([], fb.SWGDRUG_BANDS)
    assert all(t["novel"] == 0 and t["class_assessable"] == 0 for t in table)


def test_the_denominators_account_for_every_compound(fb):
    table = fb.band_table(rows((950, True, "cathinone", "cathinone"),
                               (940, False, None, None),
                               (810, False, "fentanyl", "cathinone")), fb.SWGDRUG_BANDS)
    for band in table:
        assert band["class_assessable"] + band["class_not_assessable"] == band["novel"], \
            "a compound without an assessable class must be counted, not dropped"


def test_the_assessable_outcomes_sum_to_their_denominator(fb):
    table = fb.band_table(rows((950, True, "cathinone", "cathinone"),
                               (940, False, "cathinone", "cathinone"),
                               (930, False, "cathinone", "fentanyl")), fb.SWGDRUG_BANDS)
    top = table[0]
    assert top["isomer_group_right_assessable"] + top["class_right_only"] + top["neither"] == \
           top["class_assessable"]


def test_a_compound_with_no_class_still_counts_in_the_isomer_column(fb):
    """isomer_group_right is over every new compound; it does not need a class."""
    table = fb.band_table(rows((950, True, None, None)), fb.SWGDRUG_BANDS)
    assert table[0]["isomer_group_right"] == 1
    assert table[0]["class_assessable"] == 0


def test_bands_are_half_open_at_the_upper_edge(fb):
    table = fb.band_table(rows((900, False, None, None), (899, False, None, None)),
                          fb.SWGDRUG_BANDS)
    assert [t["novel"] for t in table[:2]] == [1, 1], "900 is in the top band, 899 in the next"


def test_dart_bands_cover_the_zero_to_one_range(fb):
    table = fb.band_table(rows((0.99, False, None, None), (0.5, False, None, None)), fb.DART_BANDS)
    assert table[0]["novel"] == 1 and table[-1]["novel"] == 1


def test_the_band_table_keeps_a_stable_column_set(fb):
    table = fb.band_table(rows((950, True, "cathinone", "cathinone")), fb.SWGDRUG_BANDS)
    assert list(table[0]) == fb.BAND_FIELDS


# --- classes ----------------------------------------------------------------

def test_an_unrecognised_name_has_no_provisional_class(fb, classes):
    assert fb.provisional_class("Compound Zeta 7", classes) is None


def test_an_unrecognised_name_is_not_pooled_into_other(fb, classes):
    """pilot_temporal.class_guess returns "other"; pooling there would let two unrelated
    compounds count as a class match."""
    a = fb.classify("Compound Zeta 7", {}, classes)
    b = fb.classify("Compound Omega 9", {}, classes)
    assert a[0] is None and b[0] is None
    table = fb.band_table(rows((950, False, a[0], b[0])), fb.SWGDRUG_BANDS)
    assert table[0]["class_right_only"] == 0
    assert table[0]["class_not_assessable"] == 1


def test_a_recognised_name_gets_a_provisional_class(fb, classes):
    assert fb.classify("alpha-PVP", {}, classes) == ("cathinone", "provisional")


def test_an_expert_label_wins_over_the_name_pattern(fb, classes):
    expert = {"jwh-018": "expert cannabinoid"}
    assert fb.classify("JWH-018", expert, classes) == ("expert cannabinoid", "expert")


def test_the_expert_file_does_not_overwrite_the_provisional_rules(fb, classes):
    fb.classify("JWH-018", {"jwh-018": "expert cannabinoid"}, classes)
    assert fb.provisional_class("JWH-018", classes) == "synthetic cannabinoid"


def test_expert_labels_are_matched_case_insensitively(fb, classes):
    assert fb.classify("  JWH-018  ", {"jwh-018": "expert cannabinoid"}, classes)[0] == "expert cannabinoid"


def test_the_class_source_is_reported_per_band(fb, classes, tmp_path):
    path = swgdrug(tmp_path, [["novel", "JWH-018", "JWH-073", 950, "False"],
                              ["novel", "alpha-PVP", "MDPV", 940, "False"]])
    rows_, settings = fb.read_rows(path, {"jwh-018": "expert cannabinoid"}, classes)
    table = fb.band_table(rows_, settings["bands"])
    assert table[0]["expert_classed"] == 1
    assert table[0]["provisional_classed"] == 1


def test_an_expert_file_needs_the_expected_columns(fb, tmp_path):
    path = write(tmp_path / "expert.csv", ["compound", "notes"], [["JWH-018", "hello"]])
    with pytest.raises(SystemExit, match="drug_class"):
        fb.load_expert_classes(path)


def test_an_expert_file_may_be_partly_filled(fb, tmp_path):
    path = write(tmp_path / "expert.csv", ["compound", "drug_class"],
                 [["JWH-018", "expert cannabinoid"], ["alpha-PVP", ""]])
    table = fb.load_expert_classes(path)
    assert table == {"jwh-018": "expert cannabinoid"}, "a blank label falls back to the name rule"


def test_no_expert_file_means_no_expert_labels(fb):
    assert fb.load_expert_classes(None) == {}


# --- summary and figure -----------------------------------------------------

def test_the_summary_is_safe_on_empty_input(fb):
    settings = {"library": "SWGDRUG", "score": "match factor", "confident": 800}
    [line] = fb.summary_lines([], settings)
    assert "nothing to report" in line


def test_the_summary_handles_an_empty_confident_band(fb):
    settings = {"library": "SWGDRUG", "score": "match factor", "confident": 800}
    lines = fb.summary_lines(rows((500, False, "cathinone", "cathinone")), settings)
    assert any("no compound reached" in line for line in lines)


def test_the_summary_handles_a_confident_band_with_no_classes(fb):
    settings = {"library": "SWGDRUG", "score": "match factor", "confident": 800}
    lines = fb.summary_lines(rows((950, False, None, None)), settings)
    assert any("no class could be assigned" in line for line in lines)


def test_the_summary_reports_denominators(fb):
    settings = {"library": "SWGDRUG", "score": "match factor", "confident": 800}
    lines = fb.summary_lines(rows((950, True, "cathinone", "cathinone"),
                                  (500, False, "cathinone", "cathinone")), settings)
    assert "1 of 2" in lines[0]


def test_the_figure_is_skipped_when_nothing_is_assessable(fb, tmp_path):
    table = fb.band_table(rows((950, True, None, None)), fb.SWGDRUG_BANDS)
    settings = {"library": "SWGDRUG", "score": "match factor"}
    assert fb.plot_bands(table, settings, tmp_path / "fig") is False
    assert not (tmp_path / "fig.png").exists()


def test_the_figure_is_drawn_when_a_class_is_assessable(fb, tmp_path):
    table = fb.band_table(rows((950, True, "cathinone", "cathinone")), fb.SWGDRUG_BANDS)
    settings = {"library": "SWGDRUG", "score": "match factor"}
    assert fb.plot_bands(table, settings, tmp_path / "fig") is True
    assert (tmp_path / "fig.png").exists() and (tmp_path / "fig.pdf").exists()


# --- end to end -------------------------------------------------------------

def test_the_script_runs_from_the_command_line(fb, tmp_path, capsys):
    path = swgdrug(tmp_path, [["novel", "JWH-018", "JWH-073", 950, "False"],
                              ["novel", "alpha-PVP", "MDPV", 810, "False"],
                              ["known", "Cocaine", "Cocaine", 990, "True"]])
    out = tmp_path / "out"
    fb.main([str(path), str(out), "--no-plot"])
    written = list(csv.DictReader(open(out / "fallback_by_band.csv", encoding="utf-8")))
    assert sum(int(r["novel"]) for r in written) == 2, "the known query is not a new compound"
    assert "novel compounds: 2" in capsys.readouterr().out


def test_the_dart_output_is_written_under_its_own_prefix(fb, tmp_path):
    path = dart(tmp_path, [["JWH-018", "JWH-073", 0.97, "isomer"]])
    out = tmp_path / "out"
    fb.main([str(path), str(out), "--no-plot"])
    assert (out / "dart_fallback_by_band.csv").exists()
    assert not (out / "fallback_by_band.csv").exists()


def test_a_missing_input_file_fails_with_a_clear_message(fb, tmp_path):
    with pytest.raises(SystemExit, match="not found"):
        fb.main([str(tmp_path / "absent.csv"), str(tmp_path)])


def test_the_run_states_that_classes_are_provisional(fb, tmp_path, capsys):
    path = swgdrug(tmp_path, [["novel", "JWH-018", "JWH-073", 950, "False"]])
    fb.main([str(path), str(tmp_path / "out"), "--no-plot"])
    assert "provisional" in capsys.readouterr().out


def test_an_expert_file_is_reported_in_the_run(fb, tmp_path, capsys):
    path = swgdrug(tmp_path, [["novel", "JWH-018", "JWH-073", 950, "False"]])
    expert = write(tmp_path / "expert.csv", ["compound", "drug_class"], [["JWH-018", "cannabinoid"]])
    fb.main([str(path), str(tmp_path / "out"), "--classes", str(expert), "--no-plot"])
    assert "expert class file" in capsys.readouterr().out
