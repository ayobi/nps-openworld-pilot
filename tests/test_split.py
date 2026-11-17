"""The SWGDRUG temporal split: no future entry may enter a historical reference set.

If a compound added later is searchable at an earlier release, a "new" compound can be
found by name and the headline misnaming rate collapses. These are the tests that keep
the central claim honest, so they assert the invariant directly rather than a number.
"""
from conftest import record


def releases(*spans):
    """Changelog releases in the shape release_ranges returns, oldest first."""
    return [{"release": f"v{i + 1}", "date": None, "ids": set(ids)} for i, ids in enumerate(spans)]


def library(pt, ids):
    return [record(pt, f"Compound {i}", "C10H15N", id_=i) for i in ids]


# --- the leakage invariant --------------------------------------------------

def test_reference_never_contains_an_entry_from_the_release_itself(pt):
    records = library(pt, range(1, 21))
    rel = releases(range(1, 11), range(11, 21))[1]
    ref, queries = pt.release_split(records, rel)
    assert {r["id"] for r in queries} == set(range(11, 21))
    assert {r["id"] for r in ref}.isdisjoint(rel["ids"])


def test_reference_never_contains_an_entry_from_any_later_release(pt):
    records = library(pt, range(1, 31))
    rels = releases(range(1, 11), range(11, 21), range(21, 31))
    for i, rel in enumerate(rels):
        ref, _ = pt.release_split(records, rel)
        future = set().union(set(), *(r["ids"] for r in rels[i:]))
        assert {r["id"] for r in ref}.isdisjoint(future), f"future entries leaked into {rel['release']}"


def test_reference_grows_monotonically_across_releases(pt):
    records = library(pt, range(1, 31))
    sizes = [len(pt.release_split(records, rel)[0])
             for rel in releases(range(1, 11), range(11, 21), range(21, 31))]
    assert sizes == sorted(sizes)


def test_the_first_release_has_no_reference(pt):
    records = library(pt, range(1, 21))
    ref, queries = pt.release_split(records, releases(range(1, 11), range(11, 21))[0])
    assert ref == [] and len(queries) == 10


def test_entries_without_an_id_never_enter_the_reference(pt):
    records = library(pt, range(1, 11)) + [record(pt, "Unnumbered", "C10H15N", id_=None)]
    ref, _ = pt.release_split(records, releases(range(1, 6), range(6, 11))[1])
    assert all(r["id"] is not None for r in ref)


# --- backfill detection -----------------------------------------------------

def test_strictly_increasing_releases_raise_no_warning(pt):
    assert pt.check_release_order(releases(range(1, 11), range(11, 21), range(21, 31))) == []


def test_a_later_release_with_lower_ids_is_flagged(pt):
    """A backfilled or renumbered entry would otherwise sit silently in an earlier reference."""
    problems = pt.check_release_order(releases(range(100, 111), [50, 51], range(200, 211)))
    assert [p["release"] for p in problems] == ["v1"]
    assert problems[0]["leaked"] == [50, 51]


def test_the_flag_names_every_affected_release(pt):
    problems = pt.check_release_order(releases(range(100, 111), range(200, 211), [5]))
    assert [p["release"] for p in problems] == ["v1", "v2"]


# --- known versus novel -----------------------------------------------------

def test_a_compound_already_in_the_reference_is_known(pt):
    ref = [record(pt, "Cocaine", "C17H21NO4", cas="50-36-2", id_=1)]
    query = record(pt, "Cocaine", "C17H21NO4", cas="50-36-2", id_=9)
    [row] = pt.run_queries([query], ref, "v2", None)
    assert row["status"] == "known"


def test_a_compound_absent_from_the_reference_is_novel(pt):
    ref = [record(pt, "Cocaine", "C17H21NO4", cas="50-36-2", id_=1)]
    query = record(pt, "alpha-PVP", "C15H21NO", cas="14530-33-7", id_=9)
    [row] = pt.run_queries([query], ref, "v2", None)
    assert row["status"] == "novel"
    assert row["top_hit_name"] == "Cocaine", "a novel query still gets a name, and it is wrong"


def test_a_synonym_with_the_same_cas_counts_as_known(pt):
    ref = [record(pt, "Benzoylmethylecgonine", "C17H21NO4", cas="50-36-2", id_=1)]
    query = record(pt, "Cocaine", "C17H21NO4", cas="0000050-36-2", id_=9)
    [row] = pt.run_queries([query], ref, "v2", None)
    assert row["status"] == "known", "a synonym must not be counted as a new compound"


def test_the_same_name_with_a_different_formula_stays_novel(pt):
    ref = [record(pt, "Methcathinone", "C10H13NO", id_=1)]
    query = record(pt, "Methcathinone", "C11H15NO", id_=9)
    [row] = pt.run_queries([query], ref, "v2", None)
    assert row["status"] == "novel"


def test_a_known_query_reports_where_its_true_match_ranked(pt):
    ref = [record(pt, "Cocaine", "C17H21NO4", cas="50-36-2", id_=1,
                  peaks=[(82.0, 999.0), (182.0, 540.0)]),
           record(pt, "Heroin", "C21H23NO5", cas="561-27-3", id_=2,
                  peaks=[(55.0, 999.0), (91.0, 400.0)])]
    query = record(pt, "Cocaine", "C17H21NO4", cas="50-36-2", id_=9,
                   peaks=[(82.0, 980.0), (182.0, 560.0)])
    [row] = pt.run_queries([query], ref, "v2", None)
    assert row["top_hit_correct"] is True
    assert row["true_match_rank"] == 1


def test_skip_removes_an_entry_from_the_searchable_pool(pt):
    """The leave-one-out known side depends on skip actually hiding the compound's own spectrum."""
    pool = [record(pt, "Cocaine", "C17H21NO4", id_=1, peaks=[(82.0, 999.0), (182.0, 540.0)]),
            record(pt, "Heroin", "C21H23NO5", id_=2, peaks=[(55.0, 999.0), (91.0, 400.0)])]
    query = record(pt, "Cocaine", "C17H21NO4", id_=1, peaks=[(82.0, 999.0), (182.0, 540.0)])
    assert pt.evaluate(query, pool, set(), skip={0})["top_hit_name"] == "Heroin"
    assert pt.evaluate(query, pool, set())["top_hit_name"] == "Cocaine"


def test_an_isomer_already_in_the_reference_is_reported(pt):
    ref = [record(pt, "Cocaine", "C17H21NO4", cas="50-36-2", id_=1)]
    query = record(pt, "Scopolamine isomer", "C17H21NO4", cas="51-34-3", id_=9)
    [row] = pt.run_queries([query], ref, "v2", None)
    assert row["status"] == "novel"
    assert row["same_formula"] is True
    assert row["isomer_in_reference"] is True
