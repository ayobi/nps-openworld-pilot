"""Formula normalisation, name normalisation and identifier matching.

These decide whether a query compound counts as already in the library, so a false
match here becomes a false "known" and a missed match becomes a false "novel".
"""
import pytest


# --- molecular formula ------------------------------------------------------

def test_formula_key_is_order_independent(pt):
    assert pt.formula_key("C10H15N") == pt.formula_key("C10NH15") == pt.formula_key("NH15C10")


def test_formula_key_fills_in_the_implicit_one(pt):
    assert pt.formula_key("C10H15N") == pt.formula_key("C10H15N1")


def test_formula_key_ignores_whitespace(pt):
    assert pt.formula_key("C17 H21 N O4") == pt.formula_key("C17H21NO4")


def test_formula_key_separates_different_formulae(pt):
    assert pt.formula_key("C10H15N") != pt.formula_key("C10H15N2")


def test_formula_key_reads_two_letter_elements(pt):
    """Cl must not be read as C then l, or chlorinated compounds collapse together."""
    assert pt.formula_key("C10H14ClN") != pt.formula_key("C11H14N")
    assert "Cl1" in pt.formula_key("C10H14ClN")


def test_empty_formula_gives_an_empty_key(pt):
    assert pt.formula_key("") == ""


# --- compound name ----------------------------------------------------------

def test_norm_name_strips_salt_forms(pt):
    assert pt.norm_name("4-Methylmethcathinone hydrochloride") == pt.norm_name("4-methylmethcathinone")


def test_norm_name_spells_out_greek_letters(pt):
    assert pt.norm_name("\u03b1-PVP") == pt.norm_name("alpha-PVP")


def test_norm_name_keeps_primed_positions_distinct(pt):
    """3- and 3'- are different substitution positions and must not normalise together."""
    assert pt.norm_name("3'-Methylfentanyl") != pt.norm_name("3-Methylfentanyl")


def test_norm_name_ignores_case_and_punctuation(pt):
    assert pt.norm_name("JWH-018") == pt.norm_name("jwh 018") == pt.norm_name("Jwh018")


# --- identifiers ------------------------------------------------------------

def rec(name, formula, cas=""):
    return {"name": name, "formula": formula, "cas": cas}


def test_cas_leading_zeros_are_normalised(pt):
    a = pt.identifiers(rec("Cocaine", "C17H21NO4", "0000050-36-2"))
    b = pt.identifiers(rec("Benzoylmethylecgonine", "C17H21NO4", "50-36-2"))
    assert a & b, "the same CAS number written two ways must match"


def test_a_zero_cas_is_not_an_identifier(pt):
    ids = pt.identifiers(rec("Unknown", "C10H15N", "0-00-0"))
    assert not any(kind == "cas" for kind, _ in ids)


def test_name_identifier_carries_the_formula(pt):
    """Same name, different formula is not the same compound; the name key must not match alone."""
    a = pt.identifiers(rec("Methcathinone", "C10H13NO"))
    b = pt.identifiers(rec("Methcathinone", "C11H15NO"))
    assert not a & b


def test_same_name_and_formula_match(pt):
    a = pt.identifiers(rec("Methcathinone", "C10H13NO"))
    b = pt.identifiers(rec("METHCATHINONE", "C10H13NO"))
    assert a & b


def test_different_compounds_do_not_match(pt):
    a = pt.identifiers(rec("Cocaine", "C17H21NO4", "50-36-2"))
    b = pt.identifiers(rec("Heroin", "C21H23NO5", "561-27-3"))
    assert not a & b


def test_a_nameless_record_still_yields_its_cas(pt):
    ids = pt.identifiers(rec("", "C17H21NO4", "50-36-2"))
    assert ids == {("cas", "50-36-2")}


# --- provisional classes ----------------------------------------------------

@pytest.mark.parametrize("name,expected", [
    ("JWH-018", "synthetic cannabinoid"),
    ("Fentanyl", "fentanyl"),
    ("alpha-PVP", "cathinone"),
    ("Ketamine", "arylcyclohexylamine"),
    ("Diazepam", "benzodiazepine"),
])
def test_class_guess_recognises_the_main_families(pt, name, expected):
    assert pt.class_guess(name) == expected


def test_class_guess_is_other_for_an_unrecognised_name(pt):
    assert pt.class_guess("Compound Zeta 7") == "other"
