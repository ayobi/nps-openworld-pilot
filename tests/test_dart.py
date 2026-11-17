"""DART-MS: SDF parsing, energy levels, and the connectivity-level temporal split.

The DART side tells isomers apart by InChIKey rather than by name, so the tests that
matter are about connectivity: a stereoisomer is not a new compound, and a compound
whose full key changed but whose connectivity did not is re-keyed, not new.
"""
import pytest

# Two real-shaped InChIKeys. The first block is connectivity, the second stereochemistry.
COCAINE = "ZPUCINDJVBIVPJ-LJISPDSOSA-N"
COCAINE_EPIMER = "ZPUCINDJVBIVPJ-XXXXXXXXSA-N"   # same connectivity, different stereochemistry
SCOPOLAMINE = "STECJAGHUSJQJN-FWXGHANASA-N"      # C17H21NO4 as well: an isomer, not a stereoisomer
HEROIN = "GVGLGOZIDCSQPN-PVHGPHFFSA-N"


def entry(name, key, formula, peaks, level="LOW"):
    lines = [name, "  fixture", "", "", f"> <NAME>\n{name} {level}", f"> <INCHIKEY>\n{key}",
             f"> <FORMULA>\n{formula}",
             "> <MASS SPECTRAL PEAKS>\n" + "\n".join(f"{mz} {i}" for mz, i in peaks)]
    return "\n".join(lines) + "\n$$$$\n"


def sdf(tmp_path, name, *entries):
    path = tmp_path / name
    path.write_text("".join(entries), encoding="utf-8")
    return path


# --- formula and connectivity ----------------------------------------------

def test_formula_key_is_order_independent(dp):
    assert dp.formula_key("C10H14ClN") == dp.formula_key("C10Cl1H14N1")


def test_block_is_the_connectivity_layer(dp):
    assert dp.block(COCAINE) == dp.block(COCAINE_EPIMER) == "ZPUCINDJVBIVPJ"


@pytest.mark.parametrize("key,fkey,expected", [
    (COCAINE_EPIMER, "C17H21N1O4", "stereoisomer"),
    (SCOPOLAMINE, "C17H21N1O4", "isomer"),
    (HEROIN, "C21H23N1O5", "other"),
])
def test_relation_separates_stereoisomers_isomers_and_others(dp, key, fkey, expected):
    query = {"key": COCAINE, "fkey": "C17H21N1O4"}
    assert dp.relation(query, {"key": key, "fkey": fkey}) == expected


def test_relation_without_a_formula_falls_back_to_other(dp):
    assert dp.relation({"key": COCAINE, "fkey": ""}, {"key": HEROIN, "fkey": ""}) == "other"


# --- spectrum preparation ---------------------------------------------------

def test_prepare_drops_peaks_below_the_relative_floor(dp):
    prepared = dp.prepare([(50.0, 100.0), (60.0, 4.0), (70.0, 50.0)], 0.05)
    assert prepared["mz"] == [50.0, 70.0], "the 4% peak is below a 5% floor"


def test_prepare_scales_to_the_base_peak(dp):
    prepared = dp.prepare([(50.0, 200.0), (70.0, 100.0)], 0.0)
    assert prepared["w"][0] == pytest.approx(1.0)
    assert prepared["w"][1] == pytest.approx(0.5 ** 0.5)


def test_prepare_sorts_by_mass(dp):
    prepared = dp.prepare([(70.0, 50.0), (50.0, 100.0)], 0.0)
    assert prepared["mz"] == sorted(prepared["mz"]), "cosine walks both peak lists in m/z order"


def test_prepare_of_an_empty_spectrum_is_none(dp):
    assert dp.prepare([], 0.05) is None
    assert dp.prepare([(50.0, 0.0)], 0.05) is None


# --- cosine -----------------------------------------------------------------

def test_cosine_self_is_one(dp):
    a = dp.prepare([(50.0, 100.0), (70.0, 50.0)], 0.0)
    assert dp.cosine(a, a, 0.01) == pytest.approx(1.0)


def test_cosine_of_disjoint_spectra_is_zero(dp):
    a = dp.prepare([(50.0, 100.0)], 0.0)
    b = dp.prepare([(90.0, 100.0)], 0.0)
    assert dp.cosine(a, b, 0.01) == 0.0


def test_cosine_matches_within_tolerance_only(dp):
    a = dp.prepare([(50.000, 100.0)], 0.0)
    b = dp.prepare([(50.004, 100.0)], 0.0)
    assert dp.cosine(a, b, 0.01) == pytest.approx(1.0)
    assert dp.cosine(a, b, 0.001) == 0.0


def test_cosine_matches_each_peak_once(dp):
    """Two query peaks inside tolerance of one reference peak must not both score."""
    a = dp.prepare([(50.000, 100.0), (50.002, 100.0)], 0.0)
    b = dp.prepare([(50.001, 100.0)], 0.0)
    assert dp.cosine(a, b, 0.01) <= 1.0


# --- SDF parsing ------------------------------------------------------------

def test_parse_sdf_keys_compounds_by_inchikey(dp, tmp_path):
    path = sdf(tmp_path, "r1.sdf",
               entry("Cocaine", COCAINE, "C17H21NO4", [(82.0, 999.0), (182.0, 540.0)]),
               entry("Heroin", HEROIN, "C21H23NO5", [(55.0, 999.0), (91.0, 400.0)]))
    compounds, unlabelled = dp.parse_sdf(path, 0.0)
    assert set(compounds) == {COCAINE, HEROIN}
    assert compounds[COCAINE]["fkey"] == dp.formula_key("C17H21NO4")
    assert unlabelled == 0


def test_parse_sdf_collects_the_energy_levels_of_one_compound(dp, tmp_path):
    path = sdf(tmp_path, "r1.sdf",
               entry("Cocaine", COCAINE, "C17H21NO4", [(82.0, 999.0)], level="LOW"),
               entry("Cocaine", COCAINE, "C17H21NO4", [(82.0, 500.0), (182.0, 999.0)], level="MED"),
               entry("Cocaine", COCAINE, "C17H21NO4", [(182.0, 999.0)], level="HIGH"))
    compounds, _ = dp.parse_sdf(path, 0.0)
    assert sorted(compounds[COCAINE]["spectra"]) == [1, 2, 3]


def test_parse_sdf_reads_voltage_labels_as_the_same_levels(dp, tmp_path):
    """2021-2022 releases label energies +30 V / +60 V / +90 V; 2023 on use LOW / MED / HIGH."""
    volts = sdf(tmp_path, "volts.sdf",
                entry("Cocaine", COCAINE, "C17H21NO4", [(82.0, 999.0)], level="+30 V"))
    words = sdf(tmp_path, "words.sdf",
                entry("Cocaine", COCAINE, "C17H21NO4", [(82.0, 999.0)], level="LOW"))
    assert sorted(dp.parse_sdf(volts, 0.0)[0][COCAINE]["spectra"]) == \
           sorted(dp.parse_sdf(words, 0.0)[0][COCAINE]["spectra"]) == [1]


def test_parse_sdf_strips_the_energy_suffix_from_the_name(dp, tmp_path):
    path = sdf(tmp_path, "r1.sdf", entry("Cocaine", COCAINE, "C17H21NO4", [(82.0, 999.0)]))
    compounds, _ = dp.parse_sdf(path, 0.0)
    assert compounds[COCAINE]["name"] == "Cocaine"


def test_parse_sdf_counts_unlabelled_energies(dp, tmp_path):
    path = tmp_path / "r1.sdf"
    path.write_text("Cocaine\n\n\n\n> <NAME>\nCocaine\n> <INCHIKEY>\n" + COCAINE +
                    "\n> <FORMULA>\nC17H21NO4\n> <MASS SPECTRAL PEAKS>\n82.0 999\n$$$$\n",
                    encoding="utf-8")
    _, unlabelled = dp.parse_sdf(path, 0.0)
    assert unlabelled == 1


def test_parse_sdf_drops_compounds_with_no_usable_spectrum(dp, tmp_path):
    path = sdf(tmp_path, "r1.sdf", entry("Ghost", HEROIN, "C21H23NO5", [(55.0, 0.0)]))
    compounds, _ = dp.parse_sdf(path, 0.0)
    assert compounds == {}


# --- the temporal split -----------------------------------------------------

def new_connectivities(old_path, new_path, dp):
    """Connectivities present in the new release and absent from the old, as dart_pilot splits them."""
    old, _ = dp.parse_sdf(old_path, 0.0)
    new, _ = dp.parse_sdf(new_path, 0.0)
    seen = {dp.block(k) for k in old}
    return {dp.block(k) for k in new} - seen


def test_a_compound_absent_from_the_earlier_release_is_new(dp, tmp_path):
    old = sdf(tmp_path, "old.sdf", entry("Cocaine", COCAINE, "C17H21NO4", [(82.0, 999.0)]))
    new = sdf(tmp_path, "new.sdf",
              entry("Cocaine", COCAINE, "C17H21NO4", [(82.0, 999.0)]),
              entry("Heroin", HEROIN, "C21H23NO5", [(55.0, 999.0)]))
    assert new_connectivities(old, new, dp) == {dp.block(HEROIN)}


def test_a_re_keyed_compound_is_not_new(dp, tmp_path):
    """Same connectivity, corrected stereochemistry: a re-key, not an arrival."""
    old = sdf(tmp_path, "old.sdf", entry("Cocaine", COCAINE, "C17H21NO4", [(82.0, 999.0)]))
    new = sdf(tmp_path, "new.sdf", entry("Cocaine", COCAINE_EPIMER, "C17H21NO4", [(82.0, 999.0)]))
    assert new_connectivities(old, new, dp) == set(), "a changed stereo layer is not a new compound"


def test_an_isomer_of_a_known_compound_is_new(dp, tmp_path):
    """Same formula is not the same compound; a true constitutional isomer does arrive."""
    old = sdf(tmp_path, "old.sdf", entry("Cocaine", COCAINE, "C17H21NO4", [(82.0, 999.0)]))
    new = sdf(tmp_path, "new.sdf", entry("Scopolamine", SCOPOLAMINE, "C17H21NO4", [(82.0, 999.0)]))
    assert new_connectivities(old, new, dp) == {dp.block(SCOPOLAMINE)}


def test_the_earlier_release_never_contributes_a_new_compound(dp, tmp_path):
    old = sdf(tmp_path, "old.sdf",
              entry("Cocaine", COCAINE, "C17H21NO4", [(82.0, 999.0)]),
              entry("Heroin", HEROIN, "C21H23NO5", [(55.0, 999.0)]))
    new = sdf(tmp_path, "new.sdf", entry("Cocaine", COCAINE, "C17H21NO4", [(82.0, 999.0)]))
    assert new_connectivities(old, new, dp) == set()
