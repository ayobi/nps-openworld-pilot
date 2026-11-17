"""Spectrum preparation, the two similarity scores, and the statistics helpers.

Properties rather than fixed values where a fixed value would just re-state the code:
self-similarity, disjoint spectra, symmetry, and the bounds each score promises.
"""
import math

import pytest


# --- spectrum preparation ---------------------------------------------------

def test_unit_spectrum_scales_the_base_peak_to_one(pt):
    spec = pt.unit_spectrum([(100.0, 50.0), (200.0, 250.0)])
    assert spec == {100: 0.2, 200: 1.0}


def test_unit_spectrum_rounds_to_unit_mass(pt):
    spec = pt.unit_spectrum([(100.4, 50.0), (100.6, 20.0), (200.0, 100.0)])
    assert set(spec) == {100, 101, 200}, "100.6 belongs at nominal mass 101"


def test_unit_spectrum_keeps_the_larger_peak_at_a_shared_mass(pt):
    spec = pt.unit_spectrum([(100.1, 20.0), (100.2, 80.0)])
    assert spec == {100: 1.0}


def test_unit_spectrum_drops_non_positive_intensities(pt):
    assert pt.unit_spectrum([(100.0, 0.0), (200.0, -5.0)]) == {}


def test_unit_spectrum_of_nothing_is_empty(pt):
    assert pt.unit_spectrum([]) == {}


# --- match factor -----------------------------------------------------------

def spec(pt, peaks):
    return pt.prepare_mf(pt.unit_spectrum(peaks))


def test_match_factor_of_a_spectrum_with_itself_is_the_maximum(pt):
    q = spec(pt, [(82.0, 999.0), (182.0, 540.0), (303.0, 120.0)])
    assert pt.match_factor(q, q) == pytest.approx(999.0)


def test_match_factor_of_disjoint_spectra_is_zero(pt):
    a = spec(pt, [(82.0, 999.0), (182.0, 540.0)])
    b = spec(pt, [(55.0, 999.0), (91.0, 540.0)])
    assert pt.match_factor(a, b) == 0.0


def test_match_factor_is_symmetric(pt):
    a = spec(pt, [(82.0, 999.0), (182.0, 540.0), (303.0, 120.0)])
    b = spec(pt, [(82.0, 800.0), (182.0, 999.0), (210.0, 300.0)])
    assert pt.match_factor(a, b) == pytest.approx(pt.match_factor(b, a))


def test_match_factor_is_bounded(pt):
    a = spec(pt, [(82.0, 999.0), (182.0, 540.0)])
    b = spec(pt, [(82.0, 100.0), (182.0, 999.0), (91.0, 50.0)])
    assert 0.0 <= pt.match_factor(a, b) <= 999.0


def test_a_near_copy_outscores_an_unrelated_spectrum(pt):
    query = spec(pt, [(82.0, 999.0), (182.0, 540.0), (303.0, 120.0)])
    near = spec(pt, [(82.0, 980.0), (182.0, 560.0), (303.0, 110.0)])
    far = spec(pt, [(55.0, 999.0), (91.0, 400.0), (105.0, 200.0)])
    assert pt.match_factor(query, near) > pt.match_factor(query, far)


def test_match_factor_with_an_empty_spectrum_is_zero(pt):
    a = spec(pt, [(82.0, 999.0)])
    assert pt.match_factor(a, spec(pt, [])) == 0.0


# --- entropy similarity -----------------------------------------------------

def test_entropy_similarity_of_a_spectrum_with_itself_is_one(pt):
    e = pt.prepare_entropy(pt.unit_spectrum([(82.0, 999.0), (182.0, 540.0), (303.0, 120.0)]))
    assert pt.entropy_similarity(e, e) == pytest.approx(1.0, abs=1e-9)


def test_entropy_similarity_of_disjoint_spectra_is_zero(pt):
    a = pt.prepare_entropy(pt.unit_spectrum([(82.0, 999.0), (182.0, 540.0)]))
    b = pt.prepare_entropy(pt.unit_spectrum([(55.0, 999.0), (91.0, 540.0)]))
    assert pt.entropy_similarity(a, b) == pytest.approx(0.0, abs=1e-9)


def test_entropy_similarity_is_bounded_and_symmetric(pt):
    a = pt.prepare_entropy(pt.unit_spectrum([(82.0, 999.0), (182.0, 540.0), (303.0, 120.0)]))
    b = pt.prepare_entropy(pt.unit_spectrum([(82.0, 300.0), (182.0, 999.0), (210.0, 120.0)]))
    assert 0.0 <= pt.entropy_similarity(a, b) <= 1.0
    assert pt.entropy_similarity(a, b) == pytest.approx(pt.entropy_similarity(b, a))


def test_the_two_scores_agree_on_which_spectrum_is_closer(pt):
    """The paper argues findings do not hinge on one formula; this pins that on a clear case."""
    peaks = [(82.0, 999.0), (182.0, 540.0), (303.0, 120.0)]
    near = [(82.0, 980.0), (182.0, 560.0), (303.0, 110.0)]
    far = [(55.0, 999.0), (91.0, 400.0), (105.0, 200.0)]
    mf = lambda p: pt.match_factor(spec(pt, peaks), spec(pt, p))
    ent = lambda p: pt.entropy_similarity(pt.prepare_entropy(pt.unit_spectrum(peaks)),
                                          pt.prepare_entropy(pt.unit_spectrum(p)))
    assert (mf(near) > mf(far)) and (ent(near) > ent(far))


# --- sqrt cosine ------------------------------------------------------------

def test_sqrt_cosine_self_is_one(pt):
    a = pt.unit_spectrum([(82.0, 999.0), (182.0, 540.0)])
    assert pt.sqrt_cosine(a, a) == pytest.approx(1.0)


def test_sqrt_cosine_disjoint_is_zero(pt):
    a = pt.unit_spectrum([(82.0, 999.0)])
    b = pt.unit_spectrum([(55.0, 999.0)])
    assert pt.sqrt_cosine(a, b) == 0.0


# --- statistics -------------------------------------------------------------

def test_wilson_interval_contains_the_point_estimate(pt):
    low, high = pt.wilson(5, 10)
    assert low < 0.5 < high


def test_wilson_narrows_as_n_grows(pt):
    small = pt.wilson(50, 100)
    large = pt.wilson(500, 1000)
    assert (large[1] - large[0]) < (small[1] - small[0])


def test_wilson_stays_inside_zero_and_one(pt):
    for k, n in ((0, 10), (10, 10), (1, 3)):
        low, high = pt.wilson(k, n)
        assert 0.0 <= low <= high <= 1.0


def test_wilson_of_an_empty_denominator_does_not_divide_by_zero(pt):
    assert pt.wilson(0, 0) == (0.0, 0.0)


def test_auroc_perfect_separation(pt):
    assert pt.auroc([3.0, 4.0], [1.0, 2.0]) == 1.0


def test_auroc_reverse_separation(pt):
    assert pt.auroc([1.0, 2.0], [3.0, 4.0]) == 0.0


def test_auroc_counts_ties_as_half(pt):
    assert pt.auroc([1.0, 2.0], [1.0, 2.0]) == 0.5


def test_auroc_of_an_empty_side_is_not_a_number(pt):
    assert math.isnan(pt.auroc([], [1.0]))
    assert math.isnan(pt.auroc([1.0], []))


def test_conformal_p_is_a_valid_p_value(pt):
    calibration = [0.1, 0.4, 0.6, 0.9]
    assert pt.conformal_p(calibration, -1.0) == pytest.approx(1 / 5)
    assert pt.conformal_p(calibration, 2.0) == pytest.approx(1.0)


def test_conformal_p_rises_with_the_score(pt):
    calibration = [0.1, 0.4, 0.6, 0.9]
    values = [pt.conformal_p(calibration, s) for s in (0.0, 0.5, 1.0)]
    assert values == sorted(values)


def test_pct_handles_a_zero_denominator(pt):
    assert pt.pct(0, 0) == "n/a"
    assert pt.pct(1, 4) == "25%"
