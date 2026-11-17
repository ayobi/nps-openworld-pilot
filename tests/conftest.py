"""Shared fixtures.

The pilot scripts live in scripts/ and are not a package, so they are loaded by path.
Every test uses small synthetic fixtures: no test needs SWGDRUG or NIST DART-MS data,
so the suite runs on a clean checkout before ./get_data.sh.
"""
import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def load(name: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="session")
def pt():
    return load("pilot_temporal")


@pytest.fixture(scope="session")
def dp():
    return load("dart_pilot")


@pytest.fixture(scope="session")
def fb():
    return load("pilot_fallback")


@pytest.fixture(scope="session")
def classes(pt):
    """The provisional name patterns, as pilot_fallback reads them."""
    return pt.CLASSES


def record(pt, name, formula, cas="", id_=1, source="", peaks=((100.0, 100.0), (150.0, 40.0))):
    """A library record in the shape run_queries and evaluate expect."""
    rec = {"id": id_, "name": name, "formula": formula, "cas": cas, "source": source,
           "peaks": list(peaks)}
    unit = pt.unit_spectrum(rec["peaks"])
    rec.update({"ids": pt.identifiers(rec), "fkey": pt.formula_key(formula),
                "class": pt.class_guess(name), "contributor": pt.contributor(source),
                "mf": pt.prepare_mf(unit), "ent": pt.prepare_entropy(unit)})
    return rec
