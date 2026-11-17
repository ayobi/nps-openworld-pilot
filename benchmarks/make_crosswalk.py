#!/usr/bin/env python3
"""Build the canonical chemical identity crosswalk.

The SWGDRUG temporal analysis matches identities on CAS numbers and normalised names;
the DART-MS analysis matches on InChIKey connectivity. A compound that is one record in
one and two in the other produces a false "novel" or a false "known". This script lays
both libraries side by side and marks every identity that a rule can see is unsafe.

What it will NOT do, by design:

  - It never writes identity_status = confirmed. Confirmation is an expert judgement and
    belongs to the adjudicator column, filled in by a reviewer. Rules can only find
    trouble, never clear it.
  - It never infers a missing identifier. A blank CAS, InChIKey or SMILES stays blank.
  - A cross-library link resting on name or formula agreement alone is "probable", never
    better. Same molecular formula is not proof of a constitutional isomer relationship.

Statuses written automatically:
  conflicting  identifiers disagree inside one library (one CAS, two formulae; or one
               name and formula, two CAS numbers)
  probable     linked to the other library by normalised name and formula only
  unresolved   no CAS and no InChIKey, so nothing anchors the record
  unreviewed   nothing a rule can say; awaiting adjudication

Usage:
  python benchmarks/make_crosswalk.py --jcamp "data/swgdrug/jcamp/SWGDRUG 314.HPJ" \
      [--sdf data/dartms/<release>/<file>.sdf] [--out benchmarks/identity_crosswalk.csv]
"""
import argparse
import csv
import importlib.util
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

FIELDS = ["source", "entry_id", "original_library_name", "normalised_name", "cas", "inchikey",
          "connectivity", "smiles", "molecular_formula", "formula_key", "identity_status",
          "evidence", "adjudicator", "notes"]


def load(name: str, relative: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def swgdrug_rows(path: Path, pt) -> list[dict]:
    """One row per SWGDRUG library entry, with its identifiers exactly as deposited."""
    rows = []
    for rec in pt.parse_jcamp(pt.read_lines(path)):
        cas = next((value for kind, value in pt.identifiers(rec) if kind == "cas"), "")
        rows.append({
            "source": "SWGDRUG", "entry_id": rec["id"] if rec["id"] is not None else "",
            "original_library_name": rec["name"], "normalised_name": pt.norm_name(rec["name"]),
            "cas": cas, "inchikey": "", "connectivity": "", "smiles": "",
            "molecular_formula": rec["formula"], "formula_key": pt.formula_key(rec["formula"]),
            "identity_status": "", "evidence": "", "adjudicator": "", "notes": "",
        })
    return rows


def dart_rows(path: Path, dp, pt) -> list[dict]:
    """One row per DART-MS compound; the InChIKey is the identifier that library is keyed on."""
    compounds, _ = dp.parse_sdf(path, 0.0)
    rows = []
    for key, compound in sorted(compounds.items()):
        rows.append({
            "source": "DART-MS", "entry_id": "",
            "original_library_name": compound["name"], "normalised_name": pt.norm_name(compound["name"]),
            "cas": "", "inchikey": key, "connectivity": dp.block(key), "smiles": "",
            "molecular_formula": compound["formula"], "formula_key": compound["fkey"],
            "identity_status": "", "evidence": "", "adjudicator": "", "notes": "",
        })
    return rows


def find_conflicts(rows: list[dict]) -> None:
    """Mark identifiers that disagree within one library. Rules find trouble, never clear it."""
    by_cas: dict[tuple, set] = defaultdict(set)
    by_name: dict[tuple, set] = defaultdict(set)
    for row in rows:
        if row["cas"]:
            by_cas[(row["source"], row["cas"])].add(row["formula_key"])
        if row["normalised_name"]:
            by_name[(row["source"], row["normalised_name"], row["formula_key"])].add(row["cas"])

    for row in rows:
        reasons = []
        if row["cas"] and len(by_cas[(row["source"], row["cas"])]) > 1:
            others = sorted(by_cas[(row["source"], row["cas"])] - {row["formula_key"]})
            reasons.append(f"CAS {row['cas']} also carries formula {', '.join(others)}")
        key = (row["source"], row["normalised_name"], row["formula_key"])
        numbers = {c for c in by_name.get(key, set()) if c}
        if row["normalised_name"] and len(numbers) > 1:
            others = sorted(numbers - {row["cas"]})
            reasons.append(f"same name and formula also deposited under CAS {', '.join(others)}")
        if reasons:
            row["identity_status"] = "conflicting"
            row["evidence"] = "; ".join(reasons)


def link_libraries(rows: list[dict]) -> int:
    """Propose cross-library links on normalised name plus formula. Probable, never confirmed."""
    index: dict[tuple, list[dict]] = defaultdict(list)
    for row in rows:
        if row["normalised_name"] and row["formula_key"]:
            index[(row["normalised_name"], row["formula_key"])].append(row)

    linked = 0
    for group in index.values():
        sources = {row["source"] for row in group}
        if len(sources) < 2:
            continue
        for row in group:
            if row["identity_status"] == "conflicting":
                continue
            partners = [r for r in group if r["source"] != row["source"]]
            other = partners[0]
            row["identity_status"] = "probable"
            row["evidence"] = (f"normalised name and molecular formula agree with "
                               f"{other['source']} record '{other['original_library_name']}'"
                               f"{' (one of several)' if len(partners) > 1 else ''}; "
                               f"no shared structure identifier")
            if other["connectivity"] and not row["connectivity"]:
                row["notes"] = f"candidate connectivity from {other['source']}: {other['connectivity']}"
            linked += 1
    return linked


def finalise(rows: list[dict]) -> None:
    for row in rows:
        if row["identity_status"]:
            continue
        if not row["cas"] and not row["inchikey"]:
            row["identity_status"] = "unresolved"
            row["evidence"] = "no CAS number and no InChIKey; nothing anchors this record"
        else:
            row["identity_status"] = "unreviewed"


def build(jcamp: Path | None, sdf: Path | None, pt, dp) -> list[dict]:
    rows = []
    if jcamp:
        rows += swgdrug_rows(jcamp, pt)
    if sdf:
        rows += dart_rows(sdf, dp, pt)
    find_conflicts(rows)
    if jcamp and sdf:
        link_libraries(rows)
    finalise(rows)
    return rows


def write(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--jcamp", type=Path, help="SWGDRUG JCAMP library (.HPJ)")
    parser.add_argument("--sdf", type=Path, help="one NIST DART-MS release (.sdf)")
    parser.add_argument("--out", type=Path, default=ROOT / "benchmarks" / "identity_crosswalk.csv")
    args = parser.parse_args(argv)

    if not args.jcamp and not args.sdf:
        raise SystemExit("give --jcamp, --sdf, or both")
    for path in (args.jcamp, args.sdf):
        if path and not path.exists():
            raise SystemExit(f"{path}: not found; run ./get_data.sh first")

    pt = load("pilot_temporal", "scripts/pilot_temporal.py")
    dp = load("dart_pilot", "scripts/dart_pilot.py")
    rows = build(args.jcamp, args.sdf, pt, dp)
    write(args.out, rows)

    counts = defaultdict(int)
    for row in rows:
        counts[row["identity_status"]] += 1
    print(f"Crosswalk: {args.out} ({len(rows)} records)")
    for status in ("conflicting", "probable", "unresolved", "unreviewed"):
        if counts[status]:
            print(f"  {status:12s} {counts[status]}")
    print("  no record is marked confirmed: that is an adjudicator's call, not a rule's")
    if counts["conflicting"]:
        print(f"  {counts['conflicting']} conflicting identities need review before any novelty "
              f"count is quoted", file=sys.stderr)


if __name__ == "__main__":
    main()
