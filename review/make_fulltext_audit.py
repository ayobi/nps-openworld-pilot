#!/usr/bin/env python3
"""Order the eligible records by how much reading them in full would move the result.

Reads review/extraction/abstract_coding.csv and writes review/extraction/fulltext_audit.csv:
the same records plus a priority, the reason for it, and empty columns for the retrieval
audit. Regenerate at any time; already-filled audit columns are preserved.

Batch 1 is the records marked tested_absent_compounds = yes from an abstract alone. They
carry most of the yes counts, so reading them either confirms the primary outcome or
collapses it. Library-search records sort last: that method cannot identify a compound
absent from its library, so a "no" there is definitional, not an evaluation gap.
"""
import pandas as pd
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "review" / "extraction" / "abstract_coding.csv"
OUT = ROOT / "review" / "extraction" / "fulltext_audit.csv"
AUDIT = ["fulltext_obtained", "retrieval_date", "access_status", "pages_examined",
         "eligibility_confirmed", "tested_absent_recoded", "absence_evidence_type",
         "extractor", "notes"]


def priority(row) -> tuple[int, str]:
    if row.coded_from == "full text":
        return 9, "already read in full"
    if row.tested_absent_compounds == "yes":
        return 1, "headline claim: marked yes from the abstract alone"
    if row.method_family == "structure prediction or analogue search":
        return 2, "structure prediction: family carrying most of the yes counts"
    if row.method_family in ("retention-time prediction", "diagnostic-ion or class rules"):
        return 3, "open-world-capable family, abstract-coded"
    if row.method_family == "machine-learning classifier":
        return 4, "open-world-capable family, abstract-coded"
    return 5, "library search baseline: cannot identify an absent compound by construction"


def main() -> None:
    records = pd.read_csv(SOURCE)
    eligible = records[records.eligibility == "eligible"].copy()
    eligible[["priority", "priority_reason"]] = eligible.apply(
        lambda r: pd.Series(priority(r)), axis=1)
    eligible = eligible.sort_values(["priority", "method_family", "year"])

    out = eligible[["id", "priority", "priority_reason", "title", "year", "journal",
                    "method_family", "tested_absent_compounds", "coded_from"]].copy()
    for column in AUDIT:
        out[column] = ""

    if OUT.exists():  # keep anything already filled in by hand
        previous = pd.read_csv(OUT).set_index("id")
        for column in AUDIT:
            if column in previous:
                out[column] = out["id"].map(previous[column]).fillna("")

    out.to_csv(OUT, index=False)
    print(f"{OUT.relative_to(ROOT)}: {len(out)} records")
    for (rank, reason), n in eligible.groupby(["priority", "priority_reason"]).size().items():
        print(f"  {rank}  {n:3d}  {reason}")


if __name__ == "__main__":
    main()
