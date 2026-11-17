#!/usr/bin/env python3
"""Build the two files that need a chemist, from the pilot outputs.

Everything a rule could decide is decided. What is left are two questions a name
pattern cannot answer, so each file asks one thing per row and nothing else.

  review/leo/identity_adjudication.csv
      Are these two library records the same substance? Rows where both records
      lack a CAS number and share a molecular formula, so the pipeline has no
      structural evidence either way and may be counting one compound twice.

  benchmarks/expert_classes.csv
      What class does this compound belong to? Written in the format
      pilot_fallback.py reads with --classes, so filling it in and rerunning
      compares expert labels against the provisional name-derived ones without
      replacing them.

Batch 1 of the class file is the decisive test. In the DART-MS bands at 0.90 and
above, class_right_only is currently 0: every correct fallback answer comes from the
isomer group, never the class. If expert labels move that off zero, class-level
fallback is real. If they do not, the claim should be dropped and the isomer-group
finding reported on its own.

Usage: python review/make_leo_packet.py
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SWGDRUG_Q = ROOT / "results" / "series" / "queries.csv"
DART_Q = ROOT / "results" / "dart_temporal" / "queries.csv"
CROSSWALK = ROOT / "benchmarks" / "identity_crosswalk.csv"
OUT_IDENTITY = ROOT / "review" / "leo" / "identity_adjudication.csv"
OUT_CLASSES = ROOT / "benchmarks" / "expert_classes.csv"

RELATIONSHIPS = ("positional isomer | stereoisomer | synonym | salt or derivative | "
                 "precursor or metabolite | different compound | unclear")


def need(path: Path) -> pd.DataFrame:
    if not path.exists():
        sys.exit(f"{path.relative_to(ROOT)}: not found; run ./run_all.sh and make_crosswalk.py first")
    return pd.read_csv(path, dtype=str).fillna("")


def keep_filled(out: pd.DataFrame, path: Path, key: str, columns: list[str]) -> pd.DataFrame:
    """Carry over anything already filled in by hand, so the file can be regenerated."""
    if not path.exists():
        return out
    previous = pd.read_csv(path, dtype=str).fillna("").drop_duplicates(key).set_index(key)
    for column in columns:
        if column in previous:
            out[column] = out[key].map(previous[column]).fillna("")
    return out


def identity_rows(crosswalk: pd.DataFrame, swgdrug: pd.DataFrame) -> pd.DataFrame:
    sw = crosswalk[crosswalk["source"] == "SWGDRUG"]
    cas = dict(zip(sw["original_library_name"], sw["cas"]))
    lacks = lambda s: s.map(cas).fillna("") == ""

    swgdrug = swgdrug.copy()
    swgdrug["mf"] = pd.to_numeric(swgdrug["top_mf"], errors="coerce").fillna(0)
    confident = swgdrug[(swgdrug["status"] == "novel") & (swgdrug["mf"] >= 800)]
    risk = confident[lacks(confident["name"]) & lacks(confident["top_hit_name"])
                     & (confident["same_formula"] == "True")].copy()

    out = pd.DataFrame({
        "pair_id": ["ID" + str(i + 1).zfill(3) for i in range(len(risk))],
        "match_factor": risk["mf"].astype(int).values,
        "release": risk["release"].values if "release" in risk else "",
        "compound_a": risk["name"].values,
        "compound_b": risk["top_hit_name"].values,
        "formula": risk["formula"].values if "formula" in risk else "",
        "cas_a": "", "cas_b": "",
        "same_substance": "", "relationship": "", "adjudicator": "", "notes": "",
    })
    out = out.sort_values("match_factor", ascending=False).reset_index(drop=True)
    out["pair_id"] = ["ID" + str(i + 1).zfill(3) for i in range(len(out))]
    out["allowed_relationship_values"] = RELATIONSHIPS
    return out


def class_rows(swgdrug: pd.DataFrame, dart: pd.DataFrame) -> pd.DataFrame:
    """Compounds needing an expert class, in the order that makes the test decisive."""
    swgdrug = swgdrug.copy()
    swgdrug["mf"] = pd.to_numeric(swgdrug["top_mf"], errors="coerce").fillna(0)
    sw_conf = swgdrug[(swgdrug["status"] == "novel") & (swgdrug["mf"] >= 900)]

    dart = dart.copy()
    dart["sim"] = pd.to_numeric(dart["similarity"], errors="coerce").fillna(0)
    dart_conf = dart[dart["sim"] >= 0.90]

    batches: dict[str, tuple[int, str]] = {}

    def add(names, rank, reason):
        for name in names:
            name = (name or "").strip()
            if name and (name not in batches or batches[name][0] > rank):
                batches[name] = (rank, reason)

    add(pd.concat([dart_conf["query"], dart_conf["top_hit"]]), 1,
        "DART-MS 0.90+: class_right_only is 0 here, so these decide whether class fallback is real")
    add(pd.concat([sw_conf["name"], sw_conf["top_hit_name"]]), 2,
        "SWGDRUG match factor 900+: the band where class currently looks strongest")

    out = pd.DataFrame([{"compound": name, "batch": rank, "batch_reason": reason,
                         "drug_class": "", "structural_group": "", "adjudicator": "", "notes": ""}
                        for name, (rank, reason) in batches.items()])
    return out.sort_values(["batch", "compound"]).reset_index(drop=True)


def main() -> None:
    crosswalk = need(CROSSWALK)
    swgdrug = need(SWGDRUG_Q)
    dart = need(DART_Q)

    OUT_IDENTITY.parent.mkdir(parents=True, exist_ok=True)
    identity = keep_filled(identity_rows(crosswalk, swgdrug), OUT_IDENTITY, "pair_id",
                           ["cas_a", "cas_b", "same_substance", "relationship", "adjudicator", "notes"])
    identity.to_csv(OUT_IDENTITY, index=False)

    classes = keep_filled(class_rows(swgdrug, dart), OUT_CLASSES, "compound",
                          ["drug_class", "structural_group", "adjudicator", "notes"])
    classes.to_csv(OUT_CLASSES, index=False)

    print(f"{OUT_IDENTITY.relative_to(ROOT)}: {len(identity)} pairs")
    print("  one question per row: are compound_a and compound_b the same substance?")
    print(f"{OUT_CLASSES.relative_to(ROOT)}: {len(classes)} compounds")
    for batch, group in classes.groupby("batch"):
        print(f"  batch {batch}: {len(group):4d}  {group.iloc[0].batch_reason}")
    print("\nWhen drug_class is filled in, rerun to compare against the provisional labels:")
    print("  python scripts/pilot_fallback.py results/dart_temporal/queries.csv "
          "results/dart_temporal --classes benchmarks/expert_classes.csv")


if __name__ == "__main__":
    main()
