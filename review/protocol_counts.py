#!/usr/bin/env python3
"""Every review count in the manuscript, computed under the registered protocol.

Rules applied (review/protocol.md):
  - Amendment 1: the primary outcome (tested_absent_compounds) is taken only from
    records coded from full text. Abstract-coded records count as "unclear" on it.
    Their earlier abstract-level calls are kept only to order the full-text reading.
  - Amendment 2: the 41 records at eligibility = unclear are reported as awaiting
    classification, not as excluded.
  - Denominator rule: the primary proportion uses studies whose method family could
    in principle identify an absent compound; library search is a comparator stratum.
    Both denominators are shown.
  - Counts are split by coded_from everywhere.

Usage: python review/protocol_counts.py [--json results/protocol_counts.json]
"""
import argparse, csv, json, math
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CODING = ROOT / "review" / "extraction" / "abstract_coding.csv"
WORKBOOK = ROOT / "review" / "extraction" / "NPS_fulltext_extraction.xlsx"
LIBRARY = "library search or suspect screening"


def wilson(k, n, z=1.96):
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return c - h, c + h


def share(k, n):
    lo, hi = wilson(k, n)
    return {"k": k, "n": n, "pct": round(100 * k / n), "lo": round(100 * lo), "hi": round(100 * hi)}


def protocol_outcome(r):
    """Amendment 1: only full-text coding may give yes or no."""
    return r["tested_absent_compounds"] if r["coded_from"] == "full text" else "unclear"


def load():
    rows = list(csv.DictReader(open(CODING, encoding="utf-8")))
    for r in rows:
        r["outcome"] = protocol_outcome(r)
    return rows


def workbook_fields():
    """Fields 8 (abstention), 9 (confidence) and 11 (isomers) for the full-text includes."""
    import openpyxl
    ws = openpyxl.load_workbook(WORKBOOK, data_only=True)["Extraction"]
    hdr = next(ws.iter_rows(min_row=2, max_row=2, values_only=True))
    recs = [dict(zip(hdr, v)) for v in ws.iter_rows(min_row=3, values_only=True)]
    inc = [r for r in recs if str(r["ID"]) != "EX" and str(r.get("Full text obtained") or "").lower() == "yes"
           and str(r.get("Full-text decision") or "").lower() == "include"]
    return {"n": len(inc),
            "abstention_scored": sum(str(r["8 Abstention scored"]) == "yes" for r in inc),
            "calibrated_threshold": sum(str(r["9 Confidence"]) == "calibrated to an error rate" for r in inc),
            "isomer_confusions": sum(str(r["11 Isomers"]) == "yes" for r in inc),
            "ids": sorted(int(r["ID"]) for r in inc)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", type=Path)
    args = ap.parse_args()
    rows = load()
    elig = [r for r in rows if r["eligibility"] == "eligible"]
    ft = [r for r in elig if r["coded_from"] == "full text"]
    ab = [r for r in elig if r["coded_from"] == "abstract"]
    ft_open = [r for r in ft if r["method_family"] != LIBRARY]
    ft_lib = [r for r in ft if r["method_family"] == LIBRARY]
    out = {}

    cnt = Counter((r["coded_from"], r["eligibility"]) for r in rows)
    out["assessed"] = {"total": len(rows), "full_text": sum(r["coded_from"] == "full text" for r in rows),
                       "abstract_only": sum(r["coded_from"] == "abstract" for r in rows)}
    out["eligibility"] = {f"{a}|{b}": n for (a, b), n in sorted(cnt.items())}

    o = Counter(r["outcome"] for r in ft)
    fine = Counter(r["fulltext_code_validation"] for r in ft)
    out["primary_all_fulltext"] = {"yes": o["yes"], "no": o["no"], "unclear": o["unclear"], "yes_unqualified": fine["yes"],
                                   "yes_some": fine["some"], "share": share(o["yes"], len(ft)),
                                   "share_unqualified": share(fine["yes"], len(ft)), "unclear_share": share(o["unclear"], len(ft))}
    oo = Counter(r["outcome"] for r in ft_open)
    oo_fine = Counter(r["fulltext_code_validation"] for r in ft_open)
    out["primary_open_world_families"] = {"n": len(ft_open), "yes": oo["yes"], "no": oo["no"], "unclear": oo["unclear"],
                                          "yes_unqualified": oo_fine["yes"], "share": share(oo["yes"], len(ft_open)),
                                          "share_unqualified": share(oo_fine["yes"], len(ft_open))}
    ol = Counter(r["outcome"] for r in ft_lib)
    out["library_stratum_fulltext"] = {"n": len(ft_lib), "yes": ol["yes"], "no": ol["no"], "unclear": ol["unclear"]}
    out["fulltext_by_family"] = {f: dict(Counter(r["outcome"] for r in ft if r["method_family"] == f))
                                 for f in sorted({r["method_family"] for r in elig})}
    out["abstract_by_family"] = dict(Counter(r["method_family"] for r in ab))
    out["abstract_level_calls_not_counted"] = dict(Counter(r["tested_absent_compounds"] for r in ab))
    out["fulltext_split_by_outcome"] = {s: dict(Counter(r["outcome"] for r in ft if r["split_type"] == s))
                                        for s in sorted({r["split_type"] for r in ft})}
    out["years_fulltext"] = dict(sorted(Counter(int(r["year"]) for r in ft).items()))
    out["years_abstract"] = dict(sorted(Counter(int(r["year"]) for r in ab).items()))
    out["eligible_before_2020"] = {"full_text": sum(int(r["year"]) < 2020 for r in ft), "abstract": sum(int(r["year"]) < 2020 for r in ab)}
    out["table1_abstract_vs_fulltext"] = {f"{a}|{b}": n for (a, b), n in
                                          sorted(Counter((r["abstract_code_validation"], r["fulltext_code_validation"]) for r in ft).items())}
    out["tested_ids_fulltext"] = sorted(int(r["id"]) for r in ft if r["outcome"] == "yes")
    unresolved = [r for r in rows if r["eligibility"] == "unclear"]
    out["awaiting_classification"] = {"n": len(unresolved),
                                      "abstract_level_yes_ids": sorted(int(r["id"]) for r in unresolved if r["tested_absent_compounds"] == "yes")}
    src = lambda r: {s.strip() for s in r["sources"].split(";") if s.strip()}
    out["citation_only_eligible"] = {"full_text": sum(src(r) <= {"forward citation", "backward citation"} for r in ft),
                                     "abstract": sum(src(r) <= {"forward citation", "backward citation"} for r in ab)}
    out["fulltext_fields_8_9_11"] = workbook_fields()

    text = json.dumps(out, indent=1)
    print(text)
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(text + "\n")


if __name__ == "__main__":
    main()
