#!/usr/bin/env python3
"""Class-level fallback in the SWGDRUG and DART-MS temporal tests.

For every compound that was new at its release (absent from the library it was searched against),
asks whether answering with the top hit's isomer group (same formula) or drug class, instead of its
name, would have been right, by score band. Reads the per-query output of pilot_temporal.py (SWGDRUG,
match factor) or dart_pilot.py (DART-MS, similarity; detected from the columns).

Compound classes come from an expert annotation file when one is given (--classes), and otherwise
from the provisional name patterns of pilot_temporal.py. Expert labels are never written back over
the provisional ones: the source of every class is reported in the band table and the summary.

Every outcome is reported with its denominator. Compounds with no assessable class are counted in
class_not_assessable rather than dropped.

Usage:
  python scripts/pilot_fallback.py [queries.csv] [out_dir] [--classes FILE]
  python scripts/pilot_fallback.py results/dart_temporal/queries.csv results/dart_temporal
"""
import argparse
import csv
import importlib.util
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

# Score bands, highest first. The SWGDRUG match factor runs 0 to 999 and DART-MS
# similarity 0 to 1, so each library has its own bands and "confident" threshold.
SWGDRUG_BANDS = [("900 or more", 900, 10_000), ("800 to 899", 800, 900), ("700 to 799", 700, 800),
                 ("600 to 699", 600, 700), ("below 600", 0, 600)]
DART_BANDS = [("0.95 or more", 0.95, 2), ("0.90 to 0.95", 0.90, 0.95), ("0.80 to 0.90", 0.80, 0.90),
              ("0.70 to 0.80", 0.70, 0.80), ("below 0.70", 0, 0.70)]

SWGDRUG_COLUMNS = ("status", "top_mf", "same_formula", "name", "top_hit_name")
DART_COLUMNS = ("similarity", "relation", "query", "top_hit")

BAND_FIELDS = ["score_band", "novel", "isomer_group_right", "class_assessable",
               "class_not_assessable", "isomer_group_right_assessable", "class_right_only",
               "neither", "expert_classed", "provisional_classed"]


def load_pilot_temporal():
    """Import pilot_temporal.py by path, so this script works from any working directory."""
    spec = importlib.util.spec_from_file_location("pilot_temporal", ROOT / "scripts" / "pilot_temporal.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def provisional_class(name: str, patterns) -> str | None:
    """The name-derived class of pilot_temporal.py, or None when no pattern matches.

    Unlike pilot_temporal.class_guess this returns None rather than "other", so a compound
    with no recognised class counts as not assessable instead of being pooled into a bucket
    that would make a wrong answer look right.
    """
    text = (name or "").lower().replace(".alpha.", "alpha")
    for label, pattern in patterns:
        if re.search(pattern, text):
            return label
    return None


def load_expert_classes(path: Path | None) -> dict[str, str]:
    """Expert class annotations, keyed by lower-cased compound name.

    A CSV with a compound column (compound, name or query) and a class column (drug_class,
    class or expert_class). Blank classes are ignored, so a partly filled file is usable.
    """
    if path is None:
        return {}
    with open(path, newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames or []
        name_col = next((c for c in ("compound", "name", "query") if c in fields), None)
        class_col = next((c for c in ("drug_class", "class", "expert_class") if c in fields), None)
        if not name_col or not class_col:
            raise SystemExit(f"{path}: needs a compound column (compound/name/query) and a class "
                             f"column (drug_class/class/expert_class); found {fields}")
        table = {}
        for row in reader:
            compound, label = (row.get(name_col) or "").strip(), (row.get(class_col) or "").strip()
            if compound and label:
                table[compound.lower()] = label
    return table


def classify(name: str, expert: dict[str, str], patterns) -> tuple[str | None, str]:
    """(class, source) for a compound: an expert label where there is one, else the name pattern."""
    label = expert.get((name or "").strip().lower())
    if label:
        return label, "expert"
    label = provisional_class(name, patterns)
    return (label, "provisional") if label else (None, "none")


def classed(query: str, hit: str, expert, patterns) -> dict:
    q_class, q_source = classify(query, expert, patterns)
    hit_class, _ = classify(hit, expert, patterns)
    return {"q_class": q_class, "hit_class": hit_class, "class_source": q_source}


def to_float(value) -> float:
    """A blank or unparsable score bands as 0 rather than crashing the run."""
    try:
        return float(value)
    except (TypeError, ValueError):
        return 0.0


def read_rows(path: Path, expert: dict[str, str], patterns) -> tuple[list[dict], dict]:
    """Rows of new compounds plus the settings for the library the file came from.

    DART-MS output is detected by its similarity column. SWGDRUG output is filtered to
    status == "novel"; every DART temporal row is already a compound new at its release.
    """
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames or []
        dart = "similarity" in fields
        required = DART_COLUMNS if dart else SWGDRUG_COLUMNS
        missing = [c for c in required if c not in fields]
        if missing:
            kind = "DART-MS" if dart else "SWGDRUG"
            raise SystemExit(f"{path}: {kind} query output is missing column(s) "
                             f"{', '.join(missing)}; found {', '.join(fields) or 'no columns'}")
        raw = list(reader)

    if dart:
        settings = {"bands": DART_BANDS, "confident": 0.80, "score": "similarity",
                    "library": "DART-MS", "prefix": "dart_"}
        rows = [{"score": to_float(r["similarity"]),
                 "isomer": r["relation"] in ("isomer", "stereoisomer"),
                 **classed(r["query"], r["top_hit"], expert, patterns)} for r in raw]
    else:
        settings = {"bands": SWGDRUG_BANDS, "confident": 800, "score": "match factor",
                    "library": "SWGDRUG", "prefix": ""}
        rows = [{"score": to_float(r["top_mf"]),
                 "isomer": r["same_formula"] == "True",
                 **classed(r["name"], r["top_hit_name"], expert, patterns)}
                for r in raw if r["status"] == "novel"]
    return rows, settings


def band_table(rows: list[dict], bands) -> list[dict]:
    """One row per score band, with the denominator of every outcome.

    class_assessable + class_not_assessable == novel in every band, so no compound is
    dropped silently. Empty bands are kept, with zeros.
    """
    table = []
    for label, low, high in bands:
        band = [r for r in rows if low <= r["score"] < high]
        assess = [r for r in band if r["q_class"]]
        table.append({
            "score_band": label,
            "novel": len(band),
            "isomer_group_right": sum(r["isomer"] for r in band),
            "class_assessable": len(assess),
            "class_not_assessable": len(band) - len(assess),
            "isomer_group_right_assessable": sum(r["isomer"] for r in assess),
            "class_right_only": sum((not r["isomer"]) and r["q_class"] == r["hit_class"] for r in assess),
            "neither": sum((not r["isomer"]) and r["q_class"] != r["hit_class"] for r in assess),
            "expert_classed": sum(r["class_source"] == "expert" for r in band),
            "provisional_classed": sum(r["class_source"] == "provisional" for r in band),
        })
    return table


def share(n: int, d: int) -> str:
    return f"{n / d:.0%}" if d else "n/a"


def summary_lines(rows: list[dict], settings: dict) -> list[str]:
    """The headline numbers, each with its denominator. Safe on empty input and empty bands."""
    library, score, confident = settings["library"], settings["score"], settings["confident"]
    if not rows:
        return [f"{library}: no compounds new at their release in this input; nothing to report."]
    conf = [r for r in rows if r["score"] >= confident]
    ca = [r for r in conf if r["q_class"]]
    lines = [f"{library}: novel compounds: {len(rows)}; confident wrong names ({score} {confident}+): "
             f"{len(conf)} of {len(rows)} ({share(len(conf), len(rows))})"]
    if not conf:
        lines.append(f"  no compound reached {score} {confident}; no confident-band breakdown")
        return lines
    isomers = sum(r["isomer"] for r in conf)
    lines.append(f"  top hit an isomer: {isomers} of {len(conf)} ({share(isomers, len(conf))})")
    lines.append(f"  class assessable: {len(ca)} of {len(conf)}; "
                 f"{sum(r['class_source'] == 'expert' for r in conf)} expert, "
                 f"{sum(r['class_source'] == 'provisional' for r in conf)} provisional")
    if not ca:
        lines.append("  no class could be assigned in the confident band; no class accuracy reported")
        return lines
    lines.append(f"  class right, where a class is known: "
                 f"{sum(r['q_class'] == r['hit_class'] for r in ca)} of {len(ca)}")
    lines.append(f"  isomer group or class right, where a class is known: "
                 f"{sum(r['isomer'] or r['q_class'] == r['hit_class'] for r in ca)} of {len(ca)}")
    return lines


def plot_bands(table: list[dict], settings: dict, stem: Path) -> bool:
    """Stacked bars per band over the class-assessable compounds. False when there is nothing to draw."""
    if not any(t["class_assessable"] for t in table):
        return False
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    BLUE, LIGHT, GREY, INK, SOFT = "#2c6fbb", "#9dbfe3", "#c8c8bf", "#1f1f1f", "#5a5a5a"
    fig, ax = plt.subplots(figsize=(6.6, 3.2))
    ys = list(range(len(table)))[::-1]
    for y, t in zip(ys, table):
        n = t["class_assessable"]
        if not n:
            ax.text(0.01, y, f"no assessable class (n = {t['novel']})", va="center", color=SOFT, fontsize=8)
            continue
        a, b, c = t["isomer_group_right_assessable"] / n, t["class_right_only"] / n, t["neither"] / n
        ax.barh(y, a, color=BLUE, height=0.6)
        ax.barh(y, b, left=a, color=LIGHT, height=0.6)
        ax.barh(y, c, left=a + b, color=GREY, height=0.6)
        ax.text(1.02, y, f"n = {n}", va="center", color=SOFT, fontsize=8)
    ax.set_yticks(ys)
    ax.set_yticklabels([t["score_band"] for t in table], color=INK)
    ax.set_xlim(0, 1.12)
    ax.set_xticks([0, 0.5, 1])
    ax.set_xticklabels(["0%", "50%", "100%"], color=SOFT)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    ax.set_ylabel(f"top {settings['score']}", color=SOFT)
    fig.text(0.012, 0.975, "For a new compound, a high score points to its class, never its name",
             fontsize=10.5, weight="bold", color=INK, va="top")
    fig.text(0.012, 0.905, f"Compounds new at their {settings['library']} release with an assessable "
             f"class; the exact name is wrong for every one", fontsize=8, color=SOFT, va="top")
    for x, colour, label in ((0.25, BLUE, "isomer group right"), (0.47, LIGHT, "class right, not an isomer"),
                             (0.75, GREY, "neither")):
        fig.patches.append(plt.Rectangle((x, 0.80), 0.014, 0.035, color=colour, transform=fig.transFigure))
        fig.text(x + 0.02, 0.817, label, fontsize=8, color=SOFT, va="center")
    plt.subplots_adjust(left=0.2, right=0.93, top=0.74, bottom=0.12)
    fig.savefig(stem.with_suffix(".png"), dpi=300)
    fig.savefig(stem.with_suffix(".pdf"))
    plt.close(fig)
    return True


def write_table(path: Path, table: list[dict]) -> None:
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=BAND_FIELDS)
        writer.writeheader()
        writer.writerows(table)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("queries", nargs="?", default=ROOT / "results" / "series" / "queries.csv",
                        type=Path, help="per-query output of pilot_temporal.py or dart_pilot.py")
    parser.add_argument("out", nargs="?", default=ROOT / "results", type=Path, help="output directory")
    parser.add_argument("--classes", type=Path, default=None,
                        help="expert class annotations (CSV: compound, drug_class); provisional "
                             "name-derived classes are used where this file is silent")
    parser.add_argument("--no-plot", action="store_true", help="write the table only")
    args = parser.parse_args(argv)

    if not args.queries.exists():
        raise SystemExit(f"{args.queries}: not found; run ./run_all.sh first")
    args.out.mkdir(parents=True, exist_ok=True)

    patterns = load_pilot_temporal().CLASSES
    expert = load_expert_classes(args.classes)
    rows, settings = read_rows(args.queries, expert, patterns)
    table = band_table(rows, settings["bands"])
    stem = args.out / f"{settings['prefix']}fallback_by_band"
    write_table(stem.with_suffix(".csv"), table)

    for line in summary_lines(rows, settings):
        print(line)
    if expert:
        print(f"  expert class file: {args.classes} ({len(expert)} compounds)")
    else:
        print("  classes are provisional and name-derived; pass --classes for expert labels")

    if not args.no_plot and not plot_bands(table, settings, stem):
        print("  no compound has an assessable class; figure not drawn", file=sys.stderr)


if __name__ == "__main__":
    main()
