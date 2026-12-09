"""Draw the figures of the NPS validation review from review/extraction/abstract_coding.csv.

Run from anywhere: python review/figures/make_figures.py
Writes PDF and PNG files next to this script, in review/figures/.

The figures follow the registered protocol (review/protocol.md):
  - Amendment 1: the primary outcome (tested_absent_compounds) is shown only for records coded
    from full text. Abstract-coded records are drawn as "abstract only", outcome not coded.
  - Amendment 2: records at eligibility = unclear are "awaiting classification", not excluded.
  - Every figure keeps full-text-coded and abstract-coded records apart.
Identification and screening counts come from the search run logs (review/run_log_run2.md) and the
screening decisions; the counts after screening are computed from the coding file and the
full-text workbook.
"""
import csv, math
from collections import Counter
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import FancyBboxPatch, Patch

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "review" / "extraction" / "abstract_coding.csv"
WORKBOOK = ROOT / "review" / "extraction" / "NPS_fulltext_extraction.xlsx"
OUT = ROOT / "review" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

FAM = "Liberation Sans" if any(f.name == "Liberation Sans" for f in font_manager.fontManager.ttflist) else "DejaVu Sans"
plt.rcParams.update({"font.family": FAM, "font.size": 8.5, "pdf.fonttype": 42, "hatch.linewidth": 0.7})
BLUE, GREY, INK, SOFT, LINE = "#2c6fbb", "#c8c8bf", "#1f1f1f", "#5a5a5a", "#9a9a92"
NO, UNCLEAR, HATCH = "#9a9a90", "#e4ddcb", "#a39b86"   # not tested; full text left it unclear (hatched)
CLASS = {"a": "#e8833a", "b": "#3a9e6f", "n": "#8e5cc4"}
LIBRARY = "library search or suspect screening"

rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
elig = [r for r in rows if r["eligibility"] == "eligible"]
ft = [r for r in elig if r["coded_from"] == "full text"]
ab = [r for r in elig if r["coded_from"] == "abstract"]
outcome = lambda r: r["tested_absent_compounds"] if r["coded_from"] == "full text" else "unclear"  # Amendment 1


def save(fig, name):
    fig.savefig(OUT / f"{name}.pdf"); fig.savefig(OUT / f"{name}.png", dpi=300); plt.close(fig)


def wilson(k, n, z=1.96):
    p = k / n; c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return c - h, c + h


def seg(ax, y, left, width, kind, height):
    """One stacked segment. kind: yes, no, unclear (hatched) or abstract (outline only)."""
    if width <= 0:
        return
    if kind == "yes":
        ax.barh(y, width, left=left, height=height, color=BLUE, edgecolor="white", linewidth=1.0)
    elif kind == "no":
        ax.barh(y, width, left=left, height=height, color=NO, edgecolor="white", linewidth=1.0)
    elif kind == "unclear":
        ax.barh(y, width, left=left, height=height, color=UNCLEAR, edgecolor="white", linewidth=1.0, hatch="////", hatchcolor=HATCH)
    else:
        ax.barh(y, width, left=left, height=height, color="white", edgecolor=LINE, linewidth=0.9, linestyle=(0, (2.5, 1.5)))


def vseg(ax, x, bottom, h, kind, width):
    if h <= 0:
        return
    kw = dict(width=width, bottom=bottom)
    if kind == "yes":
        ax.bar(x, h, color=BLUE, edgecolor="white", linewidth=0.8, **kw)
    elif kind == "no":
        ax.bar(x, h, color=NO, edgecolor="white", linewidth=0.8, **kw)
    elif kind == "unclear":
        ax.bar(x, h, color=UNCLEAR, edgecolor="white", linewidth=0.8, hatch="////", hatchcolor=HATCH, **kw)
    else:
        ax.bar(x, h, color="white", edgecolor=LINE, linewidth=0.8, linestyle=(0, (2.5, 1.5)), **kw)


def legend_handles(abstract=True):
    h = [Patch(facecolor=BLUE, edgecolor="white", label="read in full: tested a compound absent from the reference"),
         Patch(facecolor=NO, edgecolor="white", label="read in full: did not"),
         Patch(facecolor=UNCLEAR, edgecolor=HATCH, hatch="////", label="read in full: the paper does not say")]
    if abstract:
        h.append(Patch(facecolor="white", edgecolor=LINE, linestyle=(0, (2.5, 1.5)), label="abstract only: not coded (Amendment 1)"))
    return h


# Figure 1: the five evaluation designs
def fig_designs():
    fig = plt.figure(figsize=(6.8, 4.6)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")
    designs = [
        ("Random split of spectra", "other spectra of the same compounds", list("AABCD"), "aaabb", [("A", "a", 0), ("C", "b", 0)]),
        ("External or real samples", "new samples of known compounds", list("ABCDE"), "aabba", [("B", "a", 0), ("D", "b", 0)]),
        ("Compound-disjoint", "new compounds of known classes", list("ABCD"), "aabb", [("E", "a", 1), ("F", "b", 1)]),
        ("Class-disjoint", "a whole compound class held out", list("ABCD"), "aabb", [("G", "n", 1), ("H", "n", 1)]),
        ("Temporal", "compounds first reported after a cut-off date", list("ABCD"), "aabb", [("E", "a", 1), ("G", "n", 1)]),
    ]
    ax.text(50, 95, "Reference library or training data", ha="center", color=SOFT, fontsize=8)
    ax.text(77.5, 95, "Test set", ha="center", color=SOFT, fontsize=8)
    ax.text(92, 97.5, "Unseen\ncompounds\nin the test set?", ha="center", va="top", color=SOFT, fontsize=7.2, linespacing=1.15)
    for k, (name, desc, ref, cls, test) in enumerate(designs):
        y = 82 - k * 16
        ax.text(2, y + 2.2, name, weight="bold", color=INK, fontsize=8.6, va="center")
        ax.text(2, y - 3.0, desc, color=SOFT, fontsize=7.6, va="center")
        xs = [38 + 5.4 * i for i in range(len(ref))]
        ax.scatter(xs, [y] * len(ref), s=230, c=[CLASS[c] for c in cls], edgecolors="white", linewidths=1.0, zorder=2)
        for x, letter in zip(xs, ref):
            ax.text(x, y, letter, ha="center", va="center", color="white", fontsize=7.6, weight="bold", zorder=3)
        ax.annotate("", xy=(71.5, y), xytext=(66.5, y), arrowprops=dict(arrowstyle="->", color=LINE, lw=0.9))
        for i, (letter, c, new) in enumerate(test):
            x = 75 + 5.4 * i
            ax.scatter([x], [y], s=230, c=[CLASS[c]], edgecolors=INK if new else "white", linewidths=2.0 if new else 1.0, zorder=2)
            ax.text(x, y, letter, ha="center", va="center", color="white", fontsize=7.6, weight="bold", zorder=3)
        unseen = any(t[2] for t in test)
        ax.text(92, y, "yes" if unseen else "no", ha="center", va="center", fontsize=8.6,
                color=BLUE if unseen else SOFT, weight="bold" if unseen else "normal")
        if name == "Temporal":
            ax.text(49, y - 5.6, "first reported before the cut-off", ha="center", color=SOFT, fontsize=6.8)
            ax.text(77.7, y - 5.6, "after", ha="center", color=SOFT, fontsize=6.8)
        if k < len(designs) - 1:
            ax.plot([2, 98], [y - 8, y - 8], color="#e4e4de", lw=0.6)
    ly = 5
    for i, (lab, c) in enumerate([("class 1", "a"), ("class 2", "b"), ("a class absent from the reference", "n")]):
        x = [4, 16, 28][i]
        ax.scatter([x], [ly], s=60, c=[CLASS[c]], edgecolors="white", zorder=2); ax.text(x + 1.8, ly, lab, va="center", color=SOFT, fontsize=7.4)
    ax.scatter([66], [ly], s=60, c=["white"], edgecolors=INK, linewidths=1.8); ax.text(67.8, ly, "compound absent from the reference", va="center", color=SOFT, fontsize=7.4)
    save(fig, "fig1_designs")


# Figure 2: flow of records (PRISMA 2020 layout, with records awaiting classification kept apart)
def fig_flow():
    import openpyxl
    ws = openpyxl.load_workbook(WORKBOOK, data_only=True)["Extraction"]
    hdr = next(ws.iter_rows(min_row=2, max_row=2, values_only=True))
    wb = [dict(zip(hdr, v)) for v in ws.iter_rows(min_row=3, values_only=True)]
    wb = [r for r in wb if str(r["ID"]) != "EX" and str(r.get("Full text obtained") or "").lower() == "yes"]
    ft_reasons = Counter(r["Full-text exclusion reason"] for r in wb if str(r["Full-text decision"]).lower() == "exclude")

    fig = plt.figure(figsize=(6.8, 7.4)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")
    def box(x, y, w, h, title, body="", strong=False):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2",
                                    fc="#eaf1f9" if strong else "#f3f3ef", ec=BLUE if strong else LINE, lw=0.9 if strong else 0.8))
        ax.text(x + 1.8, y + h - 1.8, title, weight="bold", va="top", color=INK, fontsize=8.3)
        if body: ax.text(x + 1.8, y + h - 4.9, body, va="top", color=SOFT, fontsize=7.4, linespacing=1.42)
    def arrow(x1, y1, x2, y2): ax.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="->", color=LINE, lw=0.9))

    cnt = Counter((r["coded_from"], r["eligibility"]) for r in rows)
    n_ft = sum(r["coded_from"] == "full text" for r in rows); n_ab = len(rows) - n_ft
    ident = {"PubMed": 370, "Scopus": 472, "References of the seed studies": 140, "Studies citing the seed studies": 301, "Preprint search": 216, "Seed studies": 5}
    dup, early, screened = 483, 11, 1010
    excl = [("Not about NPS", 299), ("Case report or survey", 181), ("Review or opinion", 166), ("No identification step", 95),
            ("No mass-spectrometry arm", 51), ("Toxicity or QSAR only", 29), ("Quantification only", 15)]
    total = sum(ident.values()); assert total - dup - early == screened and screened - sum(n for _, n in excl) == len(rows)
    not_elig = cnt[("full text", "not eligible")] + cnt[("abstract", "not eligible")]
    assert sum(ft_reasons.values()) == cnt[("full text", "not eligible")]
    waiting, no_abs = cnt[("abstract", "unclear")], cnt[("abstract", "no abstract")]
    assert len(elig) + not_elig + waiting + no_abs == len(rows)

    for lab, y in [("Identification", 91), ("Screening", 69.8), ("Eligibility", 42), ("Included", 8.8)]:
        ax.text(2.2, y, lab, rotation=90, ha="center", va="center", color=SOFT, fontsize=8)
    box(6, 84.5, 46, 13, f"Records identified (n = {total:,})",
        f"PubMed {ident['PubMed']}, Scopus {ident['Scopus']}\nReferences of the seed studies {ident['References of the seed studies']}\n"
        f"Studies citing the seed studies {ident['Studies citing the seed studies']}\nPreprint search {ident['Preprint search']}, seed studies {ident['Seed studies']}")
    box(57, 86.5, 41, 9, f"Removed before screening (n = {dup + early})", f"Duplicates {dup}\nPublished before 2010 {early}")
    arrow(52, 91, 57, 91)
    box(6, 66, 46, 7.5, "Screened on title and abstract", f"n = {screened:,}")
    box(57, 58, 41, 19.5, f"Excluded (n = {sum(n for _, n in excl)})", "\n".join(f"{a} {n}" for a, n in excl))
    arrow(52, 69.75, 57, 69.75)
    box(6, 40, 46, 10, f"Assessed for eligibility (n = {len(rows)})",
        f"Full text read {n_ft}\nAbstract only {n_ab} (access not yet audited)")
    box(57, 43.5, 41, 11, f"Not eligible (n = {not_elig})",
        f"From full text {cnt[('full text', 'not eligible')]}: no performance\nfigure on a test set {ft_reasons['no performance figure on a test set']}, "
        f"case report {ft_reasons['case report or survey']}\nFrom abstracts {cnt[('abstract', 'not eligible')]}")
    box(57, 36, 41, 5.5, f"No abstract retrieved (n = {no_abs})", "")
    box(57, 22, 41, 12, f"Awaiting classification (n = {waiting})",
        "Abstract describes an eligible kind of\nmethod but gives no performance figure;\nto be decided at full text (Amendment 2)")
    ax.plot([54.5, 54.5], [28, 49], color=LINE, lw=0.9)
    arrow(52, 45, 54.5, 45); arrow(54.5, 49, 57, 49); arrow(54.5, 38.75, 57, 38.75); arrow(54.5, 28, 57, 28)
    box(6, 3, 46, 11.5, f"Eligible studies (n = {len(elig)})",
        f"Read in full {len(ft)}: primary outcome coded\nAbstract only {len(ab)}: primary outcome not\ncoded until read in full (Amendment 1)", strong=True)
    arrow(29, 84.5, 29, 73.5); arrow(29, 66, 29, 50); arrow(29, 40, 29, 14.5)
    save(fig, "fig2_flow")
    return {"not_eligible": not_elig, "awaiting": waiting, "no_abstract": no_abs, "ft_reasons": dict(ft_reasons)}


# Figure 3: primary outcome by method family, full text and abstract-only kept apart
def fig_families():
    fams = [("structure prediction or analogue search", "Structure prediction or\nanalogue search"),
            ("diagnostic-ion or class rules", "Diagnostic-ion or class rules"),
            ("retention-time prediction", "Retention-time prediction"),
            ("machine-learning classifier", "Machine-learning classifier"),
            (LIBRARY, "Library search or suspect\nscreening (comparator)")]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.9, 3.5), gridspec_kw={"width_ratios": [1.0, 1.25], "wspace": 0.08})
    ys = [5.2, 4.1, 3.0, 1.9, 0.4]
    for (f, lab), y in zip(fams, ys):
        c = Counter(outcome(r) for r in ft if r["method_family"] == f)
        left = 0
        for kind in ("yes", "no", "unclear"):
            seg(a1, y, left, c[kind], kind, 0.62); left += c[kind]
        a1.text(left + 0.25, y, f"{c['yes']} of {left}", va="center", color=SOFT, fontsize=8)
        n_ab = sum(r["method_family"] == f for r in ab)
        seg(a2, y, 0, n_ab, "abstract", 0.62)
        a2.text(n_ab + 0.6, y, f"{n_ab}", va="center", color=SOFT, fontsize=8)
    for ax, xmax, title in ((a1, 9.5, f"Read in full (n = {len(ft)})"), (a2, 41, f"Abstract only (n = {len(ab)})")):
        ax.set_xlim(0, xmax); ax.set_ylim(-0.3, 5.9); ax.set_xticks([])
        for s in ("top", "right", "bottom"): ax.spines[s].set_visible(False)
        ax.spines["left"].set_color("#999999"); ax.tick_params(axis="y", length=0, pad=6)
        ax.set_title(title, loc="left", fontsize=8.8, color=INK, weight="bold")
        ax.axhline(1.15, color="#d9d9d2", lw=0.7, ls=(0, (3, 2)))
    a1.set_yticks(ys); a1.set_yticklabels([l for _, l in fams], color=INK, fontsize=8)
    a2.set_yticks([]); a2.spines["left"].set_visible(False)
    a2.text(0, -0.25, "primary outcome not coded from abstracts", color=SOFT, fontsize=7.4, va="center")
    t = sum(outcome(r) == "yes" for r in ft); n_open = sum(r["method_family"] != LIBRARY for r in ft)
    t_open = sum(outcome(r) == "yes" and r["method_family"] != LIBRARY for r in ft)
    fig.text(0.012, 0.985, "Few studies read in full tested a compound absent from the reference", fontsize=10.5, weight="bold", color=INK, va="top")
    fig.text(0.012, 0.915, f"{t} of {len(ft)} read in full ({t_open} of {n_open} excluding library search, which cannot name an absent compound by construction)",
             fontsize=8.0, color=SOFT, va="top")
    fig.legend(handles=legend_handles(), loc="lower left", bbox_to_anchor=(0.005, 0.0), ncol=2, frameon=False, fontsize=7.4,
               handlelength=1.6, columnspacing=1.2)
    plt.subplots_adjust(left=0.255, right=0.985, top=0.80, bottom=0.2)
    save(fig, "fig3_families")


# Figure 4: eligible studies by publication year, full text and abstract-only kept apart
def fig_years():
    years = list(range(2010, 2027))
    fig, ax = plt.subplots(figsize=(6.6, 3.4))
    for y in years:
        c = Counter(outcome(r) for r in ft if int(r["year"]) == y)
        n_ab = sum(int(r["year"]) == y for r in ab)
        b = 0
        for kind in ("yes", "no", "unclear"):
            vseg(ax, y, b, c[kind], kind, 0.7); b += c[kind]
        vseg(ax, y, b, n_ab, "abstract", 0.7); b += n_ab
        if b: ax.text(y, b + 0.25, str(b), ha="center", color=SOFT, fontsize=7.5)
    pre = [r for r in elig if int(r["year"]) < 2020]; post = [r for r in elig if int(r["year"]) >= 2020]
    pre_ft = sum(r["coded_from"] == "full text" for r in pre); post_ft = sum(r["coded_from"] == "full text" for r in post)
    ax.axvline(2019.5, color="#999999", lw=0.8, ls="--")
    ax.text(2014.6, 13.6, f"before 2020: {len(pre)} eligible, {'none' if pre_ft == 0 else pre_ft} read in full", ha="center", color=SOFT, fontsize=8)
    ax.text(2023, 13.6, f"2020 onwards: {len(post)} eligible, {post_ft} read in full", ha="center", color=SOFT, fontsize=8)
    ax.set_xticks(years); ax.set_xticklabels([str(y) if y % 2 == 0 else "" for y in years], color=INK)
    ax.set_ylim(0, 14.6); ax.set_yticks([0, 5, 10]); ax.tick_params(colors=SOFT, length=0)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color("#999999")
    ax.set_ylabel("eligible studies", color=SOFT)
    fig.text(0.012, 0.985, "No study published before 2020 has yet been read in full", fontsize=10.5, weight="bold", color=INK, va="top")
    fig.text(0.012, 0.92, "Eligible studies by year of publication (2026 up to November)", fontsize=8.2, color=SOFT, va="top")
    fig.legend(handles=legend_handles(), loc="lower left", bbox_to_anchor=(0.005, 0.0), ncol=2, frameon=False, fontsize=7.4,
               handlelength=1.6, columnspacing=1.2)
    plt.subplots_adjust(left=0.08, right=0.98, top=0.83, bottom=0.27)
    save(fig, "fig4_years")
    return len(pre), pre_ft, len(post), post_ft


# Figure S1: what each search source contributed, full text and abstract-only kept apart
def fig_sources():
    order = [("import: scopus.ris", "Scopus"), ("pubmed", "PubMed"), ("forward citation", "Studies citing the seed studies"),
             ("backward citation", "References of the seed studies"), ("seed", "Seed studies"), ("preprint search", "Preprint search")]
    src = lambda r: {s.strip() for s in r["sources"].split(";") if s.strip()}
    vals = [(lab, sum(key in src(r) for r in ft), sum(key in src(r) for r in ab), sum(key in src(r) for r in rows)) for key, lab in order]
    cit_ft = sum(src(r) <= {"forward citation", "backward citation"} for r in ft)
    cit_ab = sum(src(r) <= {"forward citation", "backward citation"} for r in ab)
    fig, ax = plt.subplots(figsize=(6.6, 3.0))
    ys = list(range(len(vals)))[::-1]
    for y, (lab, f, a, c) in zip(ys, vals):
        ax.barh(y, f, color="#5d6670", edgecolor="white", linewidth=1.0, height=0.55)
        ax.barh(y, a, left=f, color="white", edgecolor=LINE, linewidth=0.9, linestyle=(0, (2.5, 1.5)), height=0.55)
        ax.text(f + a + 0.8, y, f"{f + a} of {c} candidates ({f} read in full)", va="center", color=SOFT, fontsize=8)
    ax.set_yticks(ys); ax.set_yticklabels([v[0] for v in vals], color=INK); ax.set_xlim(0, 118); ax.set_xticks([])
    for s in ("top", "right", "bottom"): ax.spines[s].set_visible(False)
    ax.spines["left"].set_color("#999999"); ax.tick_params(axis="y", length=0, pad=6)
    fig.text(0.012, 0.975, "Eligible studies by search source", fontsize=10.5, weight="bold", color=INK, va="top")
    fig.text(0.012, 0.895, f"A study can come from several sources; {cit_ft + cit_ab} eligible studies ({cit_ft} read in full) were found only by citation chasing",
             fontsize=8.2, color=SOFT, va="top")
    fig.legend(handles=[Patch(facecolor="#5d6670", edgecolor="white", label="read in full"),
                        Patch(facecolor="white", edgecolor=LINE, linestyle=(0, (2.5, 1.5)), label="abstract only")],
               loc="lower left", bbox_to_anchor=(0.005, 0.0), ncol=2, frameon=False, fontsize=7.6)
    plt.subplots_adjust(left=0.33, right=0.97, top=0.78, bottom=0.14)
    save(fig, "figS1_sources")
    return cit_ft, cit_ab


if __name__ == "__main__":
    fig_designs(); flow = fig_flow(); fig_families(); yrs = fig_years(); cit = fig_sources()
    t = sum(outcome(r) == "yes" for r in ft); lo, hi = wilson(t, len(ft))
    print(f"primary outcome, read in full: {t} of {len(ft)} ({100 * lo:.0f}-{100 * hi:.0f}%)")
    print("flow:", flow)
    print("before 2020: %d eligible, %d read in full; 2020 onwards: %d eligible, %d read in full" % yrs)
    print("eligible found only by citation chasing: %d read in full, %d abstract only" % cit)
