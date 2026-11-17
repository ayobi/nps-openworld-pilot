# Two questions for Leo

Everything a rule could decide has been decided. These two files hold what is left,
and each asks one thing per row.

## 1. `identity_adjudication.csv` — are these the same substance?

SWGDRUG identifies compounds by CAS number and name. 1,502 of its 3,826 entries (39%)
carry no CAS number at all, so for those the pipeline decides whether two records are
the same compound by comparing normalised names and molecular formulas. That is string
matching, and it can go wrong in one direction that matters: two records for the same
substance, spelled differently, are counted as a new compound and a misidentification
of it.

This file holds every pair at match factor 800 or above where neither record has a CAS
number and both share a molecular formula, which is the exact configuration where the
pipeline has no structural evidence either way.

Fill in `same_substance` (yes / no / unclear) and `relationship`. Allowed values for
`relationship` are repeated in the last column of every row.

Most of these look like genuine positional isomers, which is the finding rather than an
error. A handful are worth a closer look because the hit's name omits a ring position
the query names explicitly. The three I would start with:

- `4-Methylethcathinone metabolite` / `4-Methyl-N-ethyl-norephedrine`
- `Thiophene fentanyl 3-thiophenecarboxamide` / `Thiofuranyl fentanyl`
- `Tetrahydrofuran fentanyl 3-tetrahydrofurancarboxamide` / `Tetrahydrofuran fentanyl`

**What turns on it:** the headline is that 19% of new compounds get a confident wrong
name. If every pair in this file were the same substance, that figure would fall to
about 16%. So the finding survives either way, but we would rather report the right
number and say how we checked.

## 2. `../../benchmarks/expert_classes.csv` — what class is this compound?

This one is a real experiment, not bookkeeping.

When the search returns a wrong name for a new compound, we ask whether answering with
the compound's **isomer group** or its **drug class** would have been defensible instead.
Isomer group is decided by molecular formula, which involves no names, and it holds up:
54 of 64 compounds at match factor 900+ had an isomer as the top hit, and DART-MS
reproduces it independently.

Drug class is the problem. Classes are currently assigned by matching patterns against
the compound's name, so `Butyryl fentanyl` and `Valeryl fentanyl` count as a class match
because both strings contain "fentanyl". That may be measuring chemistry or it may be
measuring spelling, and we cannot tell from the inside.

The evidence that it is spelling: in the DART-MS results at similarity 0.90 and above,
across 20 compounds, the class was **never** right except where the isomer group was
already right. `class_right_only` is 0. SWGDRUG shows 8 and 42 in the equivalent bands.
Same phenomenon, two libraries, and the difference is that DART-MS resolves identity by
InChIKey while SWGDRUG resolves it by name.

So: **batch 1 is the decisive set.** If expert labels move `class_right_only` off zero
on the DART-MS side, class-level fallback is real and belongs in the paper. If they do
not, we drop the claim and report the isomer-group finding on its own, which is the
cleaner result anyway.

Fill in `drug_class`. Use whatever vocabulary you think is right; the analysis takes the
labels as given. `structural_group` is optional and only for cases where class and
structural relationship come apart.

Expert labels never overwrite the name-derived ones. Both are kept and the analysis
reports which source each class came from, so we can compare directly.

## Running it

Both files regenerate without losing anything already filled in:

```
python review/make_leo_packet.py
```

Once `drug_class` has values:

```
python scripts/pilot_fallback.py results/dart_temporal/queries.csv results/dart_temporal \
    --classes benchmarks/expert_classes.csv
python scripts/pilot_fallback.py results/series/queries.csv results/series \
    --classes benchmarks/expert_classes.csv
```

Watch `class_right_only` and the `expert` / `provisional` counts in the summary.

## Still ours, not yours

Independent screening of the calibration sample, and the forensic reporting language, are
still for the two of us together. Nothing in this folder covers them.
