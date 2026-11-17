# Data dictionary: `review/extraction/abstract_coding.csv`

Describes the 174 full-text candidates as the file currently stands, not as the coding
scheme intends. Where the two differ, the difference is recorded as an open issue rather
than silently corrected, because several of the counts reported so far depend on it.

Regenerate the value counts with:

```
python -c "import pandas as pd; d=pd.read_csv('review/extraction/abstract_coding.csv'); \
[print(c, d[c].value_counts(dropna=False).to_dict()) for c in d.columns]"
```

## Two decisions that are easy to confuse

`screening_decision` and `eligibility` are different judgements made at different stages,
and they do not agree:

| | eligible | unclear | not eligible | no abstract | total |
|---|---|---|---|---|---|
| include | 76 | 8 | 2 | 0 | 86 |
| maybe | 10 | 33 | 36 | 9 | 88 |
| total | 86 | 41 | 38 | 9 | 174 |

Both margins are 86, but they are **different sets of 86**. The eligible set is 76 records
carried over from `include` plus 10 promoted from `maybe`; 10 records marked `include` at
title and abstract did not survive. Any sentence of the form "86 marked include, 86
eligible" invites a reader to assume these are the same records. They are not.

41 records still sit at `eligibility = unclear`. Two of them (ids 299, 370) carry
`tested_absent_compounds = yes`, so resolving them moves the headline count from 19 to 21.

## Fields

### Identification

| field | type | values |
|---|---|---|
| `id` | integer | unique within the file, 1 to 1010; the row number in the screening export, so it is **not** contiguous and **not** a rank |
| `title` | free text | 174 distinct |
| `year` | integer | 2010 to 2026 |
| `journal` | free text | 64 distinct, no controlled form |
| `sources` | free text | 15 distinct combinations, separated by `; ` (`import: scopus.ris`, `pubmed`, `seed`, `backward citation`, `forward citation`) |

### Screening and eligibility

**`screening_decision`** — the title-and-abstract decision.
`include` (86), `maybe` (88). No `exclude` records are in this file; those 836 are in
`review/screening/screening_decisions_claude.csv`.

**`eligibility`** — the decision after reading whatever text was available.
`eligible` (86), `unclear` (41), `not eligible` (38), `no abstract` (9).
`unclear` is a live state, not an archive: these records have no final decision.
`no abstract` means no abstract could be retrieved, which is a retrieval failure rather
than a judgement about the study.

**`coded_from`** — which text the coder actually read.
`abstract` (140), `full text` (34). Within the eligible 86: 67 abstract, 19 full text.
This field governs how far every other field in the row can be trusted.

### The primary outcome

**`tested_absent_compounds`** — did the study test its method on a compound absent from
its own reference data?
`no` (100), blank (47), `yes` (21), `unclear` (6).

This is the review's primary outcome and the field most affected by `coded_from`:

| coded from | no | unclear | yes |
|---|---|---|---|
| abstract (67 eligible) | 53 | **0** | 14 |
| full text (19 eligible) | 8 | **6** | 5 |

No abstract-coded record was ever marked `unclear`; roughly a third of full-text-coded
records were. Reading the full paper makes the answer *less* certain, which is the
opposite of what the counts imply. Abstracts do not describe reference library
composition, so a coder with only an abstract falls through to `no` instead of `unclear`.
The 53 `no` values and the 14 `yes` values from abstracts are therefore determinations the
source text cannot support.

> **Coding rule, from 2026-11-17.** `tested_absent_compounds` may not be coded from an
> abstract. Where `coded_from = abstract`, the only permitted value is `unclear`. A `yes`
> or `no` requires full text and a quoted sentence in `evidence_sentence`.

The 14 abstract-coded `yes` records are batch 1 in `review/extraction/fulltext_audit.csv`.

**`fulltext_code_validation`** — the same judgement at finer grain, full-text records only.
`no` (8), `unclear` (6), `yes` (3), `some` (2), blank (155).
`some` means the study tested absent compounds for part of its evaluation only.
It agrees with `tested_absent_compounds` on every record: `yes` maps to `yes` or `some`,
`no` to `no`, `unclear` to `unclear`, with no off-diagonal cases. The two fields are one
judgement recorded twice, not two measurements. Reporting them as separate counts (19 and
5) reads as a contradiction and is not one: the 5 are a subset of the 19.

**`abstract_code_validation`** — `N` (13), `R` (6), blank (155).
Single-letter codes with no definition anywhere in the repository. **Open issue:** define
both or drop the field. Until defined it must not appear in any table or figure.

**`evidence_sentence`** — the sentence supporting the code. 150 distinct, 24 blank.
**Open issue:** no source page or section is recorded alongside it, so a quote cannot be
located in the original. Add `evidence_location`.

### Method description

**`method_family`** — what the study's identification method is, one value per record.
Blank for all 88 non-eligible records.

| value | n | can it identify an absent compound? |
|---|---|---|
| `library search or suspect screening` | 42 | No, by construction: the answer must be in the library |
| `machine-learning classifier` | 18 | Depends on the label space |
| `structure prediction or analogue search` | 10 | Yes, in principle |
| `diagnostic-ion or class rules` | 9 | Yes, at class level |
| `retention-time prediction` | 7 | Yes, as a filter |

The 42 library-search records cannot be counted toward an evaluation gap. A `no` there is
definitional. Any gap statistic should use the 44 records in the lower four families as
its denominator, and treat library search as the comparator baseline.

**`ml_or_chemometric_model`** — `no` (56), `yes` (30), blank (88).
Whether a fitted model is involved. Independent of `method_family`: a library search can
use chemometrics, and a structure-prediction method need not.

**`drug_class_focus`** — the compound classes studied. **Multi-valued**, separated by `; `.
`broad panel` (37), `fentanyls/opioids` (19), `cannabinoids` (11), `cathinones` (5),
`cathinones; phenethylamines/amphetamines` (4), `nitazenes` (3), `benzodiazepines` (2),
and five single-record values. `broad panel` is a statement about breadth, not a class,
and must not be tabulated alongside the named classes without saying so.

**`split_type`** — how the evaluation data were held out.
Blank (88), `external` (48), `not stated` (10), `external only` (7),
`compound-disjoint` (7), `not reported` (7), `random` (4), `random spectra` (2),
`temporal` (1).

**Open issue: the vocabulary is not controlled.** Three pairs appear to be the same label
written two ways:

| probable duplicate | counts | resolution needed |
|---|---|---|
| `external` / `external only` | 48 / 7 | is `external only` a narrower claim, or the same thing? |
| `not stated` / `not reported` | 10 / 7 | almost certainly identical; merge |
| `random` / `random spectra` | 4 / 2 | `random spectra` may mean a split over spectra rather than compounds, which is a materially weaker design |

Nine labels probably collapse to five or six. Until they are merged under a versioned
codebook, no table of split types is reportable. `random spectra` matters most: if it
means spectra of the same compound fall on both sides of the split, that is leakage, and
it is a different finding from an ordinary random split.

A split type is **not** the same as a test of an absent compound. A study can have a
rigorous external split in which every test compound is still present in the reference
library. `split_type` describes the data partition; `tested_absent_compounds` describes
whether the answer was available to the method. Both are needed and neither substitutes
for the other.

## Open issues, collected

1. Define `abstract_code_validation` `N` and `R`, or drop the field.
2. Merge `split_type` duplicates under a versioned codebook; resolve `random spectra`.
3. Resolve the 41 `eligibility = unclear` records, starting with ids 299 and 370.
4. Recode the 67 abstract-coded records under the rule above; expect most to become
   `unclear`.
5. Add `evidence_location` beside `evidence_sentence`.
6. Add an absence-evidence field distinguishing how absence was established: compound
   absent from library, compound-disjoint test, temporal arrival, external case sample,
   or not demonstrated. The column exists in `fulltext_audit.csv` and is not yet in the
   coding file.
7. Stop reporting any count that mixes `coded_from` values without stating the split.
