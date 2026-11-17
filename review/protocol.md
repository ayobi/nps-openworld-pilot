# Protocol: detecting unknown new psychoactive substances

**Title.** Detecting unknown new psychoactive substances: a systematic review of how
identification methods are evaluated.

**Authors.** Aaron O'Brien, Centro de Biotecnología de Sistemas, Universidad Andrés
Bello, Santiago, Chile (ORCID 0009-0008-4742-4683). Leonardo Costalonga Rodrigues,
UNICAMP, Brazil.

**Contributions.** Both authors contributed to the search protocol and screening. AO'B
ran the searches, the extraction pipeline and the computational benchmark. LCR provides
toxicological and chemical adjudication. Author order is not yet fixed; both authors
expect comparable contributions.

**Repository.** https://github.com/ayobi/nps-openworld-pilot

**Registry.** OSF Registries, Generalized Systematic Review Registration template.
PROSPERO is not eligible: it accepts health-related systematic reviews with health
outcomes, and this review has a methodological outcome.

---

## Registration timing: this is a late registration

Stated plainly, because a reader is entitled to know what was already known when this
was written.

As of the registration date, the following had already been done:

| Stage | Status at registration |
|---|---|
| Search protocol and query development | Complete (runs logged 2026-11-09) |
| Database searches | Complete; 1,010 unique records after deduplication |
| Title and abstract screening | Complete; 174 records carried to full-text assessment |
| Eligibility assessment | Partial; 86 eligible, 41 unclear, 38 not eligible, 9 no abstract |
| Data extraction | Partial; 19 of 86 eligible records coded from full text, 67 from abstracts |
| Dual-reviewer calibration | **Not started** |
| Full-text retrieval audit | **Not started** |
| Synthesis and manuscript | **Not started** |

Preliminary counts from the partial extraction are therefore known to the authors and
are reported in the repository. The primary outcome has **not** been finalised: the
decision recorded below, that it may not be coded from an abstract, requires recoding
67 of the 86 eligible records and is expected to change the headline figure
substantially. See Amendment 1.

No analysis has been run that selects between alternative outcome definitions, and no
eligibility rule has been changed in response to a result.

## Background and rationale

New psychoactive substances appear faster than reference libraries can be updated, so
the compound in front of an analyst is frequently one the reference data does not
contain. Methods for identifying such compounds are published continually. The question
this review asks is not whether those methods work, but whether their published
evaluations test the condition that defines the problem: performance on a compound
absent from the method's own reference data.

An evaluation can be methodologically careful, with an external test set and held-out
data, and still never present the method with a compound it has no entry for. If that
is common, reported accuracy figures describe a task easier than the one the method is
deployed to do.

## Objectives

**Primary question.** Among published methods for identifying new psychoactive
substances by mass spectrometry, what proportion are evaluated on compounds absent from
the method's own reference data?

**Secondary questions.**

1. How is absence established when it is established at all: compound absent from
   library, compound-disjoint split, temporal arrival, external case sample?
2. Does this differ by method family (library search, machine-learning classifier,
   structure prediction, diagnostic-ion rules, retention-time prediction)?
3. What validation split types are reported, and how do they relate to whether an
   absent compound was tested?
4. Has the proportion changed over the period covered?

## Eligibility criteria

**Include.** Peer-reviewed studies and preprints, 2010 onward, presenting or evaluating
a method for identifying NPS or designer drugs from mass spectrometric data, where the
evaluation is described in enough detail to judge what the method was tested on.

**Exclude.** Prevalence and epidemiological surveillance reports with no method
evaluation; pharmacology and toxicology without an identification component; methods for
quantifying compounds whose identity is already established; reviews and commentaries
without primary evaluation; studies published before 2010.

**No language restriction** was applied at search. Records not in English or Spanish
that reach full text will be recorded and handled by machine translation of the methods
section, with the limitation reported.

A method whose design cannot identify an absent compound, such as library search, is
eligible and is retained as a comparator stratum. See Synthesis for how it is handled.

## Information sources

| Source | Role | Records |
|---|---|---|
| Scopus | Primary database; exported as `scopus.ris` | 472 |
| PubMed, via NCBI E-utilities | Second database; query recorded in full | 370 |
| OpenAlex, backward citations of seeds | Citation chasing | 140 |
| OpenAlex, forward citations of seeds | Citation chasing | 301 |
| OpenAlex, preprint search | Preprint coverage | 216 |
| Seed set | Known-relevant anchors | 5 |

Unique records after deduplication: **1,010**. Eleven records were excluded as dated
before 2010.

**Web of Science was not available** to the authors for this search run. It was not
searched. This is a limitation and is reported as such; no claim is made that it was
covered by the other sources.

Search date: **2026-11-09**. A documented update search will be run before submission,
and its results reported separately from the original run.

## Search strategy

The PubMed query is recorded in full in `review/pubmed_query.txt`, together with
PubMed's own query translation and the hit count, in `review/run_log_run2.md`. It
combines three blocks with AND: NPS terminology, mass spectrometry terminology, and
computational or library-based identification terminology, limited to 2010 to 2026.

> **To complete before submitting this registration.** The exact Scopus query string,
> the platform and date it was run, and any field or document-type limits applied, are
> not currently recorded anywhere in the repository; only the resulting `scopus.ris`
> export is referenced. Scopus is the primary database and contributed the most records,
> so the review is not reproducible without it. This must be reconstructed from the
> Scopus session history and committed to `review/protocol.md` and
> `review/run_log_run2.md` before registration is submitted.

Database-specific strategies are kept separately. The PubMed query is not a translation
of the Scopus query and neither substitutes for the other.

**Seed-based recall check.** Five known-relevant papers were held as anchors
(`review/seeds.csv`). Scopus retrieved 5 of 5. PubMed retrieved 4 of 5; the fifth
(Skinnider 2021, *Nature Machine Intelligence*) is not indexed in PubMed at all, which
the run log distinguishes from a query failure. Five seeds give a wide interval on
recall (5/5 is a 95% Wilson interval of 57% to 100%), so the seed set will be expanded
to at least 15 papers selected without reference to the search output, and recall
reported with its interval. One seed, Davidsen 2020, was used to tune the PubMed query
and is therefore excluded from the PubMed recall estimate; it remains valid for Scopus.

## Screening

Title and abstract screening of all 1,010 records is complete, recorded in
`review/screening/screening_decisions_claude.csv`. Decisions were `include`, `maybe` or
`exclude`; 174 records with `include` or `maybe` were carried to full-text assessment.

**Dual-reviewer calibration (not yet performed).** A calibration sample is drawn from
the search run by `review/calibration_sample.py` at a fixed random seed, so the sample
is reproducible from the seed alone. Both reviewers screen it independently and blind.

Pre-specified before any agreement is computed:

- **Sample size:** 100 records, drawn at seed `20261109`.
- **Statistic:** Cohen's kappa with a 95% confidence interval, on the three-level
  decision.
- **Threshold:** kappa below 0.60 triggers revision of the eligibility rules, followed
  by re-screening of the full set under the revised rules. Between 0.60 and 0.75, the
  rules are clarified and the disagreements resolved by discussion, without
  re-screening. Above 0.75, screening proceeds as divided work.
- **Disagreements** are resolved by discussion; where discussion does not resolve them,
  the record is retained for full-text assessment.

Because title and abstract screening has already been completed by one reviewer, this
calibration measures the reproducibility of the applied rules rather than prospectively
governing screening. That limitation is reported.

## Data extraction

Extracted into `review/extraction/abstract_coding.csv`. Every field, its permitted
values and its current state is documented in `review/data_dictionary.md`.

**Primary outcome.** `tested_absent_compounds`: did the study test its method on at
least one compound absent from its own reference data? Values `yes`, `no`, `unclear`.

**Coding rule (Amendment 1).** This field may not be coded from an abstract. Where only
an abstract is available, the only permitted value is `unclear`. A `yes` or `no`
requires the full text and a supporting sentence recorded in `evidence_sentence`, with
its location.

**Secondary fields.** Method family; whether a fitted model is used; drug classes
studied; validation split type; how absence was established, where it was.

**Full-text retrieval audit.** `review/extraction/fulltext_audit.csv` records, for each
eligible record, whether the full text was obtained, the retrieval date, access status,
pages examined, and whether the eligibility decision is confirmed, changed or
unresolved. Records are prioritised by how much reading them would change the primary
outcome; the ordering rule is in `review/make_fulltext_audit.py`.

**Extraction checking.** A sample of at least 20% of full-text-coded records will be
independently re-extracted by the second reviewer, with disagreements resolved by
discussion.

## Risk of bias

No formal risk-of-bias instrument is applied. The studies are method-development
papers, not clinical studies, and the available instruments do not fit. Instead, the
review reports the evaluation design of each study directly, which is the review's
subject matter rather than a confounder of it.

The review's own principal bias is the one documented in the data dictionary: coding
from abstracts produces false certainty. No abstract-coded record was ever marked
`unclear` on the primary outcome; approximately one third of full-text-coded records
were. The recoding required by Amendment 1 addresses it.

## Synthesis

Structured narrative synthesis with descriptive statistics. No meta-analysis: the
outcome is a property of study design, not an effect estimate, so pooling is not
meaningful.

Counts will be reported **separately for full-text-coded and abstract-coded records in
every table and figure.** No count mixing the two will be reported without stating the
split.

**Denominator rule.** Library search and suspect screening cannot identify a compound
absent from the searched library; a negative finding there is definitional rather than
an evaluation gap. The primary proportion is therefore computed over studies whose
method family could in principle identify an absent compound, with library search
reported as a comparator stratum. Both denominators will be shown.

Proportions are reported with 95% Wilson intervals.

**Reporting.** PRISMA 2020, with a flow diagram. The NIRO (Non-Interventional,
Reproducible and Open) Systematic Reviews guideline is used as supplementary guidance,
as this is a non-interventional review.

## Companion computational benchmark

The review is accompanied by a benchmark, reported in the same manuscript, which
measures directly what the review finds the literature rarely measures. It is not part
of the review's synthesis and does not contribute to any review count.

Compounds added to the SWGDRUG mass spectral library across 13 releases, and to the NIST
DART-MS Forensics Database across 9 releases, are searched against the library as it
stood before they were added. Code, parameters and a run manifest recording software
versions, input checksums and the commit are in the repository. The benchmark was
specified and run before this registration; its results are already known and are
reported in the repository.

## Amendments

**Amendment 1, 2026-11-17. Primary outcome may not be coded from an abstract.**
Prompted by an audit of the extraction file, not by any result. Among eligible records,
zero of 67 abstract-coded records were marked `unclear` on the primary outcome, against
6 of 19 full-text-coded records. Abstracts do not describe reference library
composition, so a coder with only an abstract falls through to a determination the
source cannot support. Expected effect: most of the 67 abstract-coded records move to
`unclear`, and the defensible headline falls from 19 of 86 to 5 of 19, or 3 of 19
counting only unqualified answers, until full-text retrieval is complete. The amendment
makes the reported figure smaller and more uncertain, not larger.

**Amendment 2, 2026-11-17. Eligibility re-examination of 41 unresolved records.**
41 records remain at `eligibility = unclear` and have no final decision. Two of them
carry `tested_absent_compounds = yes`. These will be resolved at full text before any
final count is reported.

Further amendments will be appended here with their date, the reason, and the expected
direction of effect, and mirrored in the OSF registration.

## Deviations from this protocol

To be recorded here as they occur, with reasons, and reported in the manuscript.
