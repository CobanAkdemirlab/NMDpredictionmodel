# TrunKitten Annotation Pipeline — Design & Specification

**TrunKitten** is the reduced 8-feature NMD-prediction model (features chosen by
mean |SHAP| and kept only if present in all five leave-one-fold-out top-10
rankings) derived from **TrunCat** (TRUNcation-aware Classifier using Annotated Transcripts).
This pipeline annotates pre-called PTC / stop-gain variants with exactly
the 8 features TrunKitten requires. All conventions are aligned with the
TrunCat training-pipeline scripts (`conservation_score_extraction_v2.py`,
`ejc_occupancy_txnames_parallel_modified.py`, and feature-generation code
in the `CobanAkdemirLab/NMDpredictionmodel` repo), so TrunKitten predictions
on external cohorts are directly comparable to the TrunCat training cohort.

> The implementation package is named `minicat` for historical reasons;
> all module paths and imports remain unchanged.

**Do not use this pipeline to call PTCs.** It assumes the input rows are
already confirmed stop-gained SNVs with a valid per-variant `txnames`
transcript assignment.

---

## 0. Revision history

**v0.3.0 — TOPMed Freeze 10 retrain (December 2026).** The LOFO feature-selection
rule was re-run on the Freeze 10 training table (6,042 variants × 642 features) and
returned a different set of 8:

| Out | In |
| --- | --- |
| `mut.exon` | `AmountExonsAfter` |
| `MedianExpression_log2` | `isoform_count` |
| `phastcons_new3utr_first200_median` | `phylop_new3utr_first200_median` |

The GTEx dependency is gone entirely (`expression.py` deleted). `mut.exon` survives
as an internal quantity, because `AmountExonsAfter` is derived from it.

**Four definitions in this document were wrong before v0.3.0** and have been
corrected against the code and the R. They are called out inline below, because
anyone who reimplemented from the old text would not have reproduced the training
features:

1. §1.1 `last.EJC` said "all transcript exons". The code and
   `Annotation/03_PTC_annotation.R` use **coding** exons.
2. §1.5 `mut.exon` (was §1.2) said "all transcript exons". The R computes it by
   walking `coding.pos` against `cds_exons`, so it is the **coding** exon rank.
3. §1.3 `relativePTClocation` said the denominator was the full spliced transcript
   length including UTRs. It is **CDS length + stop codon**.
4. §1.1 omitted the ≥50 bp penultimate-CDS-length guard, and the last-50bp bound is
   `≤ 49`, not `≤ 50`.

Feature sections below are numbered in the model's own column order
(`trunkitten_features.json["features_in_order"]`), since CatBoost is order-sensitive.

---

## 1. Feature definitions

All transcript-oriented coordinates use **1-based, inclusive** positions within
the spliced mature transcript (5′ UTR + CDS + 3′ UTR), ordered 5′→3′ in the
transcript's reading direction. Genomic coordinates are 1-based inclusive on
input (GTF convention) and converted to 0-based half-open only at the
BED/BigWig boundary.

### Universal convention: the "PTC position"

The variant `position` column is the **genomic coordinate of the mutated base**
(the SNV ref→alt site). Everywhere downstream, "PTC" = this genomic position.
This matches `conservation_score_extraction_v2.py` exactly.

**Ambiguity: "after the PTC" = after the full stop codon or after the first mutated base?**
Plausible interpretations:
- (a) After the first mutated base (genomic `position`).
- (b) After the full 3-nt stop codon (position + 2 on + strand, position − 2 on − strand).

**Resolved: (a), the first mutated base.** This matches the existing
training-data conservation script (`new3utr_blocks` uses `ptc + 1` on +strand
and `ptc − 1` on −strand — one base past the mutated site, which is the SNV
position). Using (b) would shift all `new3utr` regions by 2 bp relative to the
training distribution and create silent skew in `phylop_new3utr_first200_median`.

### 1.1 `last.EJC` — categorical {`upstream`, `penultimate.last50bp`, `last.exon`}

- **Meaning**: Canonical NMD positional rule. PTCs in the last exon or within
  50 nt of the last exon-exon junction typically escape the canonical EJC-EJC
  mechanism.
- **Rule**: Use **coding exons only**, ordered 5′→3′ along the transcript.
  (Corrected — this document previously said all transcript exons. See
  `transcript.py::last_ejc_category`, which works from `coding_exon_flags()` and
  `coding_exon_rank()`.)
  - `last.exon` ⇢ PTC is in the final coding exon (`c_rank == n_coding`), or the
    transcript has a single coding exon.
  - `penultimate.last50bp` ⇢ **all three** of:
    1. PTC is in the second-to-last coding exon (`c_rank == n_coding - 1`);
    2. the transcript-oriented distance from the PTC to the 3′ end of that exon's
       coding portion is **≤ 49**;
    3. the CDS-with-stop length of that penultimate coding exon is **≥ 50 bp**.
  - `upstream` ⇢ everything else.
- **Why ≤ 49 and not ≤ 50**: `Annotation/03_PTC_annotation.R` sets
  `fifty_position <- penultimate_end - 49`, a 50-position window counted
  inclusively. An earlier version of this document recorded `- 50`, and the code
  matched the document, spanning 51 positions. 45 variants in the Freeze 10
  training table sit exactly on that boundary and are labelled `upstream`; of the
  57 variants with `PTC.2.EJC == 50` exactly, training calls 45 `upstream` and 12
  `last.exon`, and **none** `penultimate.last50bp`.
- **Why the ≥50 bp length guard**: it prevents a tiny penultimate exon, where the
  whole exon is effectively "the last 50 bp", from being called
  `penultimate.last50bp`. Matches `penultimate_length >= 50` in the R.
- **Exon ordering**: On + strand, 5′→3′ = ascending genomic start. On −
  strand, reverse — the exon with the smallest genomic start is the *last*
  exon. We compute rank from strand-oriented order.
- **Boundary PTCs**: If the PTC genomic position sits exactly at an exon
  boundary, it is assigned to the exon whose interval includes it (exon
  intervals are closed `[start, end]`). A variant at a splice site itself is
  flagged in the QC `boundary_ambiguous` column but still assigned by the
  inclusive rule above.
- **Output**: string in {`upstream`, `penultimate.last50bp`, `last.exon`}.
- **Categorical handling**: this is the model's **only** categorical feature
  (`trunkitten_features.json["categorical_features"] == ["last.EJC"]`). Level
  strings must match training exactly.
- **Edge cases**: Single-coding-exon transcripts → always `last.exon`.

### 1.2 `half_life_PC1` — float

- **Source**: Excel file indexed by ENSG gene IDs (Agarwal & Kelley 2022
  supplementary table).
- **Merge logic**:
  1. From the GTF, for each `txnames` (transcript ID), read the transcript
     feature's `gene_id` attribute.
  2. Strip the Gencode version suffix (`ENSG00000123456.5` → `ENSG00000123456`).
  3. Strip version suffixes from the Excel table's ENSG keys too.
  4. Left-join. A gene-symbol fallback handles ENSGs absent from the table.
- **Missing handling**: retain `NaN` plus a `half_life_missing` flag.
  `predict.py` median-imputes it from `training_medians.json`, as notebook 02
  does. For the Freeze 10 model the training median is **0.7728**.
  (Imputing per-cohort medians would be wrong — it would drift the feature
  distribution relative to training.)
- **This is the only one of the 8 that `predict.py` median-imputes.**

### 1.3 `relativePTClocation` — float in (0, 1]

**Corrected in v0.3.0.** This document previously specified the full spliced
transcript length (UTR + CDS + UTR) as the denominator. That is wrong. The
training convention is `relativePTClocation <- coding.pos / cds_length`, where
`cds_length` comes from Bioconductor `extractTranscriptSeqs(cdsBy(...))`, which
extends CDS ranges to include the `stop_codon` records.

- **Numerator**: `coding.pos` — the PTC's 1-based position within the CDS,
  walking CDS intervals 5′→3′ in transcript order. Does not include the stop
  codon, since the PTC is by definition before the native stop.
- **Denominator**: `sum(CDS interval lengths) + sum(stop_codon interval lengths)`
  — i.e. CDS length + 3 for a standard stop.
- **Formula**:
  ```
  relativePTClocation = coding.pos / (cds_length + stop_codon_length)
  ```
- **UTRs are NOT included** in either the numerator or the denominator.
- **PTC convention**: uses genomic `position` (first mutated base); same
  convention as `conservation_score_extraction_v2.py`.
- **Implementation**: `transcript.py::relative_ptc_location`.
- **Output**: float in (0, 1]. `NaN` if the PTC does not map inside the CDS.

### 1.4 `cdsseqs_AU_content` — float in [0, 1]

**"cdsseqs" — disambiguation.**

Plausible interpretations:
- (a) The **full** annotated CDS sequence of the transcript (start codon → native stop).
- (b) The **truncated** CDS from start codon up to and including the PTC codon.
- (c) The truncated CDS up to but excluding the PTC codon.

**Resolved: (a), the full annotated CDS**, start codon through (and
including) the native stop codon. Rationale:
1. The training feature name is plural "cdsseq**s**" — plural = the full CDS
   strings as annotated, not a variant-specific truncation.
2. CDS-level composition features in the training set (`cdsseqs_AU_content`,
   `cdsseqs_UC_content`) correlate with transcript-intrinsic half-life /
   codon-optimality signals, which are properties of the annotated mRNA —
   not of the mutated, truncated product.
3. This makes the feature depend only on `txnames`, not on the variant
   position, so it's stable across any variant hitting the same transcript.

**DNA vs RNA alphabet.** Reference FASTA stores DNA (A/C/G/T). For
transcript-oriented sequence on − strand we reverse-complement the genomic
sequence. AU/UC content is a *biological* (RNA) concept but equivalent to
AT / TC on the DNA alphabet. We compute on the DNA alphabet and name the
feature as-trained (AU, UC) — no character substitution needed:

- `AU_content = (count(A) + count(T)) / total_bases`
- `UC_content = (count(T) + count(C)) / total_bases`

"Content" = fraction of single bases in the set, **not** dinucleotides.
The denominator is the full sequence length, including any N bases, to match
R `Biostrings::alphabetFrequency(baseOnly = TRUE, as.prob = TRUE)` used in training.

### 1.5 `AmountExonsAfter` — integer ≥ 0

**Reinstated in v0.3.0.** This document previously carried it as "REMOVED from
TrunKitten" — true for the first submission's feature set, where it appeared in
only 4 of 5 LOFO top-10 rankings. On Freeze 10 it meets the 5/5 rule and is back
in the model.

- **Formula** (`Features/05_PTC_geometry_derived_features.R` line 139):
  ```
  AmountExonsAfter = as.integer(exon_count) - PTCBearingExon
  ```
  which in minicat is `coding_exon_count - mut_exon`.
- **`exon_count` is the CODING exon count, not the transcript exon count.**
  `Annotation/02_GENCODEv26_transcript_structure.R` §8 ("Number of coding exons")
  defines `get_exon_count` as the number of rows where `!is.na(tx_metadata$CDSID)`.
  The column name invites the other reading. Using the transcript exon count
  instead reproduces only ~61% of training values.
- **Related gotcha**: `cds_exons` in the training tables is a **list** of
  comma-separated CDS exon offsets, not a count. `exon_count` is the count of
  them. Reading `cds_exons` as a scalar silently yields nonsense, and a CSV
  round-trip can split it across columns.
- **Semantics**: since `mut.exon` is also a coding-exon rank (§1.5 note below),
  this equals the number of coding exons strictly downstream, in transcript
  order, of the coding exon containing the PTC.
- **Transcript order**: strand-oriented 5′→3′, same as §1.1.
- **Last-coding-exon PTCs**: `AmountExonsAfter = 0`.
- **Output**: int ≥ 0.

### 1.6 `cdsseqs_UC_content` — float in [0, 1]

Same as §1.4 but `(count(T) + count(C)) / total_bases` ("UC" in the RNA alphabet
= T+C on DNA), computed on the full annotated CDS including the native stop
codon (§1.4 convention). Depends only on the transcript, not on the variant.
It is not missing for any transcript with a CDS.

### 1.7 `phylop_new3utr_first200_median` — float

**Changed in v0.3.0** from phastCons to phyloP on the same window. The region
definition is unchanged; only the conservation track differs. phastCons is no
longer an input.

- **Track**: phyloP 100-way vertebrate, hg38 (`hg38.phyloP100way.bw`). Note that
  phyloP is signed (positive = conserved, negative = accelerated), unlike
  phastCons probabilities in [0, 1], so the feature's range and sign conventions
  differ from the pre-v0.3.0 values. Do not compare them numerically.
- **Region** (transcript-oriented): from the base immediately **after** the
  PTC position through the 3′ end of the transcript, truncated to the first
  200 transcript bases.
- **"After the PTC" convention**: first mutated base + 1 (see universal
  convention above). This matches `new3utr_blocks` in
  `conservation_score_extraction_v2.py`.
- **Mapping to genomic coordinates**: walk transcript exon blocks 5′→3′,
  skip blocks entirely upstream of the PTC, clip the PTC-containing block
  to `(ptc+1 .. exon_end)` on + strand or `(exon_start .. ptc-1)` on −
  strand, then take the first 200 transcript bases across subsequent exon
  blocks (uses `take_first_N` logic from the existing script — strand-aware
  block ordering + last-block clipping).
- **Median computation**: concatenate BigWig values across all constituent
  genomic intervals, drop NaN, take `np.median`. If every base is missing,
  return `NaN`.
- **Last-exon PTCs**: the new3utr region exists (it spans the remainder of
  the last exon). Generally shorter than 200 nt; `downstream_new3utr_len`
  records the actual length.
- **Missing / absent region**: `NaN`, plus `new3utr_empty` flag. Left as NaN
  for CatBoost's native handling — **not** zero-filled and **not**
  median-imputed. Notebook 02's `utr_zero_fill` list covers only 3′/5′UTR
  content and length columns, none of which are in this model, and
  `predict.py::ZERO_FILL_COLUMNS` is correspondingly empty.
- **BigWig vs BED input**:
  - BigWig → `pyBigWig.values(chrom, start0, end0, numpy=True)` per segment.
  - BED/bedGraph → build an interval tree (e.g. via `pyranges`) keyed by
    chromosome; for each region segment, compute the weighted per-base
    vector by intersecting with BED entries and carrying the score field.
    We provide a `_extract_from_bed` fallback in `conservation.py`.
- **Caveat**: this feature partly reflects last-exon status (it is associated with
  `last.EJC`), so it should not be read as an independent conservation signal.

### 1.8 `isoform_count` — integer ≥ 1

**New in v0.3.0.**

- **Definition** (`Features/13_isoform_count_features.py` line 115): the number of
  distinct `transcript` records for the gene in the GENCODE v26 GTF, **any
  biotype** — protein-coding, retained-intron, NMD-targeted and lncRNA
  transcripts all count. Unmapped genes are filled with `1`
  (`df["isoform_count"] = mapped.fillna(1).astype(int)`).
- **Implementation**: `gtf_index.build_gene_isoform_counts()`. For GENCODE v26
  this yields 58,278 genes over 199,391 transcripts; median 1 isoform per gene,
  max 170.
- **Why a separate GTF pass**: `build_transcript_index()` may be filtered to
  `wanted_tx_ids_stripped`, so counting genes from that index would undercount —
  usually to 1 — without raising anything. The second pass is deliberate; do not
  "optimise" it away.
- **Gene key**: version-stripped ENSG from the GTF (`gene_id` of the `txnames`
  transcript), i.e. resolved **through the transcript**.
- **Divergence from the training table**: the training tables carry
  `ensembl_gene_id` from the gene-level constraint tables in
  `Features/04_gene_level_features.R`, which is a *different source* from the
  transcript and can be on a newer Ensembl release. When the two disagree,
  training's gene-keyed lookups miss and fall back to `isoform_count = 1` with a
  median-imputed `half_life_PC1`, while minicat resolves correctly. This accounts
  for the single disagreement in the 6,327-variant validation (HOMEZ,
  `ENSG00000290292` in the table vs v26's `ENSG00000215271`). minicat's value is
  the correct one.
- **Missing handling**: `isoform_count_missing=True` and the value filled with `1`,
  matching training. Not median-imputed.
- **Output**: int ≥ 1.

### Retired features

Kept here because the definitional work is still referenced elsewhere and because
the retirements are easy to re-introduce by accident. `tests/test_feature_contract.py`
asserts that none of these reappears in `REQUIRED_FEATURES`.

#### `mut.exon` — retired as a feature, retained internally

- **Status**: dropped from the model in v0.3.0, but still computed, because
  `AmountExonsAfter` (§1.5) is derived from it and §1.3's `coding.pos` walk uses
  the same exon location.
- **Meaning**: the 1-based transcript-order rank of the PTC-containing exon among
  **coding** exons. *(Corrected — this document previously said "across all
  transcript exons". `Annotation/03_PTC_annotation.R` line 327 computes it as
  `mapply(get_mutated_exon, variants$coding.pos, variants$cds_exons)`, walking the
  CDS, so it is the coding rank. `features.py` line 175 does the same:
  `mut_exon = coding_rank if coding_rank is not None else loc.exon_rank`, with the
  all-exon fallback reachable only for a PTC in a non-coding exon, which should
  not occur for a stop-gain.)*
- **Ordering**: strand-oriented 5′→3′, same as §1.1.
- **Boundary handling**: same inclusive rule as `last.EJC`.
- **Note**: `AmountExonsBefore` was dropped from the full feature set as redundant
  with `mut.exon`. That rationale no longer transfers to `AmountExonsAfter`, which
  is in the model on its own SHAP and LOFO evidence.

#### `MedianExpression_log2` — retired in v0.3.0

- **Was**: GTEx v8 median gene-level TPM by tissue — for each gene, the median
  across all tissue columns of the per-tissue median TPM (NaN ignored), then
  `log2(x + 1)`. Same file and logic as `Features/04_gene_level_features.R`.
- **Why it mattered that it went**: it was the second of the two median-imputed
  features and the only reason the pipeline needed a 500 MB GTEx download.
  `expression.py` is deleted; `config.yaml` no longer takes a `gtex:` path or an
  `expression_symbol_fallback` flag.
- **Caveat worth remembering**: in the TOPMed data this feature correlated modestly
  with sequencing read depth, which was a standing concern for cohorts with a
  different depth profile. Its removal retires that concern.

#### `phastcons_new3utr_first200_median` — replaced by phyloP in v0.3.0

Same window, different track. See §1.7. phastCons is no longer an input file.

#### `cdsseq_AUcontentlast200` — removed before the first resubmission

Removed during feature cleaning (notebook 02) as redundant with
`cdsseq_AUcontentlast100` (r = 0.94), so it is not in TrunCat's final feature set
either. Note singular `cdsseq` here vs plural `cdsseqs` in §1.4 and §1.6. The
window was the last 200 nt of the annotated CDS immediately before the native stop
codon (not a variant-truncated window), which notebook 02's zero-fill behaviour —
zero-filling only when the CDS is shorter than the window — confirms.

#### `phylop_ptc_to_ejc_median` — removed before the first resubmission

Retained in `RETIRED` in the feature-contract test. `ptc_to_ejc_interval` remains
in `transcript.py` and is covered by the toy tests, since the region builder is
still exercised.

---

## 2. Pipeline architecture

### Language & dependencies

Python ≥ 3.10. Install into a fresh venv:

```bash
pip install pandas numpy pyfaidx pyBigWig pyranges gffutils openpyxl catboost joblib
```

Optional: `pysam` (not strictly needed — `pyfaidx` handles FASTA; `pyranges`
handles BED).

### Directory layout

```
pipeline/
├── config/
│   └── config.yaml              # paths, conventions, flags
├── inputs/                      # user-supplied
│   ├── variants.tsv
│   ├── annotation.gtf.gz
│   ├── genome.fa(.fai)
│   ├── phylop.bw
│   └── half_life_pc1.xlsx
├── minicat/                     # package
│   ├── __init__.py
│   ├── config.py                # yaml loader
│   ├── gtf_index.py             # build exon/CDS index by transcript; per-gene isoform counts
│   ├── transcript.py            # position mapping, exon ranking
│   ├── sequence.py              # CDS reconstruction, AU/UC content
│   ├── conservation.py          # BigWig / BED median extraction
│   ├── halflife.py              # Excel merge by ENSG
│   ├── features.py              # per-variant feature assembly
│   ├── qc.py                    # QC columns + missing flags
│   └── cli.py                   # CLI entry point
├── outputs/
│   ├── annotated.tsv            # final feature table
│   ├── qc_report.tsv            # per-variant QC
│   └── run.log
└── tests/
    ├── test_feature_contract.py # feature list/order contract + annotator unit tests
    └── test_toy_transcripts.py  # §5 validation
```

`expression.py` was deleted in v0.3.0.

### Module responsibilities

| Module           | Responsibility                                                                 |
| ---------------- | ------------------------------------------------------------------------------ |
| `config.py`      | Load YAML, validate paths exist, return immutable config dataclass.            |
| `gtf_index.py`   | Parse GTF → `{transcript_id: TranscriptRecord}` with exons, CDS, gene_id. Normalises version suffixes. Separately, `build_gene_isoform_counts()` makes a second, unfiltered pass to count transcripts per gene. |
| `transcript.py`  | `genomic_to_transcript_pos`, `locate_exon`, `rank_exons_5to3`, `coding_exons`, `coding_exon_rank`, `last_ejc_category`, `relative_ptc_location`, `amount_exons_after`. |
| `sequence.py`    | Build spliced transcript string (strand-aware RC), extract CDS, compute AU and UC content. |
| `conservation.py`| Query the phyloP BigWig/BED over the `new3utr_first200` region, return median + QC length. |
| `halflife.py`    | Load Excel; map `txnames → ENSG → half_life_PC1`.                              |
| `features.py`    | Orchestrator: for each variant row, produce the 8-feature dict + QC fields.   |
| `qc.py`          | Assembles missing-flag columns, boundary-ambiguous markers, length QC.         |
| `cli.py`         | Argparse entry point; parallelises per-variant annotation; writes outputs.     |

### Logging / QC strategy

- Python `logging` → both stderr and `outputs/run.log` at INFO.
- Per-variant failures are collected into a warnings list, not raised.
- `qc_report.tsv` has one row per input variant with columns:
  `variant_id, txnames, transcript_id_used, gene_id, strand, exon_count,
  coding_exon_count, ptc_transcript_pos, transcript_length, cds_length,
  downstream_new3utr_len, boundary_ambiguous, tx_not_in_gtf, version_mismatch,
  new3utr_empty, half_life_missing, isoform_count_missing,
  any_conservation_missing`.
- Final summary at exit: count of successfully annotated variants, missing
  transcripts, missing half-life keys, unmapped isoform counts, empty regions.

---

## 3. Region / sequence logic (consolidated)

| Region | Transcript-oriented definition | Genomic realisation |
|---|---|---|
| new3utr_first200 | First 200 tx-bases strictly after the PTC position | Clip PTC-containing exon at (ptc±1, boundary); concat downstream exon blocks in transcript order; take_first_N=200. |
| Full CDS (for content) | start codon → native stop codon inclusive | Concatenate CDS + stop_codon GTF intervals in transcript order; RC if − strand. |
| CDS (for relativePTClocation denominator) | start codon → native stop codon inclusive | `sum(CDS lengths) + sum(stop_codon lengths)`. |

BigWig mechanics: all regions are converted to BED half-open `[start0, end0)`
segments only at the query boundary. Medians are computed over the
concatenation of `bw.values()` arrays across all segments for a given region,
dropping NaN. No re-weighting by segment length (per-base values are
intrinsically per-base).

BED fallback: if the conservation file is a bedGraph-like BED with a `value`
column, we build per-chromosome `pyranges` and do an interval intersection,
expanding to per-base values using the entry's score. Median over valid bases.
(BigWig is strongly preferred — bedGraph is an order of magnitude slower for
per-base median.)

---

## 4. Starter code — see `minicat/` package

Each module is in `minicat/*.py`. See code for docstrings and examples.

---

## 5. Validation plan

### Against the training table

The decisive check is `scripts/validate_against_training.py` against
`Model/TrunCat/data/TOPMed_merged.csv`. Current status on Freeze 10:
**6,326 / 6,327 variants match exactly on all 8 features**, with the single
disagreement explained in §1.8 (HOMEZ gene-ID drift in the training table, where
minicat is correct).

Run it over the full table, not a sample — the `last.EJC` off-by-one in §1.1
affected 45 variants and a 300-variant sample missed it entirely.

### Toy transcripts

Three toy transcripts are constructed programmatically in
`tests/test_toy_transcripts.py`:

#### Toy 1 — `+` strand, 3 exons

```
      exon1: 100-199   exon2: 300-399   exon3: 500-699 (last)
      |--------|        |--------|       |---------------|
 CDS:         150-199,  300-399,         500-599    stop at 600-602
 tx strand = +
```

Variant A: `position = 350` (in exon 2).
- `last.EJC` = **`penultimate.last50bp`**. Exon 2 is the penultimate coding exon;
  distance from PTC to the coding 3′ end = 399 − 350 = **49**, which satisfies
  `≤ 49`; the penultimate coding exon's CDS length is 100 bp, satisfying `≥ 50`.
  This now sits exactly on the corrected boundary, which makes it the regression
  test for §1.1 — a variant one base earlier (`position = 349`, distance 50) must
  come back `upstream`.
- `mut.exon` = 2 (coding rank; exon 1 is coding from 150).
- `AmountExonsAfter` = `coding_exon_count - mut.exon` = 3 − 2 = 1.
- `relativePTClocation` = `coding.pos / (cds_length + stop)`.
  `coding.pos` = 50 (exon 1 CDS) + (350 − 300 + 1) = 101.
  Denominator = (50 + 100 + 100) + 3 = 253.
  **101 / 253 = 0.3992.**
  *(An earlier version of this document gave 151/400 = 0.3775, using the spliced
  transcript length. That was the §1.3 error.)*

Variant B: `position = 340`.
- Distance to exon 2 coding 3′ end = 59 → `upstream`.

Variant C: `position = 550` (in exon 3).
- `last.EJC` = `last.exon`; `mut.exon` = 3; `AmountExonsAfter` = 0.

#### Toy 2 — `−` strand, 3 exons, same coordinates

Exon order flips: genomic-small-start exon is the *last* exon. Validates that
rank assignment produces `last.exon` for a PTC at `position=150` (in the
genomically-leftmost exon, which is the *last* exon on − strand).

#### Toy 3 — Single-exon transcript

Always `last.exon`, `AmountExonsAfter = 0`, `mut.exon = 1`.

#### Isoform counting

`test_feature_contract.py` builds a toy GTF with a gene carrying 7 transcripts of
mixed biotype and asserts `isoform_count == 7` — i.e. biotype is not filtered —
and that an unmapped gene is filled with `1` rather than `NaN`.

#### Conservation region validation

Mock BigWig: build a small in-memory array over a known region, write with
`pyBigWig.open(..., "w")`, validate that our median matches a manually
computed median.

#### Strand correctness

For each toy transcript, compare our reconstructed CDS string against a
hand-computed one (write out exon sequences manually).

---

## 6. Common failure modes / QC checks

| Failure mode                                           | Detection                                       | Behaviour                                                                                    |
| ------------------------------------------------------ | ----------------------------------------------- | -------------------------------------------------------------------------------------------- |
| `txnames` not in GTF (even after version strip)        | `tx_not_in_gtf=True`                            | Skip variant; emit NaN row with flag; log warning.                                           |
| `txnames` version differs from the GTF's record        | Compare input against `transcript_id_raw`        | Report `version_mismatch=True` (informational only). **Fixed in v0.3.0**: this previously compared the input against its own stripped form, so it was True for every versioned input — an always-true flag. Against GENCODE v26 it now reports 0, because the upstream pipeline already drops transcripts absent from v26. |
| Input `position` not inside any exon of `txnames`      | Exon-containing lookup returns empty            | Skip variant; emit NaN row; log. This is a data quality issue — PTC should be exonic.        |
| PTC at exon boundary                                   | `position == exon_start` or `position == exon_end` | `boundary_ambiguous=True`; still assigned by inclusive rule.                              |
| new3utr region empty (shouldn't happen if not last exon — but sanity check) | `take_first_N` returns empty list     | Set `new3utr_empty=True`; features → NaN.                                                    |
| All BigWig values NaN in region                        | `valid_bp == 0`                                 | Feature → NaN; `any_conservation_missing=True`.                                              |
| Excel missing ENSG                                     | Merge miss                                      | `half_life_missing=True`; feature → NaN; `predict.py` imputes the training median (0.7728).  |
| Gene absent from the GTF's isoform counts              | Lookup miss                                     | `isoform_count_missing=True`; feature filled with `1`, matching `Features/13`. **Not** median-imputed. |
| Chromosome naming mismatch (`chr1` vs `1`) between GTF and BigWig | Harmonisation step at BigWig open | Auto-detect by probing `bw.chroms()` and prefixing / stripping `chr`.                        |

### Final output schema

One row per input variant, column order:

1. `variant_id` *(str)*
2. `txnames` *(str)* — as provided
3. `transcript_id_used` *(str)* — the GTF-matched id (may differ by version suffix)
4. `gene` *(str)* — as provided
5. `gene_id` *(str)* — ENSG from GTF (version-stripped)
6. `strand` *(str)* — `+` or `−`
7. **Features (8), in model order:**
   - `last.EJC` *(str / category)*
   - `half_life_PC1` *(float64 or NaN)*
   - `relativePTClocation` *(float64)*
   - `cdsseqs_AU_content` *(float64)*
   - `AmountExonsAfter` *(int)*
   - `cdsseqs_UC_content` *(float64)*
   - `phylop_new3utr_first200_median` *(float64 or NaN)*
   - `isoform_count` *(int)*

   (This is `trunkitten_features.json["features_in_order"]`. CatBoost is
   order-sensitive; `predict.py` reindexes to this list before scoring.)
8. **QC** *(all written to `qc_report.tsv`)*: `exon_count`, `coding_exon_count`,
   `ptc_transcript_pos`, `transcript_length`, `cds_length`, `downstream_new3utr_len`,
   `boundary_ambiguous`, `tx_not_in_gtf`, `version_mismatch`,
   `new3utr_empty`, `half_life_missing`, `isoform_count_missing`, `any_conservation_missing`.

Example row (tab-separated, abbreviated; illustrative values):
```
variant_id           txnames             transcript_id_used   gene   gene_id           strand  last.EJC   half_life_PC1   relativePTClocation   cdsseqs_AU_content   AmountExonsAfter   cdsseqs_UC_content   phylop_new3utr_first200_median   isoform_count
chr8_41977233_C_A    ENST00000265713     ENST00000265713.8    KAT6A  ENSG00000083168   -       upstream   1.0523          0.3421                0.511                12                 0.498                0.431                            9
```

---