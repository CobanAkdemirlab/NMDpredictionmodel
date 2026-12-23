# TrunKitten — reduced NMD-prediction annotation + scoring pipeline

End-to-end pipeline for annotating externally-called PTC / stop-gain variants with
the 8 features required by **TrunKitten**, the reduced 8-feature model derived from
**TrunCat** (TRUNcation-aware Classifier using Annotated Transcripts).

- **Input**: pre-called PTC variants (one transcript per variant via `txnames`).
- **Output**: 8-feature table + NMD escape predictions from TrunKitten.
- Feature conventions match the TrunCat training pipeline in
  `CobanAkdemirLab/NMDpredictionmodel` (see `DESIGN.md` for every ambiguity
  resolved + rationale).

> **Naming note**: the Python package is named `minicat` for historical reasons. All
> imports, module paths, and the `python -m minicat.cli` entry point continue to work
> unchanged. "TrunKitten" is the user-facing name for the reduced pipeline; `minicat`
> is its implementation package.

## The 8 features

`last.EJC`, `half_life_PC1`, `relativePTClocation`, `cdsseqs_AU_content`,
`AmountExonsAfter`, `cdsseqs_UC_content`, `phylop_new3utr_first200_median`,
`isoform_count`

This is the model's column order (`trunkitten_features.json["features_in_order"]`).
CatBoost is order-sensitive, so `predict.py` reindexes to this list before scoring.

> Changed in v0.3.0 (TOPMed Freeze 10 retrain): `mut.exon` and
> `MedianExpression_log2` are out, `AmountExonsAfter` and `isoform_count` are in, and
> the 3'UTR conservation window switched from phastCons to phyloP. The GTEx
> dependency is gone entirely.

## Install

```bash
pip install pandas numpy pyfaidx pyBigWig pyranges gffutils openpyxl catboost joblib pyyaml pytest
```

## Inputs

| File | Required columns / notes |
| --- | --- |
| `variants.tsv` | `variant_id, contig, position, refAllele, altAllele, gene, txnames` |
| `annotation.gtf(.gz)` | GENCODE v26 (hg38); `transcript_id`, `gene_id`, `exon_number` attributes |
| `genome.fa(.fai)` | hg38; must be indexed (`samtools faidx genome.fa`) |
| `phylop.bw` | phyloP 100-way vertebrate, hg38 (`hg38.phyloP100way.bw`); BigWig preferred, bedGraph also supported |
| `half_life_pc1.xlsx` | Agarwal & Kelley (2022) supplementary half-life table (column names set in the config) |

phastCons and the GTEx median-TPM table are **no longer needed**. `isoform_count` is
counted from the GTF itself, so it needs no extra input file.

Reference files live in `Model/TrunKitten/inputs/` (`../inputs/` from `pipeline/`; see `../inputs/README.md` for sources). All paths are set in `config/config.yaml`. Run the commands below from `pipeline/`.

## Run

```bash
# 1. Annotate
python -m minicat.cli --config config/config.yaml

# 2. Score
python predict.py \
    --annotated outputs/annotated.tsv \
    --model     ../model/trunkitten.pkl \
    --metadata  ../model/trunkitten_features.json \
    --out       outputs/predictions.tsv \
    --training-medians ../../TrunCat/predict/training_medians.json
```

Outputs:

- `outputs/annotated.tsv` — feature table, one row per input variant
- `outputs/qc_report.tsv` — exon counts, region lengths, boundary flags, missingness
  (`tx_not_in_gtf`, `half_life_missing`, `isoform_count_missing`, ...)
- `outputs/run.log` — full annotation log
- `outputs/predictions.tsv` — TrunKitten escape probability and classification at the
  Youden threshold stored in `trunkitten_features.json` (0.5763 for the Freeze 10
  model)

## Feature definitions

See `DESIGN.md` §1. Every ambiguous feature (sequence windows, "after PTC"
conventions, DNA vs RNA alphabet, coding vs all exons) is addressed with a chosen
interpretation, rationale and code pointer. Two worth flagging here:

- **`AmountExonsAfter`** follows `Features/05_PTC_geometry_derived_features.R`:
  `exon_count - mut.exon`. Despite the name, `exon_count` in the training tables is
  the **coding** exon count — `Annotation/02_GENCODEv26_transcript_structure.R` §8
  counts rows with a non-NA `CDSID`. Using the transcript exon count instead gives
  the wrong answer for roughly 40% of variants.
- **`isoform_count`** follows `Features/13_isoform_count_features.py`: the number of
  distinct `transcript` records for the gene in the GTF, any biotype, filled with `1`
  when the gene cannot be resolved. `gtf_index.build_gene_isoform_counts()` makes a
  deliberately separate pass over the GTF, because the transcript index may be
  filtered to the requested transcripts and counting from it would silently
  undercount to 1.

## Important: feeding external cohorts to TrunKitten

The TrunCat training pipeline (notebook 02) imputes missing values as follows, and
`predict.py` applies the same rules:

- **Median-impute** from the training medians; for TrunKitten that is
  `half_life_PC1` alone. Pass `Model/TrunCat/predict/training_medians.json` via
  `--training-medians` (a flat `{column: median}` file shared with TrunCat's own
  predict notebooks).
- **No zero-fill** for any of the 8 features. A missing
  `phylop_new3utr_first200_median` is left as NaN for CatBoost's native handling,
  exactly as in training and in TrunCat's own scoring. Notebook 02's zero-fill list
  covers only 3'/5'UTR content and length columns, none of which are in this model.

If `--training-medians` is omitted, CatBoost's native NaN handling is used instead —
defensible, but it introduces a mild distribution shift.

## Validate against the training features

Check that the annotation pipeline reproduces the features in the TOPMed training
table:

```bash
python scripts/validate_against_training.py \
    --merged ../../TrunCat/data/TOPMed_merged.csv \
    --config config/config.yaml \
    --n 6327 --sample-seed 42 \
    --out outputs/validation_report.tsv
```

Current status: **6,326 / 6,327 variants match exactly on all 8 features.**

The single disagreement is `chr14_23276156_G_A` / `ENST00000357460.6` (HOMEZ). The
training table carries `ensembl_gene_id = ENSG00000290292`, which arrives from the
gene-level constraint tables in `Features/04_gene_level_features.R` and is from a
newer Ensembl release than v26, so the gene-keyed lookups missed and training filled
`isoform_count = 1` with a median-imputed `half_life_PC1`. minicat resolves the gene
through the transcript and gets v26's `ENSG00000215271` (4 isoforms, half-life
-5.39). `hgnc_symbol` is HOMEZ on both sides — only the identifier drifted. minicat's
value is the correct one; this is a known training-table artefact, not a pipeline bug.

Add `--min-match 0.98` to make the script exit non-zero if any feature matches in
fewer than 98% of variants. Drop `--n` to score every row.

## Tests

```bash
pytest -v tests
```

`tests/test_feature_contract.py` checks that `minicat.REQUIRED_FEATURES` equals the
trained model's feature list and order, and unit-tests AU/UC content, per-gene
isoform counting and the feature annotator on toy data. It also asserts that the
retired columns (`mut.exon`, `MedianExpression_log2`,
`phastcons_new3utr_first200_median`, and the two earlier retirees) never reappear in
the feature contract.

## What this pipeline does NOT do

- **Call PTCs.** Inputs must already be confirmed stop-gained SNVs with a valid
  per-variant transcript choice in `txnames`.
- **Select transcripts.** TrunCat training-pipeline logic picks from multi-transcript
  `txnames` lists. TrunKitten expects exactly one transcript per row.
- **Validate the variant is a stop-gain.** We don't translate the CDS to verify
  ref->alt creates a PTC. That's upstream.
- **Run ensembles or calibration.** Single-model prediction at the training Youden
  threshold.

## On the relationship between TrunCat and TrunKitten

**TrunCat** is the full NMD-prediction model trained on 642 features. **TrunKitten**
is the reduced model trained on the 8 features that are in TrunCat's top 10 by mean
|SHAP| and in all five leave-one-fold-out top-10 rankings, intended for external-cohort
scoring where reproducing the full annotation pipeline is impractical. This repository
implements the TrunKitten annotation and scoring workflow.

On TOPMed Freeze 10, TrunCat reaches 0.7766 OOF AUC and TrunKitten 0.7716 — the
reduced model gives up 0.005 AUC for a 642-to-8 reduction in annotation burden.