"""Contract + unit tests for TrunKitten's 8-feature set — no external data needed.

Run with: pytest -v tests/test_feature_contract.py

Covers:
  * REQUIRED_FEATURES matches the trained model's trunkitten_features.json (same names, same order)
  * AU / UC content (incl. minus strand and N handling)
  * FeatureAnnotator output has exactly the 8 features and no retired ones
  * predict.py imputation (median-impute expression/half-life, no zero-fill)
"""
from __future__ import annotations
import gzip
import json
import math
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from minicat import REQUIRED_FEATURES
from minicat.features import FeatureAnnotator
from minicat.gtf_index import TranscriptRecord
from minicat.sequence import _au_content, _uc_content, compute_cds_composition

TRUNKITTEN_DIR = Path(__file__).resolve().parents[2]
RETIRED = {"phylop_ptc_to_ejc_median", "cdsseq_AUcontentlast200",
           "mut.exon", "MedianExpression_log2", "phastcons_new3utr_first200_median"}


# ---------------------------------------------------------------------------
# Contract with the trained model
# ---------------------------------------------------------------------------
def _features_json() -> Path:
    override = os.environ.get("TRUNKITTEN_FEATURES_JSON")
    return Path(override) if override else TRUNKITTEN_DIR / "model" / "trunkitten_features.json"


def test_required_features_match_trained_model():
    path = _features_json()
    if not path.exists():
        pytest.skip(f"{path} not found")
    meta = json.loads(path.read_text())
    assert list(REQUIRED_FEATURES) == meta["features_in_order"], (
        "minicat.REQUIRED_FEATURES is out of sync with the trained model's feature list/order. "
        "Column order changes CatBoost results, so both must match exactly."
    )
    assert meta["n_features"] == len(REQUIRED_FEATURES) == 8


def test_no_retired_features_required():
    assert not (set(REQUIRED_FEATURES) & RETIRED)


# ---------------------------------------------------------------------------
# AU / UC content
# ---------------------------------------------------------------------------
def test_au_uc_content_basic():
    assert _au_content("AATTCCGG") == pytest.approx(0.5)
    assert _uc_content("AATTCCGG") == pytest.approx(0.5)
    assert _au_content("AAAA") == 1.0 and _uc_content("AAAA") == 0.0
    assert _uc_content("TTCC") == 1.0 and _au_content("TTCC") == 0.5


def test_au_uc_denominator_includes_n_and_empty_is_nan():
    # Matches R Biostrings::alphabetFrequency(as.prob=TRUE): N stays in the denominator
    assert _au_content("ANNN") == pytest.approx(0.25)
    assert _uc_content("TNNN") == pytest.approx(0.25)
    assert math.isnan(_au_content("")) and math.isnan(_uc_content(""))


def _write_fasta(tmp_path, seq: str, name="chr1") -> Path:
    p = tmp_path / "toy.fa"
    p.write_text(f">{name}\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
    return p


def _toy_genome(n=800) -> str:
    # deterministic, non-trivial composition
    rng = np.random.default_rng(7)
    return "".join(rng.choice(list("ACGT"), size=n, p=[0.35, 0.2, 0.15, 0.3]))


def _rc(s: str) -> str:
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _expected_cds(genome: str, blocks, strand: str) -> str:
    parts = [genome[s - 1:e] for s, e in blocks]
    if strand == "-":
        parts = [_rc(p) for p in parts]
    return "".join(parts)


def _toy_tx(strand: str) -> TranscriptRecord:
    if strand == "+":
        return TranscriptRecord("ENSTTOY01.1", "ENSTTOY01", "ENSGTOY01", "ENSGTOY01.1", "chr1", "+",
                                exons=[(100, 199), (300, 399), (500, 699)],
                                cds=[(150, 199), (300, 399), (500, 599)],
                                stop_codon=[(600, 602)])
    # minus strand: transcript order is descending genomic
    return TranscriptRecord("ENSTTOY02.1", "ENSTTOY02", "ENSGTOY02", "ENSGTOY02.1", "chr1", "-",
                            exons=[(500, 699), (300, 399), (100, 199)],
                            cds=[(500, 599), (300, 399), (150, 199)],
                            stop_codon=[(147, 149)])


@pytest.mark.parametrize("strand", ["+", "-"])
def test_compute_cds_composition_matches_hand_computation(tmp_path, strand):
    pyfaidx = pytest.importorskip("pyfaidx")
    genome = _toy_genome()
    fa = pyfaidx.Fasta(str(_write_fasta(tmp_path, genome)), sequence_always_upper=True)
    tx = _toy_tx(strand)
    comp = compute_cds_composition(fa, tx)
    cds = _expected_cds(genome, tx.cds_with_stop(), strand)
    assert comp["cds_length"] == len(cds)
    assert comp["cdsseqs_AU_content"] == pytest.approx(_au_content(cds))
    assert comp["cdsseqs_UC_content"] == pytest.approx(_uc_content(cds))
    assert set(comp) == {"cdsseqs_AU_content", "cdsseqs_UC_content", "cds_length"}



# ---------------------------------------------------------------------------
# FeatureAnnotator end to end (toy transcript, fake conservation / half-life)
# ---------------------------------------------------------------------------
class _FakePhylop:
    def median_over_blocks(self, blocks):
        # real signature: blocks are (chrom, start_1based, end_1based); returns (median, total_bp, valid_bp)
        total = sum(e - s + 1 for _chrom, s, e in blocks)
        return 0.42, total, total


class _FakeHalfLife:
    def lookup(self, ensg, strip_versions=True, gene_symbol=None):
        return 1.25


def test_annotator_returns_exactly_the_eight_features(tmp_path):
    pyfaidx = pytest.importorskip("pyfaidx")
    genome = _toy_genome()
    fa = pyfaidx.Fasta(str(_write_fasta(tmp_path, genome)), sequence_always_upper=True)
    tx = _toy_tx("+")
    annot = FeatureAnnotator(
        tx_index={tx.transcript_id: tx}, fasta=fa, phylop=_FakePhylop(),
        halflife=_FakeHalfLife(), isoform_counts={"ENSGTOY01": 7},
    )
    res = annot.annotate({"variant_id": "v1", "txnames": "ENSTTOY01.1", "gene": "TOYGENE",
                          "contig": "chr1", "position": 350})
    row = res.to_feature_row()

    ids = {"variant_id", "txnames", "transcript_id_used", "gene", "gene_id", "strand"}
    assert set(row) - ids == set(REQUIRED_FEATURES)
    assert not (set(row) & RETIRED)

    cds = _expected_cds(genome, tx.cds_with_stop(), "+")
    assert row["cdsseqs_AU_content"] == pytest.approx(_au_content(cds))
    assert row["cdsseqs_UC_content"] == pytest.approx(_uc_content(cds))
    assert row["half_life_PC1"] == pytest.approx(1.25)
    assert row["phylop_new3utr_first200_median"] == pytest.approx(0.42)
    assert row["isoform_count"] == 7
    # toy "+" has 3 exons and the PTC sits in coding exon 2,
    # so AmountExonsAfter = exon_count - mut.exon = 3 - 2 = 1
    assert row["last.EJC"] == "penultimate.last50bp" and row["AmountExonsAfter"] == 1

    qc = res.to_qc_row()
    assert qc["isoform_count_missing"] is False and "ptc_to_ejc_empty" not in qc


def test_annotator_fills_unmapped_isoform_count(tmp_path):
    """A gene absent from the GTF counts gets isoform_count = 1, matching
    Features/13_isoform_count_features.py line 115 (mapped.fillna(1)), and is
    flagged in QC so the assumption isn't invisible."""
    pyfaidx = pytest.importorskip("pyfaidx")
    fa = pyfaidx.Fasta(str(_write_fasta(tmp_path, _toy_genome())), sequence_always_upper=True)
    tx = _toy_tx("+")
    annot = FeatureAnnotator({tx.transcript_id: tx}, fa, _FakePhylop(), _FakeHalfLife(),
                             {"ENSGOTHER": 12})
    res = annot.annotate({"variant_id": "v1", "txnames": "ENSTTOY01", "gene": "NOTHERE",
                          "contig": "chr1", "position": 350})
    assert res.isoform_count == 1 and res.isoform_count_missing is True


# ---------------------------------------------------------------------------
# predict.py imputation (needs catboost installed)
# ---------------------------------------------------------------------------
def test_predict_imputation_uses_training_medians_and_does_not_zero_fill(tmp_path):
    pytest.importorskip("catboost")
    pytest.importorskip("joblib")
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    import predict as tk_predict

    medians = tmp_path / "medians.json"
    medians.write_text(json.dumps({"half_life_PC1": 0.7728, "CADD_phred": 37.0}))
    X = pd.DataFrame({
        "half_life_PC1": [np.nan, 0.5],
        "phylop_new3utr_first200_median": [np.nan, 0.3],
        "isoform_count": [np.nan, 7.0],
    })
    out, report = tk_predict.apply_training_imputation(X.copy(), medians)
    assert out["half_life_PC1"].tolist() == [0.7728, 0.5]
    # neither median-imputed nor zero-filled — left NaN for CatBoost
    assert np.isnan(out["phylop_new3utr_first200_median"].iloc[0])
    assert np.isnan(out["isoform_count"].iloc[0])
    assert report["zero_filled"] == {}
    assert tk_predict.ZERO_FILL_COLUMNS == []
