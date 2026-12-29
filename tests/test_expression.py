"""Tests for gene expression checks."""

import numpy as np
import pytest

from labcheck.checks.expression import (
    duplicate_samples,
    expression_range,
    feature_sample_ratio,
    housekeeping_stability,
    mitochondrial_fraction,
    nan_fraction,
    sex_chromosome_consistency,
)
from labcheck.core import Status


def _make_data(matrix, genes=None, unit="log2_tpm", **extra):
    n_genes = np.asarray(matrix).shape[1] if np.asarray(matrix).ndim == 2 else 10
    if genes is None:
        genes = [f"GENE{i}" for i in range(n_genes)]
    n_samples = np.asarray(matrix).shape[0] if np.asarray(matrix).ndim == 2 else 1
    samples = [f"S{i}" for i in range(n_samples)]
    return {"matrix": matrix, "genes": genes, "unit": unit, "samples": samples, **extra}


# --- expression_range ---

class TestExpressionRange:
    def test_pass(self):
        m = np.random.uniform(0, 15, (10, 100))
        v = expression_range(_make_data(m))
        assert v.status == Status.PASS

    def test_fail_above(self):
        m = np.array([[500.0, 1.0, 2.0]])
        v = expression_range(_make_data(m, genes=["A", "B", "C"]))
        assert v.status == Status.FAIL
        assert v.details["n_above"] == 1

    def test_fail_below_counts(self):
        m = np.array([[-1.0, 10.0, 20.0]])
        v = expression_range(_make_data(m, genes=["A", "B", "C"], unit="counts"))
        assert v.status == Status.FAIL
        assert v.details["n_below"] == 1

    def test_unknown_unit(self):
        m = np.array([[1.0]])
        v = expression_range(_make_data(m, genes=["A"], unit="widgets"))
        assert v.status == Status.ERROR

    def test_all_nan(self):
        m = np.array([[np.nan, np.nan]])
        v = expression_range(_make_data(m, genes=["A", "B"]))
        assert v.status == Status.FAIL


# --- nan_fraction ---

class TestNanFraction:
    def test_pass(self):
        m = np.ones((5, 5))
        v = nan_fraction(_make_data(m))
        assert v.status == Status.PASS

    def test_warning(self):
        m = np.ones((10, 10))
        m[0, 0] = np.nan
        v = nan_fraction(_make_data(m))
        assert v.status == Status.WARNING

    def test_fail(self):
        m = np.full((10, 10), np.nan)
        m[0, 0] = 1.0
        v = nan_fraction(_make_data(m))
        assert v.status == Status.FAIL


# --- housekeeping_stability ---

class TestHousekeepingStability:
    def test_pass(self):
        genes = ["ACTB", "GAPDH", "B2M", "HPRT1", "OTHER1", "OTHER2"]
        m = np.array([
            [10.0, 10.1, 9.9, 10.0, 1.0, 20.0],
            [10.1, 10.0, 10.0, 9.9, 2.0, 18.0],
            [9.9, 9.9, 10.1, 10.1, 3.0, 22.0],
        ])
        v = housekeeping_stability(_make_data(m, genes=genes))
        assert v.status == Status.PASS

    def test_fail_unstable(self):
        genes = ["ACTB", "GAPDH", "B2M", "HPRT1"]
        m = np.array([
            [1.0, 100.0, 10.0, 10.0],
            [100.0, 1.0, 10.0, 10.0],
            [50.0, 50.0, 10.0, 10.0],
        ])
        v = housekeeping_stability(_make_data(m, genes=genes))
        assert v.status == Status.FAIL

    def test_too_few_hk(self):
        genes = ["ACTB", "RANDOMGENE"]
        m = np.array([[10.0, 1.0], [10.0, 2.0]])
        v = housekeeping_stability(_make_data(m, genes=genes))
        assert v.status == Status.WARNING


# --- sex_chromosome_consistency ---

class TestSexChromosomeConsistency:
    def test_pass(self):
        genes = ["XIST", "SRY", "OTHER"]
        m = np.array([
            [15.0, 0.0, 5.0],  # F: high XIST, no SRY
            [0.0, 8.0, 5.0],   # M: low XIST, SRY present
        ])
        v = sex_chromosome_consistency(_make_data(
            m, genes=genes, sex={"S0": "F", "S1": "M"},
        ))
        assert v.status == Status.PASS

    def test_fail_swap(self):
        genes = ["XIST", "SRY", "OTHER"]
        m = np.array([
            [15.0, 0.0, 5.0],  # labelled M but XIST high
            [0.0, 8.0, 5.0],   # labelled F but SRY present
        ])
        v = sex_chromosome_consistency(_make_data(
            m, genes=genes, sex={"S0": "M", "S1": "F"},
        ))
        assert v.status == Status.FAIL

    def _check(self, rows, labels, unit="fpkm", genes=("XIST", "RPS4Y1", "DDX3Y"), **kw):
        sex = {f"S{i}": x for i, x in enumerate(labels)}
        return sex_chromosome_consistency(
            _make_data(np.array(rows, dtype=float), genes=list(genes), unit=unit, sex=sex), **kw,
        )

    def test_trace_xist_in_male_is_not_a_mismatch(self):
        # Trace XIST failed 40% of correctly labelled OpenPBTA males in 0.3.0.
        assert self._check([[0.6, 40.0, 25.0]], ["M"]).status == Status.PASS

    def test_same_call_on_raw_and_log2(self):
        rows = np.array([[0.6, 40.0, 25.0], [60.0, 1.5, 0.2]])
        for labels, expected in ((["M", "F"], Status.PASS), (["F", "M"], Status.FAIL)):
            assert self._check(rows, labels).status == expected
            assert self._check(np.log2(rows + 1), labels, unit="log2_fpkm").status == expected

    def test_similar_signals_are_undetermined_not_mismatched(self):
        v = self._check([[70.0, 60.0, 50.0], [0.5, 40.0, 30.0]], ["M", "M"])
        assert v.status == Status.WARNING
        assert v.details["undetermined"] == ["S0"]

    def test_male_tumour_expressing_both_is_undetermined(self):
        # Levels from a TCGA testicular tumour (normalised RSEM).
        rows = [[11391.9, 1920.9, 2500.4]]
        assert self._check(rows, ["M"], unit="counts").status == Status.SKIPPED
        assert self._check(rows, ["M"], unit="counts", mismatch_margin=1.0).status == Status.FAIL

    def test_nothing_callable_is_skipped(self):
        assert self._check([[0.0, 0.0, 0.0]], ["M"]).status == Status.SKIPPED
        assert self._check([[np.nan, 40.0, 30.0]], ["F"]).status == Status.SKIPPED

    def test_full_word_labels_are_read(self):
        assert self._check([[0.0, 40.0, 30.0]], ["Female"]).status == Status.FAIL

    def test_needs_both_chromosomes_and_a_known_unit(self):
        assert self._check([[5.0, 1.0]], ["F"], genes=("XIST", "OTHER")).status == Status.SKIPPED
        assert self._check([[5.0, 1.0]], ["F"], genes=("OTHER", "DDX3Y")).status == Status.SKIPPED
        assert self._check([[5.0, 1.0, 1.0]], ["F"], unit="zscore").status == Status.ERROR

    def test_skipped_no_metadata(self):
        v = sex_chromosome_consistency(_make_data(np.ones((2, 3)), genes=["A", "B", "C"]))
        assert v.status == Status.SKIPPED


# --- mitochondrial_fraction ---

class TestMitochondrialFraction:
    def test_pass(self):
        genes = ["MT-CO1", "ACTB", "TP53"]
        m = np.array([
            [1.0, 50.0, 50.0],
            [2.0, 48.0, 48.0],
        ])
        v = mitochondrial_fraction(_make_data(m, genes=genes, unit="counts"))
        assert v.status == Status.PASS

    def test_fail_high_mt(self):
        genes = ["MT-CO1", "MT-ND1", "ACTB"]
        m = np.array([
            [40.0, 40.0, 20.0],  # 80% MT
            [45.0, 45.0, 10.0],  # 90% MT
        ])
        v = mitochondrial_fraction(_make_data(m, genes=genes, unit="counts"))
        assert v.status == Status.FAIL


# --- duplicate_samples ---

class TestDuplicateSamples:
    def test_pass(self):
        rng = np.random.default_rng(42)
        m = rng.normal(size=(5, 50))
        v = duplicate_samples(_make_data(m))
        assert v.status == Status.PASS

    def test_fail_exact_dups(self):
        row = np.arange(50, dtype=float)
        m = np.vstack([row, row, row + 100])
        v = duplicate_samples(_make_data(m))
        assert v.status == Status.FAIL


# --- feature_sample_ratio ---

class TestFeatureSampleRatio:
    def _data(self, n_per_group, n_genes=2000, signal=0.0, **extra):
        m = np.random.default_rng(1).normal(size=(2 * n_per_group, n_genes))
        m[:n_per_group, 0] += signal
        return _make_data(m, groups=["A"] * n_per_group + ["B"] * n_per_group, **extra)

    def test_ratio_alone_is_not_judged(self):
        v = feature_sample_ratio(_make_data(np.ones((5, 20000))))
        assert v.status == Status.SKIPPED

    def test_real_signal_passes_despite_high_ratio(self):
        v = feature_sample_ratio(self._data(20, signal=8.0))
        assert v.status == Status.PASS
        assert v.details["best_feature"] == "GENE0"

    def test_noise_warns(self):
        assert feature_sample_ratio(self._data(20)).status == Status.WARNING

    def test_feature_picked_from_noise_fails(self):
        data = self._data(10)
        best = feature_sample_ratio(data).details
        assert best["best_auc"] > 0.85  # looks like a biomarker
        assert feature_sample_ratio({**data, "selected_features": [best["best_feature"]]}).status == Status.FAIL

    def test_selected_real_feature_passes(self):
        assert feature_sample_ratio(self._data(20, signal=8.0, selected_features=["GENE0"])).status == Status.PASS

    def test_too_few_samples_never_pass(self):
        # Perfect separation is common by chance at 3 v 3, at any ratio.
        v = feature_sample_ratio(self._data(3, n_genes=60, signal=50.0))
        assert v.status == Status.WARNING
        assert v.details["too_few_samples"] and "too small to tell" in v.message
        assert not feature_sample_ratio(self._data(20)).details["too_few_samples"]

    def test_filtered_matrix_does_not_pass(self):
        v = feature_sample_ratio(self._data(20, n_genes=20, signal=8.0, n_features_tested=20000))
        assert v.status == Status.WARNING
        assert "unfiltered" in v.message

    def test_ties_and_missing_values(self):
        m = np.zeros((6, 3))
        m[:3, 0] = 1.0            # separates perfectly
        m[:, 1] = [1, 1, 0, 1, 0, 0]  # AUC 2/3 with ties
        m[0, 2] = np.nan          # ignored
        v = feature_sample_ratio(_make_data(m, groups=["A"] * 3 + ["B"] * 3, selected_features=["GENE1"]))
        assert v.details["best_auc"] == 1.0
        assert abs(v.details["selected"]["GENE1"]["auc"] - 2 / 3) < 1e-6
        assert v.details["n_features_compared"] == 2

    def test_bad_input(self):
        m = np.random.default_rng(0).normal(size=(4, 3))
        assert feature_sample_ratio(_make_data(m, groups=["A", "B"])).status == Status.ERROR
        assert feature_sample_ratio(_make_data(m, groups=["A", "B", "C", "A"])).status == Status.SKIPPED
        assert feature_sample_ratio(
            _make_data(m, groups=["A", "A", "B", "B"], selected_features=["NOPE"])
        ).status == Status.ERROR
