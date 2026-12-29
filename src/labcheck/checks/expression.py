"""Gene expression sanity checks.

Each check prevents a specific, documented failure mode.
Input: a dict with keys described per check. Typically:
  - "matrix": 2D array-like (samples × genes) or (genes × samples)
  - "genes": list of gene symbol strings
  - "samples": list of sample ID strings
  - "unit": str, one of the keys in EXPRESSION_RANGES
  - "sex": optional dict mapping sample_id → "M"/"F"
  - "orientation": "samples_x_genes" or "genes_x_samples"
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np

from labcheck.core import Status, Verdict, check
from labcheck.registries.expression import (
    EXPRESSION_RANGES,
    HOUSEKEEPING_GENES,
    MITOCHONDRIAL_GENES,
    SEX_GENES,
)


def _get_matrix(data: dict[str, Any]) -> np.ndarray:
    m = np.asarray(data["matrix"], dtype=float)
    if data.get("orientation") == "genes_x_samples":
        m = m.T
    return m


@check(
    name="expression_range",
    failure_mode=(
        "AI hallucinates expression values outside biological range. "
        "A log2-TPM of 500 or a negative count is not a measurement — "
        "it is a generation artefact."
    ),
)
def expression_range(data: dict[str, Any], **kw: Any) -> Verdict:
    unit = data.get("unit", "").lower()
    if unit not in EXPRESSION_RANGES:
        return Verdict(
            status=Status.ERROR,
            check_name="expression_range",
            message=f"Unknown unit '{unit}'. Supported: {sorted(EXPRESSION_RANGES)}",
        )
    lo, hi = EXPRESSION_RANGES[unit]
    m = _get_matrix(data)
    finite = m[np.isfinite(m)]
    if finite.size == 0:
        return Verdict(
            status=Status.FAIL,
            check_name="expression_range",
            message="Matrix contains no finite values.",
        )
    vmin, vmax = float(finite.min()), float(finite.max())
    n_below = int(np.sum(finite < lo))
    n_above = int(np.sum(finite > hi))
    if n_below > 0 or n_above > 0:
        return Verdict(
            status=Status.FAIL,
            check_name="expression_range",
            message=(
                f"{n_below + n_above} values outside [{lo}, {hi}] for unit '{unit}'. "
                f"Range in data: [{vmin:.4g}, {vmax:.4g}]."
            ),
            details={"min": vmin, "max": vmax, "n_below": n_below, "n_above": n_above},
        )
    return Verdict(
        status=Status.PASS,
        check_name="expression_range",
        message=f"All values within [{lo}, {hi}] for unit '{unit}'.",
        details={"min": vmin, "max": vmax},
    )


@check(
    name="nan_fraction",
    failure_mode=(
        "AI-generated matrices sometimes contain NaN or Inf where real "
        "instruments produce zeros or low counts. A high NaN fraction "
        "means the data was not measured — it was interpolated or corrupted."
    ),
)
def nan_fraction(data: dict[str, Any], *, threshold: float = 0.05, **kw: Any) -> Verdict:
    m = _get_matrix(data)
    n_nan = int(np.sum(~np.isfinite(m)))
    total = m.size
    frac = n_nan / total if total > 0 else 0.0
    if frac > threshold:
        return Verdict(
            status=Status.FAIL,
            check_name="nan_fraction",
            message=f"{frac:.1%} non-finite values ({n_nan}/{total}). Threshold: {threshold:.1%}.",
            details={"nan_count": n_nan, "total": total, "fraction": frac},
        )
    if frac > 0:
        return Verdict(
            status=Status.WARNING,
            check_name="nan_fraction",
            message=f"{frac:.1%} non-finite values ({n_nan}/{total}).",
            details={"nan_count": n_nan, "total": total, "fraction": frac},
        )
    return Verdict(
        status=Status.PASS,
        check_name="nan_fraction",
        message="No non-finite values.",
    )


@check(
    name="housekeeping_stability",
    failure_mode=(
        "If housekeeping genes vary wildly across samples, normalisation "
        "failed or batch effects dominate the signal. Biology cannot be "
        "extracted from data where ACTB and GAPDH look like differentially "
        "expressed genes."
    ),
)
def housekeeping_stability(
    data: dict[str, Any], *, cv_threshold: float = 0.5, **kw: Any,
) -> Verdict:
    genes = [g.upper() for g in data["genes"]]
    m = _get_matrix(data)
    hk_indices = [i for i, g in enumerate(genes) if g in HOUSEKEEPING_GENES]
    if len(hk_indices) < 3:
        return Verdict(
            status=Status.WARNING,
            check_name="housekeeping_stability",
            message=f"Only {len(hk_indices)} housekeeping genes found. Need ≥3.",
            details={"found": [genes[i] for i in hk_indices]},
        )
    hk_data = m[:, hk_indices]
    means = np.nanmean(hk_data, axis=0)
    sds = np.nanstd(hk_data, axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        cvs = np.where(means != 0, sds / np.abs(means), np.inf)
    unstable = []
    for idx, cv_val in zip(hk_indices, cvs):
        if cv_val > cv_threshold:
            unstable.append((genes[idx], float(cv_val)))
    if unstable:
        return Verdict(
            status=Status.FAIL,
            check_name="housekeeping_stability",
            message=(
                f"{len(unstable)} housekeeping gene(s) have CV > {cv_threshold}: "
                f"{', '.join(f'{g} (CV={cv:.2f})' for g, cv in unstable[:5])}."
            ),
            details={"unstable": unstable},
        )
    return Verdict(
        status=Status.PASS,
        check_name="housekeeping_stability",
        message=f"All {len(hk_indices)} housekeeping genes stable (CV ≤ {cv_threshold}).",
        details={"n_checked": len(hk_indices), "max_cv": float(np.max(cvs))},
    )


_SEX_LABELS = {"M": "M", "MALE": "M", "F": "F", "FEMALE": "F"}
_Y_GENES = ("SRY", "RPS4Y1", "DDX3Y", "KDM5D")


@check(
    name="sex_chromosome_consistency",
    failure_mode=(
        "Sample swaps are propagated silently by AI pipelines. If a sample "
        "labelled male expresses XIST rather than Y-linked genes, or the "
        "reverse, the label is probably wrong and downstream analysis is "
        "contaminated."
    ),
)
def sex_chromosome_consistency(
    data: dict[str, Any],
    *,
    match_margin: float = 1.0,
    mismatch_margin: float = 3.0,
    **kw: Any,
) -> Verdict:
    """Compare XIST with the highest Y-linked gene, within each sample.

    Margins are differences on a log2(x + 1) scale. Contradicting a label needs a larger one than
    confirming it, because some tumours, notably germ-cell tumours, express both. Samples between
    the two margins are reported as undetermined, not as mismatches.
    """
    name = "sex_chromosome_consistency"

    def skipped(message: str) -> Verdict:
        return Verdict(status=Status.SKIPPED, check_name=name, message=message)

    sex_map: dict[str, str] | None = data.get("sex")
    if not sex_map:
        return skipped("No sex metadata provided. Cannot check.")
    labels = [_SEX_LABELS.get(str(sex_map.get(s, "")).strip().upper()) for s in data["samples"]]
    if not any(labels):
        return skipped("No sample has a male or female label. Cannot check.")
    index = {g.upper(): i for i, g in enumerate(data["genes"])}
    y_columns = [index[g] for g in _Y_GENES if g in index]
    if "XIST" not in index or not y_columns:
        return skipped(f"Needs XIST and at least one of {', '.join(_Y_GENES)}. Cannot check.")
    unit = str(data.get("unit", "")).lower()
    if unit not in EXPRESSION_RANGES:
        return Verdict(
            status=Status.ERROR,
            check_name=name,
            message=f"Unknown unit '{unit}'. Supported: {sorted(EXPRESSION_RANGES)}",
        )

    values = np.clip(_get_matrix(data)[:, [index["XIST"], *y_columns]].astype(float), 0, None)
    if not unit.startswith("log"):
        values = np.log2(values + 1)
    y_max = np.where(np.isnan(values[:, 1:]), -np.inf, values[:, 1:]).max(axis=1)

    mismatches, undetermined, n_checked = [], [], 0
    for sample, label, xist, y in zip(data["samples"], labels, values[:, 0], y_max):
        if label is None:
            continue
        support = y - xist if label == "M" else xist - y
        if not np.isfinite(support) or -mismatch_margin < support < match_margin:
            undetermined.append(sample)
            continue
        n_checked += 1
        if support < 0:
            reason = (
                "XIST exceeds Y-linked genes in reported male" if label == "M"
                else "Y-linked genes exceed XIST in reported female"
            )
            mismatches.append((sample, reason))

    details = {"mismatches": mismatches, "undetermined": undetermined, "n_checked": n_checked}
    unclear = f" {len(undetermined)} sample(s) could not be determined." if undetermined else ""
    if mismatches:
        status = Status.FAIL
        message = f"{len(mismatches)} sex/expression mismatch(es): {mismatches[:5]}.{unclear}"
    elif n_checked == 0:
        status = Status.SKIPPED
        message = f"XIST and Y-linked expression are too similar to call any sample.{unclear}"
    else:
        status = Status.WARNING if undetermined else Status.PASS
        message = f"Sex labels match expression in all {n_checked} sample(s) that could be called.{unclear}"
    return Verdict(status=status, check_name=name, message=message, details=details)


@check(
    name="mitochondrial_fraction",
    failure_mode=(
        "High mitochondrial transcript fraction (>20% in single-cell, "
        ">5% in bulk) signals dead or dying cells or degraded RNA. "
        "AI pipelines that do not filter these cells produce biomarker "
        "signatures driven by cell death, not biology."
    ),
)
def mitochondrial_fraction(
    data: dict[str, Any],
    *,
    threshold: float = 0.20,
    sample_threshold: float = 0.5,
    **kw: Any,
) -> Verdict:
    genes = [g.upper() for g in data["genes"]]
    m = _get_matrix(data)
    mt_indices = [i for i, g in enumerate(genes) if g in MITOCHONDRIAL_GENES]
    if not mt_indices:
        return Verdict(
            status=Status.SKIPPED,
            check_name="mitochondrial_fraction",
            message="No mitochondrial genes found in gene list.",
        )
    sample_totals = np.nansum(m, axis=1)
    mt_totals = np.nansum(m[:, mt_indices], axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        mt_fracs = np.where(sample_totals > 0, mt_totals / sample_totals, 0.0)
    n_high = int(np.sum(mt_fracs > threshold))
    frac_high = n_high / len(mt_fracs) if len(mt_fracs) > 0 else 0.0
    if frac_high > sample_threshold:
        return Verdict(
            status=Status.FAIL,
            check_name="mitochondrial_fraction",
            message=(
                f"{frac_high:.0%} of samples have MT fraction > {threshold:.0%}. "
                f"This suggests widespread cell death or RNA degradation."
            ),
            details={
                "n_high": n_high,
                "total_samples": len(mt_fracs),
                "median_mt_frac": float(np.median(mt_fracs)),
            },
        )
    if n_high > 0:
        return Verdict(
            status=Status.WARNING,
            check_name="mitochondrial_fraction",
            message=f"{n_high} sample(s) have MT fraction > {threshold:.0%}.",
            details={
                "n_high": n_high,
                "total_samples": len(mt_fracs),
                "median_mt_frac": float(np.median(mt_fracs)),
            },
        )
    return Verdict(
        status=Status.PASS,
        check_name="mitochondrial_fraction",
        message=f"All samples below {threshold:.0%} mitochondrial fraction.",
        details={"median_mt_frac": float(np.median(mt_fracs))},
    )


@check(
    name="duplicate_samples",
    failure_mode=(
        "Technical replicates or copy-pasted rows treated as independent "
        "samples inflate statistical power and produce false discoveries. "
        "AI-generated datasets sometimes contain exact or near-exact "
        "duplicate rows."
    ),
)
def duplicate_samples(
    data: dict[str, Any], *, correlation_threshold: float = 0.999, **kw: Any,
) -> Verdict:
    m = _get_matrix(data)
    n_samples = m.shape[0]
    if n_samples < 2:
        return Verdict(
            status=Status.PASS,
            check_name="duplicate_samples",
            message="Only 1 sample. No duplicates possible.",
        )
    if n_samples > 500:
        return Verdict(
            status=Status.SKIPPED,
            check_name="duplicate_samples",
            message=f"Too many samples ({n_samples}) for pairwise check. Skipped.",
        )
    duplicates = []
    for i in range(n_samples):
        for j in range(i + 1, n_samples):
            finite_mask = np.isfinite(m[i]) & np.isfinite(m[j])
            if finite_mask.sum() < 10:
                continue
            r = np.corrcoef(m[i, finite_mask], m[j, finite_mask])[0, 1]
            if r > correlation_threshold:
                si = data["samples"][i] if "samples" in data else str(i)
                sj = data["samples"][j] if "samples" in data else str(j)
                duplicates.append((si, sj, float(r)))
    if duplicates:
        return Verdict(
            status=Status.FAIL,
            check_name="duplicate_samples",
            message=f"{len(duplicates)} near-duplicate sample pair(s) (r > {correlation_threshold}).",
            details={"pairs": duplicates[:10]},
        )
    return Verdict(
        status=Status.PASS,
        check_name="duplicate_samples",
        message="No near-duplicate samples found.",
    )


def _midranks(m: np.ndarray) -> np.ndarray:
    """Ranks within each column, ties averaged."""
    n = m.shape[0]
    order = np.argsort(m, axis=0, kind="stable")
    ordered = np.take_along_axis(m, order, axis=0)
    position = np.arange(n)[:, None]
    changes = ordered[1:] != ordered[:-1]
    edge = np.ones((1, m.shape[1]), dtype=bool)
    first = np.maximum.accumulate(np.where(np.vstack([edge, changes]), position, 0), axis=0)
    last = np.minimum.accumulate(np.where(np.vstack([changes, edge]), position, n)[::-1], axis=0)[::-1]
    ranks = np.empty(m.shape, dtype=np.float32)
    np.put_along_axis(ranks, order, ((first + last) / 2 + 1).astype(np.float32), axis=0)
    return ranks


@check(
    name="feature_sample_ratio",
    failure_mode=(
        "With thousands of features and few samples, some feature separates "
        "any two groups by chance. Reported alone, it looks like a biomarker."
    ),
)
def feature_sample_ratio(
    data: dict[str, Any],
    *,
    n_shuffles: int = 200,
    alpha: float = 0.05,
    seed: int = 0,
    **kw: Any,
) -> Verdict:
    """Compare single-feature separation of two groups with what shuffled labels achieve.

    Needs `groups`, one label per sample, None to leave a sample out. The ratio itself is not judged:
    it is high in every transcriptome study. `selected_features` names the features being claimed.
    `n_features_tested` is the number screened, if the matrix was filtered afterwards.
    """
    name = "feature_sample_ratio"
    m = _get_matrix(data)
    n_samples, n_features = m.shape
    details: dict[str, Any] = {"n_features": n_features, "n_samples": n_samples}

    def verdict(status: Status, message: str) -> Verdict:
        return Verdict(status=status, check_name=name, message=message, details=details)

    if n_samples == 0 or n_features == 0:
        return verdict(Status.FAIL, f"Empty matrix: {n_samples} samples, {n_features} features.")
    groups = data.get("groups")
    if groups is None:
        return verdict(
            Status.SKIPPED,
            f"{n_features} features, {n_samples} samples. The ratio alone does not show overfitting; "
            f"provide `groups` to compare with shuffled labels.",
        )
    if len(groups) != n_samples:
        return verdict(Status.ERROR, f"{len(groups)} group labels for {n_samples} samples.")
    levels = sorted({g for g in groups if g is not None}, key=str)
    if len(levels) != 2:
        return verdict(Status.SKIPPED, f"Needs exactly two groups, found {len(levels)}.")
    selected = data.get("selected_features") or []
    genes = [str(g) for g in data.get("genes", range(n_features))]
    missing = sorted({str(g) for g in selected} - set(genes))
    if missing:
        return verdict(Status.ERROR, f"Selected feature(s) not in the matrix: {missing[:5]}.")

    kept = np.array([g is not None for g in groups])
    m = m[kept].astype(float)
    in_first = np.array([g == levels[0] for g in groups])[kept]
    usable = np.isfinite(m).all(axis=0) & (m.max(axis=0) > m.min(axis=0))
    if not usable.any():
        return verdict(Status.SKIPPED, "No feature is complete and variable across the two groups.")
    n1, n = int(in_first.sum()), len(in_first)

    rng = np.random.default_rng(seed)
    labels = np.array([in_first, *(rng.permutation(in_first) for _ in range(n_shuffles))], dtype=np.float32)
    aucs = np.full(n_features, np.nan)
    best_shuffled = np.zeros(n_shuffles)
    columns = np.flatnonzero(usable)
    for start in range(0, len(columns), 5000):
        block = columns[start:start + 5000]
        auc = (labels @ _midranks(m[:, block]) - n1 * (n1 + 1) / 2) / (n1 * (n - n1))
        auc = np.maximum(auc, 1 - auc)
        aucs[block] = auc[0]
        best_shuffled = np.maximum(best_shuffled, auc[1:].max(axis=1))

    def p_value(auc: float) -> float:
        return float((1 + (best_shuffled >= auc - 1e-6).sum()) / (1 + n_shuffles))

    best = int(np.nanargmax(aucs))
    typical = float(np.median(best_shuffled))
    details.update(
        group_sizes={str(levels[0]): n1, str(levels[1]): n - n1},
        n_features_compared=len(columns),
        best_feature=genes[best],
        best_auc=float(aucs[best]),
        best_p=p_value(aucs[best]),
        shuffled_best_auc_median=typical,
    )
    context = f"With shuffled labels the best of {len(columns)} features typically reaches AUC {typical:.2f}."
    details["too_few_samples"] = p_value(1.0) > alpha
    if details["too_few_samples"]:
        context += " The groups are too small to tell: even perfect separation would not beat chance."
    tested = int(data.get("n_features_tested") or n_features)
    filtered = ""
    if tested > n_features:
        filtered = (
            f" {tested} features were screened but only {n_features} are here, so chance is understated. "
            f"Run this on the unfiltered matrix."
        )

    if selected:
        wanted = {str(g) for g in selected}
        found = {g: float(a) for g, a in zip(genes, aucs) if g in wanted and np.isfinite(a)}
        details["selected"] = {g: {"auc": a, "p": p_value(a)} for g, a in found.items()}
        beating = [g for g, a in found.items() if p_value(a) <= alpha]
        if not beating:
            top = max(found.values(), default=float("nan"))
            return verdict(
                Status.FAIL,
                f"None of {len(wanted)} selected feature(s) separates the groups better than chance "
                f"(best AUC {top:.2f}). {context} Confirm in independent samples.{filtered}",
            )
        return verdict(
            Status.WARNING if filtered else Status.PASS,
            f"{len(beating)} of {len(wanted)} selected feature(s) beat chance: {beating[:5]}. {context}{filtered}",
        )
    if details["best_p"] > alpha:
        return verdict(
            Status.WARNING,
            f"No single feature separates the groups better than chance "
            f"(best: {genes[best]}, AUC {aucs[best]:.2f}). {context}{filtered}",
        )
    return verdict(
        Status.WARNING if filtered else Status.PASS,
        f"Best feature {genes[best]} (AUC {aucs[best]:.2f}) beats chance. {context}{filtered}",
    )
