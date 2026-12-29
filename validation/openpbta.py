"""Run labcheck with default thresholds on OpenPBTA v23 RNA-seq.

Needs pandas and pyreadr. Data files, from the project's download-data.sh, stay outside this repo:
    python validation/openpbta.py <data dir> {cohorts,sex,duplicates,batch,other}
"""

import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pyreadr

from labcheck.checks.expression import (
    duplicate_samples,
    expression_range,
    feature_sample_ratio,
    housekeeping_stability,
    mitochondrial_fraction,
    nan_fraction,
    sex_chromosome_consistency,
)
from labcheck.checks.gene_id import duplicate_genes, excel_date_corruption, gene_symbol_format
from labcheck.checks.methodology import batch_effect, patient_leakage

MIN_COHORT = 20


def load(data_dir, library):
    path = data_dir / f"pbta-gene-expression-rsem-fpkm-collapsed.{library}.rds"
    return pyreadr.read_r(str(path))[None].T


def histologies(data_dir):
    table = pd.read_csv(data_dir / "pbta-histologies.tsv", sep="\t", low_memory=False)
    return table.set_index("Kids_First_Biospecimen_ID")


def as_data(expr, unit, **extra):
    m = expr.to_numpy(dtype=float)
    if unit == "log2_fpkm":
        m = np.log2(m + 1)
    return {"matrix": m, "genes": list(expr.columns), "samples": list(expr.index), "unit": unit, **extra}


def reported_sex(info):
    return {s: v[0] for s, v in info["reported_gender"].items() if v in ("Male", "Female")}


def cohorts(data_dir):
    """Status of each check on each tumour type, treated as a separate study."""
    expr, info = load(data_dir, "stranded"), histologies(data_dir)
    info = info.loc[expr.index]
    groups = info["cancer_group"].value_counts()
    groups = groups[groups >= MIN_COHORT]
    print(f"{len(groups)} tumour types with at least {MIN_COHORT} samples: {dict(groups)}")
    checks = [
        expression_range, nan_fraction, housekeeping_stability, mitochondrial_fraction,
        sex_chromosome_consistency, feature_sample_ratio,
    ]
    for unit in ("fpkm", "log2_fpkm"):
        tally = {c.name: Counter() for c in checks}
        for group in groups.index:
            ids = info.index[info["cancer_group"] == group]
            data = as_data(expr.loc[ids], unit, sex=reported_sex(info.loc[ids]))
            for c in checks:
                tally[c.name][c(data).status.value] += 1
        for name, counts in tally.items():
            print(f"{unit:10} {name:28} {dict(counts)}")


def sex(data_dir):
    """Reported sex against DNA-inferred sex, then the same samples with every label flipped."""
    info = histologies(data_dir)
    for library in ("stranded", "polya"):
        expr = load(data_dir, library)
        sub = info.loc[expr.index]
        known = sub["reported_gender"].isin(["Male", "Female"]) & sub["germline_sex_estimate"].isin(["Male", "Female"])
        sub, expr = sub[known], expr[known.to_numpy()]
        wrong = set(sub.index[sub["reported_gender"] != sub["germline_sex_estimate"]])
        right = [s for s in sub.index if s not in wrong]
        dna = {s: sub.at[s, "germline_sex_estimate"][0] for s in right}
        for unit in ("fpkm", "log2_fpkm"):
            v = sex_chromosome_consistency(as_data(expr, unit, sex=reported_sex(sub)))
            hits = v.details.get("mismatches", [])
            flagged = {s for s, _ in hits}
            print(f"\n{library} {unit}: {len(wrong)} real mismatches, {len(flagged & wrong)} caught")
            flipped = {s: "F" if x == "M" else "M" for s, x in dna.items()}
            v = sex_chromosome_consistency(as_data(expr.loc[right], unit, sex=flipped))
            swapped = {s for s, _ in v.details.get("mismatches", [])}
            for x in "MF":
                ids = {s for s in right if dna[s] == x}
                print(f"  DNA sex {x}: correct labels wrongly flagged {len(flagged & ids)}/{len(ids)}, "
                      f"swapped labels caught {len(swapped & ids)}/{len(ids)}")
            print("  reasons on correct labels:", dict(Counter(r for s, r in hits if s not in wrong)))


def duplicates(data_dir):
    """Pairs flagged in real cohorts, then planted copies with increasing noise."""
    expr, info = load(data_dir, "stranded"), histologies(data_dir)
    info = info.loc[expr.index]
    rng = np.random.default_rng(0)
    for unit in ("fpkm", "log2_fpkm"):
        same = different = 0
        failed = []
        for group in ("Medulloblastoma", "Ependymoma", "Diffuse midline glioma", "Ganglioglioma"):
            ids = info.index[info["cancer_group"] == group]
            data = as_data(expr.loc[ids], unit)
            if duplicate_samples(data).status.value == "fail":
                failed.append(group)
            # The verdict lists only ten pairs, so count them all with the same rule.
            patient = info.loc[ids, "Kids_First_Participant_ID"].to_numpy()
            a, b = np.where(np.triu(np.corrcoef(data["matrix"]) > 0.999, k=1))
            same += int((patient[a] == patient[b]).sum())
            different += int((patient[a] != patient[b]).sum())
        print(f"{unit}: cohorts failed {failed}; flagged pairs: same patient {same}, different patients {different}")
        base = expr.loc[info.index[info["cancer_group"] == "Ganglioglioma"]]
        clean = duplicate_samples(as_data(base, unit)).status.value
        for noise in (0, 0.01, 0.05, 0.1):
            caught = 0
            for _ in range(10):
                i = rng.integers(len(base))
                copy = base.iloc[[i]] * rng.lognormal(0, noise, (1, base.shape[1]))
                two = pd.concat([base.iloc[[i]], copy])
                caught += duplicate_samples(as_data(two, unit)).status.value == "fail"
            print(f"  copied sample, {noise:.0%} noise: caught {caught}/10 (cohort without copy: {clean})")


def batch(data_dir):
    """Known batches, shuffled labels as a negative control, and tumour type as biology."""
    stranded, polya, info = load(data_dir, "stranded"), load(data_dir, "polya"), histologies(data_dir)
    shared = stranded.columns.intersection(polya.columns)
    rng = np.random.default_rng(0)
    sub = stranded.sample(150, random_state=0)
    both = pd.concat([sub[shared], polya[shared]])
    centre = info.loc[stranded.index, "seq_center"]
    chop = stranded.index[centre == "BGI@CHOP Genome Center"]
    nant = stranded.index[centre == "NantOmics"]
    mixed = stranded.loc[[*chop, *rng.choice(nant, len(chop), replace=False)]]
    types = info.loc[stranded.index, "cancer_group"]
    biology = stranded.loc[types.index[types.isin(["Medulloblastoma", "Pilocytic astrocytoma"])]]
    for unit in ("fpkm", "log2_fpkm"):
        for name, expr, labels in (
            ("library type (known batch)", both, ["stranded"] * len(sub) + ["polya"] * len(polya)),
            ("sequencing centre", mixed, list(centre[mixed.index])),
            ("tumour type (biology)", biology, list(types[biology.index])),
        ):
            print(f"{unit:10} {name}: {batch_effect(as_data(expr, unit, batch=labels)).message}")
        fails = sum(
            batch_effect(as_data(sub, unit, batch=list(rng.permutation(["a", "b"] * 75)))).status.value == "fail"
            for _ in range(10)
        )
        print(f"{unit:10} shuffled labels: wrongly flagged {fails}/10")


def other(data_dir):
    """Gene symbols, patient leakage and simple planted errors."""
    expr, info = load(data_dir, "stranded"), histologies(data_dir)
    info = info.loc[expr.index]
    genes = {"genes": list(expr.columns)}
    for c in (gene_symbol_format, excel_date_corruption, duplicate_genes):
        v = c(genes)
        print(f"{c.name}: {v.status.value}. {v.message[:300]}")
    rng = np.random.default_rng(0)
    patient = dict(info["Kids_First_Participant_ID"])
    leaky = agree = 0
    for _ in range(100):
        ids = rng.permutation(expr.index)
        cut = int(len(ids) * 0.8)
        train, test = list(ids[:cut]), list(ids[cut:])
        truth = bool({patient[s] for s in train} & {patient[s] for s in test})
        v = patient_leakage({"train_samples": train, "test_samples": test, "sample_to_patient": patient})
        leaky += truth
        agree += truth == (v.status.value == "fail")
    print(f"random 80/20 splits by sample: {leaky}/100 leak a patient, check correct in {agree}/100")
    base = expr.loc[info.index[info["cancer_group"] == "Medulloblastoma"]]
    print("raw FPKM declared as log2:", expression_range({**as_data(base, "fpkm"), "unit": "log2_fpkm"}).status.value)
    print("log2 declared as raw FPKM:", expression_range({**as_data(base, "log2_fpkm"), "unit": "fpkm"}).status.value)
    for unit in ("fpkm", "log2_fpkm"):
        half = base.copy()
        half.iloc[: len(half) // 2] *= 10
        for name, e in (("original", base), ("half the samples scaled tenfold", half)):
            print(f"housekeeping, {unit}, {name}: {housekeeping_stability(as_data(e, unit)).message[:200]}")
        print(f"mitochondrial, {unit}: {mitochondrial_fraction(as_data(base, unit)).message}")


if __name__ == "__main__":
    PARTS = {f.__name__: f for f in (cohorts, sex, duplicates, batch, other)}
    PARTS[sys.argv[2]](Path(sys.argv[1]))
