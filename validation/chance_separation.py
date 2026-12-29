"""Run feature_sample_ratio on real expression data, with real and with meaningless groups.

Real groups: male against female, where XIST is a known answer.
Meaningless groups: the same labels shuffled, then the best-looking gene claimed as a biomarker.
    python validation/chance_separation.py <openpbta dir> openpbta
    python validation/chance_separation.py <file.gct.gz> gtex <SubjectPhenotypes file>
"""

import csv
import gzip
import sys
from collections import Counter
from pathlib import Path

import numpy as np

from labcheck.checks.expression import feature_sample_ratio

SIZES = [3, 5, 10, 15, 20]
DRAWS = 20


def load_openpbta(folder):
    from openpbta import histologies, load

    expr = load(folder, "stranded")
    info = histologies(folder).loc[expr.index]
    sex = info["germline_sex_estimate"].map({"Male": "M", "Female": "F"})
    sex = np.array([s if s in ("M", "F") else None for s in sex], dtype=object)
    return expr.to_numpy(np.float32), list(expr.columns), sex, info["cancer_group"].to_numpy()


def load_gtex(path, phenotypes):
    with open(phenotypes, encoding="utf-8") as f:
        donors = {r["SUBJID"]: {"1": "M", "2": "F"}[r["SEX"]] for r in csv.DictReader(f, delimiter="\t")}
    with gzip.open(path, "rt", encoding="utf-8") as lines:
        next(lines), next(lines)
        header = next(lines).rstrip("\n").split("\t")
        first = header.index("Description") + 1
        genes, rows = [], []
        for line in lines:
            parts = line.rstrip("\n").split("\t")
            genes.append(parts[first - 1])
            rows.append(np.array(parts[first:], dtype=np.float32))
    sex = np.array([donors["-".join(s.split("-")[:2])] for s in header[first:]], dtype=object)
    return np.array(rows).T, genes, sex


def by_size(matrix, genes, sex):
    rng = np.random.default_rng(0)
    for size in SIZES:
        real, claimed, noise, false_claim, false_auc = Counter(), Counter(), Counter(), Counter(), []
        for draw in range(DRAWS):
            rows = np.concatenate([rng.choice(np.flatnonzero(sex == s), size, replace=False) for s in "MF"])
            data = {"matrix": matrix[rows], "genes": genes, "groups": list(sex[rows])}
            real[feature_sample_ratio(data, seed=draw).status.value] += 1
            claimed[feature_sample_ratio({**data, "selected_features": ["XIST"]}, seed=draw).status.value] += 1
            data["groups"] = list(rng.permutation(sex[rows]))
            v = feature_sample_ratio(data, seed=draw)
            noise[v.status.value] += 1
            false_auc.append(v.details["best_auc"])
            claim = {**data, "selected_features": [v.details["best_feature"]]}
            false_claim[feature_sample_ratio(claim, seed=draw).status.value] += 1
        print(f"{size} v {size}: real sex {dict(real)}, XIST claimed {dict(claimed)} | shuffled {dict(noise)}, "
              f"best shuffled gene claimed {dict(false_claim)}, its median AUC {np.median(false_auc):.2f}", flush=True)


def main(path, source, *rest):
    if source == "gtex":
        matrix, genes, sex = load_gtex(path, *rest)
    else:
        matrix, genes, sex, tumour = load_openpbta(path)
        for name, count in Counter(t for t in tumour if isinstance(t, str)).most_common():
            if count < 20:
                break
            rows = tumour == name
            v = feature_sample_ratio({"matrix": matrix[rows], "genes": genes, "groups": list(sex[rows])})
            print(f"{name}: {v.status.value} {v.details['group_sizes']} best {v.details['best_feature']} "
                  f"{v.details['best_auc']:.2f}, shuffled {v.details['shuffled_best_auc_median']:.2f}", flush=True)
    print(f"{matrix.shape[1]} genes, {Counter(sex)}")
    by_size(matrix, genes, sex)


if __name__ == "__main__":
    main(Path(sys.argv[1]), *sys.argv[2:])
