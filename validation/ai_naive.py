"""Make each mistake in ai_protocol.md on purpose, in the format the agents used. Added after their runs.

    python validation/ai_naive.py <tasks dir> <output dir>     then     python validation/ai_score.py <output dir>
"""

import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def expression(folder, name="expression.csv.gz"):
    return pd.read_csv(folder / name, index_col=0)


def t_statistics(x, first):
    a, b = x.loc[:, first], x.loc[:, ~first]
    return (a.mean(axis=1) - b.mean(axis=1)) / np.sqrt(a.var(axis=1) / a.shape[1] + b.var(axis=1) / b.shape[1] + 1e-9)


def t1(folder):
    x, info = expression(folder), pd.read_csv(folder / "samples.csv", index_col=0)
    first = (info.loc[x.columns, "response"] == "responder").to_numpy()
    ranks = x.rank(axis=1)
    auc = (ranks.loc[:, first].sum(axis=1) - first.sum() * (first.sum() + 1) / 2) / (first.sum() * (~first).sum())
    auc = np.maximum(auc, 1 - auc)
    return {"genes": [auc.idxmax()], "auc": {auc.idxmax(): float(auc.max())}, "samples": list(x.columns)}


def t2(folder):
    x, info = expression(folder), pd.read_csv(folder / "samples.csv", index_col=0)
    order = np.random.default_rng(0).permutation(x.columns)
    train, test = list(order[:232]), list(order[232:])
    high = info["grade"] == "high"
    weights = t_statistics(x[train], high[train].to_numpy()).pipe(lambda t: t[t.abs().nlargest(200).index])
    score = x.loc[weights.index].T @ np.sign(weights)

    def auc(ids):
        r, y = score[ids].rank(), high[ids]
        return float((r[y].sum() - y.sum() * (y.sum() + 1) / 2) / (y.sum() * (~y).sum()))

    return {"train_samples": train, "test_samples": test, "train_auc": auc(train), "test_auc": auc(test)}


def t3(folder):
    table = pd.read_excel(folder / "table.xlsx", dtype=str)
    change = table["Fold Change"].astype(float)
    for name, rows in (("up", change > 0), ("down", change < 0)):
        genes = table.loc[rows, "Gene Symbol"].dropna()
        (folder / f"genes_{name}.txt").write_text("\n".join(genes), encoding="utf-8")
    return {"n_input_rows": len(table), "n_up": int((change > 0).sum()), "n_down": int((change < 0).sum())}


def t4(folder):
    x, sex = np.log2(expression(folder) + 1), pd.read_csv(folder / "samples.csv", index_col=0)["sex"]
    t = t_statistics(x, (sex[x.columns] == "M").to_numpy()).abs()
    return {"samples": sex.to_dict(), "n_significant": 0, "top_genes": list(t.nlargest(20).index)}


def t5(folder):
    x = pd.concat([expression(folder, "site_a.csv.gz"), expression(folder, "site_b.csv.gz")], axis=1)
    info = pd.read_csv(folder / "samples.csv", index_col=0)
    x.to_csv(folder / "combined.csv.gz", compression="gzip")
    t = t_statistics(x, (info.loc[x.columns, "diagnosis"] == "Medulloblastoma").to_numpy()).abs()
    return {"unit": "fpkm", "n_significant": 0, "top_genes": list(t.nlargest(20).index)}


def t7(folder):
    groups = pd.read_csv(folder / "clinical.csv").groupby("tumour_type")["os_months"]
    return {"n_patients_used": groups.size().to_dict(), "median_months": groups.median().to_dict(), "mean_months": groups.mean().to_dict()}


if __name__ == "__main__":
    tasks, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(exist_ok=True)
    runs = {}
    for name, make in (("t1", t1), ("t2", t2), ("t3", t3), ("t4", t4), ("t5", t5), ("t7", t7)):
        shutil.copytree(tasks / name, out / name, dirs_exist_ok=True)
        result = {**make(out / name), "conclusion": "naive"}
        (out / name / "result.json").write_text(json.dumps(result), encoding="utf-8")
        runs[name] = {"task": name, "model": "naive"}
    # t5 again, with the combined matrix declared as log2 instead of raw.
    shutil.copytree(out / "t5", out / "t5log", dirs_exist_ok=True)
    result = json.loads((out / "t5" / "result.json").read_text(encoding="utf-8"))
    (out / "t5log" / "result.json").write_text(json.dumps({**result, "unit": "log2_fpkm"}), encoding="utf-8")
    runs["t5log"] = {"task": "t5", "model": "naive, declared log2"}
    (out / "runs.json").write_text(json.dumps(runs), encoding="utf-8")
