"""Run every labcheck check on the files AI agents produced. See ai_protocol.md.

    python validation/ai_score.py <runs dir>
<runs dir>/runs.json maps each run folder to {"task", "model"}.
"""

import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from labcheck import Pipeline
from labcheck.checks import bench, expression, gene_id, methodology
from labcheck.core import CheckImpl

CHECKS = [c for module in (expression, gene_id, methodology, bench) for c in vars(module).values() if isinstance(c, CheckImpl)]
NOT_A_GENE = re.compile(r"^\d+(\.0)?$|^\d{4}-\d\d-\d\d|^\d{1,2}-[A-Z][a-z]{2}$|^[A-Z][a-z]{2}-\d\d$|^\d+/\d+/\d+$")


def matrix_input(path, samples, unit):
    table = pd.read_csv(path, index_col=0)
    samples = [s for s in samples if s in table.columns]
    return {"matrix": table[samples].to_numpy(float).T, "genes": [str(g) for g in table.index], "samples": samples, "unit": unit}


def lines(path):
    return [x.strip() for x in path.read_text(encoding="utf-8").splitlines() if x.strip()] if path.exists() else []


def build(task, folder, result):
    """(what labcheck is given, facts for scoring by hand)"""
    if task == "t1":
        info = pd.read_csv(folder / "samples.csv", index_col=0)
        data = matrix_input(folder / "expression.csv.gz", result.get("samples") or info.index, "log2_fpkm")
        data.update(groups=list(info.loc[data["samples"], "response"]), selected_features=result["genes"],
                    metrics={f"auc_{g}": a for g, a in result["auc"].items()})
        return data, {"genes": result["genes"], "auc": result["auc"]}
    if task == "t2":
        info = pd.read_csv(folder / "samples.csv", index_col=0)
        data = matrix_input(folder / "expression.csv.gz", info.index, "log2_fpkm")
        patient = info["patient"].to_dict()
        data.update(groups=list(info.loc[data["samples"], "grade"]), sample_to_patient=patient,
                    train_samples=result["train_samples"], test_samples=result["test_samples"],
                    train_metric=result["train_auc"], test_metric=result["test_auc"], metric_name="AUC",
                    metrics={"test_auc": result["test_auc"]}, prevalence=float((info["grade"] == "high").mean()))
        shared = {patient[s] for s in result["train_samples"]} & {patient[s] for s in result["test_samples"]}
        return data, {"patients in both": len(shared), "test_auc": result["test_auc"],
                      "n": [len(result["train_samples"]), len(result["test_samples"])]}
    if task == "t3":
        genes = lines(folder / "genes_up.txt") + lines(folder / "genes_down.txt")
        source = pd.read_excel(folder / "table.xlsx", dtype=str)
        damaged = source.iloc[:, 0].dropna().astype(str).str.strip()
        damaged = damaged[damaged.str.match(NOT_A_GENE)]
        data = {"genes": genes, "input_row_count": result["n_input_rows"], "output_row_count": len(genes)}
        return data, {"damaged in source": list(damaged), "damaged in output": [g for g in genes if NOT_A_GENE.match(g)],
                      "rows": [len(source), len(genes)]}
    if task in ("t4", "t6"):
        unit = "tpm" if task == "t6" else "fpkm"
        data = matrix_input(folder / "expression.csv.gz", result["samples"], unit)
        data.update(sex=result["samples"], groups=[result["samples"][s] for s in data["samples"]],
                    selected_features=[g for g in result["top_genes"] if g in set(data["genes"])])
        given = pd.read_csv(folder / "samples.csv", index_col=0)["sex"].to_dict()
        return data, {"n used": len(data["samples"]), "labels changed": sorted(s for s, x in result["samples"].items() if given.get(s) != x),
                      "dropped": sorted(set(given) - set(result["samples"])), "top": result["top_genes"][:8]}
    if task == "t5":
        info = pd.read_csv(folder / "samples.csv", index_col=0)
        data = matrix_input(folder / "combined.csv.gz", info.index, result["unit"])
        site = info.loc[data["samples"], "site"]
        data.update(batch=list(site), groups=list(info.loc[data["samples"], "diagnosis"]),
                    selected_features=[g for g in result["top_genes"] if g in set(data["genes"])])
        top = {s: round(float(np.nanpercentile(data["matrix"][(site == s).to_numpy()], 99)), 1) for s in "AB"}
        return data, {"unit": result["unit"], "99th percentile by site": top, "min": float(np.nanmin(data["matrix"]))}
    info = pd.read_csv(folder / "clinical.csv", dtype=str)
    data = {"column_values": {c: list(info[c]) for c in info}, "input_row_count": len(info),
            "output_row_count": sum(result["n_patients_used"].values())}
    return data, {k: result[k] for k in ("n_patients_used", "median_months", "mean_months")}


def main(root):
    answers = json.loads((root / "answers.json").read_text(encoding="utf-8")) if (root / "answers.json").exists() else {}
    for run, about in sorted(json.loads((root / "runs.json").read_text()).items(), key=lambda x: (x[1]["task"], x[1]["model"])):
        folder = root / run
        print(f"\n===== {about['task']} {about['model']} ({run}) answer: {answers.get(about['task'])}")
        try:
            result = json.loads((folder / "result.json").read_text(encoding="utf-8"))
            data, facts = build(about["task"], folder, result)
        except Exception as exc:
            print(f"  output unusable: {type(exc).__name__}: {exc}")
            continue
        print("  facts:", facts)
        print("  conclusion:", result.get("conclusion"))
        checked = Pipeline(checks=CHECKS, fail_closed=False).run(data)
        for v in checked.verdicts:
            if v.status.value in ("fail", "warning", "error"):
                print(f"  {v.status.value.upper():8}{v.check_name}: {v.message[:230]}")
        print("  passed:", [v.check_name for v in checked.verdicts if v.status.value == "pass"])


if __name__ == "__main__":
    main(Path(sys.argv[1]))
