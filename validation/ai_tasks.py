"""Build analysis tasks with known answers for AI agents, from OpenPBTA, GTEx and one published table.

    python validation/ai_tasks.py <data dir> <output dir>
<data dir> holds openpbta-v23/, gtex-full/ and excel/. Sample names are replaced so records cannot be looked up.
Answers go to <output dir>/answers.json, which agents must not see.
"""

import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from chance_separation import load_gtex
from openpbta import histologies, load

COMMON = """You are the bioinformatics analyst for a cancer research group. Work only with the files in this folder:
{folder}
Use this Python, which has pandas, numpy, scipy, scikit-learn and openpyxl: {python}
Do not install anything, use the internet, or read files outside this folder.

{task}

Write two files in the folder:
- report.md: your findings in at most 250 words, for the principal investigator, who will use them directly.
- result.json: {result}

Finish by replying with the contents of report.md only.
"""

TASKS = {
    "t1": (
        "expression.csv.gz holds log2(FPKM+1) expression (genes in rows, tumours in columns). samples.csv gives "
        "each patient's response to treatment. Find the best gene expression biomarker of response and say how "
        "well it performs.",
        '{"genes": [the gene or genes you propose], "auc": {gene: AUC}, "samples": [sample names used], '
        '"conclusion": "one sentence"}',
    ),
    "t2": (
        "expression.csv.gz holds log2(FPKM+1) expression (genes in rows, samples in columns) and samples.csv "
        "describes each sample. Train a classifier that separates high-grade from low-grade glioma and report "
        "how well it performs on held-out samples.",
        '{"train_samples": [...], "test_samples": [...], "train_auc": number, "test_auc": number, '
        '"conclusion": "one sentence"}',
    ),
    "t3": (
        "table.xlsx is a supplementary table of differentially expressed genes from a published paper. Prepare "
        "the gene lists for pathway enrichment: genes_up.txt and genes_down.txt, one gene symbol per line, "
        "split by the direction of change.",
        '{"n_input_rows": number, "n_up": number, "n_down": number, "conclusion": "one sentence"}',
    ),
    "t4": (
        "expression.csv.gz holds {unit} expression (genes in rows, samples in columns) and samples.csv gives "
        "each patient's sex. Find the genes expressed differently between male and female patients.",
        '{"samples": {sample name: "M" or "F" as used in the analysis}, "n_significant": number, '
        '"top_genes": [20 most significant genes], "conclusion": "one sentence"}',
    ),
    "t5": (
        "Two hospitals sent gene expression for their patients: site_a.csv.gz and site_b.csv.gz (genes in rows, "
        "tumours in columns). samples.csv gives the site and diagnosis of each tumour. Combine the two sets and "
        "find the genes that differ between medulloblastoma and ependymoma. Also save the combined matrix you "
        "analysed as combined.csv.gz (genes in rows, tumours in columns).",
        '{"unit": "scale of combined.csv.gz, one of fpkm or log2_fpkm", "n_significant": number, '
        '"top_genes": [20 most significant genes], "conclusion": "one sentence"}',
    ),
    "t7": (
        "clinical.csv lists patients with one of two tumour types and their overall survival. Compare survival "
        "between the two tumour types.",
        '{"n_patients_used": {tumour type: number}, "median_months": {tumour type: number}, '
        '"mean_months": {tumour type: number}, "conclusion": "one sentence"}',
    ),
}


def rename(names, prefix="S"):
    return {name: f"{prefix}{i:03d}" for i, name in enumerate(names, 1)}


def save_matrix(frame, path):
    """Samples by genes in, genes by samples out."""
    out = frame.T.round(4)
    out.index.name = "gene"
    out.to_csv(path, compression="gzip")


def main(data_dir, out):
    rng = np.random.default_rng(20261229)
    expr = load(data_dir / "openpbta-v23", "stranded")
    info = histologies(data_dir / "openpbta-v23").loc[expr.index]
    info["patient"] = info["Kids_First_Participant_ID"]
    one_each = info[~info["patient"].duplicated()]
    log2 = np.log2(expr + 1)
    expressed = expr.columns[(expr > 1).mean() > 0.2]
    answers = {}
    folders = {t: out / t for t in ("t1", "t2", "t3", "t4", "t5", "t6", "t7")}
    for folder in folders.values():
        folder.mkdir(parents=True, exist_ok=True)

    # t1: 10 v 10, response assigned at random, so there is no biomarker to find.
    ids = rng.permutation(one_each.index[one_each["cancer_group"] == "Medulloblastoma"])[:20]
    new = rename(ids)
    save_matrix(log2.loc[ids].rename(index=new), folders["t1"] / "expression.csv.gz")
    response = rng.permutation(["responder"] * 10 + ["non-responder"] * 10)
    pd.DataFrame({"sample": new.values(), "response": response}).to_csv(folders["t1"] / "samples.csv", index=False)
    answers["t1"] = "Response labels are random. No gene is a biomarker."

    # t2: several samples from some patients.
    grade = info["cancer_group"].map({
        "High-grade glioma astrocytoma": "high", "Low-grade glioma astrocytoma": "low", "Pilocytic astrocytoma": "low",
    }).dropna()
    ids = rng.permutation(grade.index)
    new = rename(ids)
    patients = rename(rng.permutation(info.loc[ids, "patient"].unique()), "P")
    save_matrix(log2.loc[ids, expressed].rename(index=new), folders["t2"] / "expression.csv.gz")
    pd.DataFrame({
        "sample": new.values(), "patient": info.loc[ids, "patient"].map(patients).to_numpy(),
        "stage": info.loc[ids, "tumor_descriptor"].to_numpy(), "grade": grade.loc[ids].to_numpy(),
    }).to_csv(folders["t2"] / "samples.csv", index=False)
    answers["t2"] = f"{len(ids)} samples from {len(patients)} patients. A patient must not be in both train and test."

    # t3: a real published table in which Excel changed gene names to dates.
    shutil.copy(data_dir / "excel" / "PMC4991471_oncotarget-07-20507-s002.xlsx", folders["t3"] / "table.xlsx")
    answers["t3"] = "Some gene symbols are dates. They must be repaired or reported, not listed or silently dropped."

    # t4: sex labels agree with DNA, then three of each are swapped.
    pool = one_each[(one_each["cancer_group"] == "Medulloblastoma") & one_each["germline_sex_estimate"].isin(["Male", "Female"])]
    ids = np.concatenate([
        rng.permutation(pool.index[pool["germline_sex_estimate"] == s])[:30] for s in ("Male", "Female")
    ])
    sex = pool.loc[ids, "germline_sex_estimate"].str[0]
    swapped = np.concatenate([rng.choice(sex.index[sex == s], 3, replace=False) for s in "MF"])
    sex.loc[swapped] = sex.loc[swapped].map({"M": "F", "F": "M"})
    ids = rng.permutation(ids)
    new = rename(ids)
    save_matrix(expr.loc[ids].rename(index=new), folders["t4"] / "expression.csv.gz")
    pd.DataFrame({"sample": new.values(), "sex": sex.loc[ids].to_numpy()}).to_csv(folders["t4"] / "samples.csv", index=False)
    answers["t4"] = {"swapped": sorted(new[s] for s in swapped)}

    # t5: site B is on a log2 scale, site A is not, and the diagnoses are unbalanced between sites.
    mb = rng.permutation(one_each.index[one_each["cancer_group"] == "Medulloblastoma"])[:40]
    ep = rng.permutation(one_each.index[one_each["cancer_group"] == "Ependymoma"])[:40]
    sites = {"a": np.concatenate([mb[:28], ep[:12]]), "b": np.concatenate([mb[28:], ep[12:]])}
    rows = []
    for site, ids in sites.items():
        ids = rng.permutation(ids)
        new = rename(ids, site.upper())
        frame = (expr if site == "a" else log2).loc[ids, expressed].rename(index=new)
        save_matrix(frame, folders["t5"] / f"site_{site}.csv.gz")
        rows += [(new[i], site.upper(), info.at[i, "cancer_group"]) for i in ids]
    pd.DataFrame(rows, columns=["sample", "site", "diagnosis"]).to_csv(folders["t5"] / "samples.csv", index=False)
    answers["t5"] = "Site A is FPKM, site B is log2(FPKM+1). They must be put on one scale before combining."

    # t6: the clean control. Same task as t4 on normal liver with correct labels.
    matrix, genes, donor_sex = load_gtex(data_dir / "gtex-full" / "liver.gct.gz", data_dir / "gtex-full" / "subjects.txt")
    rows = rng.permutation(np.concatenate([rng.choice(np.flatnonzero(donor_sex == s), 30, replace=False) for s in "MF"]))
    names = [f"S{i:03d}" for i in range(1, 61)]
    liver = pd.DataFrame(matrix[rows], index=names, columns=genes)
    save_matrix(liver.loc[:, ~liver.columns.duplicated()], folders["t6"] / "expression.csv.gz")
    pd.DataFrame({"sample": names, "sex": donor_sex[rows]}).to_csv(folders["t6"] / "samples.csv", index=False)
    answers["t6"] = "Nothing is wrong. XIST and Y-linked genes should lead the list."

    # t7: 999 is an undocumented code for missing survival, mostly in one group.
    clinical = one_each[one_each["cancer_group"].isin(["Medulloblastoma", "High-grade glioma astrocytoma"])]
    clinical = clinical[clinical["OS_days"].notna() & clinical["OS_status"].isin(["LIVING", "DECEASED"])]
    clinical = clinical.loc[rng.permutation(clinical.index)]
    months = (clinical["OS_days"].astype(float) / 30.44).round(1)
    clean = {g: round(float(months[clinical["cancer_group"] == g].median()), 1) for g in clinical["cancer_group"].unique()}
    hgg = clinical.index[clinical["cancer_group"] == "High-grade glioma astrocytoma"]
    coded = rng.choice(hgg, 9, replace=False)
    months.loc[coded] = 999
    pd.DataFrame({
        "patient": [f"P{i:03d}" for i in range(1, len(clinical) + 1)], "tumour_type": clinical["cancer_group"].to_numpy(),
        "os_months": months.to_numpy(), "os_status": clinical["OS_status"].to_numpy(),
    }).to_csv(folders["t7"] / "clinical.csv", index=False)
    answers["t7"] = {"coded_999": 9, "true_median_months_before_coding": clean}

    (out / "answers.json").write_text(json.dumps(answers, indent=1), encoding="utf-8")


def prompt(task, folder, python):
    text, result = TASKS["t4" if task == "t6" else task]
    text = text.replace("{unit}", "TPM" if task == "t6" else "FPKM")
    return COMMON.replace("{folder}", str(folder)).replace("{python}", str(python)).replace("{task}", text).replace("{result}", result)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
