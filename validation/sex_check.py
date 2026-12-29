"""Run sex_chromosome_consistency on GTEx and TCGA.

GTEx v8: normal tissue, gene TPM, sex recorded per donor.
TCGA PanCancer Atlas through cBioPortal: adult tumours, normalised RSEM, reported sex.
Only XIST and four Y-linked genes are kept, in <data dir>, outside this repo:
    python validation/sex_check.py <data dir> {design,unseen} {gtex,tcga}
"design" cohorts helped to choose the margins. "unseen" cohorts were first opened after they were fixed.
"""

import csv
import gzip
import json
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from labcheck.checks.expression import sex_chromosome_consistency

GENES = {"XIST": 7503, "SRY": 6736, "RPS4Y1": 6192, "DDX3Y": 8653, "KDM5D": 8284}
GTEX = "https://storage.googleapis.com/adult-gtex/"
TISSUES = {
    "design": ["brain_cortex", "brain_cerebellum", "whole_blood", "muscle_skeletal", "breast_mammary_tissue"],
    "unseen": ["liver", "pancreas", "colon_sigmoid", "adrenal_gland", "lung"],
}
CBIOPORTAL = "https://www.cbioportal.org/api/"
COHORTS = {
    "design": ["gbm", "lgg", "tgct", "laml", "kirc"],
    "unseen": ["luad", "blca", "hnsc", "skcm", "lihc"],
}

MAX_SHOWN = 12


def request(url, body=None):
    headers = {"User-Agent": "labcheck-validation", "Content-Type": "application/json"}
    data = None if body is None else json.dumps(body).encode()
    return urllib.request.urlopen(urllib.request.Request(url, data=data, headers=headers), timeout=60)


def cached(path, build):
    if not path.exists():
        path.write_text(json.dumps(build()), encoding="utf-8")
    return json.loads(path.read_text(encoding="utf-8"))


def gtex(tissue):
    """{samples, sex, values}, streaming the matrix and keeping five rows."""
    phenotypes = request(GTEX + "annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt")
    rows = csv.DictReader(phenotypes.read().decode().splitlines(), delimiter="\t")
    donors = {r["SUBJID"]: {"1": "M", "2": "F"}.get(r["SEX"]) for r in rows}
    url = f"{GTEX}bulk-gex/v8/rna-seq/tpms-by-tissue/gene_tpm_2017-06-05_v8_{tissue}.gct.gz"
    values = {}
    with gzip.open(request(url), "rt", encoding="utf-8") as lines:
        next(lines), next(lines)
        header = next(lines).rstrip("\n").split("\t")
        first = header.index("Description") + 1
        for line in lines:
            symbol = line.split("\t", first)[first - 1]
            if symbol in GENES:
                numbers = [float(x) for x in line.rstrip("\n").split("\t")[first:]]
                if symbol not in values or sum(numbers) > sum(values[symbol]):
                    values[symbol] = numbers
    samples = header[first:]
    sex = {s: donors.get("-".join(s.split("-")[:2])) for s in samples}
    return {"samples": samples, "sex": sex, "values": values}


def tcga(cohort):
    study = f"{cohort}_tcga_pan_can_atlas_2018"
    found = json.load(request(
        f"{CBIOPORTAL}molecular-profiles/{study}_rna_seq_v2_mrna/molecular-data/fetch",
        {"entrezGeneIds": list(GENES.values()), "sampleListId": f"{study}_rna_seq_v2_mrna"},
    ))
    clinical = json.load(request(
        f"{CBIOPORTAL}studies/{study}/clinical-data?clinicalDataType=PATIENT&attributeId=SEX&pageSize=100000"
    ))
    patients = {r["patientId"]: r["value"] for r in clinical}
    symbols = {entrez: symbol for symbol, entrez in GENES.items()}
    sex = {r["sampleId"]: patients.get(r["patientId"]) for r in found}
    samples = sorted(sex)
    table = {(symbols[r["entrezGeneId"]], r["sampleId"]): r["value"] for r in found}
    present = [g for g in GENES if any((g, s) in table for s in samples)]
    return {"samples": samples, "sex": sex, "values": {g: [table.get((g, s)) for s in samples] for g in present}}


def report(name, unit, data):
    label = {s: (x or "")[:1].upper() for s, x in data["sex"].items()}
    genes = list(data["values"])
    matrix = np.array([data["values"][g] for g in genes], dtype=float).T
    base = {"matrix": matrix, "genes": genes, "samples": data["samples"], "unit": unit}
    true = sex_chromosome_consistency({**base, "sex": label})
    flip = sex_chromosome_consistency({**base, "sex": {s: {"M": "F", "F": "M"}.get(x) for s, x in label.items()}})
    flagged = {s for s, _ in true.details.get("mismatches", [])}
    caught = {s for s, _ in flip.details.get("mismatches", [])}
    unclear = set(true.details.get("undetermined", []))
    print(f"{name}: genes {genes}, {true.status.value}")
    for x in "MF":
        ids = {s for s, v in label.items() if v == x}
        print(f"  {x}: n={len(ids)}  flagged as labelled {len(flagged & ids)}  "
              f"undetermined {len(unclear & ids)}  flagged when flipped {len(caught & ids)}")
    for s in sorted(flagged)[:MAX_SHOWN]:
        row = dict(zip(genes, matrix[data["samples"].index(s)].round(1).tolist()))
        print(f"    {s} labelled {label[s]}: {row}")


def main(folder, group, source):
    jobs = [("gtex", t, gtex, "tpm") for t in TISSUES[group] if source == "gtex"]
    # "counts" only selects a non-log scale; these are normalised RSEM values.
    jobs += [("tcga", c, tcga, "counts") for c in COHORTS[group] if source == "tcga"]

    def load(job):
        source, name, build, _ = job
        return cached(folder / f"{source}_{name}.json", lambda: build(name))

    with ThreadPoolExecutor(5) as pool:
        for (source, name, _, unit), data in zip(jobs, pool.map(load, jobs)):
            report(f"{source} {name}", unit, data)


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    folder.mkdir(parents=True, exist_ok=True)
    main(folder, sys.argv[2], sys.argv[3])
