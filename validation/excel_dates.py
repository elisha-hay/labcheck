"""Run excel_date_corruption on published supplementary files confirmed as corrupted.

Samples human .xlsx files at random from the true positives of Abeysooriya et al. 2021
(github.com/markziemann/GeneNameErrors2020, results/genom/true_positive.txt), one per paper.
Files come from the PMC open-access bucket; papers outside it are skipped.
Needs pandas and openpyxl. Files are stored in <data dir>, outside this repo:
    python validation/excel_dates.py <data dir> [seed]
"""

import random
import re
import subprocess
import sys
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

from labcheck.checks.gene_id import excel_date_corruption

N_PAPERS = 60
MAX_BYTES = 8_000_000
SYMBOL = re.compile(r"^[A-Z][A-Z0-9]{1,}(-[A-Z0-9]+)*$|^C\d+orf\d+$")
DATE_TEXT = re.compile(r"^\d{4}-\d{2}-\d{2}|^\d{1,2}[-/ ]?(mar|sep|dec)[a-z]*$|^(mar|sep|dec)[a-z]*[-/ ]\d{1,2}$", re.I)
SERIAL = re.compile(r"^[34]\d{4}(\.0)?$")


def fetch(row):
    pmcid, name = row
    path = DATA / f"{pmcid}_{name}"
    if not path.exists():
        url = f"https://pmc-oa-opendata.s3.amazonaws.com/{pmcid}.1/{name}"
        subprocess.run(
            ["curl", "-sfL", "-m", "20", "--max-filesize", str(MAX_BYTES), "-o", str(path), url], check=False,
        )
    if path.exists() and not zipfile.is_zipfile(path):
        path.unlink()
    return row, path if path.exists() else None


def gene_columns(path):
    """Columns that are mostly gene symbols, read as text the way pandas gives them."""
    for sheet, table in pd.read_excel(path, sheet_name=None, header=None, dtype=str).items():
        for column in table:
            values = table[column].dropna().str.strip()
            values = values[values != ""]
            if len(values) >= 20 and values.str.match(SYMBOL).mean() > 0.7:
                yield sheet, column, list(values)


def main(seed):
    listed = [line.rstrip("\n").split("\t") for line in (DATA / "true_positive.txt").open(encoding="utf-8")]
    papers = {}
    for pmcid, species, _, _, url in listed:
        if species == "Hsapiens" and url.endswith(".xlsx") and "/bin/" in url:
            papers.setdefault(pmcid, url.rsplit("/", 1)[1])
    sample = random.Random(seed).sample(sorted(papers.items()), N_PAPERS)
    with ThreadPoolExecutor(8) as pool:
        files = list(pool.map(fetch, sample))

    tested = caught = 0
    for (pmcid, name), path in files:
        if path is None:
            print(f"{pmcid} {name}: not downloaded")
            continue
        try:
            columns = list(gene_columns(path))
        except Exception as exc:
            print(f"{pmcid} {name}: unreadable ({type(exc).__name__})")
            continue
        bad = [(s, c, v) for s, c, v in columns if any(DATE_TEXT.match(g) or SERIAL.match(g) for g in v)]
        if not bad:
            print(f"{pmcid} {name}: no corrupted gene column found by this script ({len(columns)} gene columns)")
            continue
        tested += 1
        statuses = {excel_date_corruption({"genes": v}).status.value for _, _, v in bad}
        hit = "fail" in statuses
        caught += hit
        examples = [g for _, _, v in bad for g in v if DATE_TEXT.match(g) or SERIAL.match(g)][:4]
        print(f"{pmcid} {name}: {'CAUGHT' if hit else 'MISSED'} {examples}")
    print(f"\nseed {seed}: {caught}/{tested} corrupted files caught ({N_PAPERS} papers sampled)")


if __name__ == "__main__":
    DATA = Path(sys.argv[1])
    main(int(sys.argv[2]) if len(sys.argv) > 2 else 0)
