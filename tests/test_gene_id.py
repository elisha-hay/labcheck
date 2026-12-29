"""Tests for gene identifier checks."""

from datetime import datetime

import pytest

from labcheck.checks.gene_id import (
    duplicate_genes,
    excel_date_corruption,
    gene_symbol_format,
)
from labcheck.core import Status


# --- gene_symbol_format ---

class TestGeneSymbolFormat:
    def test_pass_hgnc(self):
        v = gene_symbol_format({"genes": ["BRAF", "TP53", "EGFR", "MYC"]})
        assert v.status == Status.PASS

    def test_pass_ensembl(self):
        v = gene_symbol_format({"genes": ["ENSG00000157764", "ENSG00000141510"]})
        assert v.status == Status.PASS

    def test_fail_bad_format(self):
        v = gene_symbol_format({"genes": ["BRAF", "123bad", "tp53 extra", ""]})
        assert v.status == Status.FAIL
        assert v.details["total_invalid"] == 3

    def test_error_no_genes(self):
        v = gene_symbol_format({"genes": []})
        assert v.status == Status.ERROR


# --- excel_date_corruption ---

class TestExcelDateCorruption:
    def test_pass(self):
        v = excel_date_corruption({"genes": ["BRAF", "TP53", "MARCHF1"]})
        assert v.status == Status.PASS

    def test_fail_date_format(self):
        v = excel_date_corruption({"genes": ["1-Mar", "2-Sep", "BRAF"]})
        assert v.status == Status.FAIL
        assert len(v.details["corrupted"]) == 2

    def test_warning_old_symbol(self):
        v = excel_date_corruption({"genes": ["MARCH1", "SEPT2", "BRAF"]})
        assert v.status == Status.WARNING


# --- duplicate_genes ---

class TestDuplicateGenes:
    def test_pass(self):
        v = duplicate_genes({"genes": ["BRAF", "TP53", "EGFR"]})
        assert v.status == Status.PASS

    def test_fail(self):
        v = duplicate_genes({"genes": ["BRAF", "TP53", "BRAF", "EGFR", "TP53"]})
        assert v.status == Status.FAIL
        assert "BRAF" in v.details["duplicates"]


@pytest.mark.parametrize("value", [
    "1-Mar", "2-Sep", "Mar-01", "2019-03-10", "2019-03-10 00:00:00", "3/1/2019",
    "43161", "43161.0", 43161, datetime(2019, 3, 10),
])
def test_excel_forms_seen_in_published_files(value):
    v = excel_date_corruption({"genes": ["BRAF", "TP53", "EGFR", value]})
    assert v.status == Status.FAIL


def test_entrez_ids_are_not_excel_dates():
    v = excel_date_corruption({"genes": ["673", "7157", "43161", "38230"]})
    assert v.status == Status.PASS
