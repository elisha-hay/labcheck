# labcheck

[![tests](https://github.com/elisha687-pixel/labcheck/actions/workflows/tests.yml/badge.svg)](https://github.com/elisha687-pixel/labcheck/actions/workflows/tests.yml)

Composable sanity checks for AI-generated scientific results.

Each check is a function: data in, verdict out. Each targets one specific way a result can be wrong while looking plausible. Checks chain into a pipeline you can run on the output of any analysis, whether an AI agent, a script or a person produced it.

**Status: early (v0.5.0).** [Tested on real data](validation/README.md), with mixed results:

- `excel_date_corruption` found corrupted gene names in all 48 readable files from a random sample of published supplementary tables.
- `sex_chromosome_consistency` raised no false alarms on 1,763 normal samples it was not designed on, and flagged 10 of 2,241 tumours. It cannot judge most testicular tumours.
- `feature_sample_ratio` rejected 198 of 200 false biomarkers, made by shuffling labels on real data and picking the best gene. Below about 15 samples per group it rejects true ones too, because there is not enough evidence to tell.
- On [28 analyses done by AI agents](validation/ai_results.md), it found no error the agent had missed and raised at least one false failure each time. It did catch five of six mistakes made on purpose. **There is no evidence yet that it adds anything to a current AI agent's own checks.**
- `gene_symbol_format`, `housekeeping_stability`, `expression_range` and `mitochondrial_fraction` still give false alarms on real data. Do not rely on their defaults yet.

Not for clinical use.

## Install

Requires Python 3.10 or later. Not on PyPI yet, so install from GitHub:

```
pip install git+https://github.com/elisha687-pixel/labcheck.git
```

## Example

```python
from labcheck import Pipeline
from labcheck.checks.bench import perfect_metric
from labcheck.checks.gene_id import duplicate_genes, excel_date_corruption
from labcheck.checks.methodology import patient_leakage, train_test_leakage

result = Pipeline(checks=[
    excel_date_corruption,
    duplicate_genes,
    train_test_leakage,
    patient_leakage,
    perfect_metric,
]).run({
    "genes": ["BRAF", "TP53", "1-Mar"],
    "train_samples": ["S1", "S2"],
    "test_samples": ["S3"],
    "sample_to_patient": {"S1": "P1", "S2": "P2", "S3": "P1"},
    "metrics": {"auc": 1.0},
})

print(result.summary())
for v in result.failures:
    print(f"{v.check_name}: {v.message}")
```

```
FAIL: | 3 fail | 2 pass | taken on trust: perfect_metric
excel_date_corruption: 1 gene(s) look like Excel-converted dates: ['1-Mar'].
patient_leakage: 1 patient(s) have samples in both train and test: ['P1'].
perfect_metric: Suspiciously perfect metric(s): auc=1.0. Check for label leakage — is a feature derived from the label?
```

## Reading the result

| Status | Meaning | Blocks `result.passed`? |
|---|---|---|
| `pass` | Checked, no problem found | No |
| `warning` | Checked, worth a look | No |
| `fail` | Checked, problem found | Yes |
| `error` | The check could not run or crashed | Yes, unless `fail_closed=False` |
| `skipped` | The check's inputs were missing, or the data was too large | **No** |

If no check ran, because all were skipped or errored or the pipeline is empty, `passed` is always `False`.

**`passed` does not mean everything was checked.** Individual skips do not block. `result.summary()` names them and `result.skipped` lists them. To insist that particular checks run, name them:

```python
Pipeline(checks=[train_test_leakage, patient_leakage], required=["patient_leakage"])
```

If a required check is skipped, errors or is not in the pipeline, the result does not pass, and `result.missing_required` names it.

## Checks

22 checks in four modules. All take a single dict; thresholds are keyword arguments.

### `labcheck.checks.expression`

Needs `matrix`; `genes`, `samples`, `unit` and `sex` as noted. The matrix is samples × genes unless `orientation` is `"genes_x_samples"`.

| Check | Catches |
|---|---|
| `expression_range` | Values outside the plausible range for `unit` |
| `nan_fraction` | Too many non-finite values |
| `housekeeping_stability` | Housekeeping `genes` that vary widely across samples |
| `sex_chromosome_consistency` | XIST against Y-linked expression that contradicts the `sex` labels. Needs `unit`; reports unclear samples as undetermined |
| `mitochondrial_fraction` | High mitochondrial transcript fraction |
| `duplicate_samples` | Near-identical samples (skipped above 500 samples) |
| `feature_sample_ratio` | Single features that separate two `groups` no better than shuffled labels do. Name the claimed ones in `selected_features` |

### `labcheck.checks.gene_id`

Needs `genes`.

| Check | Catches |
|---|---|
| `gene_symbol_format` | Malformed identifiers |
| `excel_date_corruption` | Symbols turned into dates or five-digit day counts; warns on old MARCH/SEPT symbols |
| `duplicate_genes` | Repeated symbols |

### `labcheck.checks.methodology`

| Check | Catches | Needs |
|---|---|---|
| `train_test_leakage` | The same sample in both splits | `train_samples`, `test_samples` |
| `patient_leakage` | The same patient in both splits | the above and `sample_to_patient` |
| `batch_effect` | First principal component that tracks batch | `matrix`, `batch` |
| `overfit_gap` | Large train/test performance gap | `train_metric`, `test_metric` |

### `labcheck.checks.bench`

Derived from failures seen in a real wet-lab measurement workflow.

| Check | Catches | Needs |
|---|---|---|
| `perfect_metric` | Metrics of 0 or 1, a common sign of label leakage | `metrics` |
| `prevalence_blind_metric` | AUC reported without precision on imbalanced data | `prevalence`, `metrics` |
| `sentinel_collision` | Status values such as "NA" that readers silently drop | `status_values` or `column_values` |
| `denominator_provenance` | Ratios that mix membranes, plates or batches | `ratios` |
| `row_count_conservation` | Rows lost or gained without explanation | `input_row_count`, `output_row_count` |
| `file_integrity` | A file changed since its hash was recorded | `file_path`, `expected_hash` |
| `unsourced_threshold` | Thresholds with no recorded source | `thresholds` |
| `circular_validation` | Validation against the pipeline's own output | `validations` |

## Limits

- **It does not verify that a gene exists.** `gene_symbol_format` checks format only: invented symbols such as `BRAF2` and `TP54` pass.
- **It does not judge biological plausibility.** A pass means these specific problems were not found, not that the result is right.
- **Seven checks trust what you declare.** They cannot tell whether it is true, which is the same kind of failure this library exists to catch, and it is not solved here.
  - `denominator_provenance`, `unsourced_threshold` and `circular_validation` read provenance you state.
  - `perfect_metric`, `prevalence_blind_metric`, `overfit_gap` and `row_count_conservation` read numbers you report.
  - `result.summary()` lists any that ran as "taken on trust". They make a missing declaration visible, but if you supply none at all they skip, so use `required` to insist on one.
- **Default thresholds are starting points.** Set them for your assay.

## Write your own check

```python
from labcheck import Status, Verdict, check

@check(name="min_replicates", failure_mode="Conclusions drawn from too few replicates.")
def min_replicates(data, *, minimum=3, **kw):
    n = data["n_replicates"]
    status = Status.PASS if n >= minimum else Status.FAIL
    return Verdict(status=status, check_name="min_replicates", message=f"{n} replicates.")
```

If a check raises an exception, it is reported as an `error` verdict rather than crashing the pipeline.

## Development

```
git clone https://github.com/elisha687-pixel/labcheck.git
cd labcheck
pip install -e ".[dev]"
pytest
```

## Licence

[MIT](LICENSE)
