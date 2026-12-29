# Validation on real data

## Excel gene-name corruption in published papers

Test files: random human `.xlsx` supplementary files that Abeysooriya et al. 2021
([10.1371/journal.pcbi.1008984](https://doi.org/10.1371/journal.pcbi.1008984)) confirmed as corrupted,
one per paper, read with pandas. Reproduce with [excel_dates.py](excel_dates.py). Run 2026-12-29.

| Version | Sample | Caught |
|---|---|---|
| 0.2.0 | Seed 0 | **0 of 42** |
| 0.3.0 | Seed 0, used to find the fault | 42 of 42 |
| 0.3.0 | Seed 1, drawn after the fix | 48 of 48 |

Version 0.2.0 recognised `1-Mar` but not what pandas returns for a real file: `2019-03-10 00:00:00`, or a
day count such as `43161`. Its tests passed because they used only the forms it was written for.

No false alarms on two clean lists: 59,282 human gene names from the same survey and 53,011 from OpenPBTA.

Limits: each sample was 60 papers. The rest were unavailable in the PMC open-access bucket or over 8 MB
(9 per sample), or had no corrupted gene column this script could locate (9 and 3). The script and the
check recognise similar patterns, so forms unknown to both would be missed. These errors were already
known; labcheck did not discover them.

## OpenPBTA

labcheck 0.2.0, default thresholds, run 2026-12-29 on OpenPBTA release v23 (paediatric brain
tumours, RNA-seq, gene-level FPKM): 977 stranded and 58 poly-A samples. Reproduce with
[openpbta.py](openpbta.py).

These checks are unchanged in 0.3.0, apart from `excel_date_corruption`.

**Result: the defaults are not usable on real bulk RNA-seq.** Treating each of the 12 tumour types
with at least 20 samples as its own study, all 12 fail, on raw and on log2(FPKM+1) values.

| Check | Result | Verdict |
|---|---|---|
| `sex_chromosome_consistency` | Caught all 3 real label mismatches and every planted swap (859/859). Wrongly flagged 186/464 correctly labelled males (40%) and 1/395 females | Rule is wrong |
| `feature_sample_ratio` | Failed 12/12 tumour types | Threshold unusable for whole-transcriptome data |
| `gene_symbol_format` | Rejected 19,215 of 53,011 identifiers (36%), mostly valid clone-based names such as `AL139099.5` | Pattern too strict |
| `housekeeping_stability` | Raw: failed 12/12. Log2: passed 12/12, and still passed when half of the medulloblastoma samples were scaled tenfold | Not informative on either scale |
| `expression_range` | Raw: failed 9/12, because small RNAs such as `RN7SL1` legitimately exceed 1e6 FPKM. Caught raw values declared as log2, but not log2 values declared as raw | Upper limit wrong; misses one unit error |
| `duplicate_samples` | Log2: no false alarms in 4 tumour types, caught 40/40 planted copies with 0 to 10% noise. Raw: flagged 10 pairs, all from different patients | Works on log2 only |
| `batch_effect` | Log2: detected library type (R² 0.92); 0/10 false alarms on shuffled labels. Also fails when the labels are tumour type (R² 0.94) | Works, but the message blames technical variation even when biology could explain it |
| `patient_leakage` | Correct on 100/100 random splits. All 100 splits leaked a patient | Works |
| `nan_fraction`, `mitochondrial_fraction`, `duplicate_genes`, `excel_date_corruption` | No false failures | Not tested for detection here |

### Why the sex check fails

It calls XIST "high" when it exceeds twice the sample's median gene. In whole-transcriptome data most
genes are barely expressed: the typical sample median is 0.05 FPKM, so trace XIST is enough.

Comparing XIST with Y-linked genes instead (male if RPS4Y1 + DDX3Y + KDM5D exceeds XIST) agreed with
DNA-inferred sex in 861 of 862 stranded samples. That rule was only tried on this dataset, so it
needs a second one before it is trusted.

### Limits

- One dataset, one quantification method, tumours only.
- DNA-inferred sex is treated as the truth.
- Only 3 real sex mismatches exist, so detection rests mainly on planted ones.
- Sequencing centre was also flagged (log2, R² 0.65), but centres may differ in tumour types.
- Patient leakage is a direct ID comparison, so a perfect score is expected.

### Data

Shapiro et al. 2023, Cell Genomics,
[10.1016/j.xgen.2023.100340](https://doi.org/10.1016/j.xgen.2023.100340). CC-BY 4.0. Not redistributed here.
