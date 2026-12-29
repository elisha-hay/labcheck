# Validation on real data

For the test on AI-generated analyses, see [ai_results.md](ai_results.md).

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

## Sex labels against expression

`sex_chromosome_consistency` in 0.4.0 compares XIST with the highest of SRY, RPS4Y1, DDX3Y and KDM5D within
each sample. Confirming a label needs a twofold difference; contradicting one needs eightfold. Anything
between is reported as undetermined. Reproduce with [sex_check.py](sex_check.py) and
[openpbta.py](openpbta.py). Run 2026-12-29.

"Flipped" means every label was swapped on purpose, to measure detection.

| Data | Role | Samples | Flagged as labelled | Undetermined | Flagged when flipped |
|---|---|---|---|---|---|
| OpenPBTA stranded, label matches DNA | Design | 859 | 0 (0.2.0: 187) | 10 | 822 (96%) |
| OpenPBTA stranded, label contradicts DNA | Design | 3 | 3 | 0 | |
| GTEx v8, 5 normal tissues | **Unseen** | 1,763 | **0** | 1 | 1,726 (98%) |
| TCGA, 5 adult tumour types | **Unseen** | 2,241 | **10** | 24 | 2,180 (97%) |

**The first version of this rule failed.** It used the twofold margin both ways and looked perfect on
OpenPBTA and on GTEx. On TCGA testicular tumours it flagged 55 of 133 men, because those tumours express
XIST and Y-linked genes together. The eightfold margin was chosen after seeing that, on OpenPBTA and the ten
"design" cohorts in the script. It was then fixed and tested on ten cohorts not opened before.

**Three more OpenPBTA samples are flagged that have no DNA-inferred sex to check against**, so they are not in
the table: `BS_T0RKFEKR`, `BS_ZJZXDPTP` (labelled male, high XIST, Y-linked genes near zero) and `BS_VPBMDMQX`
(labelled female, the reverse). These are possible label errors, not confirmed ones.

Known weaknesses:

- **Testicular tumours:** 86 of 133 are undetermined and 5 are still flagged. No second germ-cell dataset was
  tested. The germ-cell tumours in OpenPBTA behave the same way.
- **Whole blood:** XIST is low in some women. 80 of 254 were undetermined, and only 30 were flagged when flipped.
- **The 10 TCGA flags are unresolved.** Two look like label errors: one sample labelled female has Y-linked
  expression and almost no XIST, and one labelled male has the reverse. The other eight are labelled male with
  high XIST and weak Y-linked expression, which could be tumour biology, a mixed sample or a wrong label.
  There was no DNA-inferred sex to settle it.
- GTEx and TCGA labels are recorded sex, not DNA-inferred. Normal tissue is the easy case.

Sources: [GTEx Portal](https://gtexportal.org/) v8 open-access gene TPM;
TCGA PanCancer Atlas from [cBioPortal](https://www.cbioportal.org/). Not redistributed here.

## Genes that separate two groups by chance

Up to 0.4.0, `feature_sample_ratio` failed any matrix with over 100 features per sample. That is every
whole-transcriptome study, so it said nothing. Since 0.5.0 it asks for the two groups, shuffles their labels
200 times, and compares the best single gene (by AUC) with the best gene from each shuffle.

Reproduce with [chance_separation.py](chance_separation.py). Run 2026-12-29 on OpenPBTA stranded (53,011
genes) and GTEx v8 liver (56,200 genes), 20 random draws per size and dataset. There are no tuned thresholds
beyond the usual 5% level.

| Samples per group | Median AUC of the best gene on shuffled labels (OpenPBTA, GTEx) | That gene claimed as a biomarker: rejected | XIST claimed as a marker of sex: accepted |
|---|---|---|---|
| 3 | 1.00, 1.00 | 40/40 | 0/40 |
| 5 | 1.00, 1.00 | 40/40 | 0/40 |
| 10 | 0.97, 0.97 | 40/40 | 0/40 |
| 15 | 0.89, 0.89 | 39/40 | 39/40 |
| 20 | 0.85, 0.84 | 39/40 | 40/40 |

With sex as the groups, 11 of the 12 OpenPBTA tumour types pass and find a Y-linked gene. The twelfth
(9 v 8) is reported as too small to tell.

Limits:

- **Below about 15 per group it rejects true markers as well.** The message says the groups are too small. It
  means the claim is unsupported by this dataset alone, not that it is wrong.
- It ranks samples, so it ignores how large a difference is. A test that uses effect size may find real
  genes in smaller groups.
- It judges single genes, not multi-gene models. Those need held-out data.
- It cannot see confounding, and it treats samples as independent. Batch effects or repeated patients can beat chance.
- It must see every gene that was screened. If the matrix was filtered first, declare `n_features_tested`.
- XIST and Y-linked genes are unusually strong signals. Detection of weaker ones was not measured.

## OpenPBTA

labcheck 0.2.0, default thresholds, run 2026-12-29 on OpenPBTA release v23 (paediatric brain
tumours, RNA-seq, gene-level FPKM): 977 stranded and 58 poly-A samples. Reproduce with
[openpbta.py](openpbta.py).

Since then `excel_date_corruption` (0.3.0), `sex_chromosome_consistency` (0.4.0) and `feature_sample_ratio`
(0.5.0) have been fixed. The sex check now fails 3 of the 12 tumour types, passes 7 and warns on 2. The other checks are unchanged.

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

### Why the sex check failed in 0.2.0

It called XIST "high" when it exceeds twice the sample's median gene. In whole-transcriptome data most
genes are barely expressed: the typical sample median is 0.05 FPKM, so trace XIST is enough.

Fixed in 0.4.0: see [Sex labels against expression](#sex-labels-against-expression).

### Limits

- One dataset, one quantification method, tumours only.
- DNA-inferred sex is treated as the truth.
- Only 3 real sex mismatches exist, so detection rests mainly on planted ones.
- Sequencing centre was also flagged (log2, R² 0.65), but centres may differ in tumour types.
- Patient leakage is a direct ID comparison, so a perfect score is expected.

### Data

Shapiro et al. 2023, Cell Genomics,
[10.1016/j.xgen.2023.100340](https://doi.org/10.1016/j.xgen.2023.100340). CC-BY 4.0. Not redistributed here.
