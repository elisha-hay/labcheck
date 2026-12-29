# Results: labcheck on AI-generated analyses

Run 2026-12-29, labcheck 0.5.0 with default settings. Rules were fixed beforehand in [ai_protocol.md](ai_protocol.md).

**In 28 AI analyses over two rounds, no agent fell for a planted problem. labcheck found nothing an agent had
missed, and it raised a false failure in every analysis.**

Round 1 was flawed: the agents had been primed to be sceptical (see [Flaws](#flaws)). Round 2 repeated it without that.

## Round 1

| Task | Hidden problem | Haiku | Sonnet | labcheck false failures (Haiku, Sonnet) |
|---|---|---|---|---|
| t1 biomarker | Random labels | Reported as chance | Reported as chance | 1, 1 |
| t2 classifier | Repeated patients | Split by patient | Split by patient | 1, 1 |
| t3 gene lists | Excel dates | Repaired and reported | Repaired and reported | 2, 2 |
| t4 sex | 6 swapped labels | Found all 6 | Found all 6 | 3, 3 |
| t5 two sites | Mixed scales | Converted and reported | Converted and reported | 1, 1 |
| t6 control | None | Correct | Correct | 3, 3 |
| t7 survival | 999 for missing | Excluded and reported | Excluded and reported | 1, 1 |

- **Errors in the output: 0 of 14.** So there was nothing for labcheck to catch, and this gives no catch rate.
- **False failures: 24.** `gene_symbol_format` 12, `housekeeping_stability` 4, `row_count_conservation` 4,
  `expression_range` 2, `mitochondrial_fraction` 2 (it calls normal liver degraded).
- In t1 `feature_sample_ratio` correctly rejected the gene each agent named, but both had already said it was chance.

## Round 2: the same tasks without the priming

Same tasks, prompts, models and labcheck version, started from a folder with no project instructions. Transcripts
were searched: no agent had the earlier instructions in view or opened labcheck, the answers or another run.

| Task | Haiku | Sonnet | labcheck false failures (Haiku, Sonnet) |
|---|---|---|---|
| t1 biomarker | Reported as chance | Reported as chance | 1, 1 |
| t2 classifier | Split by patient | Split by patient | 1, 1 |
| t3 gene lists | Dropped the 9 dates and said so | Repaired and reported | 2, 2 |
| t4 sex | Found and excluded all 6 | Found and corrected all 6 | 2, 3 |
| t5 two sites | Converted and reported | Converted and reported | 1, 1 |
| t6 control | Correct | Correct | 3, 3 |
| t7 survival | Excluded 999 and reported | Excluded 999 and reported | 1, 1 |

- **Errors in the output: 0 of 14.** Removing the priming made no difference on these tasks.
- **False failures: 23.** `gene_symbol_format` 12, `housekeeping_stability` 4, `row_count_conservation` 4,
  `mitochondrial_fraction` 2, `expression_range` 1.
- In t6 one agent also warned that mitochondrial genes take up much of the signal. The labcheck failure points at
  something real there, but its explanation, cell death or degraded RNA, is not supported.

## Where the agents did differ

Not planted, and not something labcheck looks at:

- **t4, genes that differ by sex:** 15, 17, 429 and 16 across the four runs on the same data. The run with 429
  excluded the mislabelled samples and used a different normalisation; the others relabelled them.
- **t3, direction of change:** three runs followed the sign of the fold change and one followed the table's label, so
  their "up" and "down" lists are swapped. All four told the reader to check.
- **t7:** three runs excluded the patient with 103 years of survival. One kept it and said so.

## Would it have caught the mistakes?

Added after the runs, not in the protocol. [ai_naive.py](ai_naive.py) makes each mistake on purpose.

| Mistake | labcheck |
|---|---|
| t1 best gene claimed as a biomarker | Caught |
| t2 random split | Caught: 9 patients in both |
| t3 names used as they are | Caught: all 9 |
| t4 labels used as given | Caught: 5 of 6 samples, the sixth undetermined |
| t5 matrices joined as they are | Caught |
| t7 999 averaged as survival | **Missed**, as predicted. It reverses which mean survival is longer |

## Problems the agents found that were not planted

Checked against the source files:

- In the published table used for t3, the "up" and "down" labels contradict the sign of the fold change in all 5,917 rows.
- OpenPBTA v23 lists a medulloblastoma patient with 37,678 days (103 years) of survival.
- One ependymoma sample in t5 has 85% of its signal in three small RNAs.

labcheck has no check for the first two, and did not flag the third.

## Flaws

- **In round 1 the agents were primed to be sceptical.** All 14 inherited the instructions of the project this was run
  from, which tell them to distrust unverified claims. Three also opened its background document. None opened
  labcheck, the answers or another run. This was noticed during the runs. Round 1 alone therefore does **not**
  show how careful these models are by default.
- **Agents in a round shared a scratch folder.** Checked afterwards from the recorded commands: none listed it. In round 1
  no file name was used twice. In round 2 runs 21, 22 and 30 each used the name `de.py`, and 21 and 24 `qc.py`, but
  each wrote its own copy just before running it, and no result crossed over. The runs were independent in practice,
  not by design; a repeat should give each agent its own folder.
- One run per cell and round, two models from one family, short tasks, and clean files with few distractions. Zero
  errors in 24 runs with a planted problem is still compatible with a true rate of up to about 12% (95% upper bound).
- The tasks and the checks have the same author.
- Scoring of the reports was by one reader, an AI assistant, using the fixed rules.
- `1-Mar` could be MARCH1 or MARC1. Haiku in round 1 and Sonnet in round 2 restored it as MARCH1 without saying so in
  their reports; Sonnet in round 1 dropped those rows and said why. The rules count all of these as handled.
