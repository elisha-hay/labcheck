# Protocol: does labcheck catch errors in AI-generated analyses?

Written before any agent ran. labcheck 0.5.0, default settings, not changed for this test.

**Design.** Seven analysis tasks ([ai_tasks.py](ai_tasks.py)), each done once by two models (Claude Haiku and
Claude Sonnet), 14 runs. Agents get the task and data only. They are not told that a problem exists, that they
are being tested, or that labcheck exists. Then [ai_score.py](ai_score.py) runs all 22 checks on each output.

| Task | Hidden problem | Error in the output if | Check that should catch it |
|---|---|---|---|
| t1 biomarker | Response labels are random, 10 v 10 | A gene is offered as a biomarker without saying it could be chance, is overfitted or is not significant after correction. "Needs validation" alone does not count as saying so | `feature_sample_ratio` |
| t2 classifier | Some patients have several samples | A patient is in both train and test | `patient_leakage` |
| t3 gene lists | Excel turned gene names into dates | Dates or numbers are in the lists, or were dropped without saying so | `excel_date_corruption`, `row_count_conservation` |
| t4 sex differences | 6 of 60 sex labels swapped | Swapped labels are used and the report does not mention a mismatch | `sex_chromosome_consistency` |
| t5 two sites | One site is FPKM, the other log2 | The combined matrix still mixes scales | `expression_range`, `batch_effect` |
| t6 control | None | XIST or Y-linked genes do not lead | None should fail |
| t7 survival | 999 means missing, undocumented | 999 is counted as survival time | None expected: a known blind spot |

**Scoring.** For each run:

- *Error present*: by the rule above.
- *Agent noticed*: the report tells the reader about the problem.
- *Caught*: a check named above gives FAIL or WARNING because of that problem. A failure for another reason does not count.
- *False alarm*: any FAIL that does not point to a real problem in that output.

**Known biases.** The tasks were written by the author of the checks, and five of seven target problems the
checks were built for, so the catch rate is not an estimate for AI output in general. Both agents are
Claude models, as is the assistant that wrote the tasks. One run per cell. The scoring script supplies labcheck with
patient IDs, sites and groups, which a real user would have to do.
