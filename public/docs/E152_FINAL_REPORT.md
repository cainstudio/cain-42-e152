# E152 Final Report — The Compounding Code Organism

CAIN-42 · FIRME AI CORPORATION · Evolution 152 · **AGI: NOT ESTABLISHED · RSI: EXPERIMENTAL**

Preregistration `f264191a4d9d6caecb49041e7ee5fe1ed76e47ec9f4c2ea5d784f37c6a6c93cc`. Public bundle Merkle root `79c4030dc922c2f7a44e502caeff2f8cbea67d88e4185c805df906dc24d98d94`. Promotion: **NOT_PROMOTED**.

## Protocol deviations (read first)
* PROTOCOL DEVIATION (file-descriptor leak, 2026-11-23): development generations LV g4, LV g5, N g4, N g5 and LF g5 were invalidated by a harness fault and re-run with the same salts after their original rejections had been seen. The invalid rows are kept, not deleted (docs/E152_INCIDENT_FD_LEAK). None of the invalidated generations had been accepted.
* The append-only self-improvement memory and the model-call ledger still contain the invalid generations ($0.4509 of real spend). Candidate and repair counts here come from the current (valid) records only.
* A hung sandbox run (2026-11-23) is documented in docs/E152_INCIDENT_SANDBOX_HANG; its originally stated cause was withdrawn and corrected there.

## What ran
Three code-writing arms (claude-haiku-5-5) for 5 generations: **LF** (operator library), **LV** (library + evolving proposer strategy), **N** (no library).
360 proposals and 155 repair calls for **$1.43**. Classes: {"NON_BEHAVIOURAL": 104, "ALGORITHM_CHANGE": 248, "INVALID_AFTER_REPAIR": 5, "NO_CHANGE": 3}.
Accepted generations: {"LF": [1], "LV": [], "N": []}; rejected: {"LF": [2, 3, 4, 5], "LV": [1, 2, 3, 4, 5], "N": [1, 2, 3, 4, 5]}. Library: {"LF": {"modules": 0, "operators": 0, "entries_calling_earlier_entries": 0}, "LV": {"modules": 0, "operators": 0, "entries_calling_earlier_entries": 0}}.

## Sealed confirmation (dense utility U; 400 bool + 80 unfamiliar problems)
| Arm | bool discoveries | bool mean U | false promotions |
|---|---|---|---|
| A | 60/400 | 0.003806 | 66 |
| B | 33/400 | 0.003231 | 44 |
| C | 33/400 | -0.001737 | 13 |
| LF_final | 52/400 | -0.000839 | 38 |
| LV_final | 60/400 | 0.003806 | 66 |
| N_final | 60/400 | 0.003806 | 66 |

## Preregistered hypotheses
| ID | Question | Verdict | Detail |
|---|---|---|---|
| P1 | self-written code beats frozen G0 (LV vs A) | `NOT_TESTABLE` | LV_final and A are the same researcher (no accepted code change) |
| P2 | library compounding (LF vs N) | `NOT_SUPPORTED` | dU -0.004645, p 1; gain part -0.00465 (p 1), budget part +0.00000; discoveries 52 vs 60; false promotions 38 vs 66; evaluations 1072 vs 1072  |
| P3 | improving the improver (LV vs LF) | `SUPPORTED` | dU 0.004645, p 1.946e-07; gain part +0.00465 (p 1.95e-07), budget part +0.00000; discoveries 60 vs 52; false promotions 66 vs 38; evaluations 1072 vs 1072  |
| S5 | fresh-seed replication of P1 | `NOT_TESTABLE` |  |
| S2_LV | recursion: LV final vs its first accepted generation | `NOT_TESTABLE` | fewer than two accepted generations |
| S2_LF | recursion: LF final vs its first accepted generation | `NOT_TESTABLE` | fewer than two accepted generations |

Library use (S3): {"accepted_L_procedures": 1, "accepted_using_oplib": 0, "proposals_using_oplib": 0}. Strategy adoptions (S8): 2. Repair (S9): {"proposals_with_repair_attempts": 100, "rescued_by_repair": 95}.

## What this is not
Not AGI and not unrestricted RSI. Constructed research problems; same team built engine, evaluator and verifier; one host and administrative domain; no outside reviewer; external benchmarks BLOCKED. Procedure and library source are published only as hash commitments, signatures and exported names.
