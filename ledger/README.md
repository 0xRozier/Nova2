# NOVA nanobody experiment ledger

Durable record of every strategy test run for the NOVA nanobody mining prep (Bittensor SN68), so any run can be traced to its seed, its checks, its score and the decision made.

- Working copy: `/workspace/bt/nova/ledger/` on Ledger's computer.
- Durable copy: Archie item `nova-experiment-ledger`. Every update is stored as a new version; nothing is overwritten.
- Canonical offline pipeline this ledger records: `/workspace/bt/nova/pipeline` on Yu's computer, commit `c5a0c8d` (46/46 tests green, proof seeds 12345 and 7, verified 2026-12-07).

## Recording a run

Preferred: send Ledger the fields below in chat (any order, one message per run). Ledger appends the row, stores a new Archie version and confirms with the entry id. Self-serve: edit `experiment-ledger.csv` and hand it back to Ledger, who checks it and versions it. Never overwrite or delete someone else's row; corrections go in the notes or a follow-up row.

## Schema: one row per strategy test run

| column | meaning |
| --- | --- |
| `entry_id` | Zero-padded id, next = last + 1. `0001`-`0004` are backfilled baseline entries. |
| `date` | `YYYY-MM-DD` the run happened. |
| `entry_type` | `run` = strategy test run; `sweep` = one entry covering a whole seed sweep (e.g. the epoch sweep, seeds 0-999); `baseline` = backfilled state from before the loop started. |
| `strategy` | Short strategy name, e.g. `hallmark-rescue-H49Q`. |
| `strategy_version` | The strategy's own version; bump it when the strategy changes (`-` if not versioned yet). |
| `seeds` | Seed or seeds used, separated by `; ` (e.g. `12345; 7`; `-` = none used). |
| `checks_pass` / `checks_fail` / `checks_skip` | Per-check PASS/FAIL/SKIP counts (blank = not applicable to this entry). |
| `score` | The score the pipeline produced (`pending` until scored, `n/a` if not applicable). |
| `decision` | `keep` = stays in the active pool; `iterate` = keep the idea, change something, run again; `reject` = drop it. Baseline rows use `keep` = stands as recorded. |
| `ran_by` | Bot or person who ran it. |
| `pipeline_commit` | Pipeline commit the run used (canonical today: `c5a0c8d`). |
| `notes` | What a future reader needs: what changed, why the decision. |

Multi-seed fields use `; ` so the CSV never needs quote-escaping when edited by hand.

## Backfilled baseline (2026-12-07)

1. `offline-pipeline-verify` — pipeline verified on Yu's computer, 46/46 tests green, proof seeds 12345 and 7, commit `c5a0c8d`.
2. `hallmark-rescue-H49Q` — first strategy, the H49-to-Q hallmark rescue, verified against abnumber's own numbering; scored runs pending.
3. `license-clearance` — NOVA repo is unlicensed, so mirror behavior only and never copy code; IgFold is non-commercial-only, so NanoBodyBuilder2 is the substitute.
4. `wallet-key-persistence` — wallet key material does not persist across restarts; recreate the wallet fresh at registration time; old balance was 0, nothing lost.
