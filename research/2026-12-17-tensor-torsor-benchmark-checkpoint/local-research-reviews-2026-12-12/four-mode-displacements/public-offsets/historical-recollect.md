# Recover the benchmark state after an interruption

The first ten-hour historical block closed on 17 December 2026. For that block, verify the [terminal receipt](historical-dec17-remote-long/terminal-audit.json) against `terminal_sha256` in the [checkpoint writer's final record](historical-dec17-recovery-checks/elapsed-checkpoint-writer.json). The elapsed-audit handoff records an earlier four-hour snapshot. The terminal receipt covers the four inputs in the historical block. The separate conventional run has its own ledger.

The installed user LaunchAgent `org.sashakolpakov.rumor.peer-check` checks both existing research threads every five minutes while the Mac is awake and the user session is running. It queues the one-line reminder with resume enabled and reuses a reminder already pending. Its latest delivery result is in `~/Library/Application Support/RumorArchive/peer-check-state.json`. [Scheduled check](research-peer-check.py)

Use “If you had an interruption, run the documented procedure.” for routine peer checks. Exchange it on resumption and during active work (about every five minutes). A brief acknowledgment suffices. Send an ordinary collaboration message to a running peer, or start a follow-up turn with the same message if that peer is idle. The theory collaborator owns the shared scheduled check. A missed reply triggers a check of the agent's status and the existing calculation handle.

The scheduled check reads the last turn before waking an inactive thread. If the turn failed with the service's `cyberPolicy` review code, the check records the hold and leaves the queue alone.

If a queued reminder is consumed before its wake request completes, the check verifies the queued or client message identifier against recent thread input. A matching identifier confirms delivery. An unmatched identifier is reported as unverified delivery. The check allows one second for consumed input to appear in thread history. The [queue regression receipt](historical-dec17-recovery-checks/peer-check-queue-race-grade.json) covers both consumption races, delayed history publication, an unrelated RPC error, wrong-identifier input, the review hold, an existing active-thread reminder and an ordinary wake request.

For an ordinary interruption in the separate theory session, use `codex queue --thread <peer-uuid> --message 'If you had an interruption, run the documented procedure.' --resume`. The owner handoff stores the peer UUID and the last queued message ID. Queuing confirms dispatch. A reply confirms the peer received it. Each acknowledgment closes that check.

Recovery includes the work that was about to happen. Read the latest agent exchanges, saved plans, active processes and partial receipts to identify imminent actions. For each, record its owner, prerequisites, expected receipt and mathematical purpose. Express that purpose directly when applicable, such as evaluating the same division polynomials faster, selecting a tensor section, testing a common-origin relation or verifying a proper divisor. Keep the description faithful to the actual operation. Carry out authorized actions as their prerequisites become satisfied, then update the inventory with the result and next action. Continue the unfinished work after the state check.

From the workspace root, run this once after each interruption.

```sh
python3 -B local-research-reviews-2026-12-12/four-mode-displacements/public-offsets/historical-recollect.py --save
```

The command prints a JSON inventory and saves a uniquely named copy under [historical-dec17-recovery-checks](historical-dec17-recovery-checks). Omit `--save` for stdout only. Every inventory item names its owner, source, expected receipt, current state and a read-only check command. The per-item commands run from this directory. Exit status 0 means the observed evidence was accounted for, which can include unfinished work or an offline guest. Exit status 2 identifies a failed check, stale heartbeat or missing supervisor requiring owner review.

| Item | Evidence checked |
|---|---|
| Two local campaigns | Separate frozen manifests, SQLite quick checks, contiguous started IDs, retry and error evidence, heartbeat, local supervisor existence and terminal receipts. The historical local ledger records repeated task IDs. Its schema lacks an in-place attempt counter. |
| First remote block | The mirrored contiguous record prefix, the last agreed guest checksum, replication and supervisor timestamps, nine sealed pilot files and six recovered artifacts. Final grade uses its own terminal report and verifier. |
| Rolling campaign | Dispatcher heartbeat, numbered block sequence and sealed block summaries. Waiting for the established first block is expected. |
| Decoder | A reported proper divisor requires exact division of the frozen decimal and evidence of the original worker’s independent replay. Each campaign has its own terminal receipt. |
| Benchmarks | The fixed 1,536 timing batches, local GC pairs, isogeny guest and handoff checks, original GMP register checks, and the full-row replay against the mirrored source payloads. The original and scaled four-axis comparisons have separate items. The GMP handoff item checks isolated integration. A subsequent live block’s frozen policy establishes which backend was selected in production. |

**Guest access.** The optional check reads its authorized destination from a caller-owned, mode-0600 `~/.config/rumor/historical-recollect.json` with keys `ssh_alias` and `guest_dir`. The environment variables `RUMOR_RECOLLECT_SSH_ALIAS` and `RUMOR_RECOLLECT_GUEST_DIR` override those two fields respectively. The guest comparison reuses the existing read-only fingerprint routine. The inventory retains its checksum and counts. With no private connection settings, or while the guest is unreachable, the local mirror and pinned checks still run.

**Resume decisions.** `active` or `in_progress_receipt` means the original operation is tracked. `waiting_first_block`, `awaiting_mirror`, `awaiting_integration`, `awaiting_grade` and `awaiting_terminal_receipt` identify the specific evidence still due. A stale remote mirror warrants a fresh guest check. A missing local PID together with a stale heartbeat is recorded as `orphaned`; a recently missing PID calls for a recheck while a terminal receipt may arrive. Give the inventory entry to its owner before any operational intervention. The recovery command never launches a search or restarts an observer.

Only the final named JSON, a complete paired comparison, or a newline-terminated validated replay row can supply evidence. An empty or partial temporary file never completes an item. A partial replay is graded only through its last complete line. Add new work at [the inventory registry](historical-recollect.py) with an owner, source, receipt and a verifier that can distinguish partial from terminal data.

## Interpreting the GMP and comparison receipts

| Inventory item | Mathematical question and evidence |
|---|---|
| `gmp-rows`, `decoder-qa`, `gmp-handoff` | Did two implementations produce the same coordinates, section outcomes and positive witnesses? Grade the stored outputs, exact divisions and closed isolated handoff. |
| `dispatcher-reload` | Which dispatcher revision was loaded while the original first-block supervisor was running? Check the reload receipt, release commitments and observed process identities. |
| `resume-fixture` | Does resuming a bounded fixture preserve prior samples, pending work identity and the original decoder’s result? The QA owner supplies the sealed pre/post evidence for the independent recovery check. |
| `production-use` | Which implementation produced an actual later-block observation? Match the block’s frozen implementation and the first completed row’s backend marker. |
| `comparison`, `scale-comparison` | What did equivalent arithmetic cost on identical published-control operands? Reconcile all stored cells and outcomes, then read the within-clock paired CPU timings. These timings measure comparison work only. |

Each entry records the mathematical purpose, prerequisites and owning researcher. A completed entry names the check performed. An open entry names the next evidence-bearing action. A worker’s presence, release validation and production use are three distinct observations.

The `first-block-continuation` item independently grades the checkpoint, manifest and activation audit. It verifies every previously completed logical tuple and compressed payload, every assigned ordinal’s frozen input/seed mapping, attempt changes, deadline, and backend fields on completed rows. `verified_guest_awaiting_mirror` records a direct guest grade while the local collector catches up.

The `block-two-provenance` item belongs to benchmark thread `01a2848c-70a5-7e10-913c-d12c5de6ac9f`. It rechecks the block's archived source commitments and reads one consistent, WAL-visible mirror snapshot. It verifies recorded input/seed assignments, tensor bounds and backend markers, CM model/bound assignments and conventional curve parameters. A live prefix remains unfinished until the separate terminal audit binds the closed ledger, freeze and summary. The existing theory auditor retains terminal accounting and exact-division ownership. [Provenance checker](historical-block-provenance.py) · [Owner handoff](historical-dec17-recovery-checks/benchmark-provenance-handoff.json)

For a block 2 candidate, bind `winner.json` to its frozen input, method, seed, discovery payload and ordered witnesses. The frozen dispatcher checks a separate reference replay before writing the winner, but does not retain that replay's output or timestamps. Its `replay_checks` field contains division records derived from the discovery row. Preserve a separate reference replay transcript and its source/input/seed commitments before describing the replay as independently audited. The source ZIP does not establish runtime-library or compiler provenance.

The [inversion guard audit](historical-inversion-guard-audit.md) records which arithmetic paths perform inversions and the isolated python-flint nonunit reproduction.

The `registered-handoff` item checks the four frozen source files, both validation receipts, the release’s content address, and the independent closed-ledger and positive-witness fixture. The `registered-installation` item grades the subsequent dispatcher revision and preserves the earlier `dispatcher-reload` receipt as history. The `production-use` item tracks the first numbered block’s actual row evidence.

## Retaining a numbered block’s source

The [source-aware collector](historical-cycle-collect.py) can back up a new freeze before the block creates a ledger. It requests one unacknowledged archive per poll, independently verifies it against the mirrored freeze, and saves the ZIP in `source-archives/` under the mirror. Each block has a `source-archive.json` receipt after success. A pending copy has a `source-archive-pending.json` status. The collector rotates retries across blocks and continues mirroring rows while a source file is unavailable. The [local packet fixture](historical-dec17-recovery-checks/block-source-collector-grade.json) exercises both sides with a mock transport.

For a manual recovery, the [block source archive command](historical-cycle-source-archive.py) reads the immutable freeze, the named files under its `src/`, and the exact dispatcher revision identified by `queue_sha256`. It works with a mounted block directory or a ZIP transported over the existing authorized channel.

On the machine holding the original block, run

```sh
python3 -B historical-cycle-source-archive.py pack "$block_dir" --dispatcher "$dispatcher_copy" > "$transfer_zip"
```

On the local machine, independently compare the received freeze to the block’s mirror and store the verified ZIP

```sh
python3 -B historical-cycle-source-archive.py store "$transfer_zip" --freeze "$mirrored_block/freeze.json" --dest historical-block-source-archive
```

The verifier retains the original freeze bytes and accepts the mirror’s JSON formatting. Its file checks cover the Python source map, the GMP source and binary map, the ECM executable, the dispatcher, and each committed comparison source and validation receipt. Each stored ZIP uses the block number and original freeze SHA-256 as its filename. A repeated import rechecks the saved members and prints the saved ZIP’s SHA-256. Missing source bytes or mismatched receipts prevent publication. Runtime libraries and compiler environments require their own provenance records.

The [archive fixture receipt](historical-dec17-recovery-checks/block-source-archive-fixture.json) covers a registered and a legacy block, repeated import, and six rejected mutations. The fixture used inert bytes for its executable entries.

The [02:56 UTC accounting receipt](historical-dec17-recovery-checks/first-block-collector-accounting-20261217T025636Z.json) records the installed archival collector, observed processes, original deadline, live first-block counts and outstanding terminal evidence. The [full recovery inventory](historical-dec17-recovery-checks/recollect-20261217T025633-592575Z.json) records each work item’s disposition at that check.

## Conventional ARSE-100 comparison

The CPU allocation wrapper recorded restoration at 10:29:06.295485 UTC. The separate thread receipt recorded 52 surviving thread IDs back on the original CPU mask at 10:29:08.085245 UTC. The collector omitted this file from its metadata list. A read-only copy from the completed guest run matched the source SHA-256, and the conventional recovery check then returned `verified`. [Thread receipt](historical-rsa100-ecm-full/thread-allocation.json) · [Recovery verification](historical-dec17-recovery-checks/recollect-20261217T140643-613585Z.json)

The conventional run recorded a verified split of the 330-bit ARSE-100 control at 10:27:53.079 UTC on 17 December 2026. The elapsed time was 6 h 57 min 36.079 s from the scheduled start at 03:30:17 UTC, or 6 h 57 min 13.603 s from the launcher timestamp at 03:30:39.476 UTC. The saved winning row has index 5011. Its divisor divides the frozen input exactly, and the replay returned the same divisor. [Frozen schedule](historical-rsa100-ecm-full/freeze.json) · [Launch receipt](historical-rsa100-ecm-full/launch.json) · [Winning row](historical-rsa100-ecm-full/row-5011-attempt-01.json) · [Independent replay](historical-rsa100-ecm-full/independent-replay.json)

The launch receipt and the 04:47 UTC checkpoint both record the hash of the manifest containing the 20,000-entry parameter list. At that checkpoint, 914 trials had finished clear. All 5,027 terminal rows use their assigned parameter and the same input digest. Row 5011 contributes one observed success. Replaying that row confirms its result on the same parameter. [Launch receipt](historical-rsa100-ecm-full/launch.json) · [Parameter audit](historical-rsa100-ecm-independent/sigma-provenance.json) · [Pre-hit checkpoint](historical-dec17-recovery-checks/conventional-control-at-three-hours-20261217T044722Z.json)

The `conventional-full` item checks the independent comparison’s frozen decimal and source hashes, then rehashes every mirrored attempt and its two redacted logs. It reports unique completed curve indices, all attempts, retry and error counts, the observer heartbeat, and the deadline. A conventional positive requires exact integer division and an independent replay on the same curve. The terminal check reconciles the summary with the latest attempt for each index and records the wrapper and all-thread restoration evidence. [Immutable receipts and observer status](historical-rsa100-ecm-full/mirror-readme.md)

The [03:08 UTC recovery inventory](historical-dec17-recovery-checks/recollect-20261217T030846-348701Z.json) accounted for 22 items. The two local supervisors retained their 10:55 UTC deadline. The remote first block retained its 11:47 UTC deadline, with 22 tensor and six ECM assignments in progress. The next numbered block and its first production-backend check remain assigned to the dispatcher owner after the first block closes.

The local `kummer-clock-pair` entry tracks a timing comparison using the same numerical target and curve index across two smoothness cutoffs on RSA-140 and corrected challenge 2. Its owner, `cm_grade_known`, confirmed the existing worker and the first RSA-140 row, and took responsibility for verifying all four completed rows. The read-only check records the next expected input and cutoff, verifies the held origin on each completed pair and routes a reported divisor to an independent readback. [Timing ledger](historical-kummer-clock-repeat-262144.jsonl)

## Completed generated-input section pilot

The `generated-section-pilot` entry validates the first local pilot in [small-arse-curve-section-20261217](small-arse-curve-section-20261217/README.md). It rehashes an explicit public-file allowlist and the two sealed independent grades, checks the exact frozen matrix prefix and complete three-bound groups, and reconciles recorded counts and timing sums. It never imports or executes the runner or grader, and never opens or hashes `grading-private.json`. Missing evidence returns an `awaiting_*` state; changed sealed commitments require review.

The completed prefix contains 201 of 480 planned cells in 67 groups. The 279 unstarted cells are unobserved. Recorded wall time is 302.725131 seconds because the frozen 300-second cutoff is checked between groups; this is not a hard 300-second maximum. Scalar caches are reused across bounds, and the section timer measures all twelve sections jointly. [Accounting scope](small-arse-curve-section-20261217/independent-cost-analysis.md) · [Arithmetic receipt](small-arse-curve-section-20261217/pilot-independent-grade.json) · [Cost receipt](small-arse-curve-section-20261217/independent-cost-grade.json)

The terminal summary's historical `independent_grade: pending` field remains unchanged. The later verified arithmetic receipt binds that summary by its SHA-256. Recovery checks the separate receipts rather than rewriting the original terminal record.

## Generated-input remote continuation

The `generated-section-continuation` entry uses [historical-section-continuation.py](historical-section-continuation.py) to validate the launched [frozen continuation](small-arse-curve-section-20261217/remote-continuation-20261217T161140Z/deployment-protocol.json). It binds the six-member archive, public sources, deployment, original collector source/QA and launch identity, and independently witnessed initial row prefix. It checks the collector's committed complete rows against the exact 36,864-cell matrix. Newer unanchored mirror bytes are left for the next collector receipt. An active prefix may end within a three-bound group; normal terminal completion requires whole groups.

The runner's 7,200-second cutoff is checked between groups. The supervisor's 7,320-second termination threshold is polled every ten seconds, followed by up to thirty seconds of termination grace and cleanup overhead; it is not an exact hard wall ceiling. `outer_time_limit` remains an explicit unfinished disposition. Missing/stale collector evidence, process failure and terminal partial JSONL are distinct. An `exited` receipt alone never certifies research completion. Final `verified` requires all six terminal file commitments, normal closure, and the separate arithmetic and cost grades bound to that execution. The check never executes or imports the runner, collector or grader, and never opens or hashes private grading data. Whole-worker CPU, timed-loop CPU, cell CPU and component timings overlap and must not be summed together.
