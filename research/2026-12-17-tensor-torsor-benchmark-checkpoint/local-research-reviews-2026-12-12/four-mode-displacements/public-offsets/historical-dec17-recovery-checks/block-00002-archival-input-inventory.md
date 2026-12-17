# Block 2: archived inputs and candidate provenance

**Closing finding:** block 2's [summary](../historical-dec17-continuous/block-00002/summary.json) and [terminal audit](../historical-dec17-continuous/block-00002/terminal-audit.json) record closure at 15:47:28 UTC with no split claim. No `winner.json` is present. The terminal audit's commitments match the frozen manifest, summary and sealed ledger bytes. Consequently there is no claimed input or divisor-bearing candidate record to trace under this assignment. [Archival closeout and hashes](block-00002-archival-closeout.json). Ledger totals, cohort identification and multiplication remain with the independent auditor.

This research record inventories the frozen calling protocol. It does not report a split or certify a terminal result. At **2026-12-17 15:19:53 UTC**, a read-only local check found no `winner.json`, no `summary.json`, and no row with state `hit` in the mirrored block 2 ledger. That observation is limited to the mirror at the stated time.

## Evidence identity

- [Source archive receipt](../historical-dec17-continuous/block-00002/source-archive.json).
- [Verified ZIP](../historical-dec17-continuous/source-archives/block-00002-68326d6581069462629b5d9c0a2df1fba997f0664ba26788f33cd0c16d64dbc3.zip): SHA-256 `2aec4b9f41cf1af28881a98d01d69a2e34430cccd53f280e6afa5cb2ee792a3e`.
- Original archived `freeze.json`: SHA-256 `68326d6581069462629b5d9c0a2df1fba997f0664ba26788f33cd0c16d64dbc3`. Its parsed contents agree with the [local freeze](../historical-dec17-continuous/block-00002/freeze.json); the original bytes in the ZIP supply this digest.
- Archived dispatcher `historical-continuous.py`: SHA-256 `8a55f381636859d63ab568851f5147eb4af091233100f25f59191fc13923d289`.

The earlier independent archive check rehashed the frozen source and executable entries, dispatcher, comparison release and its validation receipts. The member names and line references below refer to this ZIP's contents, not to an assumed current working-tree revision.

## Supplied data and derived values

| Boundary or value | Evidence in the ZIP |
|---|---|
| The dispatcher calls the worker with `kind`, decimal `n`, block number, trial number and configuration. | `historical-continuous.py:277–281`. |
| Each frozen input record contains only `name`, `panel`, `n`, `bits` and `sha256`. The configuration supplies the section profile, cutoff menus, implementation choices and CM model table. No factor, group order or precomputed point field occurs in an input record. | `freeze.json`; `historical-continuous.py:154–168`. |
| The CM model menu is derived from public congruences of `n` modulo 8, 7 and 4. The worker selects a model and cutoff from that frozen menu. | `historical-continuous.py:87–98`; `src/historical-cycle-sections.py:99–109`. |
| The worker expands the seed from block and trial. Tensor curve parameters and twist selection use deterministic streams depending on `n` and that seed. | `src/historical-cycle-sections.py:85`; `src/linked-torsor-ten-hour/src/torsor-coordinate-walk.py:17–41`; `src/linked-torsor-ten-hour/src/torsor-linked-twist-self-bsgs.py:20–40`; `src/linked-torsor-ten-hour/src/torsor-linked-twist.py:17–26`. |
| The GMP subprocess receives a modulus, scalar and initial recurrence registers derived from the generated curve data. Its auxiliary numerical input therefore has a recorded derivation from the worker inputs. | `src/cpu-gmp-clock/full_row.py:19–31`; `src/cpu-gmp-clock/clock_gmp.py:12–33`. |
| ECM receives the modulus, deterministic sigma and fixed bounds. Its stored result includes a digest of the combined output. | `src/historical-tensor-ten-hour.py:49–62`. |
| CM origin generation uses deterministic values derived from the modulus and seed. The CM functions expose optional test-point or fixture arguments, but the archived dispatcher call path does not supply them. | `src/historical-cm-prime-step.py:31–40,170–195`; `src/historical-cm-isogeny-step.py:174–192`; `src/historical-cycle-sections.py:106–109`. |

The labels and panel metadata also participate in selecting inputs before a block is frozen. The dispatcher reads `historical-continuous-panel.json` outside this ZIP (`historical-continuous.py:338`) and checks previously recorded winners when selecting later inputs (`:349–351`). The block freeze preserves the selected numerical inputs, but this archive alone does not preserve all of that upstream selection history.

## Tracing a future candidate

The source-prescribed order is to store the discovery payload in `trials.sqlite3`, set its state to `hit`, and commit that transaction before invoking verification (`historical-continuous.py:262–268`). The relevant identity is `(kind, ord)`, with the input index and trial recovered by the frozen dispatcher mapping. Its replay code then compares the ordered hit list and, where present, the coordinate hash before writing `winner.json` (`historical-continuous.py:219–228`).

That ordering describes the source protocol. It is **not proof of the first surviving archive timestamp**, the first observation anywhere on the host, or the chronology of every file later recovered. Establishing those claims requires the actual candidate ledger record, collector receipts and earlier observations, with their independent commitments.

For an eventual claim, bind `winner.json` to the exact frozen decimal and digest, method, trial, reconstructed ordinal and decompressed discovery payload. Resolve the presentation name by full-decimal comparison with the catalog named in [historical-input-display-names.json](../historical-input-display-names.json), then apply its alias dictionary. A label by itself is insufficient to identify the numerical input. No candidate has been identified by this inventory.

## Limits of the evidence

The archive supports source identity and the stated calling protocol. Static source inspection does not prove which runtime libraries were loaded, completely characterize the compiler and interpreter environment, exclude every unrecorded intervention, or independently prove that the freeze was committed before a result. File timestamps and timestamps written inside JSON are evidence to reconcile, not independent proof of preregistration.

The frozen dispatcher does not retain the reference replay's raw output or execution timestamps. Its `replay_checks` are division records constructed from the original discovery row after the replay assertions. A separately preserved replay transcript is needed to inspect that execution independently. This note performs no arithmetic replay, multiplication audit, cohort accounting or new search.
