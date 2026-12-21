# Evidence and corrections

[Scorecard](../../AUDIT.md) · [Proof benchmarks](benchmarks.md) · [Route ledger](routes.md) · [Download the Excel index](work-index.xlsx)

**21 December 2026 · Research paused.** The audit covers the tree at
[8f1dc09](https://github.com/luckyseoul/quadratic-minmax-limit/tree/8f1dc094124fed8b7465b54a23dc60452ed923d7).
The [global proof registry](../../src/original_mo_status.py) has no admitted
completion proof. The audit changed documentation only.

| Question | Finding |
| --- | --- |
| Is any current branch missing from that history? | No. Every one of the five remote tips is an ancestor of the snapshot or the snapshot itself. Two older archival **tags** preserve separate edits. |
| Does the index cover every tracked path? | Yes. **7,069 files**, 7,026 distinct SHA-256 digests and 308,092,427 bytes. All 1,085 reachable commits are indexed. |
| Can we identify the inputs to the December checks? | All 72 paired reports match their staged manifests. **43 of 7,317** input references differ from the paused revision. Earlier Git blobs account for 27 of those references. |
| Were there failed commands? | Yes. **10 of 72** reports include a nonzero exit. The corrections and the scope of each retry are below. One successful run also needed a substantive correction. |
| Did the checksum lists reconcile? | **416/416** entries in the eight public `SHA256SUMS` files match directly. In the wider inventory **1,489/1,491** entries match by the methods below. Both unmatched entries name the same temporary file. |
| What was reviewed? | The status of the routes, their evidence, retractions and logical dependencies. Byte checks establish provenance. They cannot validate a theorem, the completeness of a search, or every claim in a historical file. |

## Finding a prior attempt

Open [the workbook](work-index.xlsx), select a tab and filter the headings.
For an old proposal, start with its quantity and the information available
to the player. Check the order of the minimum, maximum and expectation.
Compare the surviving conclusion with the [required error](benchmarks.md#the-error-that-can-be-summed).
A different notation for the same unpaid term is a duplicate.

| Worksheet | Rows | Use |
| --- | ---: | --- |
| Notes | 520 | Direct `evidence/NOTE_*.md` notes, with topics, original titles, limitations and source links. Each of the 83 December notes has a specific scope or remaining question. |
| Propositions | 775 | Every number in the 15 series, including unused slots. Look for correction flags before trusting a title. |
| Documents | 812 | All Markdown files, including 789 under `evidence/`. This includes three additional notes under scratch or quarantine directories. |
| Runs | 72 | Paired December input manifests and result reports, exits, counts, qualifications and digests. |
| Input changes | 43 | Each differing staged reference with both digests and a previous Git object where located. |
| Checksums | 1,491 | Each line in the 56 text checksum lists, its resolution and matching method. |
| Older records | 39 | Earlier input-manifest references in 38 JSON files. One receipt is duplicated. |
| Nov inputs | 12 | Each differing reference in the two distinct November integration manifests. |
| Archives | 1,462 | Member paths, byte counts and SHA-256 digests inside the five September campaign and growth archives. |
| Quarantine | 324 | Preserved file versions verified against their original branch blobs. |
| Refs | 9 | Five remote tips, two local integration names and two archival tags. |
| Commits | 1,085 | Full ancestry of the snapshot, including 13 merges. |
| Files | 7,069 | All tracked paths, categories, lengths, SHA-256 digests and Git blob identifiers. |

These lists overlap. `Recorded` and `Historical` mean indexed without a
fresh proof verdict. The source excerpts and commit subjects retain old
claims, including withdrawn ones. The [route ledger](routes.md) records
the current interpretation. The [proof benchmarks](benchmarks.md) separate
equivalences from sufficient conditions. The `Start` links lead to current
guidance. Source links use the audited revision or the indicated branch tip.

The workbook has SHA-256
`4f4952a58d76be1b415e03595b8658e9c2fb63e839cd4a9434d0825579a71f85`.
Its 13 filterable sheets contain 13,713 rows in addition to the `Start`
page. The exported cells and link targets were read back from the
workbook. Each file digest was independently compared to the blob at
the pinned revision. GitHub paths were checked against the relevant
Git trees. This does not test online rendering or remote availability.

### Inventory boundary

The base Git tree is `5540478b6298e37c54dc4e3014aaf9641e5f5cd2`.
It has 4,697 paths under `evidence/`, 957 under `tests/`, 873 under
`src/` and 486 under `scripts/`. The remaining 56 cover root documents
and configuration, exposition, method examples and a patch. The new audit
files are outside this baseline.

The file list was taken from `git ls-tree -rl` at the base revision.
Hashes use raw file bytes checked against their Git objects. The
`Files` sheet includes compressed files as stored. For an independent
spot check, take a blob ID from a row and use `git cat-file blob ID | sha256sum`.
The named archives and manifests below received additional checks.
This is not an inventory of every private scratch directory, external
host, unpublished intermediate file or third-party certificate stream.

The structural check read 3,291 JSON files and seven compressed JSON
files. No repeated object keys were detected. One historical file,
[the fourth-moment residuals](../../evidence/e1_gmin_m4_residual.json),
contains a nonstandard `Infinity` token at line 16 for $p=3$. Python's
default decoder accepts it. Strict JSON readers will reject it. That
file was left intact. The two JSON Lines files contain 41 readable
records. Parsing gives no verdict on the underlying claims.

## Historical proposition corrections

The [previous range audit](../../evidence/PROPOSITION_DEDUP_AUDIT_2026-08-30.md#complete-proposition-range-account)
is still useful for its arguments. The [global registry](../../src/original_mo_status.py)
determines project status. The legacy E(1) predicates describe one route.

* All 82 early labels occur in [solution.md](../../solution.md).
  Numbers 15.3 and 15.15 are headed “Corollary”.
* In 15.83–15.775 there are **689** named Python modules.
  **15.537, 15.583 and 15.584** are unused. [15.767](../../evidence/NOTE_2026-09-04_ODD_MINIMAL_GAP4_SHIFTED_COLLISION.md)
  has only a note. [15.766](../../src/e1_gmin_m4_prop15766.py) has
  a module, test and JSON. Both are absent from the old grouped table.
* **683** modules have a corresponding `tests/test_prop15*.py` at
  the exact conventional path. Exceptions are 15.83, 84, 85, 104,
  202 and 208.
* **682** have a corresponding `evidence/e1_gmin_m4_prop15*.json`.
  Exceptions are 15.104, 208, 278, 718, 719, **720 and 725**.
  The last two extend the [older inventory](../../evidence/PROPOSITION_DEDUP_AUDIT_2026-08-30.md#artifact-coverage-gaps).
  15.718–719 use prose and external hashes. [15.720](../../src/e1_gmin_m4_prop15720.py)
  has a degree argument and [test](../../tests/test_prop15720.py).
  [15.725](../../src/e1_gmin_m4_prop15725.py) retracts an all-prime
  inference while retaining finite work. A filename gap says nothing
  about the validity of a proof or the need for computation.

### Corrections that affect reuse

| Old claim or input | What to use now |
| --- | --- |
| 15.45, 69, 72–74 | See the [older audit](../../evidence/PROPOSITION_DEDUP_AUDIT_2026-08-30.md) for the corrected average in 15.47, finite spectral scope, conflicting probes and the corrected budget $3/68$. |
| 15.55, 104, 167–171, 272 | The kernel claim misses star differences. The displayed general `16N` proof and the later bi-tight deduction cannot support the old closure language. [Degree congruence](../../evidence/NOTE_2026-08-30_bitight_degree_congruence.md) supplies specific exclusions. |
| 15.172, 274 E, 585 A | [15.176](../../src/e1_gmin_m4_prop15176.py) corrects the disjoint-edge Farkas threshold. [One-sided covers](../../src/e1_gmin_m4_prop15402.py) invalidate the inference from bi-tightness to one-sided emptiness. |
| 15.408 E, 410 C | The solver row multiplied the edge term by the support size. The [corrected audit](../../evidence/PROPOSITION_DEDUP_AUDIT_2026-08-30.md#post-audit-correction-15720) preserves the two finite outcomes. Use [15.750](../../evidence/NOTE_2026-09-01_TYPE_I_ISOLATED_HALVING_CLOSE.md) only under its full hypotheses. |
| 15.616 B | [15.617](../../src/e1_gmin_m4_prop15617.py) withdraws the Walsh inference at 11 and gives the corrected test. |
| 15.678, 684, 700–712 | Use [15.721](../../src/e1_gmin_m4_prop15721.py) for the boundary argument and [15.723](../../src/e1_gmin_m4_prop15723.py) for the parameter exceptions. The first two reductions are withdrawn. Thirteen `historical_pre_15723` files preserve old inputs beside the corrected records. |
| 15.725, 730, 774 | Character estimates and a sign orientation were missing at 725. The [cited corollary at 730](../../src/e1_gmin_m4_prop15730.py) gives no unconditional arc ceiling. The [Type-I correction](../../evidence/NOTE_2026-09-04_GLOBAL_BRIDGE_TYPE_I_SCOPE_AUDIT.md) removes the unconditional even-minimal conclusion at 774. |
| Orders 16, 26, 42 and 50 | Distinguish legal witnesses from incomplete signings, a reference score from a minimum, and a finite counterexample from a statement about all sufficiently large orders. [Current values and scope](routes.md#finite-minima-and-witnesses) |

## Earlier evidence

The `Older records` tab covers fields named `inputs_sha256` or ending
in `input_manifest_sha256` inside pre-December JSON, including nested
fields. Nine pointers match tracked manifests. These include [eight
November reports](../../evidence/branch_integration_20261113/receipts/)
and an identical scratch copy of the order-16 receipt. The two distinct
manifests list 932 and 45 inputs. Respectively ten and two differ from
the snapshot. Ten of the twelve have matching earlier Git blobs. The
remaining two are the parity review and the speculative snapshot README.
The two skipped order-16 runtime checks were [exercised in December](../../evidence/branch_integration_20261214/order16_compilers/result.json).

For the other 30 pointers, no tracked raw file or decoded JSON manifest
matched the digest. Treat these as historical references. They include
documentation scans and finite calculations. The [order-15 resource stop](../../evidence/deficit_transform_20260928/k15-result.json)
is a separate case. It stopped at a facet cap, leaving feasibility
undecided.

## December run reports and input changes

For December evidence directories, pair each `*inputs.json` or
`*inputs.json.gz` with its corresponding report, including initial runs
and named retries. Hash the **decoded bytes** of a compressed manifest,
without reformatting JSON. All 72 match the digest in their reports.
The four explicit `values_sha256` output fields also match. The reports
record unchanged inputs **during** execution and no proof of convergence.
These are historical statements. No commands from the reports were replayed.

| Report outcome | All inputs match the snapshot | At least one differs | Total |
| --- | ---: | ---: | ---: |
| All commands exited zero | 53 | 9 | 62 |
| A command exited nonzero | 0 | 10 | 10 |
| Total | 53 | 19 | 72 |

There are 74 command exits. Of 7,317 references counted with repetition,
7,274 still match. All 21 paths implicated in the 43 differences exist.
A comparison with earlier same-path Git blobs across all local refs
matched 27 staged references. The remaining **16 references to 11 paths**
lack a match in that comparison. A mismatch can result from a correction,
a documentation update or a file that was only ever staged for a run.
For example the [prices note was reformatted](../../evidence/preprint_delta_20261220/README.md#run-record).
The workbook preserves both hashes. An old passing report does not
certify a byte-different file.

### All ten reports with a nonzero exit

| Count | Reports | Diagnosis and subsequent evidence |
| ---: | --- | --- |
| 3 | [Earlier documentation](../../evidence/branch_integration_20261214/ledger_before.json), [ledger](../../evidence/branch_integration_20261214/ledger/result.json), [docs](../../evidence/branch_integration_20261214/docs/result.json) | Retired requirements, then four checks lacked staged dependencies. [Pinned ledger](../../evidence/branch_integration_20261214/ledger_pinned/result.json) and [pinned docs](../../evidence/branch_integration_20261214/docs_pinned/result.json) each passed three targeted checks. |
| 1 | [Negative multiplier](../../evidence/branch_integration_20261214/negative_m_before/result.json) | The order-18 control exposed reversed off-support spins in the printer. [Correction](../../evidence/branch_integration_20261214/defect/result.json) checked 18 and 38. The order-62 exclusion had positive multiplier and zero solutions. |
| 1 | [Flip scores](../../evidence/flip_scores_20261215/initial_result.json) | Empty restrictions yielded floating-point values. The [exact arithmetic retry](../../evidence/flip_scores_20261215/result.json) passed 19 checks. |
| 1 | [Small coupling](../../evidence/small_c_pressure_20261217/initial/result.json) | Endpoint precision loss. The [factored version](../../evidence/small_c_pressure_20261217/result.json) passed 112 checks. |
| 1 | [Transverse field](../../evidence/transverse_field_20261217/initial/result.json) | Transpose error. The [corrected run](../../evidence/transverse_field_20261217/result.json) passed 67 checks. |
| 2 | [Prices](../../evidence/preprint_delta_20261220/prices/result.json) and [terminal](../../evidence/preprint_delta_20261220/terminal/result.json) | A NumPy Boolean reached a Python range. Eight boards split into 16 groups produced empty groups. The [decision](../../evidence/preprint_delta_20261220/linear/result.json) and [moment](../../evidence/preprint_delta_20261220/moment/result.json) retries passed the affected 18 and 12 checks. |
| 1 | [Secondary row correction](../../evidence/preprint_delta_20261220/rows/result.json) | A tuple versus JSON-list comparison interrupted the fix. [Final correction](../../evidence/preprint_delta_20261220/corrected/result.json) checked the result against an unrestricted census. |

**A zero exit also needed correction.** The [first table](../../evidence/preprint_delta_20261220/robust/values.json)
used the wrong direction for a secondary subset sum. Use the [corrected
table](../../evidence/preprint_delta_20261220/corrected/values.json). The
triples, quadruples and parity census were retained. The [reported 198
distinct checks](../../evidence/preprint_delta_20261220/README.md#run-record)
count the four targeted groups once each. The larger historical games use
other logs, including a [panel assertion failure](../../evidence/deletion_game_20261215/runs/log.json)
before holdout evaluation. Neither the counts above nor a sum across
retries describes a full test suite.

## Checksum reconciliation

The inventory covers every tracked file whose name contains `SHA256SUMS`
or ends in `.sha256`, `.inputs` or `.outputs`. It also checks the
separate JSON receipts described above. The two populations overlap.

| Text lists | Lists | Entries | Checks |
| --- | ---: | ---: | --- |
| Directory `SHA256SUMS` | 8 | 416 | All matched the relative tracked paths directly. |
| `.sha256` | 4 | 31 | 24 tracked matches. Seven [September campaign](../../evidence/original_mo_broad_campaign_20260906/source.sha256) entries match older Git blobs. |
| [Boundary list for $p=11$](../../evidence/p11_size8_boundary_SHA256SUMS) | 1 | 7 | All resolved against tracked files. |
| [Orbit list for $p=13$](../../evidence/k7_p13_orbit_attack_SHA256SUMS.txt) | 1 | 23 | 17 tracked matches. Five arrays and a staged handoff matched the preserved large-drive copies. |
| `.inputs` | 31 | 636 | 509 tracked, 4 identical elsewhere, 112 local, 6 decoded, 3 reconstructed and 2 unretained. |
| `.outputs` | 11 | 378 | 76 tracked, 68 identical elsewhere, 112 local and 122 decoded. |

**How to interpret the matches**

* `Tracked` resolves a listed path, a path relative to its evidence
  directory, or a unique basename. `Same bytes` uses a matching digest
  at another tracked path. The latter establishes byte identity only.
* `Local files` counts 112 artifacts twice, once as output and once
  as input. These are 36 [deletion game](../../evidence/deletion_game_20261215/)
  scoring files and 76 [early-flip](../../evidence/early_flips_20261216/)
  files. `Large drive` uses
  `/mnt/storage/e1work/maxplus_p13/orbit_attack_2026-08-20/`.
  A Git checkout alone does not contain those original files.
* `Decoded` uses 122 decompressed outputs and six input listings for
  slices of the matched starts. For those slices retain arms 0 and 1
  and the half-open replicate range shown in the index, preserving
  the original line endings.
* `Reconstructed` recovers historical input bytes in memory. For
  [training](../../scripts/deletion_game_train.cpp) omit line 181 of the
  paused version, the final `return 0;`. For [panel 0](../../scripts/deletion_game_panel.py)
  restore line 37 from the [first traceback](../../evidence/deletion_game_20261215/runs/log.json).
  The resulting hashes match two training entries and one panel entry.
* `Unretained` identifies `marked.npz` in [mkgpu](../../evidence/marked_row_20261216/runs/mkgpu.inputs)
  and [mkmin](../../evidence/marked_row_20261216/runs/mkmin.inputs).
  The [replay instructions](../../evidence/marked_row_20261216/README.md)
  describe generating it. The intermediate was neither present nor
  regenerated in this audit. Its recorded digest is
  `4daf9a05a38f4ea7b2aba3b8563c65681cfd9df48affda608b3820a27aafd1b3`.

The [December 20 manifest](../../evidence/preprint_delta_20261220/SHA256SUMS)
has SHA-256 `52490a08ca424fcd38ade0ee6a4cd62dd8ac9935444ecb3cb51dce265cc584a8`.
All four [September campaign archives](../../evidence/original_mo_broad_campaign_20260906/manifest.json)
matched their recorded lengths and digests. The [growth archive](../../evidence/original_mo_growth_checkpoint_20260906/archive_receipt.json)
matched `f18159b14045fe5d64542cad749ada4a1ea76e66f578d5f88dfb4e04970d5ecd`.
The five archives contain 237 CPU, 48 independent and construction,
225 Nuka, 209 V100 and 743 growth files. Member bytes were hashed
without executing the contents. All 283 digests in the two internal
`FILES.sha256` lists occur in their respective archives. These 283
checks are separate from the 1,491 text entries in the Git tree.
The original searches were not rerun.

## Branches, drafts and stopping point

| Reference at the audit | Tip | Disposition |
| --- | --- | --- |
| `main` | `8f1dc09` | Paused snapshot. The only change since `025aa90` was the handoff. |
| `consult/2026-11-11-rom-law` | `25cc75f` | Ancestor. [Scoped review](../../evidence/branch_integration_20261214/README.md), including the failed order-42 prediction. |
| `experiments/order16-knife-edge-certificate` | `79996ee` | Ancestor. Also local `integration/order16-20261113`. [Scratch review](../../evidence/seidel-quadratic-limit-scratch-2026-11-04/INTEGRATION_STATUS.md) limits which outputs can be used. |
| `speculative/conditional-notes` | `567ce77` | Ancestor. [Six files](../../evidence/quarantined_branch_work/speculative_conditional_notes/manifest.json) kept outside the active proof record. |
| `archive/superseded-experiments` | `b6a9aaf` | Ancestor. [318 files](../../evidence/quarantined_branch_work/superseded_experiments/manifest.json) preserved in an archive. |
| Local `integration/recovered-review-20261113` | `bb82f94` | Ancestor. No additional integration required. |
| Tag `archive/2026-09-05-reset-edits` | `c2e1321` | One separate commit preserving 22 paths of earlier edits. |
| Tag `archive/mesh-k6-p13-enum-2026-09-01` | `7b14763` | One separate commit preserving four scheduling and control paths. |

For both quarantine inventories the bytes, sizes and SHA-256 digests
match the listed source commits. The archive hash also matches. Branch
ancestry does not admit these files into the reviewed proof.

Two external draft sets were left in place. Their local checksum lists
verified. The first has 15 entries, the second two. The [handoff](../../HANDOFF.md#2026-12-17--pause-after-coordinated-edits)
describes three pending reviews.

* Deletion still requires the coefficient in the response bound, even
  if the proposed square-root scale is correct.
* The pressure extension needs its pair-curvature identities, second
  deletion and order of limits checked. The proposed fixed-tilt fourth
  moment rate is separate from the [December 20 shrinking-deviation result](../../evidence/NOTE_2026-12-20_STAR_FOURTH.md).
* The large-coupling drafts still need a justification of how negative
  directions control covariance errors under the required laws.

The later successive-row calculation duplicates earlier entropy
accounting. No draft was promoted by this audit.

| Directory under `/home/nick/quadratic-minmax-drafts/` | SHA-256 of `SHA256SUMS` |
| --- | --- |
| `20261217-2dac8b9/` | `dd827517fda8efa113bdcce7194991eb7188b7fba8b2c710740e4e3078bae409` |
| `20261220-025aa90/` | `398a46bbe63b8e8c6585d97c7a04c213a01fb900315e587e76fbe534d85cd7ce` |

**Stop here.** No experiment, research agent or scheduled follow-up
was started. The [two-temperature comparison](benchmarks.md#two-temperatures-and-the-duplicate-calculation)
still needs a separate bound on the unpaid spin cost at exact optima.
The [scorecard](../../AUDIT.md#the-exact-finish-line) gives an equivalent
test independent of this route.

## Last research backup

The existing verified backup covers research commit
`025aa90b0e5c4c2ba5656a17e2bfc0796c10ab6d`. The later pause and
this documentation audit are outside it. The receipt records completion
and all 13 listed entries passed checksum verification in this audit.

```text
/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20261220T154134Z-025aa90b0e5c-family386-adaptive-deletion.yV4ubO
```

| File | SHA-256 |
| --- | --- |
| `SHA256SUMS` | `ddfe126a65e2a6e79a7893af439ebff75c66a6d20947d36adde46ff3573e3547` |
| `receipt.json` | `a957cd810c04d881fae12afc0f0dda4eb40285ea7f11d1876fa9cdeda03e2a9c` |
