# All branches integrated on December 14

The original limit remains **OPEN**. The [handoff](../../HANDOFF.md)
states the remaining comparison for orders approaching the liminf.
The December 13 numerical interval and December 14 replication results
await independent review.

GitHub confirmed `main` at `e9dca5093c95b59ef11ec7859c6b720e68fc61da`
after a normal atomic push. Every local and remote branch tip at publication
is an ancestor. The old main was `9871fd0`. The order-16 branch advanced
from `1a4a800` to `79996ee`. All source branches were retained.

| Merge | Parent integrated | Contents |
| --- | --- | --- |
| `5e44b58` | `bb82f94` | [November review](../branch_integration_20261113/README.md) recovered from the reflog, including both coherent signs |
| `c8fd035` | `25cc75f` | November 12 update `076b8c4` already in main, plus the phase model, matching, scope corrections and [six missing vectors](../quartic_resonance_20261112/window_witnesses.json) |
| `22d68f8` | `79996ee` | [Order 16](../seidel-quadratic-limit-scratch-2026-11-04/INTEGRATION_STATUS.md) with software fixes and unchanged original results |
| `1ec332a` | `567ce77` | [Six unadmitted files](../quarantined_branch_work/speculative_conditional_notes/README.md) relocated with original bytes |
| `e9dca50` | `b6a9aaf` | [All 318 superseded paths](../quarantined_branch_work/superseded_experiments/README.md) archived to preserve live certificates |

## Verification

The [checksums](SHA256SUMS) have SHA-256
`8c893e6f7277d3d5eaae8609d02cee386a2d1c286c73bcaf97381cf5353d4cb6`.
Run `sha256sum --check SHA256SUMS` here. Input hashes in each result
refer to the uncompressed manifest. Tests used isolated copies.

* [Recovery](missing_witnesses.json) ran before the switch to Soulkiller.
  The incomplete remote pytest run is excluded. The [49 Soulkiller checks](consult/result.json)
  covered all 80 windows and the two later consultation notes.
  [Nine follow-up checks](supplement/result.json) include all six signed
  quotients, the GF(25) reduction and exclusive output. The general
  prime-power argument in [§3](../NOTE_2026-11-12_QUARTIC_RESONANCE.md)
  is a draft. No global minimum follows from a particular signing.
* The [two skipped order-16 checks](order16_compilers/result.json)
  passed with temporary PowerShell 7.7.1 and Mono 6.14.1 runtimes.
  No hunt or HIP device execution was performed.
* The [original three failures](ledger_before.json) concerned retired
  documentation requirements. The revised checks read both actual
  retractions, the entire corrected chain and live bounded/full predicates.
  The first [ledger](ledger/result.json) and [documentation](docs/result.json)
  stages passed 49 and 14 tests respectively. Four checks lacked staged
  dependencies. Adding the existing A3 proof, catalog and two Farkas
  certificates resolved all four in the [ledger](ledger_pinned/result.json)
  and [documentation](docs_pinned/result.json) retries, which also
  exercised two related predicates. No proof flag changed.
* An [order-18 control](negative_m_before/result.json) showed the old
  witness printer reversed off-support spins for negative multipliers.
  The [corrected test](defect/result.json) checks all printed fields at
  orders 18 and 38. The unchanged search at order 62 has positive
  multiplier 3 and zero solutions, so its exclusions never used that
  printer. The large historical runs were not repeated.

These are focused tests. No full-suite or independent proof review is claimed.

## Verified pre-integration checkpoint

```
/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20261214T023319Z-a0db94612e57-all-branches-20261214.hE8tFK
```

The helper verified the full tree, Git metadata, all-ref bundle and
checksums on `/dev/sda2`. Covered HEAD
`a0db94612e5703fd6fc0ddaf9eaf9b712c0512b3`.
SHA-256 of `SHA256SUMS`
`6f57ad60a93be64e5e87dc2f78a9cc0d85dfeceef30e8731afad044db57f103b`.
SHA-256 of `receipt.json`
`a3fa80eb59aec9f8a06bfed6c949fda1b091477c45ae9acf946911cdbb9ac97a`.
