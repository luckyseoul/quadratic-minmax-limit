# Branch integration, 2026-11-13

The original MO limit remains **OPEN**. This directory records scoped
integration review and external execution, not a completion proof.

The November 11 ROM/parity branch was reviewed analytically and its exact
arithmetic, defect-search controls, input handling, and provenance corrected.
See [the parity review](../parity_ceiling_20261111/REVIEW_2026-11-13.md).
The missing historical minus-I scorer patch is now implemented; an exact
integer signed-equivalence certificate transfers the retained plus-I value
to minus-I independently of that historical patch. The HIP kernel was not
recompiled or executed on a GPU during this integration.

## External verification

Checks ran on Jellyfin, separately from the Soulkiller controller, with one
CPU worker and hashed staged inputs. Raw receipts are under `receipts/`.

- `targeted_tests.json`: 69 parity, ROM, coherent-lift host-input, and
  original-status tests passed.
- `c62_second_plus.json` and `c62_second_minus.json`: the retained 15-point
  defect exclusion reproduced with 31,000,721 and 489,107,006 nodes and zero
  solutions. The smaller 12-point exclusion ran in the targeted suite.
- `conditional_evaluator.json`: 12 tiny-mask evaluator tests passed for
  the quarantined speculative snapshot. `conditional_scalar.json`: 11
  scalar checks passed. These do not admit its analytic/global claims.
- `order16_tests.json`: 10 focused scratch tests passed; PowerShell and Mono
  runtime checks were skipped because those optional runtimes were absent.

`executed_validation_driver.py` retains the first executed driver verbatim.
Its environment settings, omitted from the raw argv receipts, are recorded
in `execution_environment.json`. Raw receipts are unchanged. Later scoped
checks have separate input manifests. No full repository suite is claimed.

## Major-milestone recovery checkpoint

Before integration, the full tree, ignored/untracked artifacts, Git metadata,
dirty state, and all-ref history were backed up and verified at:

```
/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20261113T020106Z-cc39e4ef046b-branch-integration-20261113.LrJkNN
```

Covered HEAD: `cc39e4ef046bb289fae34af30b8e5708c87943a6`.
SHA-256 of `SHA256SUMS`:
`f45bc0595d7e988f6437a8df43cfd2020214dd5fff69565a28f64a24b0eaf99b`.
Receipt SHA-256:
`7fc45d8e349bd09670679bba0ad9e0c728a915944b5a4e5a3b078fdb756de166`.
The helper verified the actual writable `/dev/sda2` large-drive mount,
archive comparisons, bundle integrity, and checksums. The November 12
upstream commit arrived after this checkpoint and is preserved in Git.

AI analytic/code review and repeated execution are recorded explicitly;
independent human review or formal verification is not claimed.
