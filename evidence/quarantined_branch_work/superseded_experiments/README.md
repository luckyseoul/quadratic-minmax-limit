# Superseded experiments from August 31

The merge preserves the complete Git history of
`archive/superseded-experiments` at
`b6a9aaf2721b6003188dacc7bb6d8312a0e64768`. The archive contains the
branch versions of **all 318 changed paths** relative to
`fe48089599b7ff3b944ee2d53cd12547aa41f14e`, including 249 additions
and 69 modifications. All 9,523,204 bytes of file content were checked
against their original Git blobs, with executable flags preserved.

The [August triage](../../NOTE_2026-08-31_DIRTY_WORKTREE_TRIAGE.md)
identifies incomplete certificate exports, an unsound generalized solver,
and obsolete searches. These files are historical. The active versions
and the proof registry remain unchanged by this merge.

The [manifest](manifest.json) records per-file paths, Git modes, object
IDs, sizes and SHA-256 digests. From this directory, verify the archive
and extract into a fresh location with the following commands.

```sh
printf '%s  %s\n' be5869cd01ff7269620e20ba7619359110b4d180d9c4be3d68f02ad164fa5bf7 changed-files.tar.gz | sha256sum --check
dest=$(mktemp -d)
tar -xzf changed-files.tar.gz -C "$dest"
printf '%s\n' "$dest/superseded_experiments"
```

For the whole historical tree, use `git archive b6a9aaf2721b6003188dacc7bb6d8312a0e64768`.
