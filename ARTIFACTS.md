# Preserved research artifacts

The [21 December audit](docs/audit/README.md) records coverage, branch
ancestry, manifest checks, failed runs and corrections. Its [filterable
index](docs/audit/work-index.xlsx) covers the paused research snapshot.

**29 December 2026, small entries and prescribed row norms.**
Published to `origin/main` at `f62c9cf07d5077bba53d26eec5a8fe1aa3671915`.
The verified large-drive snapshot covers this commit and includes
the two untracked endpoint files.

* `/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20261229T162559Z-f62c9cf07d50-small-entry-reference.nKxSgd`
* SHA256SUMS digest `58fdc3b77235aba318f7ec8582eca3869bedb0ac444257497d4aba10ec05b539`
* Receipt digest `e0f699e659ac89ce3d842f6cb87547bdae25f4e918b129b633f2acc031869157`

The three analytic drafts were checked for internal consistency.
No new finite verification was run for these notes. Independent
review is pending. The [handoff](HANDOFF.md) records the limits
of the comparison and the unproved ideas at the pause.

* [Variance obstructions](evidence/NOTE_2026-12-29_VARIANCE_OBSTRUCTIONS.md) `9fa58ce415c504d8a5a5fac4d11fe4a0207c490725c2fdaa4a5b9d1a694cf0c7`
* [Weighted centered tests](evidence/NOTE_2026-12-29_WEIGHTED_CENTERED_FIELDS.md) `65bd81d02c666e4e5d52c88d48ecdd6570ad20c62b3efbf0d1ae851bde60d335`
* [Capped weights](evidence/NOTE_2026-12-29_CAPPED_WEIGHTS.md) `613cffc613067186c169de4f10fc611ddb7518c1fa2d51668905279d0826a5d3`

**29 December 2026, covariance rounding.**
Published to `origin/main` at `34389e94fcbb3ea2bbdc546ff433d0698fd507c3`.
[Negative moments](evidence/NOTE_2026-12-29_DESIGN_BEFORE_NOISE.md)
and [mean-constrained rounding](evidence/NOTE_2026-12-29_ROUNDING_TILTED_MEANS.md).
Soulkiller passed [17 finite checks](tests/test_rounding_tilted_means.py)
on four CPU workers, including two-dimensional quadrature with
the tilt reoptimized for the difference quotients.

* [Inputs](evidence/rounding_tilted_means_20261229/inputs.sha256) `71fa2e6e130db2feb86299b6e429c24094583bf2f8ec8876f6e9998a4fae110d`
* [Log](evidence/rounding_tilted_means_20261229/run.log) `e4e30c16de5b7b0bb60e8dfa323d33508119f7026b1c478533c9251496bf5fdb`
* [Receipt](evidence/rounding_tilted_means_20261229/result.json) `37f3295f90e71bb0ac9cb8d08e811151004b18a1d43a802e0916ffd962351b04`

**29 December 2026, random pressure and maximum.**
Published to `origin/main` at `7089d3bdb016513a7f15a7015acd65928ea08c87`.
The verified large-drive snapshot covers this commit and includes
the two untracked endpoint files.

* `/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20261229T152437Z-7089d3bdb016-stopped-spin-pressure.dyCriX`
* SHA256SUMS digest `5a3ad30b003f657d4d7b4d18977ef1d377c3511c7d43fdc92bbafa932cd02c2e`
* Receipt digest `332b44b4fcc81586be9743b11c85dbf0d547dffbeb12fea24ff70f5b4733cfca`

[Scalar test](evidence/NOTE_2026-12-29_STOPPED_SPINS.md) and
[weighted proof](evidence/NOTE_2026-12-29_RANDOM_PRESSURE.md).
Soulkiller passed [19 checks](tests/test_stopped_spins.py) with
four CPU workers. These include the scalar law for zero last
support point and finite batch entropy. The uniform estimates
and the input on the scalar minimizer require separate review.

* [Inputs](evidence/stopped_spins_20261229/inputs.sha256) `6d39d0bdd7385bff4f240abc8484a76e24a02aacacc94d6bb6ca118406f610d0`
* [Log](evidence/stopped_spins_20261229/run.log) `ec0d5fa36cc88b811b0697cca29d9ad93ce58b0339c77c5ff9951320db63575e`
* [Receipt](evidence/stopped_spins_20261229/result.json) `783b6290ad16347a46d956c4504ddb100d46c991f1c4d0237da62f31470347bc`

**29 December 2026, pressure at exact signing minima.**
Published to `origin/main` at `16ba892b09bedf08da809f3515f5d4796f5eaba3`.
The verified large-drive snapshot covers this commit and includes
the two untracked endpoint files.

* `/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20261229T134351Z-16ba892b09be-exact-weak-pressure.ZofYvu`
* SHA256SUMS digest `0ca82f29174d12883f4bf5a504df0bb5ae9e7d3d97a38c78e8e29c86e90de1ae`
* Receipt digest `1c1002a8b19f445667f131f1f9628aae5168530cade038305867972a3404ff11`

[Moment variations](evidence/NOTE_2026-12-29_MOMENT_VARIATIONS.md),
[negative interactions](evidence/NOTE_2026-12-29_NEGATIVE_INTERACTIONS.md)
and [main proof](evidence/NOTE_2026-12-29_HARD_PRESSURE.md).
Soulkiller passed [17 finite checks](tests/test_moment_variations.py)
and [22 further checks](tests/test_hard_pressure.py), each on four
CPU workers. The asymptotic arguments are drafts.

* [Moment inputs](evidence/moment_variations_20261229/inputs.sha256) `02a110e5de22e45a78f8a553b6f62fdb848e0e5622304e99ba4926f7c6ade185`
* [Moment log](evidence/moment_variations_20261229/run.log) `76c809287a766908b5e2ef7d497d2659fb4ace0df9d9e6f0b50b39e168c36dda`
* [Moment receipt](evidence/moment_variations_20261229/result.json) `ed397b86524cfc27b67c463853e7d1fa6af47556a33d94833f70c7c83982e620`
* [Pressure inputs](evidence/hard_pressure_20261229/inputs.sha256) `e3b063792d981e66ee590e43577f0305c3936bac02d1df8d9d5fc8e0228752b5`
* [Pressure log](evidence/hard_pressure_20261229/run.log) `5fefff2723dff0e70329a58787f0e324ef0edc3fad95c7d816363a593e1b6f37`
* [Pressure receipt](evidence/hard_pressure_20261229/result.json) `fe255569df6de8328a1a8fc2bf15a4c009d3146610688fce0dfa2a9400582923`

**29 December 2026, centered Boolean prices.**
Published to `origin/main` at `8104254d99966a3790f032507fe6fc96e88a0af3`.
The verified large-drive snapshot covers that HEAD and preserves the
two untracked endpoint files outside the commit.

* `/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20261229T115508Z-8104254d9996-centered-path-boolean-witness.VJXXEk`
* SHA256SUMS digest `08bb7b0e627e38ba5423e7fd3dca00b403a20cb363d79c671312eff959fbcd37`
* Receipt digest `bbf20c522f3301635367a883109ad89e3ebf72a13d5d48e8105cc454363d3b76`

[Proof](evidence/NOTE_2026-12-29_CENTERED_PRICES.md) and
[record of scouts, failures and checker](evidence/centered_prices_20261229/README.md).
The 65,536-step test and the two-price upper calculation used one
CPU worker on Soulkiller. Four CPU workers passed 16 separate checks.

* [Decimal witness](evidence/centered_prices_20261229/table.txt) `7ab203bf54d9558146dc62d46b1582a680fbec3b9b53147d8d09cd8729c6218a`
* [Staged inputs](evidence/centered_prices_20261229/inputs.sha256) `19134e184aa6aa2a86e87b3621e89c1029e6553b5c8e35ccf694f53d5983ebc0`
* [Integer result](evidence/centered_prices_20261229/result.json) `105bbd30984f3a8228a23a553a784cfac15b2a7a4a73a2654f96af825dc36e3a`
* [Check receipt](evidence/centered_prices_20261229/checks/result.json) `d4080e4006089eb56db0e824c6956eaff2b0fefeed4bdb151e1363053a1a9db2`

**29 December 2026, centered Gaussian path.**
Published to `origin/main` at `2a6671248557f405b1cf8f939fbc78ce52b8908a`.
[Draft](evidence/NOTE_2026-12-29_CENTERED_PATH.md) and
[finite checks](tests/test_centered_path.py). Four CPU workers on
Soulkiller passed 16 checks of conditional budgets, quantile mixing,
grids, predictors and the variance perturbation.

* [Staged inputs](evidence/centered_path_20261229/inputs.sha256) `e00f1f410c4454be2268558f2672d31394d7a23dcb3121a5e1be05cd285cc038`
* [Run log](evidence/centered_path_20261229/run.log) `9e0b262a48849501a9241737c5c272bd85a93c47ac35f74d9453bcf7b0c8360d`
* [Result](evidence/centered_path_20261229/result.json) `363880dcac6166adf55e730e72bcbf64ac101a8b518b3c50c758fcfd57447221`

**29 December 2026, uniform field information.**
Published to `origin/main` at `4ef4b97d5a418fb3eac3c8fca4ffacef46b9465a`.
[Draft](evidence/NOTE_2026-12-29_UNIFORM_FIELD_CHANNEL.md) and
[finite checks](tests/test_uniform_field_channel.py). Four CPU workers
on Soulkiller passed 13 checks of the radius, clipping, remainder and
two-vertex selection calculations and the five-cycle profiles.

* [Staged inputs](evidence/uniform_field_channel_20261229/inputs.sha256) `0fdf634696cf24183e47bbb787809b2cadae0edee0c6decf2480ab3a80c6a2cf`
* [Run log](evidence/uniform_field_channel_20261229/run.log) `65136ec6e60653c040bcb206cf5f5bf12f6b853a866e827d6445bd58cc432b17`
* [Result](evidence/uniform_field_channel_20261229/result.json) `c486c1806e08572413f05cfa599868cfb7c0b654a7b1b8a8699cb268b1e651e8`

**29 December 2026, two-layer transpose.**
Published to `origin/main` at `e651299e22ced02fe935d4897037856cec8b5746`.
[Draft](evidence/NOTE_2026-12-29_TRANSPOSE_LATTICE.md) and
[finite checks](tests/test_transpose_lattice.py). Four CPU workers
on Soulkiller passed 18 checks of the edge identities, lattice
calculation and constants. The small tests are independent of the
asymptotic threshold on $q$.

* [Staged inputs](evidence/transpose_lattice_20261229/inputs.sha256) `715e9bebb00426c40f81eb8f841bcda78101c42ec0b2751974ef2a48dd4b0f66`
* [Run log](evidence/transpose_lattice_20261229/run.log) `9fda695a80a5b0e2af73834adb3f8400d4f3452c726427c6e5076655e0171dcd`
* [Result](evidence/transpose_lattice_20261229/result.json) `001123e4fd3481f855f09a8687b6691e03d2c27fe0bf5cd8d4ff98b170e80411`

**29 December 2026, interval shuffles.**
Published to `origin/main` at `3f6381bde26aaad9d86d5a624aee180167504ade`.
The verified large-drive checkpoint covers that HEAD and includes
both untracked endpoint files outside the commit.

* Directory `/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20261229T092657Z-3f6381bde26a-shared-interval-ternary-gap.2qU3H8`
* SHA256SUMS digest `997261ad23938126181ee7b3d1606da1a3f9ddded44f88a64a9e8a8ae31ac033`
* Receipt digest `83a593a48da1764a9da67a26efad1dd78b267897730f52e38ea5b2d98f908c2c`

[Draft](evidence/NOTE_2026-12-29_INTERVAL_SHUFFLES.md) and
[finite checks](tests/test_interval_shuffles.py). Six CPU workers
on Soulkiller passed all 32 checks of the new routing, edge identities,
pool projection, split symmetry and scalar estimates. The hashes cover
the inputs before and after the run. Finite verification does not
establish the asymptotic assertions.

* [Staged inputs](evidence/interval_shuffles_20261229/inputs.sha256) `f8c9af7f16b050753a52825d6efd59d6db5b70aa98a0b370864335e757b6aa70`
* [Run log](evidence/interval_shuffles_20261229/run.log) `ea047083671f7f3b5a391fca3564e85e307d6233114e67b3e8c54e0d0621f6af`
* [Result](evidence/interval_shuffles_20261229/result.json) `d37fcab27a72247ceeed9dafa183464df0d3e7a511a00297c62df17bd251e7c1`

**29 December 2026, independent site arrays.**
Published to `origin/main` at `d38d7b2be22dc55375e23b26d63d07cb3bca49e9`.
[Path expansion](evidence/NOTE_2026-12-29_INCIDENCE_GRAM.md) and
[integer and numerical checks](tests/test_incidence_gram.py).
All 31 checks passed on Soulkiller. The checks are separate from
the analytic estimates.

* [Staged inputs](evidence/incidence_gram_20261229/inputs.sha256) `e8cd90b95010958879c69bbcf6fd0a1b2f6f35e13741011dc57f97cd6ba6775f`
* [Run log](evidence/incidence_gram_20261229/run.log) `22fd3aa0ca4d1121c635bcfcf11856d17f97737fc9cc05dcf829e8e3d3acf5d5`
* [Result](evidence/incidence_gram_20261229/result.json) `cb18718a2424f19724e89553d63c792a3a3bc3f8df1905d1d430ec07d2d94f54`

**29 December 2026, allocation with varying source signings.**
Published to `origin/main` at `1ed26074e1f0645282cb87fcbd51a36217a2f034`.
The verified large-drive checkpoint covers that HEAD and preserves
both untracked endpoint files outside the commit.

* Directory `/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20261229T080047Z-1ed26074e1f0-transversal-masked-optimum.YEFvZz`
* SHA256SUMS digest `e88fed23b48a44faa15fb276791ce256269e6eaca10fa096045113c66206ab41`
* Receipt digest `8f2c2aa5bcd4a99560bd5fac713b7dec8276cede32df537c52e988cac29c99cd`

[Proof draft](evidence/NOTE_2026-12-29_TRANSVERSAL_ALLOCATIONS.md)
and [tests](tests/test_transversal_allocations.py). Six CPU workers
on Soulkiller passed all 36 checks in a fresh stage. The receipts
cover finite calculations. No exhaustive search over signing families
or proof of an asymptotic claim is inferred from them.

* [Staged inputs](evidence/transversal_allocations_20261229/inputs.sha256) `0eaa9302a01195097641102baaad72cf8612f0a9a3ab2769d978b3fc274dc1b9`
* [Run log](evidence/transversal_allocations_20261229/run.log) `8ce8b4190bcdf4256b73701b83bf1c98b6029a4ee18117667fc8290a79aa6d45`
* [Result](evidence/transversal_allocations_20261229/result.json) `f3b86ec8500a41c73ab94fa735aae07c8c43257c914f50e805e58dad4419f365`

**29 December 2026, unsigned overlap.**
Published to `origin/main` at `4cdec96b03e055a16ca1a2e939ea182c0f99bc9e`.
[Analytic proof draft](evidence/NOTE_2026-12-29_UNSIGNED_OVERLAP.md),
SHA-256 `b896262cc257b545e107ddad292ad4d50fcef579f584fb814266baa8cdfb6476`.
No finite runs were needed for these inequalities. See
[the attempt record](RESEARCH_LOG.md#29-december-2026--can-the-two-signs-hide-large-overlaps)
for the qualifications and the prior estimates reused.

**29 December 2026, field-dependent activation.**
Published to `origin/main` at `f1817766b1ef8d75b9901e507dc9d40d936a5cc3`.
[Proof draft](evidence/NOTE_2026-12-29_TERNARY_ACTIVATION.md) and [reproduction instructions](evidence/ternary_activation_20261229/README.md)
distinguish the rejected cut, floating-point proposals and two
integer-interval certificates. The shared interval module is pinned
in both input lists.

* [Ternary inputs](evidence/ternary_activation_20261229/inputs.sha256) `d893e2b4f7da8e6ae1c83deaf6847250e98e7f5cb5803e50ca38dc109db26225`
* [Ternary result](evidence/ternary_activation_20261229/result.json) `c93e5b9f6e8612c6d1c17d009704ce7aaa95e3a05823d4bfcc7296452e925edb`
* [Boolean inputs](evidence/ternary_activation_20261229/boolean-inputs.sha256) `d69cabc123d82903b1dd2fabedeb2047b90fec9575353b66722b5ba3845d5699`
* [Boolean result](evidence/ternary_activation_20261229/boolean.json) `7d611f24d56e5c21c9cb4662cb007c41d7b162b0916a29698002edf8d5e3afda`

**29 December 2026, uniform affine width and field prices.**
Published to `origin/main` at `d0eee6f61855719361a84df2cee6ae5336f2e3dc`.
The verified large-drive checkpoint covers that HEAD and the two existing
untracked endpoint files, which were excluded from the commit.

* Directory `/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20261229T065129Z-d0eee6f61855-affine-uniform-width.i7NsiL`
* SHA256SUMS digest `26d9bb45d74250c65b39fdebed9dee87572858a064ae9794fb302e4d295dc08c`
* Receipt digest `c4aee3ec314420f31fe3589d5663d7d198a86a4cf830ad3a5cb234bde001c6f3`

[Uniform approximation](evidence/NOTE_2026-12-29_AFFINE_COMPRESSION.md),
[exact-width counterexample](evidence/NOTE_2026-12-29_AFFINE_WIDTH.md),
[fields and moment laws](evidence/NOTE_2026-12-29_AFFINE_FIELD_PRICES.md),
[method review](evidence/NOTE_2026-12-29_PREPRINT_DELTA.md) and
[tests](tests/test_affine_width_and_prices.py). The [input manifest](evidence/affine_width_20261229/inputs.sha256)
lists the six source and test hashes. The [receipt](evidence/affine_width_20261229/result.json)
records 43 checks, including a labeled floating-point calculation.
These checks cannot establish the uniform claims or convergence.

* Input manifest `87dce56b333434ab3facf7584c03f4b1a60fbaf51ec13dc335738df4c2c3f268`
* [Run log](evidence/affine_width_20261229/run.log) `4dc872eab10f6244047b54194d7777a261c6db339d3f0c53e8b66d41eda97f29`
* Receipt `d08eef8047c0a06e69f95a016586b05b6206ae703988e96989a8b6fbb092408a`
* [OpenAI source manifest](evidence/preprint_delta_20261229/scan.json) `b70dc5ed592cc40630970eeccf19565d19e25fc5355ccfff1690020afe606ec4`

**25 December 2026, affine-line residuals, cores and blow-up obstructions.**
[Analytic draft](evidence/NOTE_2026-12-25_AFFINE_RESIDUAL_OBSTRUCTIONS.md),
[verification tests](tests/test_affine_residual_obstructions.py),
[staged inputs](evidence/affine_residual_obstructions_20261225/inputs.json) and
[61 checks](evidence/affine_residual_obstructions_20261225/result.json).
No status promotion accompanies this update; independent review is pending.

* `evidence/NOTE_2026-12-25_AFFINE_RESIDUAL_OBSTRUCTIONS.md`
  `89e79b307a939ec94035c6cbbab100881dbb2357fdebae4366b0c3370951ec49`
* `tests/test_affine_residual_obstructions.py`
  `9ed0586d85474e8b5a074d660104dcf5a21d23a7c416170ffb2666e89b616fc4`
* `evidence/affine_residual_obstructions_20261225/inputs.json`
  `651f01a4a3735a436de6889031bc7b60984316fd83bb30a4a10626d1915d9b20`
* `evidence/affine_residual_obstructions_20261225/result.json`
  `1233df27c23a7b79490c3b6fc3869f3cf399594884c97dca2332a97896ca44d8`

**24 December 2026, cross-order envelopes and deletion obstructions.**
[Analytic draft](evidence/NOTE_2026-12-24_CROSS_ORDER_ENVELOPES.md),
[verification tests](tests/test_cross_order_envelopes.py),
[staged inputs](evidence/cross_order_envelopes_20261224/inputs.json) and
[76 checks](evidence/cross_order_envelopes_20261224/result.json).
No status promotion accompanies this update; independent review is pending.

* `evidence/NOTE_2026-12-24_CROSS_ORDER_ENVELOPES.md`
  `67ba5220155400401a45e968f41b18598b2f4b482cf95d48edbb7a066d25df63`
* `tests/test_cross_order_envelopes.py`
  `aa2704f26ea584ec30f83ad127d89c4da00cd5c347b674c42be5e57ffbbfb317`
* `evidence/cross_order_envelopes_20261224/inputs.json`
  `708fc7c9cdf54a71a4cc4570fd1e6d50df471afeecbd99f22bf7ad3a0de16c3d`
* `evidence/cross_order_envelopes_20261224/result.json`
  `35b1489e1a78cdc270999de053cc0aa45278cd78c6d2aaf5c58150476e605162`

**23 December 2026, contact floors and projection duality.**
[Analytic draft](evidence/NOTE_2026-12-23_CONTACT_PROJECTIONS.md),
[verification tests](tests/test_contact_projections.py),
[staged inputs](evidence/contact_projections_20261223/inputs.json) and
[93 checks](evidence/contact_projections_20261223/result.json).
No status promotion accompanies this update; independent review is pending.

* `evidence/NOTE_2026-12-23_CONTACT_PROJECTIONS.md`
  `f0ba29b39ae604adb7edb487ef76cd531444673273f348f857059452e4147b61`
* `tests/test_contact_projections.py`
  `4cec333c01a78719e57312f1226604938b760e669142576d9c0c75f819eac252`
* `evidence/contact_projections_20261223/inputs.json`
  `c5dcfeecf9ed82db6c1db5ad832566ebc0dfefcc7c3a089ee05639cb6ac6609a`
* `evidence/contact_projections_20261223/result.json`
  `01dc2be5a26e175dd84f193454330e5ce91a0eca2c239a5d2dbf5a0abeed9cdb`

**21 December 2026, final comparison.** [Local and exact minimizers](evidence/NOTE_2026-12-21_LOCAL_OPTIMA.md)
and [three Soulkiller searches](evidence/repair_targets_20261221/).
SHA-256 digests follow in file order.

* Proof draft `488c9813fff910ec3fb5e332b01f62a2850f34f8f9fa693e129259c665b344c7`
* [Inputs](evidence/repair_targets_20261221/inputs.sha256) `cbfddf5eb3bfc2369a941628a8389cb11018202c4b5ec555a601865b3f3a5e14`
* [Outputs](evidence/repair_targets_20261221/outputs.sha256) `1cc239dc6644ad83d7585b21d03ec4d432caaaa8ed7694aa6d1be02d1b09f68e`
* [Order 14](evidence/repair_targets_20261221/followup.sha256) `17cbae83ce622f8c8e927d61ce282877c35ccbe83d0b5737059cc03572a9d5e9`

**21 December 2026, post-audit proof drafts.** [Repair comparison](evidence/NOTE_2026-12-21_REPAIR_COST.md),
[sparse edits](evidence/NOTE_2026-12-21_SPARSE_EDITS.md) and
[moment prices](evidence/NOTE_2026-12-21_MOMENT_PRICES.md).
The following SHA-256 digests identify the proof texts. No numerical
run or status promotion accompanies this update.

* `NOTE_2026-12-21_MOMENT_PRICES.md`
  `9f4b5af7511cc779d05b7e649bbe101ddd96705e35cf0d424660cd32040000c5`
* `NOTE_2026-12-21_REPAIR_COST.md`
  `7cd5ace880863772a24e209b9df9599dda4f9a590884505ef5f76d6009053a89`
* `NOTE_2026-12-21_SPARSE_EDITS.md`
  `bc297e36c47f3d910bd9586bfcac1be8d97d60f405844c7cead0202ccbd2fa99`

* 20 December 2026. [Family 386 and applications](evidence/NOTE_2026-12-20_PREPRINT_DELTA.md),
  [tree comparison](evidence/preprint_delta_20261220/scan.json),
  [exact information thresholds and run history](evidence/preprint_delta_20261220/),
  [corrected record](evidence/preprint_delta_20261220/corrected/values.json)
  and [checksums](evidence/preprint_delta_20261220/SHA256SUMS).
  The 198 targeted checks are in [informed deletion](tests/test_informed_deletion.py),
  [terminal edits](tests/test_completion_repairs.py),
  [posterior noise](tests/test_posterior_noise.py) and
  [query prices](tests/test_parity_prices.py).

* 17 December 2026. [Overlapping edits](evidence/NOTE_2026-12-17_COORDINATED_EDITS.md),
  [a complete example at one vertex](evidence/NOTE_2026-12-17_COMPLETE_PAIRS.md)
  and [an embedding near the minimum](evidence/NOTE_2026-12-17_NEAR_MINIMUM_PAIRS.md).
  [Inputs](evidence/coordinated_edits_20261217/inputs.json),
  [result](evidence/coordinated_edits_20261217/result.json) and
  [110 finite tests](tests/test_coordinated_edits.py).

* 17 December 2026. [Transverse field deletion](evidence/NOTE_2026-12-17_TRANSVERSE_FIELD.md)
  and [finite comparisons](evidence/transverse_field_20261217/) with
  [code](scripts/transverse_field.py) and [67 checks](tests/test_transverse_field.py).
  The table uses the exact hard classes and numerical eigensolves.

* 17 December 2026. [Hard deletion](evidence/NOTE_2026-12-16_SHRINKAGE.md),
  [unique correlations](evidence/NOTE_2026-12-16_UNIQUE_CORRELATIONS.md) and
  [row response](evidence/NOTE_2026-12-17_ROW_RESPONSE.md) with
  [76 numerical checks](evidence/survivor_response_20261217/result.json),
  [inputs](evidence/survivor_response_20261217/inputs.json) and
  [test code](tests/test_survivor_response.py). The research log records a
  post-test typesetting fix.

## 2026-12-17 real pressure and counting

[Guide](evidence/small_c_pressure_20261217/),
[orientation](evidence/NOTE_2026-12-16_SMALL_C_ORIENTATION.md),
[spin covariance](evidence/NOTE_2026-12-16_SPIN_CAVITY.md),
[row covariance](evidence/NOTE_2026-12-16_SPECTRAL_ROW.md),
[pressure limit](evidence/NOTE_2026-12-16_SMALL_C_LIMIT.md),
[rate](evidence/NOTE_2026-12-17_PRESSURE_COUNTS.md),
[planar maps](evidence/NOTE_2026-12-16_PLANAR_SERIES.md),
[spectral equation](evidence/NOTE_2026-12-17_SPECTRAL_BOUNDARY.md)
and [operator estimate](evidence/NOTE_2026-12-16_SIGNING_OPERATOR.md).
[Tests](tests/test_small_c_pressure.py), [first inputs](evidence/small_c_pressure_20261217/initial/inputs.json),
[first run](evidence/small_c_pressure_20261217/initial/result.json),
[final inputs](evidence/small_c_pressure_20261217/inputs.json) and
[112 checks](evidence/small_c_pressure_20261217/result.json).

## 2026-12-16 pressure radius and matching

[Radius draft](evidence/NOTE_2026-12-16_PRESSURE_RADIUS.md),
[matching draft](evidence/NOTE_2026-12-16_MATCHED_PRESSURE_COEFFICIENTS.md),
[first zero](evidence/pressure_radius_20261216/),
[seed](scripts/pressure_zero_seed.py), [interval checker](scripts/pressure_zero_certificate.py),
[inputs](evidence/pressure_radius_20261216/inputs.sha256), [enclosure](evidence/pressure_radius_20261216/interval.json),
[tests](tests/test_pressure_radius_and_matching.py),
[test inputs](evidence/pressure_radius_20261216/checks/inputs.json) and [results](evidence/pressure_radius_20261216/checks/result.json).

## 2026-12-16 pressure coefficients

[Draft](evidence/NOTE_2026-12-16_PRESSURE_SERIES.md), [calculation](scripts/pressure_series.py),
[inputs](evidence/pressure_series_20261216/inputs.sha256) and [exact table](evidence/pressure_series_20261216/coefficients.json)
from the existing orbits. See also the [independent tests](tests/test_pressure_series.py),
[check inputs](evidence/pressure_series_20261216/checks/inputs.json) and [37 checks](evidence/pressure_series_20261216/checks/result.json).

## 2026-12-16 sparse sample universality

[Analytic draft](evidence/NOTE_2026-12-16_SPARSE_SAMPLE_UNIVERSALITY.md), [test source](tests/test_sparse_sample_universality.py),
[staged hashes](evidence/sparse_sample_universality_20261216/inputs.json) and [49 checks](evidence/sparse_sample_universality_20261216/result.json)
for skipping and restoring columns, penalized splits, the
row change in the log partition, exceptional sets and the
entropy estimate for sparse samples.

## 2026-12-16 observing the rows

[Draft](evidence/NOTE_2026-12-16_GAIN_FROM_OBSERVING_ROWS.md), [test source](tests/test_gain_from_observing_rows.py),
[staged hashes](evidence/gain_from_observing_rows_20261216/inputs.json) and [60 checks](evidence/gain_from_observing_rows_20261216/result.json)
for the information gain identity, curvature, one-sided tails,
independent flips, projected knots and threshold rewards.

## 2026-12-16 mean absolute fields

[Draft](evidence/NOTE_2026-12-16_FOLDED_TRANSFER.md), [test source](tests/test_folded_transfer.py),
[staged hashes](evidence/folded_transfer_20261216/inputs.json) and [61 checks](evidence/folded_transfer_20261216/result.json)
for the variance path, the unequal fields at a winner and
two-spin Gaussian comparisons. The two-spin integrations are
numerical checks. Equation (13) is analytic.

## 2026-12-16 row remainder

[Analytic draft](evidence/NOTE_2026-12-16_ROW_REMAINDER.md), [staged hashes](evidence/row_remainder_20261216/inputs.json)
and [58 checks](evidence/row_remainder_20261216/result.json) for the cut excess,
one-dimensional slope measures, normal density and comparisons
with the marked game. The [research log](RESEARCH_LOG.md#live-comparison)
records the initial normalization error in the test.

## 2026-12-16 marked row

[Result and replay](evidence/marked_row_20261216/) for every transfer fraction at
two rates. The [integer histogram](evidence/marked_row_20261216/counts.npz),
[manifest](evidence/marked_row_20261216/SHA256SUMS) and [52 checks](evidence/marked_row_20261216/checks/result.json)
support the finite claim. Regenerate the intermediate graph from
the two stored class tables only if the transition law is needed.

## 2026-12-16 cut comparison

The [draft](evidence/NOTE_2026-12-16_CUT_COMPARISON.md) and [finite checks](tests/test_cut_comparison.py)
use the [staged files](evidence/cut_comparison_20261216/inputs.json)
listed with their hashes. [Results and command](evidence/cut_comparison_20261216/result.json)
cover the algebra and examples at finite orders.

## 2026-12-16 random restrictions

The [sampling draft](evidence/NOTE_2026-12-16_MASKED_FIELDS.md)
has a [standard library calculation](scripts/masked_fields.py)
for the four rows of §4. The [staged inputs](evidence/masked_fields_20261216/inputs.json)
and [test output](evidence/masked_fields_20261216/result.json)
cover the integer inequalities and finite checks. Reproduce the
constant comparisons with `python3 -B scripts/masked_fields.py`.

## 2026-12-16 deletion games

The [second experiment](evidence/early_flips_20261216/) has 210
exact first-round values and 76 compact records for 26,255,360
continuations through order 32. The [public manifest](evidence/early_flips_20261216/SHA256SUMS)
covers the reports, replay inputs, checks and compact records.
The raw binary files are local under `evidence/early_flips_20261216/data/`
with [CPU](evidence/early_flips_20261216/runs/cpu.outputs) and
[V100](evidence/early_flips_20261216/runs/gpu.outputs) hashes.

[Results, formats and replay](evidence/deletion_game_20261215/) cover
exhaustive noisy signings through order ten, matched searches and
independent scoring up to order 32. The [manifest](evidence/deletion_game_20261215/SHA256SUMS)
covers the public data. The 36 optional pilot arrays are retained
locally with [hashes](evidence/deletion_game_20261215/runs/scoring.outputs).
See the [research log](RESEARCH_LOG.md#live-comparison) for proof
drafts and the [checkpoint record](RESEARCH_LOG.md#last-major-checkpoint).

## 2026-12-14 branch integration

The [integration record](evidence/branch_integration_20261214/README.md)
lists the merge parents, backup and checks. All branch histories are on
`main`. The [November parity review](evidence/parity_ceiling_20261111/REVIEW_2026-11-13.md),
[quartic witnesses](evidence/NOTE_2026-11-12_QUARTIC_RESONANCE.md),
[phase model](evidence/NOTE_2026-11-13_PALEY_PHASE_MODEL.md),
[matching notes](evidence/NOTE_2026-11-15_RANDOM_MATCHING_CRYSTALS.md)
and [order-16 experiments](evidence/seidel-quadratic-limit-scratch-2026-11-04/INTEGRATION_STATUS.md)
retain their individual scopes.

The [six speculative files](evidence/quarantined_branch_work/speculative_conditional_notes/README.md)
and [318 superseded files](evidence/quarantined_branch_work/superseded_experiments/README.md)
are available with per-file digests. Their historical tests and claims have
no authority over the global proof registry.

## Retired research autopilot

The self-steering `research_autopilot.py` controller and its task/dispatch
variants are retired as a dead-end orchestration path. They caused stale
worker state, duplicated finite searches, and did not establish a new
mathematical implication. The controller is absent from the active checkout;
its historical commits remain reachable only for provenance.

Do not restart or recreate that controller, its Ollama/task-row state, or its
detached linked worktree. New computation must use an explicit implication,
host-sized worker budget, scoped evidence directory, and reviewed handoff.
The reusable `src/workers.py` module is retained: it enforces CPU fan-out and
oversubscription checks for independently scoped scripts, but it is not an
autopilot and does not select research goals.

## 2026-09-06 broad CPU/GPU checkpoint

The [campaign package](evidence/original_mo_broad_campaign_20260906/README.md)
contains four compressed archives with full scripts, retained inputs/raw
data, profiles, witnesses and replay instructions. Its
[manifest](evidence/original_mo_broad_campaign_20260906/manifest.json)
pins every archive hash, size, extraction root and count scope. The CPU-v1
log-loss caveat, older V100 input bank, rejected OpenCL diagnostics, and
heuristic/exhaustive distinction are explicit. The archives are inside the
repository, so the full-worktree milestone backup includes them along with
the preceding reviewed strict-1/pi result and the rest of the research.

These finite certificates and nonexhaustive searches do not close the
original convergence problem or identify its limit value.

## NUKA ROCm capability, 2026-09-11

Current role correction, 2026-09-13: Horus has replaced Lucky as the DNS-only
node. Horus is excluded from research compute dispatch. Older inventories
that name Lucky in this role are historical; the compute nodes remain
Soulkiller, NUKA, Jellyfin, and Orin, subject to live availability checks.

NUKA now has a ROCm 10.0 runtime with a dispatchable Radeon RX 9070 XT
(`gfx1201`), verified by `rocminfo` and a compiled HIP full-cube parity
scorer.  `rocm-smi` can still report no initialized driver under its WSL
environment; do not use that warning alone to classify the GPU unavailable.
For the current order-28 exact scorer, the 16-thread CPU implementation
(0.11 seconds) beat HIP (0.14 seconds), with both returning `Phi=90` for the
same retained block.  Allocate NUKA's GPU only to a larger compatible kernel
that benchmarks faster; use its CPU threads for current exact replays.

## 2026-09-05 route-neutral reset

The user requested that faulty bookkeeping and unsupported assumptions be
branched off, while retaining valid mathematics and returning attention to
the original convergence question. Nothing in this reset proves or
disproves the parked lemmas.

| Historical branch name | Commit | Preserved state |
| --- | --- | --- |
| `archive/2026-09-05-paley-research` | `ad8c6920412af0b3c23629afe2a9e95060c5471e` | Complete pre-reset residual checkout, including all 48 dirty files, scoped corrections through 15.775, diagonal proofs, source, tests, and receipts |
| `archive/2026-09-05-main-local-edits` | `c2e13218cceb7e1fb36de8f2625bf4c4a7c0a606` | Separate original main checkout at `cf32d21` with its 22 pre-existing dirty files |

The old `residual/p13-u6-common-moments` tip is preserved at
`a25fe0ab81830438832ec7e581257f257dbe1c5d`. The first archive includes
its subsequent uncommitted work. No reviewed material was silently dropped.
The two compatible housekeeping changes from the second archive are
retained on main; stale documentation expectations are not restored.

Read an exact old document without switching the working tree:

```sh
git show ad8c6920412af0b3c23629afe2a9e95060c5471e:HANDOFF.md
git show ad8c6920412af0b3c23629afe2a9e95060c5471e:GOAL.md
git show c2e13218cceb7e1fb36de8f2625bf4c4a7c0a606:pytest.ini
```

## What is parked

The old mandatory research plans and duplicated Paley layer ledgers are
off main's canonical entry documents. In particular, the following claims
must not be used:

- The original limit closes **if and only if** the E1/bi-tight ledger closes.
- Residual (ii) is a necessary lemma for every solution of the MO question.
- Closing residual (ii) automatically supplies every missing entry bridge.
- An asymptotic optimum claim and a uniform gap-two claim are interchangeable.
- The current two-ray or diagonal-skew constructions are the only allowable
  ways to prove convergence.

Valid scoped local theorems, exact certificates, counterexamples, and
conditional reductions remain available on main. The long `solution.md`,
package, and proposition audit are reference collections, not instructions
to resume a route. Retractions remain explicitly labelled. No blanket
claim is made that every historical proof has been freshly reviewed.

The [corrected ledger](evidence/PROPOSITION_DEDUP_AUDIT_2026-08-30.md)
and [proof collection](solution.md) retain the `OPEN_RETRACTED_REDUCTION`
labels for 15.678 and 15.684. The signed transport of 15.721 supersedes
their boundary role. In the optional Paley diagnostics,
`residual_ii_bounded_even_k_le_4p_minus_2_closed=True` covers a bounded
range only. The larger even orders keep `residual_ii_full_closed=False`.

## Unambiguous terminology

For a Paley reference `C_p` of order `n=p^2+1`, let
`delta_p = Phi(C_p) - m_n >= 0`.

The literal `delta_p <= 2` for every prime `p >= 5` fails at
[orders 26 and 50](evidence/NOTE_2026-09-19_PALEY_P2_CLUSTER.md).
An eventual bound of two would imply `delta_p = o(p^3)`, which is
asymptotic reference optimality. The exact reference score and
ratio-dense orders would then give a limit of `1/2`.
The [December draft](evidence/NOTE_2026-12-12_STRICT_UPPER.md) would
exclude even this weaker assertion. Neither asymptotic condition is known
necessary for convergence without specifying its value. Check the explicit
formula before reusing historical `E1` notation. It has several meanings.

Legacy `main_L_from_e1` fields are route-local implication diagnostics,
not global status. The authoritative original-problem registry is
`src/original_mo_status.py`. A reviewed proof through another route may
settle the original question even while every parked Paley lemma is open.

## NUKA ROCm stack audit and reduction pathology, 2026-09-12

The nuka cupy wheel (`amd_cupy-13.5.1`) is ROCm 7.2.4-locked: it hard-links
`libamdhip64.so.7`/`librocblas.so.5` from `/opt/rocm/lib`, and
`LD_LIBRARY_PATH=/opt/rocm/core-10.0/lib` does not change the loaded runtime
(`runtimeGetVersion` 71526333). ROCm 10.0 IS installed
(`/opt/rocm/core-10.0`, full toolchain) and works via compiled HIP/hipBLAS
(wide sgemm `(256x18)@(18x2^18)` = 0.766 ms/call, 1577 GMAC/s); no ROCm-10
cupy wheel is published, so cupy cannot use it. Full-array cupy reductions on
the 7.2 stack are 100-450x slow on gfx1201 (max/sum/argmax over 67M f32:
75-284 ms vs ~1 ms on the V100); two-stage row reductions are fast
(0.62 ms). Use the two-stage pattern or hipcc for nuka GPU work. See
`evidence/NOTE_2026-09-12_NUKA_STACK_AND_LIFT_CAMPAIGN.md`.
