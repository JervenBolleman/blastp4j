# The experiments remeasured at forty-two rounds

Most of this project's experiments were decided on three round-pairs per cell. `measurement-power.md`
works out what three rounds can see: with σ₁ ≈ 2.02% per round-pair, a three-round 99% interval is about
±3%, so an experiment worth ±1% was a coin flip and an experiment worth ±3% could be missed. This note is
the audit. Thirteen past experiments were dispatched again at forty-two round-pairs per cell, one run at a
time, and this is what they actually bought.

The statistic is the paired difference per round, `D = 100·(code_round − ref_round)/ref_round`, reported as
mean ± 2.576·sd/√N. The margin is δ = ±1.5%. **Flat** means the whole 99% interval lies inside the margin;
it is a positive claim, not a failure to find anything. The sd is reported with every cell because a cell
far above σ₁ is a contaminated host rather than a result.

x86-64 jobs land on whatever model the pool gives them and usually do not pool, so an x86 row is often
N=14 from one job; aarch64 is uniformly Neoverse-N2 and pools to N=42. Where all three x86 jobs landed on
one model the row says N=42.

## Verdicts

| # | commit | what it did | run | aarch64 full | aarch64 fast | verdict |
|---|--------|-------------|-----|--------------|--------------|---------|
| 1 | `7f0c771` | force the inlining of the compressed scan | 46146673433 | −0.40% flat | **+2.01% [+1.11,+2.92]** | revert was right; the figure was not |
| 2 | `05727b5` | the compressed scan a vector at a time | 46162296801 | −0.00% flat | **−1.96% [−2.82,−1.10]** | keep was right |
| 3 | `f8ba9e9` | a presence bit per cell | 46176296014 | +0.03% (structural null) | not measurable | settled instead by `ef50949` below |
| 4 | `ad222c6` | the scan in two passes, 8 ahead | 46186946642 | −0.20% flat | **−2.25% [−3.52,−0.98]** | keep was right |
| 5 | `1d211d2` | the scan's cells 16 ahead | 46257181460 | −0.11% flat | +0.03% [−0.91,+0.97] | 8→16 bought nothing |
| 6 | `a9c6886` | score-only rows 8 after, not 4 | 46270096084 | +0.03% [−0.26,+0.31] | +0.12% [−1.10,+1.33] | 4→8 bought nothing |
| 7 | `dfb86fb` | the cell loop out of line | 46303112150 | **−0.38% [−0.69,−0.08]** | +0.20% flat | keep was right, and aarch64-only |
| 8 | `d5b3500` | the best offset by arithmetic | 46321671090 | −0.40% [−1.27,+0.47] | +0.10% flat | branchless bought no time |
| 9 | `cdd4447` | raise the inlining cutoffs | 46340810134 | **+2.76% [+2.03,+3.49]** | **+5.22% [+4.56,+5.89]** | revert was right; cost twice what was measured |
| 10 | `928b663` | the batch scan reads entries as chars | 46361589167 | **−1.84% [−2.14,−1.54]** | not measurable | keep was right; worth twice its credit |
| 11 | `74913e7` | row and scoreRows mask themselves | 46376777388 | +0.01% [−0.27,+0.29] | −0.10% flat | masking bought nothing |
| 12 | `dea7479` | C3: the table base in a register | 46399075754 | −0.03% [−0.80,+0.74] | +0.13% [−0.44,+0.70] | the revert was made on noise |
| 13 | `2452b8e` | the extension shifts, no rowOfQuery array | 46288414459 + 46430660988 | **−0.93% [−1.19,−0.67]** (N=84) | +0.02% flat | keep was right |

Four keeps vindicated, two reverts vindicated, five changes that bought nothing. The error of the old
three-round readings has no consistent direction: it understated rows 9, 10 and 13 and invented rows 5, 6, 8,
11 and 12 out of noise.

## The cells that are not what they look like

**Row 3 is a structural null.** `f8ba9e9` is a fastblastp-only change, and the harness of its era cannot
pair fastblastp, so its full-search cell measures code the change cannot reach. The original −1.90% was
noise read off a cell with nothing in it. The question was answered instead by removing the presence array
from HEAD (`ef50949`, run 46246833229): **+4.70% [+3.95, +5.45]** on the N2 fast cell, so the array earns
its place several times over. Locally the same removal costs only +1.78% — a 6 MB L3 hides what 1 MB of
L2 per core does not.

**Row 10 is not.** `928b663` changes `BatchWordFinder`, which `BlastpSearch.prelim(List, pool, tasks)`
reaches from `cli/Blastp.java` for every batch of more than one query, so blastp4j's own cell measures it.
Only the fast pair is missing, and the original record has no fast figure either.

**Row 13 was dispatched twice, and only half of it replicated.** The first run gave −1.03% [−1.41, −0.65]
on the N2 and +1.18% [+0.12, +2.25] on an EPYC 9V74, both intervals excluding zero: an apparent split by
architecture. The second run landed on a 9V74 again and gave **+0.29% [−0.19, +0.76]** there — flat — while
the N2 repeated at −0.82% [−1.18, −0.47]. Pooled over both runs: N2 full **−0.93% [−1.19, −0.67]** at
N=84, 9V74 full +0.73% [+0.12, +1.35] at N=28.

So the aarch64 gain is real and repeatable, and the x86 regression is not of the size first seen; the
pooled x86 figure still clears zero but is carried by the first run. Both pooled estimates lie inside the
±1.5% margin, which is the honest summary: a change that is significantly good on aarch64 and
significantly but immaterially bad on one x86 part. A single marginal cell that just clears zero is the
one result in this campaign that a second dispatch was needed to read, and it is worth remembering that
+1.18% [+0.12, +2.25] looked like a finding.

**`identical=False` on rows 1–8 is not a regression.** Only `fast` and `fastref` differ from BLAST+'s
blastp-fast, and they differ on *both* sides, with `jvm` and `ref` identical in every round: the
2026-11-08-era inexactness of fastblastp on the proteome query set. Checked in the job logs each time, not
assumed. Rows 9, 10 and 13 are `identical=True` throughout.

## What the counters say about the four that bought nothing

The campaign dispatches `diagnostics=false`, but each job checks out the commit's own
`bin/compare-blastp.sh`, and the `DIAGNOSTICS` gate was added only in `f8612a4`. Every commit measured
here predates it, so the old script ran its perf pass regardless — one whole search per system, `ref`
included. Every campaign run therefore carries paired code-versus-reference counters that nobody asked
for. N=1 per job; values print to one decimal in G units, so branch-misses near 5G quantise at about 2%.

**Row 5, AHEAD 8→16: nothing moved.** Across six jobs, instructions −0.21% to +0.49%, branches −0.87% to
+0.34%, branch-misses −0.76% to +1.79%, with no consistent sign in any counter. Touching the first entry
sixteen positions ahead instead of eight does not change what the machine does. The change is invisible,
not merely time-neutral.

**Row 6, score-only rows 8 after instead of 4: work removed, no time saved.** Instructions fell in all
four jobs (−0.35, −0.40, −0.79, −0.92; mean −0.61%) and branches in all four (mean −0.38%), while cycles
sat at +0.14% and wall time was flat. About 0.6% of every instruction the search executes was genuinely
deleted and bought nothing, so those rows were not on the critical path.

**Row 8, the best offset by arithmetic: a trade, not a win.**

| job | instructions | cycles | branches | branch-misses | stall_frontend | stall_backend |
|-----|--------------|--------|----------|---------------|----------------|---------------|
| arm-1 | −1.61% | −1.95% | **−4.39%** | **−9.26%** | **−8.62%** | **+10.07%** |
| arm-2 | −1.70% | −2.57% | **−4.75%** | **−9.26%** | **−7.71%** | **+5.62%** |
| arm-3 | −1.63% | −1.67% | **−4.29%** | **−9.26%** | **−5.64%** | **+6.08%** |
| x64-3 (AVX-512) | +2.95% | +1.27% | +4.65% | +0.00% | – | – |

On the N2 the branch genuinely went away: branches −4.4%, branch *misses* −9.3%, frontend stalls −6 to
−9%, all three jobs agreeing closely. The backend ate exactly that. On arm-1 the frontend gave back
55.7 → 50.9G stall cycles while the backend took 201.5 → 221.8G — about twenty gigacycles each way.

These perf-stat cycles read −1.7 to −2.6% on aarch64 while the forty-two-round timing for the same cell
reads −0.40% [−1.27, +0.47]. The timing is the verdict; the perf figure is one search per job. The gap is
itself the finding: aggregate user-mode cycles summed over threads fell while wall time did not, which is
the shape of a saving that is off the critical path.

On the AVX-512 Xeon every sign flips. One sample, so it settles nothing, but it is the only counter
evidence that the branchless form may cost on the 512-bit build, and it is the one thing here worth a
deliberate measurement.

**Row 12, the table base in a register: nothing, in time or in counters.** Three N2 jobs give instructions
−0.18%, +1.86%, −0.41% and cycles +0.50%, +2.71%, −0.70%; the arm-1 job is an outlier in every counter at
once (+8.82% backend stalls), which is a contaminated host, not an effect. The two x86 jobs sit at ±0.13%
on instructions. Nothing here is a signal, which matches all six timing cells. This row is the only one
whose original figure (+0.93 / +0.63) led to a **revert** of a change that is in fact neutral: the revert
cost nothing, but its stated reason was noise.

**Row 11, row and scoreRows mask themselves: the largest instruction saving that bought nothing at all.**
On all three N2 jobs, branches −4.56%, −4.74%, −4.77% and instructions −1.38%, −1.56%, −1.35% — one branch
in twenty-one removed from the whole search — while cycles read +1.43%, −0.04%, +1.26% and the
forty-two-round wall time is +0.01% [−0.27, +0.29], the tightest cell in the campaign. The three x86 jobs
show almost nothing in the same counters (branches −0.05% to −0.72%), so the masking is an aarch64 code-shape
change that the N2 executes for free either way.


## What the audit changes

Thirteen experiments, every one decided originally on three round-pairs a cell. Five of them had no effect
at all, one caused a neutral change to be reverted, and two reverts were right for reasons twice the size
of the figure that prompted them. The three-round error has no direction: it manufactured effects and it
hid them, in roughly equal measure.

The counters add something the clock cannot. Four of the five changes that bought no time did measurable
work: row 6 deleted 0.6% of all instructions, row 8 deleted 9.3% of all branch misses, row 11 deleted
4.7% of all branches. None of it was on the critical path. On the N2 this search is not instruction-bound,
and a change that removes instructions or branches is not thereby an optimisation — which is the general
lesson, and worth more than any single row above.

Two tuning constants are left where a remeasure says they are equivalent to their old values: `AHEAD` is
16 where 8 was equivalent, and ExRows takes score-only rows from 8 after where 4 was equivalent. Reverting
a constant to a value that is merely equivalent buys nothing either, so both stand; the later 2-row
experiment (`cac2447`, reverted in `8290c0b`) has not been remeasured and is the open question there.
