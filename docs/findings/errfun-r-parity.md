# `binned-qual` and `noqual` match R end to end

**Verdict:** with dada2-rs fitting its own error model, `--errfun binned-qual`
and `--errfun noqual` reproduce R DADA2's tables exactly: the forward, reverse,
merged and chimera-free tables, cell for cell. Before
[#434](https://github.com/HPCBio/dada2-rs/pull/434), 16 reads on a NovaSeq
run came out differently. The cause was rounding in two lines of our error
functions, and #434 now does that arithmetic the way R does
([#120](https://github.com/HPCBio/dada2-rs/issues/120)).

| dataset | errfun | dada2-rs | `trans` cells that differ (F / R) | dada F / dada R / chimera-free tables |
|---|---|---|---|---|
| NovaSeq 6000 soil 16S, 30 samples, pooled | `binned-qual` 2,11,25,37 | before #434 | 80 / 1 | 21 / 2 / 18 cells differ, **16 reads moved** |
| same | same | R's `makeBinnedQualErrfun` via `--errfun external` (control) | 0 / 0 | **identical** |
| same | same | #434 | 0 / 0 | **identical** |
| MiSeq, 362 samples, pooled | `noqual` | before and after #434 | 0 / 0 | **identical** (2,790 / 2,205 / 788 ASVs) |

The reference is R 4.6.2 with dada2 1.42.0 on x86-64, from the
`tada:r4.6.2-dada2-1.42.0` image. Both sides learned errors from the same
filtered reads and training samples, with input in byte order because pooled
tie-breaks follow input order ([#260](https://github.com/HPCBio/dada2-rs/issues/260)).
No R model was pinned into our `dada`. The earlier NovaSeq check
([#371](https://github.com/HPCBio/dada2-rs/issues/371)) did pin one, so this is
the first check in which dada2-rs also fits the model.

This is a fidelity result: it shows the port does what R does. It says nothing
about whether either error function is the right one for a dataset; see
[Binned quality scores](binned-quality.md) for that.

## The residual came from the error function

The control arm decides it. Running R's own `makeBinnedQualErrfun` inside our
self-consistency loop through `--errfun external` gave identical tables. That
leaves our error function as the only source, because the loop, denoising,
merging and chimera removal all ran unchanged. (Doubles are written with
`%.17g` so the external matrix survives the round trip; R's `write.table`
default of 15 digits does not.)

Our function differed from R's in two places, each by about one unit in the
last place:

| where | dada2-rs before | R |
|---|---|---|
| diagonal, all errfuns | `((1 − a) − b) − c` | `1 − colSums(...)` = `1 − ((a + b) + c)` |
| `binned-qual` interpolation between anchors | `lo·(1 − t) + hi·t` | `seq(lo, hi, length.out = n)` = `lo + k·by`, with exact endpoints |

A 1e-16 difference would normally vanish, but the NovaSeq forward model hits
the 10-round limit in both implementations without converging, so the
difference carries into the final model and moves one ASV's reads. The MiSeq
`noqual` models converge, and their tables matched before the fix.

## R itself differs by platform at this level

Given the same `trans`, `noqual` and `binned-qual` are now bit-identical to R
on arm64 in every cell of five inputs: R's `sam1F`, MiSeq SOP forward and
reverse, NovaSeq soil, and pseudocount 0.5. On x86-64, 1–3 diagonal cells per
matrix still differ by at most 1.1e-16. R's `colSums` sums in 80-bit `long
double` on x86-64 and in `double` on arm64, where
`capabilities("long.double")` is `FALSE`. On x86-64 R, `1 − colSums` equals the
plain-double sum in 98,947 of 100,000 random cases.

We match the arm64 arithmetic and do not emulate x86's 80-bit sums. Chasing one
R platform would mean diverging from another, and those cells moved nothing on
either dataset. This is the same floor described in
[What R parity can and cannot tell you](r-parity-floor-and-ceiling.md).

The diagonal change also reaches the default `loess` errfun. There it moves
diagonals by at most 1.1e-16, and the 20-sample MiSeq SOP tables, pooled and
per-sample, are unchanged.

## A few Q2 calls barely move a NovaSeq run

A run whose data contain a bin the others lack needs that anchor in
`--binned-quals`, so its model gains a segment fitted from very few
observations. On NovaSeq, Q2 is that bin. A standard prep removes it:
`--trunc-q 2`, like R's `truncQ = 2`, truncates at the first call at or below
Q2, and `--trunc-len` then drops the shortened read. Q2 reaches `learn-errors`
only in preps that skip that filter, such as cutadapt alone.

To measure the effect, one quality call was set to Q2 in a random fraction of
the filtered reads of the 30-sample NovaSeq 16S run, with the bases unchanged.
Each arm was rerun pooled with `--binned-quals 2,11,25,37` and compared with
the unmodified reads at `11,25,37`. The baseline chimera-free table has 26,796
ASVs, 215,966 nonzero sample × ASV cells and 1.30 M reads.

| reads with a Q2 call | rates at Q11–37 | chimera-free cells changed | largest changed cell | reads moved |
|---|---|---|---|---|
| none, anchors `2,11,25,37` | identical | 0 | — | 0 |
| 0.01% (318) | ≤ 0.03% | 0 | — | 0 |
| 0.1% (3,157), seed 1 | ≤ 0.03% | 16 | 7 reads | 0.003% |
| 0.1% (3,214), seed 2 | ≤ 0.05% | 55 | 11 reads | 0.009% |
| 1% (31,681) | ≤ 0.08% | 189 | 8 reads | 0.026% |

Every changed cell is small: no cell above 11 reads appeared or disappeared,
and none changed by more than 2 reads. The two 0.1% seeds differ from each
other by 71 cells, more than either differs from the baseline, so at that rate
which reads carry the calls matters more than how many there are. The forward
model hits the 10-round limit in every arm, as in the baseline.

The practical reading: when combining runs, pass the union of the observed
bins, and do not worry about a run that carries a few lowest-bin calls. This
was measured on NovaSeq 16S only. The run is in
`results/2026-12-10-q2-bins-120/` (job 47135).

## How to check

- **In CI:** `tests/errfun_r.rs` checks both functions bit for bit against R
  output stored in `tests/fixtures/errfun_r/`. Putting back either pre-#434
  form fails it: the old diagonal changes 56–78 cells, the old interpolation
  100.
- **Error function alone:** `dev/compare_loess.R` runs R's function on a
  `learn-errors` JSON's `trans` and exits non-zero when any cell differs by
  more than `--tol`. Changing only the pseudocount recorded in the JSON, from 1
  to 5, makes all 624 cells fail, which shows the check can fail. See
  [Checking an errfun against R](loess-r-coverage.md#checking-an-errfun-against-r).
- **End to end:** `dev/concordance/write_reference.R --errfun=noqual|binned-qual`
  writes the R reference tables, and `dev/benchmark/bench_pooled.py
  --errfun-arm` runs the matching R function on both platforms
  ([#433](https://github.com/HPCBio/dada2-rs/pull/433)).

The cluster runs are in `results/2026-12-10-errfun-arms-120/` (jobs 46864,
46865, 46870, 47028 and 47029).

## What this means going forward

- **Any future difference from R on these errfuns is a regression.** Look for
  it in the arithmetic first; neither the loop nor denoising has been involved.
- **Arithmetic order is part of the port.** Where R's result depends on the
  order of a floating-point operation, copy the order. Do not copy a
  platform's precision.
- **Quality-less (FASTA) input is still out of scope.** R disabled that path in
  2017 and it segfaults if reached; dada2-rs support is tracked in
  [#432](https://github.com/HPCBio/dada2-rs/issues/432).
