# blastp's `erfc` drops a polynomial coefficient: E-values wrong by up to 6e-7

> **Status.** Reported to the BLAST+ team, who will fix this in BLAST+ 2.19. The note is kept here as
> written, so that it still describes 2.17.0, the release everything in this repository is measured against.

`src/algo/blast/core/boost_erf.c` gives the `0.5 <= z < 1.5` branch of `ErfImpl` a seven-coefficient denominator and
evaluates only six of them. `Q[6] * (z - 0.5)^6` is left out, so `ErfC(z)` is off by up to 1e-7 relative for
arguments in that range -- too large towards the top of it -- and exact outside it. The four other branches of the
function use every coefficient they declare.

`BLAST_SpougeStoE` calls it twice, and the subject factor it builds from the result cancels when the subject is
shorter than `a * score + b`, which multiplies the error. Gapped protein E-values are then wrong by up to about 6e-7
relative.

## The code

    /* src/algo/blast/core/boost_erf.c, ErfImpl */
    if(z < 1.5) {
        static const double Y = 0.405935764312744140625;
        static const double P[] = {...six...};
        static const double Q[] = {1.0,
                              1.84759070983002217845,
                              1.42628004845511324508,
                              0.578052804889902404909,
                              0.12385097467900864233,
                              0.0113385233577001411017,
                              0.337511472483094676155e-5};     /* <- never used */

        double x = z - 0.5;
        double p = ((((P[5] * x + P[4]) * x + P[3]) * x + P[2]) * x + P[1]) * x + P[0];
        double q = ((((Q[5] * x + Q[4]) * x + Q[3]) * x + Q[2]) * x + Q[1]) * x + Q[0];

        result = Y + p / q;
        result *= expl(-z * z) / z;
    }

Boost's own `erf_imp` evaluates this `Q` with `tools::evaluate_polynomial(Q, x)`, which uses all seven. The comment
above the coefficients in `boost_erf.c` still states the accuracy of the full approximation: "Max Error found at
double precision = 4.841816e-17".

## Minimal reproducer, no BLAST needed

`tools/erfc-branch/erfc-branch.c` is that branch alone, as written and with `Q[6]`, against the C library's `erfc`:

    gcc -O2 -o erfc-branch tools/erfc-branch/erfc-branch.c -lm && ./erfc-branch

           z         erfc(z) (libm)    as written     with Q[6]    dropped/q
      0.5000 4.7950012218695348e-01     -1.11e-16     -1.11e-16     0.00e+00
      0.7500 2.8884436634648486e-01     -3.57e-11     +0.00e+00     5.28e-10
      1.0000 1.5729920705028513e-01     +1.13e-09     +0.00e+00     2.23e-08
      1.2500 7.7099871743541770e-02     +2.03e-08     -2.22e-16     1.73e-07
      1.3750 5.1829927217909674e-02     +5.08e-08     +2.22e-16     3.63e-07
      1.4375 4.2059393943539934e-02     +7.51e-08     -1.11e-16     5.02e-07
      1.5000 3.3894853524689274e-02     +1.07e-07     +0.00e+00     6.77e-07

With `Q[6]` the branch is right to the last bit across its whole range; without it the error grows as `x^6` to 1e-7
at the top. Arguments in `(-1.5, -0.5]` carry the same absolute error, through `2.0 - ErfImpl(-z, invert)`. The
relative error in `erfc` is smaller there, since `erfc` is close to 2, but it still reaches about 1e-9 in an
E-value.

## What it does to an E-value

`BLAST_SpougeStoE` (`src/algo/blast/core/blast_stat.c`) computes

    P_n_F = ErfC(-n_F / sqrt(2.0)) / 2.0;
    p2 = n_lj_y * P_n_F + sqrt_vj_y * const_val * exp(-0.5*n_F*n_F);

where `n_lj_y = n - (a*y + b)`. When the subject is shorter than `a * score + b` -- a short subject with a good score
-- `n_lj_y` is negative and the two terms of `p2` nearly cancel, so the relative error in `P_n_F` is multiplied by
the cancellation, about 7 at the worst. The same holds for the query factor `p1`.

One query, one subject, no database:

    blastp -query src/test/resources/queries/titin.fasta -subject tools/erfc-branch/case/Q63518.fasta \
        -outfmt 11 -out out.asn

UniProtKB/Swiss-Prot `Q8WZ42` (titin, 34,350 residues) against `Q63518` (621 residues) gives 260 HSPs, 60 of which
have their subject-side `ErfC` argument inside the broken branch. The worst is the HSP of raw score 500, whose
argument is 1.49888:

    blastp (out.asn, e_value)   1.20331987866410990e-55
    with Q[6]                   1.20332062342997248e-55     +6.19e-07

Read the E-value out of the archive, not out of `-outfmt 6` or 5: they print two and six significant digits, and the
error is in the seventh. Reproducing the branch as written, reflection included, reproduces blastp's own value for
every one of the 260 to a median of 6.7e-16 and at worst 4.7e-15 -- double rounding, and nothing left over.

## How it was found, and how far it reaches

Found from a single E-value that a reimplementation of blastp printed as `3.55e-45` where blastp prints `3.54e-45`,
for titin against `Q63518` in a search of Swiss-Prot 2026_03 (575,748 sequences, 209,017,843 residues). The two
values are 3.54500013112241300e-45 and 3.54499996829235034e-45, and the tie of `%.2e` at 3.545e-45 lies between them:
blastp is 8.9e-9 below it, the correct value 3.7e-8 above.

The reach was measured on that search, with the E-values of 1,197 HSPs of titin read at full precision from a
`-outfmt 11` archive and compared with the formula evaluated with the C library's `erfc`:

| Subject factor | HSPs | largest relative difference | median |
|---|---:|---:|---:|
| does not cancel (`n_lj_y > 0`) | 999 | 1.8e-9 | 1.1e-15 |
| cancels (`n_lj_y < 0`) | 103 | **6.2e-7** | 5.1e-15 |

and within the second group the difference rises monotonically with the cancellation. The 1.8e-9 of the first group
is the reflection for a negative argument, and its median shows that most of that group never enters the branch at
all.

Inverting the formula for `P_n_F` recovers blastp's own `erfc` at 86 arguments: its deviation from the C library's is
1e-16 below z = 0.5, rises smoothly to 1.04e-7 at z = 1.495 and is 1e-16 again above 1.5 -- the shape of a dropped
`x^6` term in that branch and nowhere else. Every one of the 86 is reproduced to its last digits by the branch as
written.

Everything else in the formula was checked and is not involved: lambda and K agree to 1.2e-15 (through the bit score,
which does not use `erfc`), the database length agrees, `a`, `b`, `Alpha`, `Beta`, `Sigma` and `Tau` come from the
same table rows through the same formulas, and `s_AdjustEvaluesForComposition` is not reached, since
`compositionTestIndex` is `options->unifiedP`, which the default options never set (the structure is `calloc`ed in
`BlastExtensionOptionsNew`), so `pvalueForThisPair` stays at -1 and the adjustment is skipped.

## Why it is worth fixing anyway

No E-value moves by enough to change a biological conclusion: 6e-7 relative is far inside the accuracy of the
statistics themselves. Two reasons to fix it regardless.

* `BLAST_SpougeEtoS` bisects on `BLAST_SpougeStoE` to get the cutoff score a hit needs to be saved
  (`BlastHitSavingParametersUpdate`, `BlastInitialWordParametersNew`). That result is an integer, so an error of 1e-7
  in the E-value can move it by one where the bisection sits on a boundary, and a cutoff that moves by one changes
  which alignments are reported, not just how they are printed. We have not observed that happening; it is a
  consequence of the same error that would be invisible until it bit.
* It makes blastp's output impossible to reproduce exactly without copying the mistake, which is how we came to look.

The fix is one term:

    double q = (((((Q[6] * x + Q[5]) * x + Q[4]) * x + Q[3]) * x + Q[2]) * x + Q[1]) * x + Q[0];

## Environment

* BLAST+ 2.17.0 (`blastp: 2.17.0+`, Package: blast 2.17.0, build Jul 1 2025 08:59:18), the released Linux x86-64
  binary, on Fedora with glibc 2.44 (i7-6700HQ); the reproducer built with gcc 16.2.1.
* `boost_erf.c` as it stands in `ncbi/ncbi-cxx-toolkit-public` master. The released 2.17.0 binary behaves as that
  source says: its own E-values are reproduced to 5e-15 by the branch as written, and not by the corrected one.
* Default options throughout: BLOSUM62, gap 11/1, word size 3, threshold 11, `-comp_based_stats 2`, `-evalue 10`.
  Note that the released binary's `BLAST_ErfC` is a tail call to the C library's `erfc` -- it is the separate `ErfC`
  of `boost_erf.c`, which `blast_stat.c` includes through `boost_erf.h`, that the Spouge correction calls.

## Files

| Path | What it is |
|---|---|
| `tools/erfc-branch/erfc-branch.c` | the branch alone, as written and with `Q[6]`, against the C library's `erfc` |
| `tools/erfc-branch/case/Q63518.fasta` | the 621-residue subject of the `blastp` case |
| `src/test/resources/queries/titin.fasta` | its query, UniProtKB `Q8WZ42` |
