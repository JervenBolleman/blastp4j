# blastp's output depends on the C library's `qsort`: macOS differs from Linux

> **Status.** Reported to the BLAST+ team, who will fix this in BLAST+ 2.19. The note is kept here as
> written, so that it still describes 2.17.0, the release everything in this repository is measured against.

BLAST+ 2.17.0 `blastp` gives different alignments on macOS (aarch64-macosx) and on Linux (x86-64 and aarch64, which
agree with each other) for the same query, the same subject and the same options. The cause is not floating point: it
is the order in which `qsort` leaves elements that compare equal. glibc's `qsort` is a stable merge sort; Apple's is
FreeBSD's quicksort (Bentley and McIlroy), which is not stable. One `blastp` call on one query and one subject shows
it.

## Minimal reproducer

Two TrEMBL proteins of *Phaseolus vulgaris*, no database to build, one invocation, default options:

    blastp -query V7AVB7.fasta -subject V7D0Z4.fasta -outfmt '6 std'

It prints ten lines on both platforms, of which the sixth differs (columns 3 to 12; the query and subject columns are
cut here):

    glibc (Linux)   23.711  388  285  3   59  437  349  734  6.39e-30  112
    Apple (macOS)   24.422  389  259  2   83  437  347  734  1.91e-32  120

A second, independent pair prints nine lines and moves the *first* of them:

    blastp -query V7BQ25.fasta -subject V7CQY7.fasta -outfmt '6 std'

    glibc (Linux)   40.830  289  163  6  597  878  275  562  1.09e-62  211
    Apple (macOS)   37.465  355  208  8  531  878  215  562  1.30e-59  202

Note that in each pair both alignments end at the same query and subject offset (437/734 and 878/562). That common
endpoint is what brings the two into `Blast_HSPListPurgeHSPsWithCommonEndpoints` together, where only the first
survives.

The four sequences are UniProtKB/TrEMBL `V7AVB7` (719 residues), `V7D0Z4` (776), `V7BQ25` (930) and `V7CQY7` (610).
They are in `tools/qsort-order/tie-case/` of this repository.

### Reproducing the macOS result on Linux

`tools/qsort-order/apple-qsort.c` reimplements Apple's `qsort` (from Apple's Libc `stdlib/FreeBSD/qsort.c` and
`heapsort.c`: Bentley and McIlroy with a recursion depth limit past which it uses heapsort, and an insertion sort
abandoned after `1 + n / 4` swaps when a partition made no swaps). Preloaded into the stock Linux `blastp` binary it
turns the Linux output into the macOS output:

    gcc -O2 -shared -fPIC -o apple-qsort.so tools/qsort-order/apple-qsort.c
    C=tools/qsort-order/tie-case
    blastp -query $C/V7AVB7.fasta -subject $C/V7D0Z4.fasta -outfmt '6 std'
    LD_PRELOAD=$PWD/apple-qsort.so blastp -query $C/V7AVB7.fasta -subject $C/V7D0Z4.fasta -outfmt '6 std'

Both commands above were run against the NCBI-released Linux x86-64 binary; the second one reproduces, byte for byte,
what the released macOS binary prints on an Apple M1. On a full search it does so for the whole output: the first 500
proteins of the *Phaseolus vulgaris* proteome against the whole proteome (28,388 sequences, `-outfmt '6 std btop'`,
55,629 lines) match the macOS run line for line.

## How it was found

The 500-query search above differs on 2 of the 500 queries between the released Linux and macOS binaries (found by a
scheduled macOS job, Apple M1, GitHub Actions run 42301834031):

* `V7AVB7` against `V7D0Z4`: a different alignment, 59-437 / 349-734 (112 bits) on Linux, 83-437 / 347-734 (120 bits)
  on macOS.
* `V7BQ25` against `V7CQY7`: a different alignment (211 bits on Linux, 202 on macOS), which also changes the order of
  7 of that query's hits. Against `V7BSJ2`: the same coordinates and the same score, a different path (BTOP).

## It is not floating point

The composition-based stage rounds an adjusted score matrix for each query/subject pair, which is the obvious place
for a platform's `exp` or `log` to show. Of the 100,366 such matrices in this search, the score closest to a rounding
boundary (x.5) is 8.2e-9 away from it; 2 are within 1e-8 and 75 within 1e-6. The two pairs that differ on macOS are
0.0027 and 0.0003 away from a boundary, orders of magnitude beyond any difference in the last bits of a libm call.

## Which call site

Running both sorts on every `qsort` call and keeping glibc's result shows which call sites see ties in a different
order. Of the 11 `qsort` call sites reached in this search, one does: the sort by start in
`Blast_HSPListPurgeHSPsWithCommonEndpoints`, which orders HSPs by query start, subject start, score and the two ends.
Of its 182,212 calls in this search, 497 come out in a different order. HSPs that are equal on all of those keys can
still differ in their alignment path, or in the seed the traceback started from, and the purge keeps only the first of
them.

## How much rests on the tie order

`tools/qsort-order/reverse-ties.c` keeps glibc's order but reverses every run of equal elements -- the opposite choice
for every tie, an upper bound rather than another platform. With it, 36 of the 500 queries change (80 query/subject
pairs, 161 lines): 62 alignments keep their coordinates and score but take another path, 14 change score (by -34 to
+8 bits), 3 keep their score but move, and one subject gets a different number of HSPs.

## Suggestion

The C standard does not require `qsort` to be stable, so this is not a bug in either C library, and it is not limited
to macOS: musl's `qsort` (Alpine) is a smoothsort and Windows' is not stable either (neither was tested). Two ways to
make the output platform-independent:

1. Make the comparator a total order, by adding a final tie-break that distinguishes any two distinct HSPs (the
   alignment's path, or the seed offsets it started from). This also makes the purge's choice explicit rather than
   incidental.
2. Use a stable sort at this call site.

The first is the smaller change and fixes the cause; the second leaves the order dependent on the comparator's keys
but matches the current glibc behaviour, which is what every published Linux result so far rests on.

## Environment

* BLAST+ 2.17.0 (`blastp: 2.17.0+`, Package: blast 2.17.0, build Jul 1 2025 08:59:18), the released binaries.
* Linux: Fedora, glibc 2.44, x86-64 (i7-6700HQ); the shim built with gcc 16.2.1.
* macOS: Apple M1, the released aarch64-macosx binary (GitHub Actions run 42301834031).
* Default options throughout: BLOSUM62, gap 11/1, word size 3, threshold 11, `-comp_based_stats 2`, `-evalue 10`.
  `-num_threads` makes no difference to any of this.

## Files

| Path | What it is |
|---|---|
| `tools/qsort-order/tie-case/*.fasta` | the four sequences of the two minimal cases |
| `tools/qsort-order/apple-qsort.c` | Apple's `qsort` order, for `LD_PRELOAD` into a Linux `blastp` |
| `tools/qsort-order/reverse-ties.c` | glibc's order with every run of equal elements reversed |
| `docs/blast-determinism.md` | the whole determinism note: platform, threads and query batches |
