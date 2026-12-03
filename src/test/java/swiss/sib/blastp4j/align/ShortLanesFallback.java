package swiss.sib.blastp4j.align;

/**
 * The scalar arm of {@link ShortLanes} for benchmarks: {@link GappedAligner#semiGapped} is package-private, and a
 * benchmark outside this package needs it for the extensions whose scores would not fit a 16-bit cell. In production
 * that choice belongs to the caller that already holds both, which is {@code BlastpSearch.LaneStage}.
 */
public final class ShortLanesFallback {
	private ShortLanesFallback() {
	}

	/** {@code semiGapped}'s score, with its {@code aOffset} and {@code bOffset} reported to {@code done}. */
	public static void semiGapped(GappedAligner aligner, byte[] a, int aBase, int m, byte[] b, int bBase, int n,
			boolean reverse, int xDrop, int id, ShortLanes.Done done) {
		final int score = aligner.semiGapped(a, aBase, m, b, bBase, n, reverse, xDrop);
		done.done(id, score, aligner.aOffset, aligner.bOffset);
	}
}
