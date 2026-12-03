package swiss.sib.blastp4j.align;

import jdk.incubator.vector.IntVector;
import jdk.incubator.vector.ShortVector;
import jdk.incubator.vector.VectorMask;
import jdk.incubator.vector.VectorOperators;
import jdk.incubator.vector.VectorSpecies;

/**
 * Many independent {@link GappedAligner#semiGapped} extensions (BLOSUM62) at once, one per lane of a vector of 8 ints.
 * Each lane computes exactly what semiGapped computes for its extension: the same cells, the same X-drop, the same
 * band, the same best score and end point. Extensions are {@linkplain #submit submitted} to a queue; {@link #step}
 * advances every lane by one row, and a lane whose extension ends reports it and takes the next one from the queue.
 * <p>
 * The lanes share their columns by keeping the DP row in diagonal coordinates: lane l's cell (ai, bi) is in slot
 * {@code k = bi - ai + off}, at {@code k * L + l}. A band follows its diagonal, so the bands of all lanes mostly cover
 * the same slots, and a step over the slots of all bands handles one cell of each lane at once. In these coordinates
 * the cell above (ai - 1, bi) is in slot k + 1 and the diagonal one (ai - 1, bi - 1) in slot k, so a row is computed
 * in place, in increasing k. B's letters are kept in a ring indexed by slot plus row step, so that the letters of all
 * lanes for a slot are one load; only the score matrix is read with a gather. The DP row is a window on the slots,
 * which moves and grows with the bands, and the letter ring grows with their span, so that the buffers stay small:
 * arrays sized for the longest subject are humongous objects for G1, which then grows the heap several times over.
 * <p>
 * Pays where the machine has 8 int lanes with a gather instruction (x86 with AVX2): {@link #AVAILABLE}. Not thread
 * safe: use one per thread.
 */
public final class ShortLanes {
	/** Receives the result of an extension: semiGapped's score and its {@code aOffset} and {@code bOffset}. */
	public interface Done {
		void done(int id, int score, int aOffset, int bOffset);
	}

	/** Scores: the machine's widest short vector, one lane an extension (bin/jvm.options selects AVX-512). */
	private static final VectorSpecies<Short> H = ShortVector.SPECIES_PREFERRED;
	/** Positions and gather indices, at half the lanes: two of these cover one {@link #H}. */
	private static final VectorSpecies<Integer> S = IntVector.SPECIES_PREFERRED;
	/** Lanes: twice what the int-celled lanes had. */
	public static final int L = H.length();
	/** Lanes of {@link #S}; {@code L == 2 * LI}. */
	private static final int LI = S.length();
	/**
	 * Whether to use the lanes: where the preferred vector has at least 8 ints (here a gather is an instruction), not
	 * in a native image (where Graal compiles a gather to scalar loads), and unless {@code -Dblastp4j.gappedLanes=false}.
	 */
	public static final boolean AVAILABLE = IntVector.SPECIES_PREFERRED.length() >= 8
			&& System.getProperty("org.graalvm.nativeimage.imagecode") == null
			&& Boolean.parseBoolean(System.getProperty("blastp4j.gappedLanes", "true"));
	private static final int MININT = GappedAligner.MININT;
	/**
	 * The sentinel at 16 bits, as {@link GappedAligner#MININT} is {@code Integer.MIN_VALUE / 2}. A cell is either
	 * dropped, and holds this, or live, and is at least its floor; with {@code xDrop <= 8180} the floor stays above
	 * it. {@link #fits} is what keeps an extension inside that.
	 */
	private static final short MINSHORT = Short.MIN_VALUE / 2;
	/** BLOSUM62's largest cell, which bounds a score by {@code CELL_MAX * min(m, n)}. */
	private static final int CELL_MAX = 11;
	/** The largest X-drop a 16-bit cell can carry: the floor must stay above {@link #MINSHORT}. */
	public static final int XDROP_MAX = 8180;
	private static final int[] MAT = GappedAligner.Rows.BLOSUM62;

	private final int goe, ext;
	/** The longest A an extension may have. */
	private final int maxA;
	/** The slot of cell (0, 0): diagonal coordinates are {@code bi - ai + off}. */
	private final int off;
	/** The DP row: slots {@code [dpBase, dpBase + dpSlots)}, slot k of lane l at {@code (k - dpBase) * L + l}. */
	private short[] dpBest, dpGap;
	private int dpBase, dpSlots;
	/**
	 * B's letters by lane, in a ring of {@code slots} positions, twice, so that a run of up to {@code slots} positions
	 * from any start is contiguous: lane l's letter for slot k in row step t is at position {@code k + t}. An extension
	 * whose row ai comes at step {@code ai + shift} has letter bi (as semiGapped reads it) at position
	 * {@code bi + shift + off + 1}.
	 */
	private int[] ring;
	/**
	 * The positions in the letter ring: more than the span of the bands of all lanes plus the cells a row's gap may
	 * add after a band and the letters written ahead.
	 */
	private int slots;
	/** The most cells a row's gap may add after a band: X-drop over the gap extension cost. */
	private int reach;
	/** A's letters as matrix rows ({@code letter << 5}) by lane: row ai at position {@code ai + shift}. */
	private final int[] aRing;
	private final int aSize;
	/** The row step. */
	private int t;

	// Per lane: the extension (as semiGapped's arguments), and semiGapped's state.
	// Positions stay 32-bit: a subject may run past 32,767 residues, which is why GappedAligner has findLong.
	private final int[] id = new int[L], ai = new int[L], m = new int[L], n = new int[L], first = new int[L],
			bSize = new int[L], aOffset = new int[L], bOffset = new int[L], last = new int[L], row = new int[L],
			bBase = new int[L], shift = new int[L], written = new int[L], busy = new int[L];
	// Scores, and the two band-relative positions row() needs, all of which fit 16 bits (see fits).
	private final short[] best = new short[L], xDrop = new short[L], gapRow = new short[L], kStart = new short[L],
			width = new short[L];
	private final boolean[] reverse = new boolean[L];
	private final byte[][] subject = new byte[L][];
	private final int[] tmp = new int[L], idx = new int[L];
	/** Scratch for {@link #widen}: a short vector's two halves at int width. */
	private final int[] tmpLo = new int[LI], tmpHi = new int[LI];
	/** Per-lane kStart and width before they are made band-relative, and the next band end. */
	private final int[] ksAll = new int[L], wAll = new int[L], bs = new int[L];
	/**
	 * Each lane's score matrix, 32 x 32 ({@code [a << 5 | b]}), at {@code l << 10}: BLOSUM62, or the matrix its
	 * extension was submitted with; {@code laneMatrix} is which.
	 */
	private final int[] mats = new int[L << 10];
	private final int[][] laneMatrix = new int[L][];
	/** {@code l << 10} for the low half of the lanes, and for the high half. */
	private static final IntVector LANE_BASE_LO = IntVector.zero(S).addIndex(1).lanewise(VectorOperators.LSHL, 10);
	private static final IntVector LANE_BASE_HI = IntVector.zero(S).addIndex(1).add(LI)
			.lanewise(VectorOperators.LSHL, 10);

	/**
	 * Whether an extension's scores fit 16-bit cells. No score passes {@code CELL_MAX * min(m, n)}, and the floor
	 * {@code best - xDrop} must stay above {@link #MINSHORT}. Measured on the benchmark's queries against
	 * Swiss-Prot, 99.9924% of extensions fit; the rest belong to {@link GappedAligner#semiGapped}.
	 */
	public static boolean fits(int m, int n, int xDrop) {
		return (long) CELL_MAX * Math.min(m, n) < Short.MAX_VALUE && xDrop <= XDROP_MAX;
	}

	// The queue of submitted extensions.
	private byte[][] qa = new byte[16][], qb = new byte[16][];
	private int[] qaBase = new int[16], qm = new int[16], qbBase = new int[16], qn = new int[16], qx = new int[16],
			qid = new int[16];
	private boolean[] qrev = new boolean[16];
	private int[][] qmat = new int[16][];
	private int head, size;

	/** Lanes for the given gap costs, and for extensions with A of at most {@code maxA} letters. */
	public ShortLanes(int gapOpen, int gapExtend, int maxA) {
		this(gapOpen, gapExtend, maxA, 256);
	}

	/** With DP row and letter ring of {@code slots} slots to start with (the tests start small, to move and grow). */
	ShortLanes(int gapOpen, int gapExtend, int maxA, int slots) {
		this.slots = slots;
		this.dpSlots = slots;
		goe = gapOpen + gapExtend;
		ext = gapExtend;
		this.maxA = maxA;
		off = maxA + 2;
		dpBest = new short[dpSlots * L];
		dpGap = new short[dpSlots * L];
		dpBase = off - dpSlots / 2;
		ring = new int[2 * slots * L];
		aSize = Integer.highestOneBit(maxA + 2) * 2;
		aRing = new int[aSize * L];
		for (int l = 0; l < L; l++) {
			idle(l);
		}
	}

	/** Extensions submitted and not yet in a lane. */
	public int queued() {
		return size;
	}

	/**
	 * Submits {@code semiGapped(a, aBase, m, b, bBase, n, reverse, xDrop)}, with {@code 0 < m <= maxA} and
	 * {@code n > 0}; {@link #step} reports its result under {@code id}.
	 */
	public void submit(byte[] a, int aBase, int m, byte[] b, int bBase, int n, boolean reverse, int xDrop, int id) {
		submit(a, aBase, m, b, bBase, n, reverse, xDrop, id, MAT);
	}

	/** As {@link #submit}, with the score matrix {@code matrix[a << 5 | b]} (32 x 32) instead of BLOSUM62. */
	public void submit(byte[] a, int aBase, int m, byte[] b, int bBase, int n, boolean reverse, int xDrop, int id,
			int[] matrix) {
		if (m <= 0 || n <= 0 || m > maxA) {
			throw new IllegalArgumentException("m " + m + ", n " + n);
		}
		reach = Math.max(reach, Math.max(xDrop, goe) / ext + 2);
		if (size == qa.length) {
			grow();
		}
		final int i = (head + size) % qa.length;
		qa[i] = a;
		qaBase[i] = aBase;
		qm[i] = m;
		qb[i] = b;
		qbBase[i] = bBase;
		qn[i] = n;
		qrev[i] = reverse;
		qx[i] = xDrop;
		qid[i] = id;
		qmat[i] = matrix;
		size++;
	}

	private void grow() {
		final int c = qa.length, c2 = 2 * c;
		final byte[][] a = new byte[c2][], b = new byte[c2][];
		final int[] aBase = new int[c2], mm = new int[c2], bBase = new int[c2], nn = new int[c2], x = new int[c2],
				ids = new int[c2];
		final boolean[] rev = new boolean[c2];
		final int[][] mat = new int[c2][];
		for (int k = 0; k < size; k++) {
			final int i = (head + k) % c;
			a[k] = qa[i];
			aBase[k] = qaBase[i];
			mm[k] = qm[i];
			b[k] = qb[i];
			bBase[k] = qbBase[i];
			nn[k] = qn[i];
			rev[k] = qrev[i];
			x[k] = qx[i];
			ids[k] = qid[i];
			mat[k] = qmat[i];
		}
		qa = a;
		qaBase = aBase;
		qm = mm;
		qb = b;
		qbBase = bBase;
		qn = nn;
		qrev = rev;
		qx = x;
		qid = ids;
		qmat = mat;
		head = 0;
	}

	/**
	 * Advances every lane by one row, reporting the extensions that end to {@code done} (which may submit more).
	 * Returns false, doing nothing, when no lane has an extension and none is queued.
	 * <p>
	 * Positions are 32-bit and there are {@code L = 2 * LI} lanes, so each of them takes two int vectors, a low half
	 * and a high half. Masks that mix the two widths -- a score test against a position test -- are combined as
	 * longs, {@code L} being at most 64, and rebuilt with {@code VectorMask.fromLong}.
	 */
	public boolean step(Done done) {
		t++;
		// Row setup: the next row of each lane, a new extension where one has passed its last row or where the lane
		// is idle.
		boolean restart = false;
		for (int half = 0; half < 2; half++) {
			final int o = half * LI;
			final IntVector aiV = IntVector.fromArray(S, ai, o).add(1);
			aiV.intoArray(ai, o);
			restart |= aiV.compare(VectorOperators.GT, IntVector.fromArray(S, m, o)).anyTrue()
					|| size > 0 && IntVector.fromArray(S, busy, o).compare(VectorOperators.EQ, 0).anyTrue();
		}
		if (restart) {
			for (int l = 0; l < L; l++) {
				if (busy[l] != 0 && ai[l] > m[l]) {
					finish(l, done);
				}
				if (busy[l] == 0 && size > 0) {
					start(l, t - 1);
					ai[l] = 1;
				}
			}
		}
		// The band's letters: cell bi reads B's letter bi - 1. Written ahead in chunks.
		boolean behind = false;
		for (int half = 0; half < 2; half++) {
			final int o = half * LI;
			behind |= IntVector.fromArray(S, written, o)
					.compare(VectorOperators.LT, IntVector.fromArray(S, bSize, o).sub(2)).anyTrue();
		}
		if (behind) {
			for (int l = 0; l < L; l++) {
				if (written[l] < bSize[l] - 2) {
					letters(l, bSize[l] + 64);
				}
			}
		}
		// kStart and width per lane, and the span of the working ones.
		int kLo = Integer.MAX_VALUE, kHi = Integer.MIN_VALUE;
		long workingBits = 0;
		for (int half = 0; half < 2; half++) {
			final int o = half * LI;
			final IntVector firstV = IntVector.fromArray(S, first, o);
			final IntVector ks = firstV.sub(IntVector.fromArray(S, ai, o)).add(off);
			final IntVector w = IntVector.fromArray(S, bSize, o).sub(firstV);
			final VectorMask<Integer> working = w.compare(VectorOperators.GT, 0);
			ks.intoArray(tmpLo, 0);
			w.intoArray(tmpHi, 0);
			for (int i = 0; i < LI; i++) {
				ksAll[o + i] = tmpLo[i];
				wAll[o + i] = tmpHi[i];
			}
			if (working.anyTrue()) {
				workingBits |= working.toLong() << o;
				kLo = Math.min(kLo, ks.reduceLanes(VectorOperators.MIN, working));
				kHi = Math.max(kHi, ks.add(w).reduceLanes(VectorOperators.MAX, working));
			}
		}
		if (workingBits == 0) {
			return size > 0;
		}
		// Band-relative, so that a slot index carrying off = maxA + 2 cannot overflow a short. A lane that is not
		// working gets kStart 0 and width 0, which makes every cell of it dead whatever its position was.
		pack(ksAll, -kLo, workingBits).intoArray(kStart, 0);
		pack(wAll, 0, workingBits).intoArray(width, 0);
		// Room for the bands, the cells the gap may add after them, and the letters written ahead.
		if (kHi - kLo + reach + 72 > slots) {
			widenRing(kHi - kLo + reach + 72);
		}
		// The DP row's slots: the bands and the cells after them, and those of a new extension's first row.
		window(Math.min(kLo, off) - 2, Math.max(kHi, off) + reach + 3);
		System.arraycopy(aRing, (t & (aSize - 1)) * L, row, 0, L);
		row(kLo, kHi);
		// Row end, as semiGapped: the next row's band ends after the last live cell, or after the cells that the
		// gap along the row still reaches, then gets a dead cell.
		long busyBits = 0, endedBits = 0, shrinkBits = 0, bsLeNBits = 0;
		for (int half = 0; half < 2; half++) {
			final int o = half * LI;
			final IntVector bSizeV = IntVector.fromArray(S, bSize, o);
			final VectorMask<Integer> busyV = IntVector.fromArray(S, busy, o).compare(VectorOperators.NE, 0);
			busyBits |= busyV.toLong() << o;
			endedBits |= IntVector.fromArray(S, first, o).compare(VectorOperators.EQ, bSizeV).and(busyV)
					.toLong() << o;
			final IntVector lastV = IntVector.fromArray(S, last, o);
			final VectorMask<Integer> shrink = lastV.compare(VectorOperators.LT, bSizeV.sub(1));
			shrinkBits |= shrink.toLong() << o;
			bSizeV.blend(lastV.add(1), shrink).intoArray(bs, o);
			bsLeNBits |= IntVector.fromArray(S, bs, o).compare(VectorOperators.LE, IntVector.fromArray(S, n, o))
					.toLong() << o;
		}
		final long going = busyBits & ~endedBits;
		// gapRow >= best - xDrop, a test between two short vectors, joined to the position tests as bits.
		final long reaches = ShortVector.fromArray(H, gapRow, 0)
				.compare(VectorOperators.GE, ShortVector.fromArray(H, best, 0)
						.sub(ShortVector.fromArray(H, xDrop, 0)))
				.toLong();
		for (long mask = going & ~shrinkBits & reaches & bsLeNBits; mask != 0; mask &= mask - 1) {
			final int l = Long.numberOfTrailingZeros(mask);
			final int floor = best[l] - xDrop[l], a = ai[l], nl = n[l];
			int b = bs[l];
			for (int g = gapRow[l]; g >= floor && b <= nl; g -= ext, b++) {
				final int k = (b - a + off - dpBase) * L + l;
				dpBest[k] = (short) g;
				dpGap[k] = (short) (g - goe);
			}
			bs[l] = b;
			bsLeNBits = b <= nl ? bsLeNBits | 1L << l : bsLeNBits & ~(1L << l);
		}
		final long dead = bsLeNBits & going;
		for (long mask = dead; mask != 0; mask &= mask - 1) {
			final int l = Long.numberOfTrailingZeros(mask);
			final int k = (bs[l] - ai[l] + off - dpBase) * L + l;
			dpBest[k] = MINSHORT;
			dpGap[k] = MINSHORT;
		}
		for (int half = 0; half < 2; half++) {
			final int o = half * LI;
			IntVector.fromArray(S, bs, o).add(1, VectorMask.fromLong(S, dead >>> o))
					.blend(IntVector.fromArray(S, bSize, o), VectorMask.fromLong(S, ~going >>> o))
					.intoArray(bSize, o);
		}
		if (endedBits != 0) {
			for (long mask = endedBits; mask != 0; mask &= mask - 1) {
				final int l = Long.numberOfTrailingZeros(mask);
				finish(l, done);
				if (size > 0) {
					start(l, t);
				}
			}
		}
		return true;
	}
	/**
	 * The cells of slots [kLo, kHi) of the current rows of all lanes.
	 * <p>
	 * The loop runs in band-relative coordinates: {@code k - kLo}, not {@code k}. A slot index carries
	 * {@code off = maxA + 2}, which a long query takes past a short, while {@code kHi - kLo} is bounded by
	 * {@link #slots}. {@link #step} therefore stores {@code kStart - kLo}, and the offsets go back to
	 * semiGapped's coordinates at int width at the end.
	 */
	private void row(int kLo, int kHi) {
		final ShortVector kStartV = ShortVector.fromArray(H, kStart, 0), widthV = ShortVector.fromArray(H, width, 0);
		final IntVector rowLo = IntVector.fromArray(S, row, 0).add(LANE_BASE_LO);
		final IntVector rowHi = IntVector.fromArray(S, row, LI).add(LANE_BASE_HI);
		final ShortVector xDropV = ShortVector.fromArray(H, xDrop, 0);
		final ShortVector bestBefore = ShortVector.fromArray(H, best, 0);
		final short goe = (short) this.goe, ext = (short) this.ext;
		ShortVector bestV = bestBefore;
		ShortVector bestK = ShortVector.zero(H), firstK = ShortVector.broadcast(H, Short.MAX_VALUE),
				lastK = ShortVector.broadcast(H, Short.MIN_VALUE), gapRowV = ShortVector.broadcast(H, MINSHORT);
		final short[] db = dpBest, dg = dpGap;
		final int[] rg = ring, ix = idx;
		final int base = ((kLo + t) & (slots - 1)) - kLo, dp = dpBase;
		for (int k = kLo; k < kHi; k++) {
			final ShortVector kv = ShortVector.broadcast(H, (short) (k - kLo));
			// The cell's place in its lane's band: outside it the cell is dead, at 0 it has no diagonal (semiGapped
			// starts a row with MININT). An idle lane has width 0, so every cell of it is dead whatever d holds.
			final ShortVector d = kv.sub(kStartV);
			// The lookup stays 32-bit: ShortVector's gather falls back to scalar (GatherWidthBench), so two int
			// gathers are taken and packed -- part 0 fills the low lanes, part -1 the high ones, the rest zero.
			rowLo.or(IntVector.fromArray(S, rg, (base + k) * L)).intoArray(ix, 0);
			rowHi.or(IntVector.fromArray(S, rg, (base + k) * L + LI)).intoArray(ix, LI);
			final IntVector g0 = IntVector.fromArray(S, mats, 0, ix, 0);
			final IntVector g1 = IntVector.fromArray(S, mats, 0, ix, LI);
			final ShortVector diag = ((ShortVector) g0.convertShape(VectorOperators.I2S, H, 0))
					.lanewise(VectorOperators.OR, (ShortVector) g1.convertShape(VectorOperators.I2S, H, -1))
					.blend(MINSHORT, d.compare(VectorOperators.EQ, 0));
			final int at = (k - dp) * L;
			final ShortVector oldBest = ShortVector.fromArray(H, db, at);
			final ShortVector oldGap = ShortVector.fromArray(H, dg, at + L);
			final ShortVector s = oldBest.add(diag).max(oldGap.max(gapRowV));
			// A cell above the best score is live (the floor is below the best), so the best is a max.
			final VectorMask<Short> dead = s.compare(VectorOperators.LT, bestV.sub(xDropV))
					.or(d.compare(VectorOperators.UGE, widthV));
			bestK = bestK.blend(kv, s.compare(VectorOperators.GT, bestV).andNot(dead));
			bestV = bestV.max(s.blend(MINSHORT, dead));
			firstK = firstK.min(kv.blend(Short.MAX_VALUE, dead));
			lastK = lastK.blend(kv, dead.not());
			// A dead cell keeps the gap along the row, and its column's gap.
			final ShortVector open = s.sub(goe);
			gapRowV = open.max(gapRowV.sub(ext)).blend(gapRowV, dead);
			s.blend(MINSHORT, dead).intoArray(db, at);
			open.max(oldGap.sub(ext)).blend(oldGap, dead).intoArray(dg, at);
		}
		// Back to semiGapped's state at int width: bi = (k - kLo) + kLo + ai - off.
		bestV.intoArray(best, 0);
		gapRowV.intoArray(gapRow, 0);
		final VectorMask<Short> improved = bestV.compare(VectorOperators.GT, bestBefore);
		final long imp = improved.toLong(), noFirst = firstK.compare(VectorOperators.EQ, Short.MAX_VALUE).toLong();
		widen(bestK, tmpLo, tmpHi);
		for (int half = 0; half < 2; half++) {
			final int o = half * LI;
			final IntVector aiV = IntVector.fromArray(S, ai, o);
			final IntVector toBi = aiV.add(kLo - off);
			final VectorMask<Integer> im = VectorMask.fromLong(S, imp >>> o);
			IntVector.fromArray(S, aOffset, o).blend(aiV, im).intoArray(aOffset, o);
			IntVector.fromArray(S, half == 0 ? tmpLo : tmpHi, 0).add(toBi)
					.blend(IntVector.fromArray(S, bOffset, o), im.not()).intoArray(bOffset, o);
		}
		widen(firstK, tmpLo, tmpHi);
		for (int half = 0; half < 2; half++) {
			final int o = half * LI;
			final IntVector toBi = IntVector.fromArray(S, ai, o).add(kLo - off);
			// No live cell: first reaches bSize, which ends the extension.
			IntVector.fromArray(S, half == 0 ? tmpLo : tmpHi, 0).add(toBi)
					.blend(IntVector.fromArray(S, bSize, o), VectorMask.fromLong(S, noFirst >>> o))
					.intoArray(first, o);
		}
		widen(lastK, tmpLo, tmpHi);
		for (int half = 0; half < 2; half++) {
			final int o = half * LI;
			IntVector.fromArray(S, half == 0 ? tmpLo : tmpHi, 0).add(IntVector.fromArray(S, ai, o).add(kLo - off))
					.intoArray(last, o);
		}
	}

	/**
	 * {@code v[l] + add} where {@code keep} has lane l set, 0 elsewhere, as one short vector: the two int halves
	 * narrowed and joined, part 0 filling the low lanes and part -1 the high ones, each leaving the other zero.
	 */
	private static ShortVector pack(int[] v, int add, long keep) {
		final IntVector lo = IntVector.fromArray(S, v, 0).add(add)
				.blend(0, VectorMask.fromLong(S, ~keep));
		final IntVector hi = IntVector.fromArray(S, v, LI).add(add)
				.blend(0, VectorMask.fromLong(S, ~keep >>> LI));
		return ((ShortVector) lo.convertShape(VectorOperators.I2S, H, 0))
				.lanewise(VectorOperators.OR, (ShortVector) hi.convertShape(VectorOperators.I2S, H, -1));
	}

	/** A short vector's lanes into two int arrays of {@link #LI}, sign-extended. */
	private static void widen(ShortVector v, int[] lo, int[] hi) {
		((IntVector) v.convertShape(VectorOperators.S2I, S, 0)).intoArray(lo, 0);
		((IntVector) v.convertShape(VectorOperators.S2I, S, 1)).intoArray(hi, 0);
	}

	/**
	 * Makes the DP row's window hold slots [lo, hi], moving it, and growing it where needed, with room to spare.
	 * Copies the slots in use of each lane, which lie between rows within its band (in the coordinates of its last or
	 * its next row) and the cells a row's gap adds after it.
	 */
	private void window(int lo, int hi) {
		if (lo >= dpBase && hi < dpBase + dpSlots) {
			return;
		}
		int n = dpSlots;
		while (n < 2 * (hi - lo + 1)) {
			n *= 2;
		}
		final int base = (lo + hi) / 2 - n / 2;
		final short[] best = new short[n * L], gap = new short[n * L];
		for (int l = 0; l < L; l++) {
			if (busy[l] != 0) {
				final int from = Math.max(first[l] - ai[l] + off - 3, Math.max(dpBase, base));
				final int to = Math.min(bSize[l] - ai[l] + off + reach + 3,
						Math.min(dpBase + dpSlots, base + n) - 1);
				for (int k = from; k <= to; k++) {
					best[(k - base) * L + l] = dpBest[(k - dpBase) * L + l];
					gap[(k - base) * L + l] = dpGap[(k - dpBase) * L + l];
				}
			}
		}
		dpBest = best;
		dpGap = gap;
		dpBase = base;
		dpSlots = n;
	}

	/**
	 * Makes the letter ring at least {@code needed} positions, and writes each lane's letters again from its band's
	 * start.
	 */
	private void widenRing(int needed) {
		int s = slots;
		while (s < needed) {
			s *= 2;
		}
		ring = new int[2 * s * L];
		slots = s;
		for (int l = 0; l < L; l++) {
			if (busy[l] != 0) {
				final int upTo = written[l];
				written[l] = Math.max(-1, first[l] - 3);
				letters(l, upTo);
			}
		}
	}

	/** Writes lane l's B letters up to letter {@code upTo} (as semiGapped reads them) into the ring. */
	private void letters(int l, int upTo) {
		final byte[] b = subject[l];
		final int nn = n[l], bb = bBase[l], position = shift[l] + off + 1;
		// As GappedAligner.bLetters: forwards b[bBase + 1 ..], backwards b[bBase + n - 1 ..], cut at b's ends.
		final int end = Math.min(upTo + 1,
				reverse[l] ? Math.min(nn + 1, bb + nn) : Math.min(nn + 1, b.length - bb - 1));
		for (int k = written[l] + 1; k < end; k++) {
			final int letter = (reverse[l] ? b[bb + nn - 1 - k] : b[bb + 1 + k]) & 31;
			final int p = (k + position) & (slots - 1);
			ring[p * L + l] = letter;
			ring[(p + slots) * L + l] = letter;
		}
		written[l] = Math.max(written[l], end - 1);
	}

	private void finish(int l, Done done) {
		final int i = id[l], score = best[l], a = aOffset[l], b = bOffset[l];
		idle(l);
		done.done(i, score, a, b);
	}

	/** A lane without an extension, which no step changes. */
	private void idle(int l) {
		busy[l] = 0;
		m[l] = Integer.MAX_VALUE;
		n[l] = -1;
		first[l] = 0;
		bSize[l] = 0;
		written[l] = Integer.MAX_VALUE;
		subject[l] = null;
	}

	/** Starts the next queued extension in lane l, whose row ai comes at step {@code ai + sh}. */
	private void start(int l, int sh) {
		final int i = head;
		head = (head + 1) % qa.length;
		size--;
		final byte[] a = qa[i];
		final int aBase = qaBase[i], mm = qm[i], nn = qn[i];
		final boolean rev = qrev[i];
		final int xd = Math.max(qx[i], goe);
		if (xd / ext + 2 + 72 > slots) {
			widenRing(xd / ext + 2 + 72);
		}
		window(off - 1, off + xd / ext + 3);
		qa[i] = null;
		subject[l] = qb[i];
		qb[i] = null;
		bBase[l] = qbBase[i];
		reverse[l] = rev;
		shift[l] = sh;
		written[l] = -1;
		for (int k = 1; k <= mm; k++) {
			aRing[((k + sh) & (aSize - 1)) * L + l] = ((rev ? a[aBase + mm - k] : a[aBase + k]) & 31) << 5;
		}
		// semiGapped's first row (ai = 0), in slots bi + off. Its band, like any, is less than the X-drop reach.
		int score = -goe;
		dpBest[(off - dpBase) * L + l] = 0;
		dpGap[(off - dpBase) * L + l] = (short) -goe;
		int bi;
		for (bi = 1; bi <= nn; bi++) {
			if (score < -xd) {
				break;
			}
			final int k = (bi + off - dpBase) * L + l;
			dpBest[k] = (short) score;
			dpGap[k] = (short) (score - goe);
			score -= ext;
		}
		if (laneMatrix[l] != qmat[i]) {
			laneMatrix[l] = qmat[i];
			System.arraycopy(qmat[i], 0, mats, l << 10, 1 << 10);
		}
		qmat[i] = null;
		id[l] = qid[i];
		ai[l] = 0;
		m[l] = mm;
		n[l] = nn;
		first[l] = 0;
		bSize[l] = bi;
		best[l] = 0;
		aOffset[l] = 0;
		bOffset[l] = 0;
		xDrop[l] = (short) xd;
		busy[l] = -1;
	}
}
