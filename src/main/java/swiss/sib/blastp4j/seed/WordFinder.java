package swiss.sib.blastp4j.seed;

import java.lang.invoke.MethodHandle;
import java.lang.invoke.MethodHandles;
import java.lang.invoke.MethodType;
import java.util.List;
import java.util.Map;

import jdk.incubator.vector.ByteVector;
import jdk.incubator.vector.IntVector;
import jdk.incubator.vector.VectorOperators;
import jdk.incubator.vector.VectorShape;
import jdk.incubator.vector.VectorSpecies;
import swiss.sib.blastp4j.stats.Blosum62;
import swiss.sib.blastp4j.util.HiddenCopies;
import swiss.sib.blastp4j.util.LruCache;

/**
 * blastp's word finder ({@code s_BlastAaWordFinder_TwoHit} and {@code s_BlastAaExtendTwoHit} in {@code aa_ungapped.c}):
 * scans a subject for words in the lookup table and extends two hits on the same diagonal into an ungapped alignment.
 * <p>
 * Per diagonal it keeps the subject offset of the last hit. A hit is extended when the last hit on its diagonal is at
 * least a word length and less than the window behind it. The extension goes left from the end of the second word
 * with X-drop; only when it reaches the first word does it also go right. Once a diagonal has been extended to the
 * right, hits on it are ignored until they lie beyond the extension. Ungapped alignments scoring at least the cutoff
 * are reported.
 * <p>
 * The diagonal array has BLAST's size and indexing (a power of two of at least query length plus window, indexed by
 * query minus subject offset), so diagonals that share an entry behave as in BLAST. Instead of clearing it for each
 * subject, an offset is added to the stored positions, as BLAST does.
 * <p>
 * Not thread safe: use one per thread.
 */
public final class WordFinder implements WordScan {
	/**
	 * The copies by their constants, the most recently used {@code blastp4j.specializations} of them (256): the cutoff
	 * depends on the query and the database, so a long-running daemon would otherwise keep a copy for each one it
	 * met. A dropped copy is a hidden class no longer referenced, which the JVM can unload.
	 */
	private static final LruCache<Key, MethodHandle> COPIES = new LruCache<>(
			Integer.getInteger("blastp4j.specializations", 256));

	/** A copy's constants. */
	private record Key(int window, int xDrop, int cutoff, int diagMask) {
	}

	/**
	 * BLOSUM62 with 32 columns per row, so that a row starts at a multiple of 32. Static, so that C2 knows its length and
	 * need not check the lookups against it.
	 */
	static final byte[] PADDED = new byte[32 * 32];
	static {
		byte[] matrix = Blosum62.matrix();
		for (int a = 0; a < Blosum62.SIZE; a++) {
			for (int b = 0; b < Blosum62.SIZE; b++) {
				PADDED[a * 32 + b] = matrix[a * Blosum62.SIZE + b];
			}
		}
	}

	/**
	 * The query's residues. The ungapped extension shifts one by 5 where it needs its row of the padded matrix,
	 * rather than reading the shifted value from a parallel array: that array held 4 bytes per residue, about
	 * 40 KB over a 10,000-residue batch, against 10 KB for these residues and 1 KB for the matrix itself, and the
	 * extension holds about 26% of the whole program's L1D refills in run 46027930493 on the Neoverse-N2 -- more
	 * than any other region, the diagonal array included. One lsl per residue pair buys three quarters of that
	 * working set back.
	 * <p>
	 * It also keeps this class away from a C2 defect. A parallel array of shifted residues needs a wider element
	 * type, and the loop that fills one -- {@code out[i] = (short) (in[i] << 5)} over a {@code byte[]} -- is the
	 * shape of <a href="https://bugs.openjdk.org/browse/JDK-8398521">JDK-8398521</a>: SuperWord vectorises it
	 * through a byte, so every value too large for one comes back truncated and sign-extended. It is wrong on
	 * JDK 27 and right on 25, and it is how the {@code short[]} form of this change first announced itself, as a
	 * flaky {@code WordFinderTest}. No loop here fills a {@code short[]} or {@code char[]} from a shifted
	 * {@code byte[]}, so nothing here waits on the fix.
	 */
	private final byte[] query;
	private final LookupTable table;
	private final int window, xDrop, cutoff;
	/**
	 * Per diagonal the subject offset of the last hit, with {@link #EXTENDED} set when the diagonal was extended to the
	 * right. One array, so that a hit reads and writes a single element.
	 */
	private final int[] diagState;
	/** Set in a diagonal's state while hits on it are ignored, as they lie within the extension. */
	static final int EXTENDED = 1 << 30;
	/**
	 * Whether the ungapped extensions track their best score without a branch on a new maximum (a select instead, which
	 * the predictor need not learn), so that only the X-drop exit branches: on AArch64 only. On the runners (654b5e5,
	 * run 42000813261) that took 0.8% less wall time on the Neoverse-N2, with 6% fewer branch misses, and 1.8% more on
	 * x86-64 (an EPYC 9V74).
	 * <p>
	 * Remeasured on x86-64 at e0f3a1e (run 46707417838), because one EPYC is not the whole architecture: +1.85% on an
	 * EPYC 7763, +3.24% on an EPYC 9V74 and +1.90% on a Xeon 6975P-C, all three 99% confident above zero, and +2.74%
	 * locally on a Skylake with 10.4% more instructions. The select costs more work than the mispredictions it saves,
	 * on every x86-64 core measured. The Neoverse-N2 cell was null, as it must be: the flag was already true there.
	 */
	static final boolean BRANCH_FREE_MAX = "aarch64".equals(System.getProperty("os.arch"));
	/**
	 * How many positions of an ungapped extension are scored between two tests of the X-drop exit. That test is what
	 * ends the extension, so it is unpredictable by nature, and it is the branch the extension runs most: 21.7
	 * positions on the left and 15.0 on the right (over 30 queries of the human proteome against Swiss-Prot), each
	 * with one. A block of four leaves a quarter of them.
	 * <p>
	 * The block that trips the X-drop is discarded and scored again one position at a time, which is where the
	 * extension really ends -- extendRight publishes the index it stopped at, so a block boundary will not do. The
	 * cost is the positions of that last block scored for nothing, three quarters of a block on average. The max
	 * update inside a block is the one BRANCH_FREE_MAX chooses, unchanged: this measures the exit alone.
	 */
	static final int DROP_BLOCK = 4;
	private final int diagMask;
	private int diagOffset;
	// Output of the last extension.
	private int hspQuery, hspSubject, hspLength, lastSubjectOffset;
	private boolean rightExtended;

	/**
	 * The machine's preferred vector of ints: one subject position per lane. bin/jvm.options selects the width (AVX-512
	 * on Zen 5). Capped at 256 bits before: with AVX-512 (16 lanes) a single-query search of CDK1 took 10% longer on a
	 * Xeon 8573C (BlastpSearchBench, two runs), and the full search of 500 bean queries 8% longer on an EPYC 9V45.
	 */
	private static final VectorSpecies<Integer> INTS = IntVector.SPECIES_PREFERRED;
	/** Positions per vector. */
	private static final int LANES = INTS.length();
	/**
	 * The letters of {@link #LANES} positions, before they are widened to ints: the smallest byte vector with at least
	 * that many lanes (there is no byte vector smaller than 64 bits, so it can have more).
	 */
	private static final VectorSpecies<Byte> BYTES = VectorSpecies.of(byte.class,
			VectorShape.forBitSize(Math.max(64, LANES * Byte.SIZE)));
	/** Whether the byte vector has one lane per position, so that its loads stay within the subject. */
	private static final boolean BYTE_PER_LANE = BYTES.length() == LANES;
	/**
	 * Whether this is a GraalVM native image (the property is set there, also while WordFinder is initialized at build
	 * time). Graal does not compile a Vector API gather to a gather instruction, so there the table is read with scalar
	 * loads; C2 does, and is faster with it.
	 */
	private static final boolean NATIVE_IMAGE = System.getProperty("org.graalvm.nativeimage.imagecode") != null;
	/** Positions per block: one bit each in a long. */
	private static final int BLOCK = 64;
	/** The words of the current block of subject positions. */
	private final int[] blockWords = new int[BLOCK];
	/** The first two letters of the words of the current block, to index the presence table. */
	private final int[] blockPairs = new int[BLOCK];
	/**
	 * The lookup table coverage (expected fraction of subject positions with neighbours) from which {@link #find}, one
	 * position at a time, is faster than {@link #findBlocks}, a block of positions with vectors. The vectors pay by
	 * skipping positions without neighbours, so the fewer of those, the less they gain, and the narrower the vectors,
	 * the sooner they lose. With
	 * SeedSearchBench on GitHub's runners (run 41454777233), against the vector scan: with 8 lanes (x64, AVX2) EGFR
	 * (coverage 0.81) was 1.5% slower and BRCA1 (0.88) 2.0% faster one position at a time; with 4 lanes (AArch64, NEON)
	 * EGFR 5.7% and BRCA1 4.0% faster, FBF1 (0.71) the same.
	 */
	static final double VECTOR_MAX_COVERAGE = LANES >= 8 ? 0.85 : 0.75;
	/** Whether {@link #findBlocks} is for this query: its table has a coverage below {@link #VECTOR_MAX_COVERAGE}. */
	private final boolean vectorScan;

	/**
	 * A word finder with diagonals of its own. {@link BatchWordFinder} keeps the diagonals of its queries itself and
	 * only calls {@link #next}.
	 */
	public WordFinder(byte[] query, LookupTable table, SeedParameters p) {
		this.query = query;
		this.table = table;
		this.window = p.window();
		this.xDrop = p.xDrop();
		this.cutoff = p.cutoff();
		final int length = diagonals(query.length, window);
		diagState = new int[length];
		diagMask = length - 1;
		diagOffset = window;
		vectorScan = table.coverage() < VECTOR_MAX_COVERAGE;
	}

	/** The diagonal array's length for a query: a power of two of at least the query length plus the window. */
	static int diagonals(int queryLength, int window) {
		int length = 1;
		while (length < queryLength + window) {
			length <<= 1;
		}
		return length;
	}

	/**
	 * A word finder for this query whose window, X-drop, cutoff and diagonal mask are constants: a copy of this class,
	 * made with the class-file API and defined as a hidden class, with each read of those fields replaced by its
	 * value. One copy per combination of values, so queries that share them share a copy. In a native image, which
	 * cannot define classes at run time, or where the copy fails, a {@link WordFinder}.
	 */
	public static WordScan of(byte[] query, LookupTable table, SeedParameters p) {
		if (!NATIVE_IMAGE) {
			final Key key = new Key(p.window(), p.xDrop(), p.cutoff(), diagonals(query.length, p.window()) - 1);
			try {
				return (WordScan) COPIES.computeIfAbsent(key, k -> {
					try {
						return specialize(k);
					} catch (Throwable e) {
						throw new IllegalStateException(e);
					}
				}).invoke(query, table, p);
			} catch (Throwable e) {
				// Fall back to the fields.
			}
		}
		return new WordFinder(query, table, p);
	}

	/** This class with each read of the fields in {@code key} replaced by the value; its constructor. */
	private static MethodHandle specialize(Key key) throws Throwable {
		final MethodHandles.Lookup lookup = HiddenCopies.define(MethodHandles.lookup(), WordFinder.class,
				Map.of("window", key.window(), "xDrop", key.xDrop(), "cutoff", key.cutoff(), "diagMask",
						key.diagMask()));
		return lookup.findConstructor(lookup.lookupClass(),
				MethodType.methodType(void.class, byte[].class, LookupTable.class, SeedParameters.class));
	}

	/**
	 * Whether to call {@link #findBlocks} rather than {@link #find} for this query: its table has a coverage below
	 * {@link #VECTOR_MAX_COVERAGE}. The caller chooses, so that C2 inlines {@link #find} into the caller as before the
	 * vector scan: a find that chose between the scans was not inlined, and its scalar scan ran 5% more instructions.
	 */
	@Override
	public boolean vectorScan() {
		return vectorScan;
	}

	/**
	 * Finds the ungapped alignments of the subject {@code residues[start .. start + length)} and adds them to
	 * {@code out}, in the order BLAST finds them (BLAST later sorts them by score). Scans one position at a time.
	 */
	@Override
	public void find(byte[] residues, int start, int length, List<UngappedHsp> out) {
		final int[] cellStart = table.start(), offsets = table.offsets();
		final int wordSize = LookupTable.WORD_SIZE;
		final int mask = LookupTable.WORDS - 1;
		// The diagonal fields as locals, for the usual hit below.
		final int[] diags = diagState;
		final int diagMaskL = diagMask, diagOffsetL = diagOffset, windowL = window;
		final int lastL = windowL - LookupTable.WORD_SIZE - 1;
		if (length >= wordSize) {
			int word = (residues[start] << LookupTable.CHAR_BITS) | residues[start + 1];
			for (int s = 0; s <= length - wordSize; s++) {
				word = ((word << LookupTable.CHAR_BITS) | residues[start + s + 2]) & mask;
				for (int k = cellStart[word], end = cellStart[word + 1]; k < end; k++) {
					final int q = offsets[k];
					final int diag = (q - s) & diagMaskL;
					final int state = diags[diag];
					// As in BatchWordFinder.find: stored or ignored here, with one branch, unless it is a hit to
					// extend or on an extended diagonal.
					final int diff = s - (state - diagOffsetL), x = diff - LookupTable.WORD_SIZE;
					if ((~(x | (lastL - x)) | state << 1) >= 0) {
						final int older = (diff - windowL) >> 31;
						diags[diag] = (state & older) | ((s + diagOffsetL) & ~older);
					} else {
						hit(residues, start, length, q, s, out);
					}
				}
			}
		}
		// The next subject's positions start beyond everything stored so far.
		if (diagOffset >= Integer.MAX_VALUE / 4) {
			diagOffset = window;
			java.util.Arrays.fill(diagState, 0);
		} else {
			diagOffset += length + window;
		}
	}

	/** As {@link #find}, scanning blocks of positions and finding those whose words have neighbours with vectors. */
	@Override
	public void findBlocks(byte[] residues, int start, int length, List<UngappedHsp> out) {
		final int[] cellStart = table.start(), offsets = table.offsets(), presence = table.presence();
		final int[] words = blockWords, pairs = blockPairs;
		final int positions = length - LookupTable.WORD_SIZE + 1;
		// The diagonal fields as locals, for the usual hit below.
		final int[] diags = diagState;
		final int diagMaskL = diagMask, diagOffsetL = diagOffset, windowL = window;
		final int lastL = windowL - LookupTable.WORD_SIZE - 1;
		for (int block = 0; block < positions; block += BLOCK) {
			// First the words of the block and a bit per position whose word has neighbours: LANES positions at a
			// time with vectors, the rest one at a time, without branches.
			final int n = Math.min(BLOCK, positions - block);
			// A vector of positions from p on loads the bytes up to start + p + BYTES.length() + 1. With one byte per
			// lane those are letters of the subject; with more they go beyond it, and must still be in the array.
			final int vectorN = BYTE_PER_LANE ? n
					: Math.min(n, residues.length - start - BYTES.length() - 2 + LANES - block);
			long present = 0;
			int j = 0;
			for (; j + LANES <= vectorN; j += LANES) {
				// The letters of the LANES words, as ints. No vector helper method: when Graal does not inline one, it
				// runs the vector operations of the whole loop in Java (native image).
				final int i = start + block + j;
				IntVector a = (IntVector) ByteVector.fromArray(BYTES, residues, i)
						.convertShape(VectorOperators.B2I, INTS, 0);
				IntVector b = (IntVector) ByteVector.fromArray(BYTES, residues, i + 1)
						.convertShape(VectorOperators.B2I, INTS, 0);
				IntVector c = (IntVector) ByteVector.fromArray(BYTES, residues, i + 2)
						.convertShape(VectorOperators.B2I, INTS, 0);
				IntVector ab = a.lanewise(VectorOperators.LSHL, LookupTable.CHAR_BITS).or(b);
				ab.lanewise(VectorOperators.LSHL, LookupTable.CHAR_BITS).or(c).intoArray(words, j);
				if (!NATIVE_IMAGE) {
					// The presence bit of word abc is bit c of presence[ab]: one gather from a 4 KB table.
					ab.intoArray(pairs, j);
					present |= IntVector.fromArray(INTS, presence, 0, pairs, j).lanewise(VectorOperators.LSHR, c)
							.and(1).compare(VectorOperators.NE, 0).toLong() << j;
				}
			}
			if (NATIVE_IMAGE) {
				for (int k = 0; k < j; k++) {
					final int word = words[k];
					present |= (long) ((presence[word >>> LookupTable.CHAR_BITS] >>> word) & 1) << k;
				}
			}
			for (; j < n; j++) {
				final int word = LookupTable.word(residues, start + block + j);
				words[j] = word;
				present |= (long) ((presence[word >>> LookupTable.CHAR_BITS] >>> word) & 1) << j;
			}
			// Then the hits of those positions, in subject order.
			for (; present != 0; present &= present - 1) {
				final int b = Long.numberOfTrailingZeros(present);
				final int s = block + b, word = words[b];
				for (int k = cellStart[word], end = cellStart[word + 1]; k < end; k++) {
					final int q = offsets[k];
					final int diag = (q - s) & diagMaskL;
					final int state = diags[diag];
					// As in BatchWordFinder.find: stored or ignored here, with one branch, unless it is a hit to
					// extend or on an extended diagonal.
					final int diff = s - (state - diagOffsetL), x = diff - LookupTable.WORD_SIZE;
					if ((~(x | (lastL - x)) | state << 1) >= 0) {
						final int older = (diff - windowL) >> 31;
						diags[diag] = (state & older) | ((s + diagOffsetL) & ~older);
					} else {
						hit(residues, start, length, q, s, out);
					}
				}
			}
		}
		// The next subject's positions start beyond everything stored so far.
		if (diagOffset >= Integer.MAX_VALUE / 4) {
			diagOffset = window;
			java.util.Arrays.fill(diagState, 0);
		} else {
			diagOffset += length + window;
		}
	}

	/** A word hit: query offset {@code q} at subject position {@code s}. */
	void hit(byte[] residues, int start, int length, int q, int s, List<UngappedHsp> out) {
		final int diag = (q - s) & diagMask;
		diagState[diag] = next(residues, start, length, q, s, out, diagState[diag], diagOffset);
	}

	/**
	 * The state of a diagonal after a word hit on it (query offset {@code q}, subject position {@code s}), from its
	 * {@code state} before: a subject position plus {@code offset}, with {@link #EXTENDED} when the diagonal was
	 * extended to the right. Also called by {@link BatchWordFinder} for a hit that is not just stored.
	 */
	int next(byte[] residues, int start, int length, int q, int s, List<UngappedHsp> out, int state, int offset) {
		final int sp = s + offset;
		final int last = state - offset;
		final int diff = s - last;
		final int x = diff - LookupTable.WORD_SIZE;
		// One branch decides whether to extend. The four conditions are non-negative exactly when this hit starts a
		// two-hit pair -- the diagonal not extended (state << 1), the gap at least a word (x) and less than the
		// window (lastL - x), and the query offset at least the gap, which in a batch says the previous hit was in
		// this query -- so their OR is non-negative only when every one of them is, as in the scan loops of find and
		// findBlocks. Where it is not, the four cases that return without extending are a pair of masks below.
		if (((state << 1) | x | (window - LookupTable.WORD_SIZE - 1 - x) | (q - diff)) >= 0) {
			int score = extendTwoHit(residues, start, length, last + LookupTable.WORD_SIZE, s, q);
			if (score >= cutoff) {
				out.add(new UngappedHsp(hspQuery, hspSubject, hspLength, score, q, s));
			}
			return rightExtended ? (lastSubjectOffset - (LookupTable.WORD_SIZE - 1) + offset) | EXTENDED : sp;
		}
		// An extended diagonal keeps its state until this hit lies beyond the extension; otherwise the state stands
		// only while the hit overlaps the previous word, and this position replaces it in every other case.
		final int extended = (state << 1) >> 31;
		final int behind = (sp - (state & ~EXTENDED)) >> 31;
		final int overlap = x >> 31;
		final int keep = (behind & extended) | (overlap & ~extended);
		return (state & keep) | (sp & ~keep);
	}

	/**
	 * {@code s_BlastAaExtendTwoHit}: the second word ends the left extension's start; the right extension runs only
	 * if the left one reached the first word (which ends at {@code sLeft}).
	 */
	private int extendTwoHit(byte[] residues, int start, int length, int sLeft, int sRight, int qRight) {
		// One beyond the position within the word that gives the best starting score.
		int score = 0, leftScore = 0, rightD = 0;
		for (int i = 0; i < LookupTable.WORD_SIZE; i++) {
			score += PADDED[((query[qRight + i] << 5) + residues[start + sRight + i]) & 1023];
			if (score > leftScore) {
				leftScore = score;
				rightD = i + 1;
			}
		}
		qRight += rightD;
		sRight += rightD;
		rightExtended = false;
		lastSubjectOffset = sRight;

		// Extend left from just before (qRight, sRight).
		leftScore = extendLeft(residues, start, sRight - 1, qRight - 1);
		int leftD = extensionLength;
		int rightScore = 0;
		rightD = 0;
		if (leftD >= sRight - sLeft) {
			rightExtended = true;
			rightScore = extendRight(residues, start, length, sRight, qRight, leftScore);
			rightD = extensionLength;
		}
		hspQuery = qRight - leftD;
		hspSubject = sRight - leftD;
		hspLength = leftD + rightD;
		return Math.max(leftScore, rightScore);
	}

	private int extensionLength;

	/** {@code s_BlastAaExtendLeft} with a start score of 0. */
	private int extendLeft(byte[] residues, int start, int sOff, int qOff) {
		final int n = Math.min(sOff, qOff);
		int best = n + 1, score = 0, maxScore = 0;
		final int sBase = start + sOff - n, qBase = qOff - n;
		int i = n;
		while (i - (DROP_BLOCK - 1) >= 0) {
			final int score0 = score, max0 = maxScore, best0 = best;
			int dropped = 0;
			for (int j = 0; j < DROP_BLOCK; j++) {
				score += PADDED[((query[qBase + i - j] << 5) + residues[sBase + i - j]) & 1023];
				if (BRANCH_FREE_MAX) {
					final int m = (maxScore - score) >> 31;
					best = ((i - j) & m) | (best & ~m);
					maxScore = Math.max(maxScore, score);
				} else if (score > maxScore) {
					maxScore = score;
					best = i - j;
				}
				// The floor is maxScore - xDrop throughout, so the test needs no floor of its own; the sign bit says
				// this position dropped, and the OR carries it to the end of the block.
				dropped |= ~(maxScore - xDrop - score);
			}
			if (dropped < 0) {
				score = score0;
				maxScore = max0;
				best = best0;
				break;
			}
			i -= DROP_BLOCK;
		}
		int floor = maxScore - xDrop;
		for (; i >= 0; i--) {
			score += PADDED[((query[qBase + i] << 5) + residues[sBase + i]) & 1023];
			if (BRANCH_FREE_MAX) {
				// -1 while score is a new maximum, so that the best offset is a mask and not a branch:
				// C2 gives Math.max a select but the ternary a branch, with the same compare again to drive it.
				final int m = (maxScore - score) >> 31;
				best = (i & m) | (best & ~m);
				maxScore = Math.max(maxScore, score);
				floor = maxScore - xDrop;
			} else if (score > maxScore) {
				maxScore = score;
				best = i;
				floor = maxScore - xDrop;
			}
			if (score <= floor) {
				break;
			}
		}
		extensionLength = n - best + 1;
		return maxScore;
	}

	/** {@code s_BlastAaExtendRight}, continuing from {@code maxScore}. */
	private int extendRight(byte[] residues, int start, int length, int sOff, int qOff, int maxScore) {
		final int n = Math.min(length - sOff, query.length - qOff);
		int best = -1, score = maxScore, i = 0;
		while (i + DROP_BLOCK <= n) {
			final int score0 = score, max0 = maxScore, best0 = best;
			int dropped = 0;
			for (int j = 0; j < DROP_BLOCK; j++) {
				score += PADDED[((query[qOff + i + j] << 5) + residues[start + sOff + i + j]) & 1023];
				if (BRANCH_FREE_MAX) {
					final int m = (maxScore - score) >> 31;
					best = ((i + j) & m) | (best & ~m);
					maxScore = Math.max(maxScore, score);
				} else if (score > maxScore) {
					maxScore = score;
					best = i + j;
				}
				dropped |= ~(Math.max(0, maxScore - xDrop) - score);
			}
			if (dropped < 0) {
				score = score0;
				maxScore = max0;
				best = best0;
				break;
			}
			i += DROP_BLOCK;
		}
		int floor = Math.max(0, maxScore - xDrop);
		for (; i < n; i++) {
			score += PADDED[((query[qOff + i] << 5) + residues[start + sOff + i]) & 1023];
			if (BRANCH_FREE_MAX) {
				// -1 while score is a new maximum, so that the best offset is a mask and not a branch:
				// C2 gives Math.max a select but the ternary a branch, with the same compare again to drive it.
				final int m = (maxScore - score) >> 31;
				best = (i & m) | (best & ~m);
				maxScore = Math.max(maxScore, score);
				floor = Math.max(0, maxScore - xDrop);
			} else if (score > maxScore) {
				maxScore = score;
				best = i;
				floor = Math.max(0, maxScore - xDrop);
			}
			if (score <= floor) {
				break;
			}
		}
		extensionLength = best + 1;
		lastSubjectOffset = sOff + i;
		return maxScore;
	}
}
