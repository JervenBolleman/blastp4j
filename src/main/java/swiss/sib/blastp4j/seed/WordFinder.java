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
import jdk.incubator.vector.VectorShuffle;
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
	/**
	 * Whether the ungapped extensions take {@link #LANES} cells at a time instead of one
	 * ({@code -Dblastp4j.blockExtend}, dormant). A block is one gather from {@link #PADDED_INTS}, a prefix sum and a
	 * running maximum by shifted adds and maxima, and the first cell at or below the X-drop floor by a compare; what
	 * is left of the extension goes one cell at a time. It needs a real gather, so it is off on AArch64 (NEON has
	 * none, and the Vector API emulates it lane by lane) and in a native image (Graal does not compile one), and it
	 * needs a byte lane per position.
	 * <p>
	 * It trades vector operations against cells: left extensions look at 23.5 cells on average and right ones at
	 * 15.5, so with 8 lanes a left extension is 3 blocks of 8 and with 16 lanes 2 blocks of 16 -- 37% fewer gathers
	 * over the run, of 26% more elements. Which side wins depends on whether a gather costs per element or per
	 * instruction, which is measured rather than reasoned (docs/acceleration-plan.md section 20).
	 * <p>
	 * {@link #extendLeftBlocks} and {@link #extendRightBlocks} hold the whole block loop and its scalar tail, and the
	 * cell arithmetic is written out in both rather than shared in a method. That is not style: a vector value that
	 * crosses a call boundary that C2 did not inline is a heap object, and with the arithmetic in helpers C2 reported
	 * "failed to inline: callee is too large" at exactly the hot call sites, where {@link #extendLeft} is already
	 * inlined deep into {@link #next}. Keeping them out of {@link #extendLeft} in turn keeps that method's bytecode
	 * the size it is today, so the default path's own inlining does not change with the flag off.
	 */
	static final boolean BLOCK_EXTEND = Boolean.getBoolean("blastp4j.blockExtend") && BYTE_PER_LANE
			&& (LANES == 8 || LANES == 16) && !NATIVE_IMAGE;
	/** {@link #PADDED} as ints, for {@link #BLOCK_EXTEND}'s gathers; there is no gather of bytes. */
	private static final int[] PADDED_INTS;
	static {
		PADDED_INTS = BLOCK_EXTEND ? new int[PADDED.length] : null;
		if (PADDED_INTS != null) {
			for (int i = 0; i < PADDED.length; i++) {
				PADDED_INTS[i] = PADDED[i];
			}
		}
	}
	/** Reverses the lanes: the left extension reads its cells backwards, so its first cell is lane 0. */
	private static final VectorShuffle<Integer> REVERSE = VectorShuffle.iota(INTS, LANES - 1, -1, true);
	/** Positions per block: one bit each in a long. */
	private static final int BLOCK = 64;
	/** The words of the current block of subject positions. */
	private final int[] blockWords = new int[BLOCK];
	/** The first two letters of the words of the current block, to index the presence table. */
	private final int[] blockPairs = new int[BLOCK];
	/** The matrix indices of the cells of one extension block, for {@link #BLOCK_EXTEND}'s gather. */
	private final int[] cellIndex = BLOCK_EXTEND ? new int[LANES] : null;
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
		if ((state & EXTENDED) != 0) {
			// Already extended past this hit: skip it; otherwise it starts a new pair.
			return s + offset >= (state & ~EXTENDED) ? s + offset : state;
		}
		final int last = state - offset;
		final int diff = s - last;
		if (diff >= window) {
			return s + offset;
		}
		if (diff < LookupTable.WORD_SIZE) {
			return state; // overlaps the previous hit
		}
		if (q < diff) {
			// In a batch, the last hit on the diagonal was in a query before this one in the concatenation: as BLAST
			// (the check after BSearchContextInfo), this one starts a new pair. Never so for a query alone.
			return s + offset;
		}
		int score = extendTwoHit(residues, start, length, last + LookupTable.WORD_SIZE, s, q);
		if (score >= cutoff) {
			out.add(new UngappedHsp(hspQuery, hspSubject, hspLength, score, q, s));
		}
		return rightExtended ? (lastSubjectOffset - (LookupTable.WORD_SIZE - 1) + offset) | EXTENDED : s + offset;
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

	/**
	 * {@code s_BlastAaExtendLeft} with a start score of 0.
	 * <p>
	 * Both extensions branch on a new maximum. Tracking it without one -- the best offset by a sign mask and
	 * {@code Math.max} for the score, which C2 gives a select -- was tried under a flag and is gone. It cost time on
	 * every x86-64 core (run 46707417838: +1.85% on an EPYC 7763, +3.24% on an EPYC 9V74, +1.90% on a Xeon 6975P-C,
	 * and +2.74% locally with 10.4% more instructions), and turning it off on AArch64, where it had been kept since
	 * 654b5e5, cost nothing: run 46840560867 put the Neoverse-N2 at -0.67% full (99%CI [-1.31,-0.03], inside the
	 * run-to-run floor) and +0.38% fast, with all six x86-64 cells null as the control required. The select is more
	 * work than the mispredictions it saves.
	 */
	private int extendLeft(byte[] residues, int start, int sOff, int qOff) {
		if (BLOCK_EXTEND) {
			return extendLeftBlocks(residues, start, sOff, qOff);
		}
		final int n = Math.min(sOff, qOff);
		int best = n + 1, score = 0, maxScore = 0, floor = -xDrop;
		final int sBase = start + sOff - n, qBase = qOff - n;
		for (int i = n; i >= 0; i--) {
			score += PADDED[((query[qBase + i] << 5) + residues[sBase + i]) & 1023];
			if (score > maxScore) {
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
		if (BLOCK_EXTEND) {
			return extendRightBlocks(residues, start, length, sOff, qOff, maxScore);
		}
		final int n = Math.min(length - sOff, query.length - qOff);
		int best = -1, score = maxScore, i;
		int floor = Math.max(0, maxScore - xDrop);
		for (i = 0; i < n; i++) {
			score += PADDED[((query[qOff + i] << 5) + residues[start + sOff + i]) & 1023];
			if (score > maxScore) {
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

	/**
	 * {@link #extendLeft} with {@link #BLOCK_EXTEND}: whole blocks of {@link #LANES} cells while they fit, then the
	 * rest one cell at a time. The cell arithmetic is written out here rather than called, so that no vector value
	 * crosses a call boundary.
	 */
	private int extendLeftBlocks(byte[] residues, int start, int sOff, int qOff) {
		final int n = Math.min(sOff, qOff);
		int best = n + 1, score = 0, maxScore = 0, floor = -xDrop;
		final int sBase = start + sOff - n, qBase = qOff - n;
		int i = n;
		// Cells i down to i - LANES + 1. Both loads stay in their array because i <= n.
		for (; i - LANES + 1 >= 0; i -= LANES) {
			final int lo = i - LANES + 1;
			final IntVector rows = ((IntVector) ByteVector.fromArray(BYTES, query, qBase + lo)
					.convertShape(VectorOperators.B2I, INTS, 0)).lanewise(VectorOperators.LSHL, 5);
			final IntVector letters = (IntVector) ByteVector.fromArray(BYTES, residues, sBase + lo)
					.convertShape(VectorOperators.B2I, INTS, 0);
			rows.add(letters).and(1023).rearrange(REVERSE).intoArray(cellIndex, 0);
			IntVector scores = IntVector.fromArray(INTS, PADDED_INTS, 0, cellIndex, 0);
			// Constant shifts: a loop over `shift <<= 1` is not a counted loop, so C2 leaves the argument of
			// unslice variable and the Vector API takes its generic path instead of the shuffle intrinsic.
			scores = scores.add(scores.unslice(1));
			scores = scores.add(scores.unslice(2));
			scores = scores.add(scores.unslice(4));
			if (LANES > 8) {
				scores = scores.add(scores.unslice(8));
			}
			scores = scores.add(score);
			IntVector top = scores.max(scores.unslice(1));
			top = top.max(top.unslice(2));
			top = top.max(top.unslice(4));
			if (LANES > 8) {
				top = top.max(top.unslice(8));
			}
			top = top.max(maxScore);
			final int stop = scores.compare(VectorOperators.LE, top.sub(xDrop)).firstTrue();
			// The constant lane on the common path: a variable one goes through memory.
			final int newMax = stop < LANES ? top.lane(stop) : top.lane(LANES - 1);
			if (newMax > maxScore) {
				// BLAST keeps the first cell of equal maxima, which is the lowest lane.
				best = i - scores.compare(VectorOperators.EQ, newMax).firstTrue();
				maxScore = newMax;
				floor = maxScore - xDrop;
			}
			if (stop < LANES) {
				extensionLength = n - best + 1;
				return maxScore;
			}
			score = scores.lane(LANES - 1);
		}
		for (; i >= 0; i--) {
			score += PADDED[((query[qBase + i] << 5) + residues[sBase + i]) & 1023];
			if (score > maxScore) {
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

	/** {@link #extendRight} with {@link #BLOCK_EXTEND}; see {@link #extendLeftBlocks}. */
	private int extendRightBlocks(byte[] residues, int start, int length, int sOff, int qOff, int maxScore) {
		final int n = Math.min(length - sOff, query.length - qOff);
		int best = -1, score = maxScore, i = 0;
		int floor = Math.max(0, maxScore - xDrop);
		// Cells i to i + LANES - 1. Both loads stay in their array because i + LANES <= n.
		for (; i + LANES <= n; i += LANES) {
			final IntVector rows = ((IntVector) ByteVector.fromArray(BYTES, query, qOff + i)
					.convertShape(VectorOperators.B2I, INTS, 0)).lanewise(VectorOperators.LSHL, 5);
			final IntVector letters = (IntVector) ByteVector.fromArray(BYTES, residues, start + sOff + i)
					.convertShape(VectorOperators.B2I, INTS, 0);
			rows.add(letters).and(1023).intoArray(cellIndex, 0);
			IntVector scores = IntVector.fromArray(INTS, PADDED_INTS, 0, cellIndex, 0);
			// Constant shifts: a loop over `shift <<= 1` is not a counted loop, so C2 leaves the argument of
			// unslice variable and the Vector API takes its generic path instead of the shuffle intrinsic.
			scores = scores.add(scores.unslice(1));
			scores = scores.add(scores.unslice(2));
			scores = scores.add(scores.unslice(4));
			if (LANES > 8) {
				scores = scores.add(scores.unslice(8));
			}
			scores = scores.add(score);
			IntVector top = scores.max(scores.unslice(1));
			top = top.max(top.unslice(2));
			top = top.max(top.unslice(4));
			if (LANES > 8) {
				top = top.max(top.unslice(8));
			}
			top = top.max(maxScore);
			final int stop = scores.compare(VectorOperators.LE, top.sub(xDrop).max(0)).firstTrue();
			final int newMax = stop < LANES ? top.lane(stop) : top.lane(LANES - 1);
			if (newMax > maxScore) {
				best = i + scores.compare(VectorOperators.EQ, newMax).firstTrue();
				maxScore = newMax;
				floor = Math.max(0, maxScore - xDrop);
			}
			if (stop < LANES) {
				extensionLength = best + 1;
				lastSubjectOffset = sOff + i + stop;
				return maxScore;
			}
			score = scores.lane(LANES - 1);
		}
		for (; i < n; i++) {
			score += PADDED[((query[qOff + i] << 5) + residues[start + sOff + i]) & 1023];
			if (score > maxScore) {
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
