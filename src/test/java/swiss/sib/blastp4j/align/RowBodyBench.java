package swiss.sib.blastp4j.align;

import java.util.concurrent.TimeUnit;
import java.util.random.RandomGenerator;

import org.openjdk.jmh.annotations.Benchmark;
import org.openjdk.jmh.annotations.BenchmarkMode;
import org.openjdk.jmh.annotations.Fork;
import org.openjdk.jmh.annotations.Measurement;
import org.openjdk.jmh.annotations.Mode;
import org.openjdk.jmh.annotations.OutputTimeUnit;
import org.openjdk.jmh.annotations.Scope;
import org.openjdk.jmh.annotations.Setup;
import org.openjdk.jmh.annotations.State;
import org.openjdk.jmh.annotations.Warmup;

import jdk.incubator.vector.IntVector;
import jdk.incubator.vector.ShortVector;
import jdk.incubator.vector.VectorMask;
import jdk.incubator.vector.VectorOperators;
import jdk.incubator.vector.VectorSpecies;

/**
 * Step 11's second gate: {@link SemiGappedLanes#row}'s cell body at int width against short width, per cell.
 * <p>
 * {@link GatherWidthBench} settled the lookup -- {@code ShortVector}'s indexed load falls back to scalar, so a
 * 16-bit kernel must keep two int gathers and pack them, which on x86-64 is already 12% cheaper than keeping them
 * as ints. What that leaves is the rest of the body: about twenty vector operations a cell, all of which a 16-bit
 * kernel would do for twice as many extensions at once. This measures exactly that body, with nothing of the lane
 * scheduler around it.
 * <p>
 * The two benchmarks cover the <b>same number of extension cells</b>: {@link #rowInt} runs {@code 2 * SLOTS}
 * iterations over {@code L} lanes, {@link #rowShort} runs {@code SLOTS} over {@code 2 * L}. So their scores are
 * directly comparable, and the ratio is what a 16-bit `SemiGappedLanes` would do to the row.
 * <p>
 * The sentinel at short width is {@code Short.MIN_VALUE / 2}, as {@code GappedAligner.MININT} is
 * {@code Integer.MIN_VALUE / 2}. The range argument that makes this legal is the plan's: BLOSUM62's largest cell
 * is 11, so no score passes {@code 11 * 2976 < 32767}, and a floor of {@code best - xDrop} with {@code xDrop <=
 * 8180} stays above -16384. Extensions outside that fall back to 32-bit cells, which this benchmark does not model
 * because it is measuring the fast path.
 */
@BenchmarkMode(Mode.AverageTime)
@OutputTimeUnit(TimeUnit.NANOSECONDS)
@Warmup(iterations = 5, time = 1)
@Measurement(iterations = 10, time = 1)
@Fork(value = 1, jvmArgs = { "--add-modules", "jdk.incubator.vector" })
@State(Scope.Benchmark)
public class RowBodyBench {
	static final VectorSpecies<Integer> S = IntVector.SPECIES_PREFERRED;
	static final VectorSpecies<Short> H = ShortVector.SPECIES_PREFERRED;
	static final int L = S.length(), LH = H.length();
	/** Cells of a row to run; the real mean band is 38.5, so this is several rows' worth. */
	static final int SLOTS = 256;
	static final int MININT = Integer.MIN_VALUE / 2;
	static final short MINSHORT = Short.MIN_VALUE / 2;

	// Int-width state, as SemiGappedLanes holds it.
	private int[] dbI, dgI, ringI, matsI, ixI, kStartI, widthI, rowI, xDropI, bestI;
	// Short-width state: the same cells, twice the lanes. The matrix table stays int, for the gather.
	private short[] dbH, dgH;
	private int[] ringH, matsH, ixH, rowH;
	private short[] kStartH, widthH, xDropH, bestH;

	@Setup
	public void setup() {
		final RandomGenerator r = RandomGenerator.getDefault();
		final int slots = SLOTS + 64;
		dbI = new int[slots * L];
		dgI = new int[slots * L];
		ringI = new int[2 * slots * L];
		matsI = new int[L << 10];
		ixI = new int[L];
		dbH = new short[slots * LH];
		dgH = new short[slots * LH];
		ringH = new int[2 * slots * LH];
		matsH = new int[LH << 10];
		ixH = new int[LH];
		rowH = new int[LH];
		for (int i = 0; i < dbI.length; i++) {
			dbI[i] = r.nextInt(-200, 200);
			dgI[i] = r.nextInt(-200, 200);
		}
		for (int i = 0; i < dbH.length; i++) {
			dbH[i] = (short) r.nextInt(-200, 200);
			dgH[i] = (short) r.nextInt(-200, 200);
		}
		for (int i = 0; i < ringI.length; i++) {
			ringI[i] = r.nextInt(32);
		}
		for (int i = 0; i < ringH.length; i++) {
			ringH[i] = r.nextInt(32);
		}
		for (int i = 0; i < matsI.length; i++) {
			matsI[i] = r.nextInt(-4, 12);
		}
		for (int i = 0; i < matsH.length; i++) {
			matsH[i] = r.nextInt(-4, 12);
		}
		kStartI = new int[L];
		widthI = new int[L];
		rowI = new int[L];
		xDropI = new int[L];
		bestI = new int[L];
		for (int l = 0; l < L; l++) {
			kStartI[l] = r.nextInt(8);
			widthI[l] = 40 + r.nextInt(24);
			rowI[l] = (l << 10) | (r.nextInt(32) << 5);
			xDropI[l] = 38;
			bestI[l] = r.nextInt(100);
		}
		kStartH = new short[LH];
		widthH = new short[LH];
		xDropH = new short[LH];
		bestH = new short[LH];
		for (int l = 0; l < LH; l++) {
			kStartH[l] = (short) r.nextInt(8);
			widthH[l] = (short) (40 + r.nextInt(24));
			rowH[l] = (l << 10) | (r.nextInt(32) << 5);
			xDropH[l] = 38;
			bestH[l] = (short) r.nextInt(100);
		}
		System.out.printf("%nint %s (%d lanes), short %s (%d lanes); cells an op %d both;"
				+ " dp bytes: int %d, short %d%n",
				S, L, H, LH, 2 * SLOTS * L, dbI.length * 4, dbH.length * 2);
	}

	/** Today's body: two sweeps of {@code SLOTS} slots over {@code L} lanes. */
	@Benchmark
	public int rowInt() {
		final IntVector kStartV = IntVector.fromArray(S, kStartI, 0), widthV = IntVector.fromArray(S, widthI, 0);
		final IntVector rowV = IntVector.fromArray(S, rowI, 0);
		final IntVector xDropV = IntVector.fromArray(S, xDropI, 0);
		final int goe = 12, ext = 1;
		IntVector bestV = IntVector.fromArray(S, bestI, 0);
		IntVector bestK = IntVector.zero(S), gapRowV = IntVector.broadcast(S, MININT);
		final int[] db = dbI, dg = dgI, rg = ringI, ix = ixI;
		for (int pass = 0; pass < 2; pass++) {
		for (int k = 0; k < SLOTS; k++) {
			final IntVector kv = IntVector.broadcast(S, k);
			final IntVector d = kv.sub(kStartV);
			rowV.or(IntVector.fromArray(S, rg, k * L)).intoArray(ix, 0);
			final IntVector diag = IntVector.fromArray(S, matsI, 0, ix, 0)
					.blend(MININT, d.compare(VectorOperators.EQ, 0));
			final int at = k * L;
			final IntVector oldBest = IntVector.fromArray(S, db, at);
			final IntVector oldGap = IntVector.fromArray(S, dg, at);
			final IntVector s = oldBest.add(diag).max(oldGap.max(gapRowV));
			final VectorMask<Integer> dead = s.compare(VectorOperators.LT, bestV.sub(xDropV))
					.or(d.compare(VectorOperators.UGE, widthV));
			bestK = bestK.blend(kv, s.compare(VectorOperators.GT, bestV).andNot(dead));
			bestV = bestV.max(s.blend(MININT, dead));
			final IntVector open = s.sub(goe);
			gapRowV = open.max(gapRowV.sub(ext)).blend(gapRowV, dead);
			s.blend(MININT, dead).intoArray(db, at);
			open.max(oldGap.sub(ext)).blend(oldGap, dead).intoArray(dg, at);
		}
		}
		return bestV.add(bestK).reduceLanes(VectorOperators.ADD);
	}

	/** A 16-bit body: one sweep of {@code SLOTS} slots over {@code 2 * L} lanes, the gather packed from two int ones. */
	@Benchmark
	public int rowShort() {
		final ShortVector kStartV = ShortVector.fromArray(H, kStartH, 0), widthV = ShortVector.fromArray(H, widthH, 0);
		final ShortVector xDropV = ShortVector.fromArray(H, xDropH, 0);
		final IntVector row0 = IntVector.fromArray(S, rowH, 0), row1 = IntVector.fromArray(S, rowH, L);
		final short goe = 12, ext = 1;
		ShortVector bestV = ShortVector.fromArray(H, bestH, 0);
		ShortVector bestK = ShortVector.zero(H), gapRowV = ShortVector.broadcast(H, MINSHORT);
		final short[] db = dbH, dg = dgH;
		final int[] rg = ringH, ix = ixH;
		for (int k = 0; k < SLOTS; k++) {
			final ShortVector kv = ShortVector.broadcast(H, (short) k);
			final ShortVector d = kv.sub(kStartV);
			// The indices stay int: two halves, each L lanes, stored for the two gathers.
			row0.or(IntVector.fromArray(S, rg, k * LH)).intoArray(ix, 0);
			row1.or(IntVector.fromArray(S, rg, k * LH + L)).intoArray(ix, L);
			final IntVector g0 = IntVector.fromArray(S, matsH, 0, ix, 0);
			final IntVector g1 = IntVector.fromArray(S, matsH, 0, ix, L);
			final ShortVector diag = ((ShortVector) g0.convertShape(VectorOperators.I2S, H, 0))
					.lanewise(VectorOperators.OR, (ShortVector) g1.convertShape(VectorOperators.I2S, H, -1))
					.blend(MINSHORT, d.compare(VectorOperators.EQ, 0));
			final int at = k * LH;
			final ShortVector oldBest = ShortVector.fromArray(H, db, at);
			final ShortVector oldGap = ShortVector.fromArray(H, dg, at);
			final ShortVector s = oldBest.add(diag).max(oldGap.max(gapRowV));
			final VectorMask<Short> dead = s.compare(VectorOperators.LT, bestV.sub(xDropV))
					.or(d.compare(VectorOperators.UGE, widthV));
			bestK = bestK.blend(kv, s.compare(VectorOperators.GT, bestV).andNot(dead));
			bestV = bestV.max(s.blend(MINSHORT, dead));
			final ShortVector open = s.sub(goe);
			gapRowV = open.max(gapRowV.sub(ext)).blend(gapRowV, dead);
			s.blend(MINSHORT, dead).intoArray(db, at);
			open.max(oldGap.sub(ext)).blend(oldGap, dead).intoArray(dg, at);
		}
		return bestV.add(bestK).reduceLanes(VectorOperators.ADD);
	}
}
