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
import jdk.incubator.vector.VectorOperators;
import jdk.incubator.vector.VectorSpecies;

/**
 * Step 11's gate: what a 16-bit DP cell would do to {@link SemiGappedLanes}' substitution-score gather.
 * <p>
 * In {@code SemiGappedLanes.row} a lane is a whole extension with its own 32x32 matrix, so the scores of all lanes
 * come from {@code mats} ({@code L << 10}) with one gather. Narrowing the cells to 16 bits doubles the lanes a
 * vector holds, which halves the vector operations per cell for everything *except* the gather: no x86 ISA has a
 * 16-bit gather, so {@code ShortVector.fromArray(..., indexMap, ...)} decomposes into two int index vectors
 * ({@code vix0}, {@code vix1}) and whatever C2 can make of them. If that costs more per element than today's int
 * gather, the lane doubling is paid for before it starts.
 * <p>
 * The three kernels cover the same {@code 2 * L} elements and the same {@code L * 4 KB} table, so they are directly
 * comparable per cell:
 * <ul>
 * <li>{@link #intGathers} -- two int gathers, which is what the code does today, twice.
 * <li>{@link #shortGather} -- one short gather, the natural form of a 16-bit kernel.
 * <li>{@link #intGathersNarrowed} -- two int gathers narrowed and joined into one short vector, the fallback if
 * the short gather is poor: it keeps today's gather and pays a pack instead.
 * </ul>
 * Indices come from 64 precomputed blocks picked by the loop counter, so nothing is loop-invariant, and the
 * accumulation is by vector add with a single reduction at the end, so no horizontal operation is in the loop.
 * The checksums of all three must agree.
 */
@BenchmarkMode(Mode.AverageTime)
@OutputTimeUnit(TimeUnit.NANOSECONDS)
@Warmup(iterations = 5, time = 1)
@Measurement(iterations = 10, time = 1)
@Fork(value = 1, jvmArgs = { "--add-modules", "jdk.incubator.vector" })
@State(Scope.Benchmark)
public class GatherWidthBench {
	static final VectorSpecies<Integer> I = IntVector.SPECIES_PREFERRED;
	static final VectorSpecies<Short> H = ShortVector.SPECIES_PREFERRED;
	/** Index blocks, so the gather is not loop-invariant; a power of two. */
	static final int BLOCKS = 64;

	/** Today's table: one 32x32 int matrix for each of {@code I.length()} lanes. */
	private int[] mats;
	/** A 16-bit kernel's table: one 32x32 short matrix for each of {@code H.length()} lanes -- the same bytes. */
	private short[] matsShort;
	/** The narrowed design's table: int matrices for {@code H.length()} lanes, so twice the bytes. */
	private int[] matsWide;
	/** Indices into {@code mats} ({@code I.length()} lanes a block) and into the wide tables. */
	private int[] ixInt, ixShort;

	@Setup
	public void setup() {
		final int li = I.length(), lh = H.length();
		// The table as SemiGappedLanes holds it: one 32x32 matrix a lane, same bytes at either width.
		final RandomGenerator r = RandomGenerator.getDefault();
		mats = new int[li << 10];
		matsWide = new int[lh << 10];
		matsShort = new short[lh << 10];
		for (int i = 0; i < mats.length; i++) {
			mats[i] = r.nextInt(-32, 32);
		}
		for (int i = 0; i < matsWide.length; i++) {
			matsWide[i] = r.nextInt(-32, 32);
			matsShort[i] = (short) matsWide[i];
		}
		// row() builds (lane << 10) | (a << 5 | b): the lane's matrix, a cell of it.
		ixInt = new int[BLOCKS * li];
		for (int i = 0; i < ixInt.length; i++) {
			ixInt[i] = ((i % li) << 10) | r.nextInt(1024);
		}
		ixShort = new int[BLOCKS * lh];
		for (int i = 0; i < ixShort.length; i++) {
			ixShort[i] = ((i % lh) << 10) | r.nextInt(1024);
		}
		System.out.printf("%nint %s (%d lanes), short %s (%d lanes); tables: mats %d KB, matsShort %d KB,"
				+ " matsWide %d KB%n", I, li, H, lh, mats.length * 4 / 1024, matsShort.length * 2 / 1024,
				matsWide.length * 4 / 1024);
	}

	/** Today: two int gathers of {@code I.length()} lanes, covering the cells one short vector would. */
	@Benchmark
	public int intGathers() {
		final int li = I.length();
		IntVector a0 = IntVector.zero(I), a1 = IntVector.zero(I);
		for (int b = 0; b < 2 * BLOCKS; b += 2) {
			a0 = a0.add(IntVector.fromArray(I, mats, 0, ixInt, (b % BLOCKS) * li));
			a1 = a1.add(IntVector.fromArray(I, mats, 0, ixInt, ((b + 1) % BLOCKS) * li));
		}
		return a0.add(a1).reduceLanes(VectorOperators.ADD);
	}

	/** A 16-bit kernel: one short gather of {@code H.length()} lanes, the same bytes of table. */
	@Benchmark
	public int shortGather() {
		final int lh = H.length();
		ShortVector a = ShortVector.zero(H);
		for (int b = 0; b < BLOCKS; b++) {
			a = a.add(ShortVector.fromArray(H, matsShort, 0, ixShort, b * lh));
		}
		return a.reduceLanes(VectorOperators.ADD);
	}

	/**
	 * The fallback: keep the int gather that the hardware has and pay a pack, so the DP arithmetic can be 16-bit
	 * while the lookup stays 32-bit. Costs twice the table bytes, because it needs an int matrix per short lane.
	 */
	@Benchmark
	public int intGathersNarrowed() {
		final int li = I.length(), lh = H.length();
		ShortVector a = ShortVector.zero(H);
		for (int b = 0; b < BLOCKS; b++) {
			final int o = b * lh;
			final IntVector v0 = IntVector.fromArray(I, matsWide, 0, ixShort, o);
			final IntVector v1 = IntVector.fromArray(I, matsWide, 0, ixShort, o + li);
			// part 0 fills the low lanes, part -1 the high ones; the other half is zero, so OR joins them.
			a = a.add(((ShortVector) v0.convertShape(VectorOperators.I2S, H, 0))
					.lanewise(VectorOperators.OR, (ShortVector) v1.convertShape(VectorOperators.I2S, H, -1)));
		}
		return a.reduceLanes(VectorOperators.ADD);
	}
}
