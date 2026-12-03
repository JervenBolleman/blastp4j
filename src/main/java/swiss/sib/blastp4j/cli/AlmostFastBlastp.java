package swiss.sib.blastp4j.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.OutputStreamWriter;
import java.io.PrintStream;
import java.io.Writer;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;

import swiss.sib.blastp4j.align.Hsp;
import swiss.sib.blastp4j.db.BlastDbReader;
import swiss.sib.blastp4j.db.FastaReader;
import swiss.sib.blastp4j.db.SequenceDatabase;
import swiss.sib.blastp4j.output.TabularFormat;
import swiss.sib.blastp4j.search.BlastpSearch;
import swiss.sib.blastp4j.search.QueryBatches;
import swiss.sib.blastp4j.stats.ScoringParameters;
import swiss.sib.blastp4j.stats.Statistics;
import swiss.sib.blastp4j.search.Task;
import swiss.sib.blastp4j.util.Arithmetic;

/**
 * The {@code almostfastblastp} command: {@link FastBlastp} where the results may differ slightly from
 * {@code blastp -task blastp-fast}'s, for changes that make the search faster but not bit for bit BLAST's, such as
 * fused multiply-adds in the floating-point code. {@link FastBlastp} stays exact. A copy of it that differs only in
 * the search's {@link Arithmetic}: {@link Arithmetic#FAST} (for now the logarithms of the composition-based stage's
 * target-frequency optimizer).
 * <p>
 * It completes the pair of pairs: {@link Blastp} and {@link FastBlastp} are exact, for the default task and for
 * {@code blastp-fast}; {@link AlmostBlastp} and this are their inexact siblings. The optimizer is a larger share of
 * {@code blastp-fast}'s work than of blastp's -- the compressed seeding takes work out of every other stage and
 * leaves that one where it was -- so this is where {@link Arithmetic#FAST} has the most to give.
 *
 * <pre>
 * almostfastblastp -query queries.fasta -db uniprot_sprot.fasta -outfmt "6 std btop" -num_threads 8 -out hits.tsv
 * </pre>
 *
 * The database is a BLAST protein database made by {@code makeblastdb}, or a FASTA file (plain or gzip-compressed).
 * For a FASTA file the results are those blastp gives for a database built from it with
 * {@code makeblastdb -parse_seqids}. Options of blastp that are not implemented are accepted
 * only with their default value.
 */
public final class AlmostFastBlastp {
	static final String VERSION = "almostfastblastp (blastp4j 0.1.0, close to BLAST+ 2.17.0 blastp -task blastp-fast)";

	static final String USAGE = """
			Usage: almostfastblastp -query FILE -db DB [options]

			Searches protein sequences against a protein database and writes the results as BLAST+ blastp's
			tabular output (-outfmt 6), as BLAST+'s blastp -task blastp-fast. Results may differ slightly from it
			for the same parameters (for its exact results use fastblastp).

			  -query FILE             query sequences, FASTA (plain or .gz)
			  -db DB                  database: a BLAST protein database (the makeblastdb -out name), or
			                          a FASTA file (plain or .gz)
			  -out FILE               output file (default: standard output)
			  -outfmt "6 [FIELDS]"    tabular output; fields as in blastp: std qseqid sseqid qacc qaccver sacc
			                          saccver qlen slen qstart
			                          qend sstart send qseq sseq evalue bitscore score length pident nident
			                          mismatch positive gapopen gaps ppos qcovhsp btop (default: 6, i.e. std)
			  -evalue X               E-value cutoff (default 10)
			  -max_target_seqs N      number of subjects to report per query (default 500)
			  -max_hsps N             number of HSPs to report per subject (default: all)
			  -comp_based_stats MODE  composition-based statistics: 2, T or D (default, conditional score matrix
			                          adjustment) or 0 or F (none)
			  -num_threads N          threads (default: number of processors)
			  -version                print the version
			  -h, -help               print this help

			Accepted with blastp-fast's value only: -task blastp-fast, -matrix BLOSUM62, -gapopen 11,
			-gapextend 1, -word_size 5, -threshold 20, -window_size 40, -seg no.
			""";

	/** Options that almostfastblastp implements only with blastp-fast's value. */
	static final Map<String, String> FIXED = Map.of("task", "blastp-fast", "matrix", "BLOSUM62", "gapopen", "11",
			"gapextend", "1", "word_size", "5", "threshold", "20", "window_size", "40", "seg", "no");

	/** A usage error. */
	static final class UsageException extends Exception {
		UsageException(String message) {
			super(message);
		}
	}

	/** The parsed command line. */
	record Options(Path query, Path db, Path out, List<TabularFormat.Column> columns, double evalue,
			int maxTargetSeqs, int maxHsps, boolean compositionBased, int threads) {
	}

	static Options parse(String[] args) throws UsageException {
		Map<String, String> values = new HashMap<>();
		for (int i = 0; i < args.length; i++) {
			String a = args[i];
			if (!a.startsWith("-") || a.length() < 2) {
				throw new UsageException("unexpected argument '" + a + "'");
			}
			String name = a.substring(a.startsWith("--") ? 2 : 1);
			if (i + 1 >= args.length) {
				throw new UsageException("option -" + name + " needs a value");
			}
			if (values.put(name, args[++i]) != null) {
				throw new UsageException("option -" + name + " is given twice");
			}
		}
		for (String name : values.keySet()) {
			switch (name) {
			case "query", "db", "out", "outfmt", "evalue", "max_target_seqs", "max_hsps", "comp_based_stats",
					"num_threads" -> {
			}
			default -> {
				String fixed = FIXED.get(name);
				if (fixed == null) {
					throw new UsageException("unknown or unsupported option -" + name);
				}
				if (!fixed.equalsIgnoreCase(values.get(name))) {
					throw new UsageException("-" + name + " " + values.get(name) + " is not supported; only "
							+ fixed + " (blastp-fast's value) is");
				}
			}
			}
		}
		if (!values.containsKey("query") || !values.containsKey("db")) {
			throw new UsageException("-query and -db are required");
		}
		String outfmt = values.getOrDefault("outfmt", "6").trim();
		String[] fmt = outfmt.split("\\s+", 2);
		if (!fmt[0].equals("6")) {
			throw new UsageException("only -outfmt 6 (tabular) is supported, not '" + fmt[0] + "'");
		}
		List<TabularFormat.Column> columns;
		try {
			columns = TabularFormat.parseColumns(fmt.length > 1 ? fmt[1] : "std");
		} catch (IllegalArgumentException e) {
			throw new UsageException(e.getMessage());
		}
		boolean cbs = switch (values.getOrDefault("comp_based_stats", "2")) {
		case "2", "T", "t", "D", "d" -> true;
		case "0", "F", "f" -> false;
		default -> throw new UsageException("-comp_based_stats " + values.get("comp_based_stats")
				+ " is not supported; use 2 (the default) or 0");
		};
		double evalue = number(values, "evalue", 10.0);
		if (!(evalue > 0)) {
			throw new UsageException("-evalue must be positive");
		}
		int maxTargetSeqs = (int) integer(values, "max_target_seqs", 500, 1);
		int maxHsps = (int) integer(values, "max_hsps", 0, 1);
		int threads = (int) integer(values, "num_threads", Runtime.getRuntime().availableProcessors(), 1);
		return new Options(Path.of(values.get("query")), Path.of(values.get("db")),
				values.containsKey("out") ? Path.of(values.get("out")) : null, columns, evalue, maxTargetSeqs, maxHsps,
				cbs, threads);
	}

	private static double number(Map<String, String> values, String name, double dflt) throws UsageException {
		String v = values.get(name);
		if (v == null) {
			return dflt;
		}
		try {
			return Double.parseDouble(v);
		} catch (NumberFormatException e) {
			throw new UsageException("-" + name + " needs a number, not '" + v + "'");
		}
	}

	private static long integer(Map<String, String> values, String name, long dflt, long min) throws UsageException {
		String v = values.get(name);
		if (v == null) {
			return dflt;
		}
		try {
			long n = Long.parseLong(v);
			if (n < min || n > Integer.MAX_VALUE) {
				throw new UsageException("-" + name + " must be at least " + min);
			}
			return n;
		} catch (NumberFormatException e) {
			throw new UsageException("-" + name + " needs a whole number, not '" + v + "'");
		}
	}

	/** Runs the search; returns the exit status. */
	static int run(String[] args, PrintStream stdout, PrintStream stderr) {
		if (args.length == 0 || List.of(args).contains("-h") || List.of(args).contains("-help")
				|| List.of(args).contains("--help")) {
			stdout.print(USAGE);
			return args.length == 0 ? 1 : 0;
		}
		if (List.of(args).contains("-version") || List.of(args).contains("--version")) {
			stdout.println(VERSION);
			return 0;
		}
		Options o;
		try {
			o = parse(args);
		} catch (UsageException e) {
			stderr.println("almostfastblastp: " + e.getMessage());
			stderr.println("Try 'almostfastblastp -help'.");
			return 1;
		}
		try {
			search(o, stdout, stderr);
			return 0;
		} catch (IOException e) {
			stderr.println("almostfastblastp: " + e.getMessage());
			return 2;
		} catch (InterruptedException e) {
			Thread.currentThread().interrupt();
			return 3;
		}
	}

	static void search(Options o, PrintStream stdout, PrintStream stderr) throws IOException, InterruptedException {
		if (!Files.isReadable(o.query())) {
			throw new IOException("cannot read query file " + o.query());
		}
		SequenceDatabase queries = FastaReader.read(o.query());
		SequenceDatabase db = openDatabase(o.db());
		try (db; ExecutorService pool = Executors.newFixedThreadPool(o.threads());
				Writer out = o.out() != null ? Files.newBufferedWriter(o.out(), StandardCharsets.US_ASCII)
						: new BufferedWriter(new OutputStreamWriter(stdout, StandardCharsets.US_ASCII))) {
			search(o, queries, db, new Statistics(ScoringParameters.BLOSUM62_11_1, db.totalResidues()), pool, out,
					stderr);
		}
	}

	/** The database at {@code path}: a BLAST protein database, or a FASTA file. */
	static SequenceDatabase openDatabase(Path path) throws IOException {
		if (BlastDbReader.exists(path)) {
			return BlastDbReader.read(path);
		} else if (Files.isReadable(path)) {
			return FastaReader.read(path);
		}
		throw new IOException("cannot read database " + path + " (neither a FASTA file nor a BLAST database)");
	}

	/**
	 * Searches {@code queries} against {@code db} with the options' search parameters, in blastp's query batches, on
	 * {@code o.threads()} tasks of {@code pool}; writes the tabular rows to {@code out} and the warnings about skipped
	 * queries to {@code stderr}.
	 */
	static void search(Options o, SequenceDatabase queries, SequenceDatabase db, Statistics statistics,
			ExecutorService pool, Writer out, PrintStream stderr) throws IOException, InterruptedException {
		// Where almostfastblastp differs from blastp4j: blastp-fast's seeding and chaining.
		BlastpSearch search = new BlastpSearch(db, statistics, o.evalue(), o.compositionBased(), o.maxTargetSeqs(),
				o.maxHsps(), Arithmetic.FAST, Task.BLASTP_FAST);
		int[] lengths = new int[queries.size()];
		for (int q = 0; q < lengths.length; q++) {
			lengths[q] = queries.length(q);
		}
		QueryBatches batches = QueryBatches.blastp(lengths);
		// BLAST's batches: queries until a batch holds the batch size in residues. The preliminary stage scans the
		// database once for a batch; the later stages go query by query. The next batch is prepared (the skip checks,
		// the parameters, the lookup tables) on a thread of its own while this one is searched, so that the workers do
		// not wait for it.
		try (ExecutorService ahead = Executors.newSingleThreadExecutor(
				r -> Thread.ofPlatform().daemon().name("blastp4j-next-batch").unstarted(r))) {
			Future<BlastpSearch.Batch> next = ahead.submit(() -> search.batch(queries, 0, batches.batchSize()));
			while (next != null) {
				final BlastpSearch.Batch batch;
				try {
					batch = next.get();
				} catch (ExecutionException e) {
					throw e.getCause() instanceof RuntimeException r ? r : new IllegalStateException(e.getCause());
				}
				next = batch.end() < queries.size()
						? ahead.submit(() -> search.batch(queries, batch.end(), batches.batchSize()))
						: null;
				final int first = batch.first(), end = batch.end();
				final String[] skipped = batch.skipped();
				List<List<BlastpSearch.Hit>> prelim = batch.prepared() != null
						? search.prelim(batch.prepared(), pool, o.threads())
						: null;
				int inBatch = 0;
				for (int q = first; q < end; q++) {
					byte[] query = queries.sequence(q);
					boolean earlyTermination = batches.next();
					if (skipped[q - first] != null) {
						batches.done(false);
						stderr.println(
								"almostfastblastp: warning: query " + queries.id(q) + " skipped: " + skipped[q - first]);
						continue;
					}
					List<BlastpSearch.Hit> hits;
					try {
						BlastpSearch.Result result = prelim != null
								? search.finish(query, prelim.get(inBatch++), pool, o.threads(), earlyTermination)
								: search.search(query, pool, o.threads(), earlyTermination);
						batches.done(result.filledToCutoff());
						hits = result.hits();
					} catch (IllegalArgumentException e) {
						batches.done(false);
						stderr.println("almostfastblastp: warning: query " + queries.id(q) + " skipped: " + e.getMessage());
						continue;
					}
					for (BlastpSearch.Hit h : hits) {
						for (Hsp hsp : h.hsps()) {
							out.write(TabularFormat.row(o.columns(), queries.name(q), query, db, h.subject(), hsp,
									statistics));
							out.write('\n');
						}
					}
					out.flush();
				}
			}
		}
	}

	public static void main(String[] args) {
		Locale.setDefault(Locale.ROOT);
		System.exit(run(args, System.out, System.err));
	}
}
