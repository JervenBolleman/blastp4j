#!/usr/bin/env bash
# Compares BLAST+ blastp, blastp4j on the JVM and a native blastp4j on one search.
# Usage: bin/compare-blastp.sh [all|blast|tuned|jvm|ref|almost|native|blastfast|tunedfast|fast|fastref|almostfast]...   (default:
# all, which is blast, jvm and native)
# almost is almostblastp (cli.AlmostBlastp) from the same jar as jvm, whose results may differ slightly from blastp's.
# blastfast is BLAST+ blastp -task blastp-fast, and fast fastblastp (cli.FastBlastp) from the same jar, which gives
# blastp-fast's results; fastref is fastblastp from REF_JAR; almostfast is almostfastblastp (cli.AlmostFastBlastp)
# from the same jar as jvm, which is to fast what almost is to jvm. These four search FAST_QUERY (default QUERY):
# blastp-fast is so much faster that it needs more queries for a search long enough to leave the JIT's warm-up
# behind.
# tuned and tunedfast are blast and blastfast again, but running TUNED_BLASTP: a BLAST+ blastp compiled with -O3
# for this exact CPU model rather than for the 2003 x86-64 baseline NCBI ships. Without it the comparison is not
# language against language, it is a JIT that compiles for the host against a binary that cannot assume AVX-512 or
# even SVE; tuned is the control that separates the two. Its output must match blast's byte for byte, and the
# comparison below checks that on every round. .github/scripts/build-tuned-blastp.sh builds them.
#
# 1. ROUNDS timing rounds (default 5), the chosen systems interleaved in each round (/usr/bin/time: wall, user, sys,
#    involuntary and voluntary context switches, and the seconds the hypervisor took from the whole machine while the
#    round ran).
#    BASELINE_ROUNDS (default ROUNDS) of them time blast, blastfast and almost as well; later rounds time only the
#    code under test (jvm, ref, fast, fastref). A verdict is the ratio of two of those within one round, and BLAST+
#    repeats to about a third of a percent, so rounds beyond the first few buy it nothing and cost as much as the
#    ones that do buy something.
# 2. One perf stat run per system (instructions, cycles, branches, branch misses, and the stall and cache-refill
#    events this machine's perf knows, as on the Neoverse-N2 or Intel cores), after all timing rounds; skipped where
#    perf has no hardware counters, which is every hosted x86-64 runner.
# 3. For each of jvm, almost and fast chosen, one run with async-profiler (CPU samples, flame graph in
#    <system>-profile.html), and one that prints the machine code of the seed, align and compo packages with the
#    samples of each instruction (<system>-machcode.txt).
# Every output is compared with the first one written of its task (BLAST+'s when blast, or blastfast, is chosen):
# blastfast, fast and fastref with each other, the others with each other.
#
# DIAGNOSTICS=false stops after step 2: step 3 runs every system twice more, which costs about as much as all the
# rounds, and a run whose point is the wall times does not need it. COUNTERS=false drops step 2 as well; it follows
# DIAGNOSTICS unless it is set, and DIAGNOSTICS=true turns it on. They are separate because they do not cost the
# same: step 2 is one search a system where the counters exist and nothing at all where they do not, so every
# repeat of a comparison run can afford it, and one job's counters are a single sample where three are a spread.
#
# Settings (environment): QUERY, DB, THREADS (8), ROUNDS (5), BASELINE_ROUNDS (ROUNDS), DIAGNOSTICS (true), COUNTERS (DIAGNOSTICS), OUT (target/compare), BLASTP (blastp on PATH),
# TIME (GNU time, for -o and -f; default /usr/bin/time, on macOS gtime from Homebrew's gnu-time), JAVA_HOME or JAVA, NATIVE (the native executable, needed for native), TUNED_BLASTP (a blastp built for this exact CPU, needed for tuned and tunedfast), ASYNC_PROFILER (libasyncProfiler.so; without
# it the profile run is skipped). The JVM runs the jar built by "mvn package", with this machine's options from
# bin/jvm.options (as bin/blastp4j). ref runs another build's jar, REF_JAR, with the options of that build's tree,
# REF_HOME (default this tree's): blastp4j at another commit, to compare code and options on the same machine.
set -e
HERE="$(cd "$(dirname "$0")/.." && pwd)"
QUERY="${QUERY:-$HERE/src/test/resources/queries/uniprot_human.fasta}"
FAST_QUERY="${FAST_QUERY:-$QUERY}"
DB="${DB:-$HOME/data/uniprot/blastdb/sprot}"
THREADS="${THREADS:-8}"
ROUNDS="${ROUNDS:-5}"
BASELINE_ROUNDS="${BASELINE_ROUNDS:-$ROUNDS}"
DIAGNOSTICS="${DIAGNOSTICS:-true}"
COUNTERS="${COUNTERS:-$DIAGNOSTICS}"
if [ "$DIAGNOSTICS" = true ]; then COUNTERS=true; fi
OUT="${OUT:-$HERE/target/compare}"
BLASTP="${BLASTP:-blastp}"
JAVA="${JAVA:-${JAVA_HOME:+$JAVA_HOME/bin/}java}"
ASYNC_PROFILER="${ASYNC_PROFILER:-}"
TIME="${TIME:-/usr/bin/time}"

SYSTEMS=()
for a in "${@:-all}"; do
	case "$a" in
	all) SYSTEMS=(blast jvm native) ;;
	blast | tuned | jvm | ref | almost | native | blastfast | tunedfast | fast | fastref | almostfast) SYSTEMS+=("$a") ;;
	*)
		echo "usage: $0 [all|blast|tuned|jvm|ref|almost|native|blastfast|tunedfast|fast|fastref|almostfast]..." >&2
		exit 1
		;;
	esac
done

JAR="$(ls "$HERE"/target/blastp4j-*.jar 2>/dev/null | grep -v -e sources -e javadoc | head -1)"
for s in "${SYSTEMS[@]}"; do
	case $s in
	jvm | almost | fast | almostfast) [ -n "$JAR" ] || { echo "compare-blastp: no jar in $HERE/target; run 'mvn package' first" >&2; exit 1; } ;;
	ref | fastref) [ -f "${REF_JAR:-}" ] || { echo "compare-blastp: set REF_JAR to the jar to compare with" >&2; exit 1; } ;;
	native) [ -x "${NATIVE:-}" ] || { echo "compare-blastp: set NATIVE to the native blastp4j executable" >&2; exit 1; } ;;
	tuned | tunedfast) [ -x "${TUNED_BLASTP:-}" ] || { echo "compare-blastp: set TUNED_BLASTP to the blastp built for this CPU" >&2; exit 1; } ;;
	esac
done
mkdir -p "$OUT"

# The command of a system, before the blastp options; extra JVM options as further arguments.
command_of() {
	case $1 in
	blast) echo "$BLASTP" ;;
	jvm) echo "$JAVA $("$HERE/bin/jvm-options") ${2:-} -jar $JAR" ;;
	almost) echo "$JAVA $("$HERE/bin/jvm-options") ${2:-} -cp $JAR swiss.sib.blastp4j.cli.AlmostBlastp" ;;
	blastfast) echo "$BLASTP -task blastp-fast" ;;
	fast) echo "$JAVA $("$HERE/bin/jvm-options") ${2:-} -cp $JAR swiss.sib.blastp4j.cli.FastBlastp" ;;
	almostfast) echo "$JAVA $("$HERE/bin/jvm-options") ${2:-} -cp $JAR swiss.sib.blastp4j.cli.AlmostFastBlastp" ;;
	fastref) echo "$JAVA $("${REF_HOME:-$HERE}/bin/jvm-options") ${2:-} -cp $REF_JAR swiss.sib.blastp4j.cli.FastBlastp" ;;
	ref) echo "$JAVA $("${REF_HOME:-$HERE}/bin/jvm-options") ${2:-} -jar $REF_JAR" ;;
	tuned) echo "$TUNED_BLASTP" ;;
	tunedfast) echo "$TUNED_BLASTP -task blastp-fast" ;;
	native) echo "$NATIVE" ;;
	esac
}

# The reference output of each task: blastp's, and blastp -task blastp-fast's (plain variables: macOS has bash 3).
REFERENCE_blastp=""
REFERENCE_fast=""
# Runs one search, its output in $OUT/$2.tsv, and compares it with its task's reference.
search() {
	local system=$1 name=$2 task=blastp reference query=$QUERY
	case $1 in blastfast | tunedfast | fast | fastref | almostfast) task=fast query=$FAST_QUERY ;; esac
	shift 2
	"$@" $(command_of "$system" "${JVM_EXTRA:-}") -query "$query" -db "$DB" -outfmt '6 std btop' -num_threads "$THREADS" \
		-out "$OUT/$name.tsv" >"$OUT/$name.log" 2>&1
	eval "reference=\$REFERENCE_$task"
	if [ -z "$reference" ]; then
		eval "REFERENCE_$task=\$OUT/\$name.tsv"
		SAME="reference"
	elif cmp -s "$reference" "$OUT/$name.tsv"; then
		SAME="identical"
	else
		SAME="DIFFERENT from $(basename "$reference")"
	fi
}

# The seconds the hypervisor took from this whole machine, from the steal column of /proc/stat (field 9 of the "cpu"
# line, in clock ticks over all CPUs). A hosted runner is a virtual machine: a round can lose time to the host
# without that time showing in its own user or sys, and a round that lost a lot of it is a round to distrust. Unlike
# every hardware counter here this one needs no PMU, so it is the same measurement on both architectures -- it is
# all the x86-64 runners can say about where their cycles went. Empty where there is no /proc/stat (macOS).
TICK=$(getconf CLK_TCK 2>/dev/null || echo 100)
steal_seconds() { awk -v t="$TICK" '$1 == "cpu" { printf "%.2f", $9 / t }' /proc/stat 2>/dev/null; }
# " steal=<seconds>s" since the reading in $1, or nothing if either reading failed.
steal_since() {
	local b
	b=$(steal_seconds)
	if [ -n "$1" ] && [ -n "$b" ]; then
		awk -v a="$1" -v b="$b" 'BEGIN { printf " steal=%.2fs", b - a }'
	fi
}

echo "systems: ${SYSTEMS[*]}; query $QUERY (blastp-fast: $FAST_QUERY); db $DB; $THREADS threads; output in $OUT"
echo "== timing, $ROUNDS rounds (wall s, user s, sys s, involuntary and voluntary context switches, steal s)$([ "$BASELINE_ROUNDS" != "$ROUNDS" ] && echo ", $BASELINE_ROUNDS of them for blast, tuned, blastfast, tunedfast, almost and almostfast")"
for r in $(seq 1 "$ROUNDS"); do
	for s in "${SYSTEMS[@]}"; do
		# The baselines drop out after BASELINE_ROUNDS; the code under test goes on to ROUNDS.
		if [ "$r" -gt "$BASELINE_ROUNDS" ]; then
			case $s in blast | tuned | blastfast | tunedfast | almost | almostfast) continue ;; esac
		fi
		# %c and %w are the involuntary and voluntary context switches: free in the format string, and together
		# with the steal seconds they say how much of a round's spread was the machine rather than the code.
		steal=$(steal_seconds)
		search "$s" "time-$s-$r" "$TIME" -o "$OUT/time-$s-$r.txt" -f "%e %U %S %c %w"
		echo "round $r $s: $(cat "$OUT/time-$s-$r.txt")$(steal_since "$steal") ($SAME)"
	done
done
for s in "${SYSTEMS[@]}"; do
	echo "$s median wall: $(cat "$OUT"/time-"$s"-*.txt | cut -d' ' -f1 | sort -n | awk '{a[NR]=$1} END{print (NR%2 ? a[(NR+1)/2] : (a[NR/2]+a[NR/2+1])/2) " s"}')"
done

# The counters, before the diagnostics gate: one perf stat run a system where this machine has hardware counters,
# and nothing but the probe where it has none, so a repeat that skips the diagnostics can still afford them. Three
# jobs counting is a spread over three machines; one job counting is a number with no error bar on it.
if [ "$COUNTERS" != true ]; then
	echo "== perf stat skipped (COUNTERS=$COUNTERS)"
else
	echo "== perf stat"
	# Virtual machines often have no hardware counters; perf then reports them as not supported, and the steal
	# seconds and context switches of the timing rounds above are then all this machine can say about itself.
	# The core's own events (from perf's tables for it), each kept only where perf counts it: not 0 over a loop of a
	# million steps (a VM gives 0 for the events it does not pass on). The Neoverse-N2's names first, then the
	# nearest ones of Intel's cores (Skylake and later): frontend and backend stalls, L1D and L2 refills, last-level
	# read misses and L1D accesses, and against them no uop delivered, no uop executed, L1D lines replaced, L2
	# misses, and the retired loads and stores.
	#
	# Both lists are probed on every machine, because which of them counts is a property of the runner GitHub drew
	# and not of the architecture. Counted over the job sections of the reports branch, the N2 has passed on
	# stall_frontend, stall_backend and l1d_cache_refill 91 times (l1d_cache in the 8 since it was first asked for,
	# and stall_backend_mem, l2d_cache_refill and ll_cache_miss_rd in one section only), and the Intel Xeon 6975P-C
	# has passed on idq_uops_not_delivered, cycle_activity.stalls_total, l1d.replacement and l2_rqsts.miss 39 times
	# (mem_inst_retired.all_loads and all_stores in the 3 since they were first asked for). No other x86-64 model has
	# counted anything: not the AMD EPYC 7763, 9V74 or 9V45, nor the Xeon Platinum 8573C or 8370C.
	#
	# The load counts are what test the load-pipeline hypothesis: the audit of
	# docs/experiments-remeasured-at-n42.md found that on the N2 every change that removed or narrowed a LOAD was worth
	# about a percent while the L1 fill traffic is a fortieth of what the memory system could carry, so the question is
	# whether the loads saturate the pipeline. They do not, on either core: run 46499101626 gave 0.82 L1D accesses a
	# cycle on the N2, about 41% of what it can issue, and run 46614408634 gave 0.45 retired loads a cycle on the
	# 6975P-C, about 15% of what that one can. The events that would split the stalls -- stall_backend_mem on the N2,
	# cycle_activity.stalls_mem_any on Intel -- are ones neither VM passes on.
	#
	# ld_spec, st_spec, cycle_activity.stalls_mem_any and longest_lat_cache.miss have never been counted in any run
	# and are not asked for.
	#
	# The list can run past the PMU's counters, and perf then multiplexes and scales. That costs accuracy, not
	# fairness: a run measures every system the same way, and the verdicts come from the timing rounds above anyway.
	EXTRA=()
	if perf stat -x, -e cycles:u -o "$OUT/perf-check.txt" -- true 2>"$OUT/perf-check.err" && grep -q '^[0-9]' "$OUT/perf-check.txt"; then
		for e in stall_frontend stall_backend stall_backend_mem l1d_cache_refill l2d_cache_refill ll_cache_miss_rd \
			l1d_cache \
			idq_uops_not_delivered.cycles_0_uops_deliv.core cycle_activity.stalls_total \
			l1d.replacement l2_rqsts.miss mem_inst_retired.all_loads mem_inst_retired.all_stores; do
			if perf stat -x, -e "$e:u" -o "$OUT/perf-check-$e.txt" -- awk 'BEGIN { for (i = 0; i < 1e6; i++) a[i % 4096] += i }' \
				2>/dev/null && grep -q '^[1-9]' "$OUT/perf-check-$e.txt"; then
				EXTRA+=("$e:u")
			fi
		done
		echo "events of this core: ${EXTRA[*]:-none}"
		EVENTS=$(IFS=,; echo "instructions:u,cycles:u,branches:u,branch-misses:u${EXTRA[*]:+,${EXTRA[*]}}")
		for s in "${SYSTEMS[@]}"; do
			search "$s" "perf-$s" perf stat -x, -e "$EVENTS" -o "$OUT/perf-$s.txt" --
			echo "$s: $(awk -F, 'NR>1 && $1 ~ /^[0-9]/{printf "%s=%.1fG ", $3, $1/1e9}' "$OUT/perf-$s.txt")($SAME)"
		done
	else
		# Which happens on most hosted x86-64 runners, though not on all of them: of the CPU models GitHub has
		# given this repository, the Intel Xeon 6975P-C passes a PMU through and the AMD EPYC 7763, 9V74 and 9V45
		# and the Xeon Platinum 8573C and 8370C do not. What perf said and which event sources the kernel exposes
		# are printed with it, so that a missing PMU is told apart from a gated one and a runner that gains one is
		# noticed in the next report rather than skipped quietly.
		echo "skipped: no hardware counters (perf stat -e cycles:u)"
		echo "perf said: $({ cat "$OUT/perf-check.err"; grep -hv '^#' "$OUT/perf-check.txt"; } 2>/dev/null | tr -s ' \t\n' ' ' | cut -c1-200)"
		echo "event sources: $(ls /sys/bus/event_source/devices/ 2>/dev/null | tr '\n' ' ')"
	fi
fi

# Everything below is diagnosis rather than measurement: a profile run and a machine-code run per JVM system, each a
# whole search again, which together cost about as much as all the timing rounds. A verdict is read from the rounds
# above, so a run that only needs the numbers can leave these out and spend the time on more rounds instead.
if [ "$DIAGNOSTICS" != true ]; then
	echo "== diagnostics skipped (DIAGNOSTICS=$DIAGNOSTICS)"
	exit 0
fi

# The JVM programs of this jar (blastp4j, almostblastp, fastblastp, almostfastblastp) chosen, each profiled the
# same way.
PROFILED=()
for s in "${SYSTEMS[@]}"; do
	case $s in jvm | almost | fast | almostfast) PROFILED+=("$s") ;; esac
done
for s in "${PROFILED[@]}"; do
	echo "== async-profiler ($s)"
	if [ -f "$ASYNC_PROFILER" ]; then
		JVM_EXTRA="-agentpath:$ASYNC_PROFILER=start,event=cpu,file=$OUT/$s-profile.jfr" search "$s" "profile-$s"
		# jfrconv is in the bin directory next to the library's lib directory.
		JFRCONV="$(dirname "$ASYNC_PROFILER")/../bin/jfrconv"
		"$JFRCONV" --norm -o html "$OUT/$s-profile.jfr" "$OUT/$s-profile.html" >/dev/null
		echo "flame graph: $OUT/$s-profile.html ($SAME)"
		# The methods with the most samples of their own (the top frame), hidden-class copies merged by --norm.
		"$JFRCONV" --norm --simple -o collapsed "$OUT/$s-profile.jfr" "$OUT/$s-profile.collapsed" >/dev/null
		echo "self time, top 15 methods:"
		# Through a file rather than straight into head: head closes the pipe at its fifteenth line and sort, still
		# writing, takes SIGPIPE and reports "write failed: 'standard output': Broken pipe" on the way out. The
		# listing itself was always complete, the message is only sort's exit, and the whole ranking is kept here.
		awk '{ n = $NF; sub(/ [0-9]+$/, ""); k = split($0, f, ";"); self[f[k]] += n; total += n }
			END { for (m in self) printf "%6.2f%%  %s\n", 100 * self[m] / total, m }' "$OUT/$s-profile.collapsed" |
			sort -rn > "$OUT/$s-self.txt"
		head -15 "$OUT/$s-self.txt"
	else
		echo "skipped: set ASYNC_PROFILER to libasyncProfiler.so"
	fi

	echo "== machine code ($s)"
	# The compiled code of the seeding, alignment and composition packages, with the samples of the same run per
	# instruction (bin/machcode.py): cycles where perf has hardware counters, a software clock otherwise. With hsdis
	# the JVM prints the disassembly, without it the bytes, which objdump disassembles. Where there are hardware
	# counters, the branch misses and the core's events of the perf stat above are sampled in the same run, and
	# bin/events.py splits them by method.
	if command -v perf >/dev/null && command -v objdump >/dev/null; then
		EVENT=cpu-clock:u
		grep -q '^[0-9]' "$OUT/perf-check.txt" 2>/dev/null && EVENT=cycles:u
		SAMPLED=$EVENT
		if [ "$EVENT" = cycles:u ]; then
			SAMPLED=$(IFS=,; echo "cycles:u,branch-misses:u${EXTRA[*]:+,${EXTRA[*]}}")
		fi
		PRINT="-XX:+UnlockDiagnosticVMOptions -XX:CompileCommand=quiet"
		for p in seed align compo; do
			PRINT+=" -XX:CompileCommand=print,swiss.sib.blastp4j.$p.*::*"
		done
		[ "$(uname -m)" = x86_64 ] && PRINT+=" -XX:PrintAssemblyOptions=intel"
		JVM_EXTRA="$PRINT" search "$s" "machcode-$s" perf record -q -e "$SAMPLED" -F 4999 -o "$OUT/$s-machcode.perf" --
		perf script -F event,period,ip -i "$OUT/$s-machcode.perf" >"$OUT/$s-machcode.samples" 2>/dev/null
		awk -v e="$EVENT:" '$2 == e { print $NF }' "$OUT/$s-machcode.samples" >"$OUT/$s-machcode.ips"
		python3 "$HERE/bin/machcode.py" "$OUT/machcode-$s.log" "$OUT/$s-machcode.ips" >"$OUT/$s-machcode.txt"
		echo "$EVENT samples ($SAME); the full listing per method in $s-machcode.txt:"
		sed -n '/^==/q;p' "$OUT/$s-machcode.txt"
		if [ "$SAMPLED" != "$EVENT" ]; then
			python3 "$HERE/bin/events.py" "$OUT/machcode-$s.log" "$OUT/$s-machcode.samples" "$OUT/perf-$s.txt" >"$OUT/$s-events.txt"
			echo "hardware events by method ($s-events.txt):"
			sed -n '/^$/q;p' "$OUT/$s-events.txt"
		fi
	else
		echo "skipped: needs perf and objdump"
	fi
done
