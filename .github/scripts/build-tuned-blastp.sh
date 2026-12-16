#!/bin/bash
# Builds NCBI BLAST+'s blastp from source, once for each CPU model the comparison fleet has actually drawn, so that
# the measurement has a BLAST+ compiled for the machine it runs on and not only the one generic x86-64 binary NCBI
# ships.
#
# Why this exists. blastp4j is measured against the binary from ftp.ncbi.nlm.nih.gov, which is built for a baseline
# instruction set because it has to run on every machine anyone owns. The JVM, meanwhile, compiles for the CPU it
# finds itself on. On a Granite Rapids Xeon that is blastp4j running AVX-512 against a binary that cannot, and the
# resulting 40% is mostly a statement about build flags rather than about Java and C. A BLAST+ built -O3 and
# -march=<this CPU> is the control that separates the two: against it, whatever margin is left is the language,
# the runtime and the algorithm.
#
# Usage:
#     build-tuned-blastp.sh [options] [target...]
#
#     --version V     BLAST+ version to build (default 2.17.0). This is the upgrade knob: the sources come from
#                     NCBI's FTP site under this number and the binaries land under it.
#     --out DIR       where the binaries land (default ./blast-tuned)
#     --work DIR      the build tree, kept between runs (default ~/.cache/blastp4j-blast-build)
#     --jobs N        make -j (default nproc)
#     --container IMG build inside this image, for the right glibc (default ubuntu:24.04)
#     --no-container  build on this host instead, which is only correct if this host IS the measurement image.
#                     The toolchain and the -dev packages are then yours to provide: gcc 14, and at least
#                     libsqlite3-dev, libbz2-dev and zlib1g-dev. Without SQLite the toolkit silently drops
#                     blastinput and blastp cannot link, which the script checks for straight after configure.
#     --list          print the target table and exit
#     --match MODEL   print the target name for an lscpu "Model name", and exit; this is how the measuring job
#                     picks its binary, so that the table has one home and not two
#     --keep          keep the build tree even on success
#
#     target...       target names from --list; the default is every target of the build machine's own
#                     architecture. An x86-64 host cannot usefully build the AArch64 targets (see below).
#
# How a "cross" build is possible at all. The toolkit builds a code generator, datatool, and RUNS it to turn the
# ASN.1 specifications into C++ before compiling the libraries. Hand -march=znver5 to a build on a machine that is
# not a Zen 5 and datatool is compiled for an instruction set the build machine cannot execute, so the build dies
# with SIGILL partway through -- which is the whole difficulty with building these binaries anywhere other than on
# the target. So the build runs in two stages:
#
#   Stage 1, once per source tree, with the toolkit's own flags: build blastp the ordinary way. datatool is built,
#           runs, and leaves every generated .cpp on disk.
#   Stage 2, once per target: append -O3 -march=<target> to the generated Makefile.mk, delete the objects and the
#           libraries, and build blastp.exe again. blastp.exe does not depend on datatool.exe, and the generated
#           sources are newer than the .asn files they came from, so nothing is regenerated and nothing built for
#           the target architecture is ever executed. Every object blastp links is compiled for the target.
#
# That trick is what makes one machine able to build for seven. It does NOT cross the ISA boundary: the stage 1
# tree is configured by probing the build machine (type sizes, header availability, and the signedness of char,
# which differs between x86-64 and AArch64), so an x86-64 tree must not be compiled with an AArch64 compiler. Build
# the AArch64 targets on an AArch64 machine -- the arm runner does it natively in a GitHub job, and
# --container with --platform linux/arm64 does it here under emulation, slowly enough that you will not want to.
set -euo pipefail

VERSION=2.17.0
OUT=
WORK=
JOBS=$(nproc 2>/dev/null || echo 4)
IMAGE=ubuntu:24.04
KEEP=false
MATCH=

# target            arch      flag    lscpu "Model name" of the runners that want it
#
# The right-hand column is matched case-insensitively as a glob, because the vendor strings are not consistent
# about case even between two Intel parts. Every model here is one the fleet has actually drawn; the counts in the
# comments are rows in the published reports at the time of writing, as a guide to which targets earn their build.
TARGETS=(
	"znver3         x86_64  -march  AMD EPYC 7763*"                      #  92 rows
	"znver4         x86_64  -march  AMD EPYC 9V74*"                      #  66 rows
	"znver5         x86_64  -march  AMD EPYC 9V45*"                      #  42 rows
	"graniterapids  x86_64  -march  Intel(R) Xeon(R) 69?3P-C|Intel(R) Xeon(R) 69?5P-C"  # 88 rows, 6975P-C and 6973P-C
	"emeraldrapids  x86_64  -march  *XEON(R) PLATINUM 8573C*"            #  17 rows
	"icelake-server x86_64  -march  *Xeon(R) Platinum 8370C*"            #  15 rows
	"neoverse-n2    aarch64 -mcpu   Neoverse-N2"                         # 249 rows
	"neoverse-v3    aarch64 -mcpu   Neoverse-V3"                         #   6 rows
)

field() { awk -v n="$2" '{ print $n }' <<<"$1"; }
# The model globs are the rest of the line, and may contain spaces.
models_of() { sed -E 's/^[^ ]+ +[^ ]+ +[^ ]+ +//' <<<"$1"; }

usage() { sed -n '2,/^set -euo/p' "$0" | sed 's/^# \?//;$d'; }

while [ $# -gt 0 ]; do
	case $1 in
	--version) VERSION=$2; shift 2 ;;
	--out) OUT=$2; shift 2 ;;
	--work) WORK=$2; shift 2 ;;
	--jobs) JOBS=$2; shift 2 ;;
	--container) IMAGE=$2; shift 2 ;;
	--no-container) IMAGE=; shift ;;
	--keep) KEEP=true; shift ;;
	--match) MATCH=$2; shift 2 ;;
	--list)
		printf '%-15s %-8s %s\n' target arch "CPU models (lscpu Model name)"
		for t in "${TARGETS[@]}"; do
			printf '%-15s %-8s %s\n' "$(field "$t" 1)" "$(field "$t" 2)" "$(models_of "$t")"
		done
		exit 0
		;;
	-h | --help) usage; exit 0 ;;
	-*) echo "build-tuned-blastp: unknown option $1" >&2; usage >&2; exit 2 ;;
	*) break ;;
	esac
done

# --match: the lscpu model string in, the target name out, nothing at all (and a non-zero status) when the fleet
# has drawn a CPU no one has built for yet. The measuring job uses the exit status to decide whether it has a
# tuned binary to measure, so a new CPU model degrades to "no tuned row in the report" and not to a broken job.
if [ -n "$MATCH" ]; then
	lower=$(tr '[:upper:]' '[:lower:]' <<<"$MATCH")
	for t in "${TARGETS[@]}"; do
		IFS='|' read -ra globs <<<"$(models_of "$t")"
		for g in "${globs[@]}"; do
			# shellcheck disable=SC2053 # the glob is the point
			if [[ "$lower" == $(tr '[:upper:]' '[:lower:]' <<<"$g") ]]; then
				field "$t" 1
				exit 0
			fi
		done
	done
	echo "build-tuned-blastp: no target for CPU model '$MATCH'" >&2
	exit 1
fi

HOST_ARCH=$(uname -m)
OUT=${OUT:-$PWD/blast-tuned}
WORK=${WORK:-$HOME/.cache/blastp4j-blast-build}

# The targets to build: the ones named, or every target of this machine's architecture.
WANTED=("$@")
if [ ${#WANTED[@]} -eq 0 ]; then
	for t in "${TARGETS[@]}"; do
		if [ "$(field "$t" 2)" = "$HOST_ARCH" ]; then WANTED+=("$(field "$t" 1)"); fi
	done
	[ ${#WANTED[@]} -gt 0 ] || { echo "build-tuned-blastp: no targets known for $HOST_ARCH" >&2; exit 1; }
fi

# Inside the container this script re-runs itself with --no-container, so this is the one place that knows how to
# install a toolchain. gcc 13, which is Ubuntu 24.04's default, does not know znver5, graniterapids,
# emeraldrapids or neoverse-v3 -- all four are gcc 14 -- so gcc 14 is what every target is built with, and the
# provenance file records it.
if [ -n "$IMAGE" ]; then
	command -v podman >/dev/null && RUNNER=podman || RUNNER=docker
	command -v "$RUNNER" >/dev/null || { echo "build-tuned-blastp: no podman or docker; use --no-container" >&2; exit 1; }

	# One container per architecture, because a stage 1 tree belongs to the ISA that configured it. The AArch64
	# one runs under qemu through binfmt_misc, which is emulation of the user-mode kind: every instruction gcc
	# executes is interpreted, so reckon on something like ten times the wall time of the native build. It is
	# correct, which the alternative -- compiling an x86-configured tree with an AArch64 compiler -- is not, and
	# it is a one-off per BLAST+ version.
	arches=$(for w in "${WANTED[@]}"; do
		for t in "${TARGETS[@]}"; do if [ "$(field "$t" 1)" = "$w" ]; then field "$t" 2; fi; done
	done | sort -u)
	[ -n "$arches" ] || { echo "build-tuned-blastp: none of '${WANTED[*]}' is a known target (try --list)" >&2; exit 2; }

	for arch in $arches; do
		here=()
		for w in "${WANTED[@]}"; do
			for t in "${TARGETS[@]}"; do
				if [ "$(field "$t" 1)" = "$w" ] && [ "$(field "$t" 2)" = "$arch" ]; then here+=("$w"); fi
			done
		done
		case $arch in
		x86_64) platform=linux/amd64 ;;
		aarch64) platform=linux/arm64 ;;
		*) echo "build-tuned-blastp: no container platform for $arch" >&2; exit 1 ;;
		esac
		if [ "$arch" != "$HOST_ARCH" ]; then
			grep -qs . /proc/sys/fs/binfmt_misc/qemu-"${arch/x86_64/x86-64}" 2>/dev/null ||
				ls /proc/sys/fs/binfmt_misc/ 2>/dev/null | grep -q "qemu-${arch%%_*}" ||
				{ echo "build-tuned-blastp: $arch needs qemu-user registered with binfmt_misc." >&2
				  echo "  Fedora: sudo dnf install qemu-user-static qemu-user-binfmt" >&2
				  echo "  Debian/Ubuntu: sudo apt install qemu-user-static binfmt-support" >&2
				  exit 1; }
			echo "!! $arch is not this machine's architecture: building ${here[*]} under qemu emulation."
			echo "   Expect roughly ten times the native build time. Leave it running."
		fi
		echo "== ${here[*]}: building in $IMAGE ($platform) via $RUNNER"
		mkdir -p "$WORK" "$OUT"
		# :z relabels for SELinux, without which a rootless podman bind mount is unreadable on Fedora.
		"$RUNNER" run --rm -i --platform "$platform" \
			-v "$WORK:/work:z" -v "$OUT:/out:z" -v "$(cd "$(dirname "$0")" && pwd):/scripts:ro,z" \
			-e DEBIAN_FRONTEND=noninteractive \
			"$IMAGE" bash -c '
				set -e
				apt-get update -qq
				apt-get install -y -qq gcc-14 g++-14 make curl ca-certificates \
					libsqlite3-dev libbz2-dev zlib1g-dev liblzo2-dev file >/dev/null
				update-alternatives --install /usr/bin/gcc gcc /usr/bin/gcc-14 100 >/dev/null
				update-alternatives --install /usr/bin/g++ g++ /usr/bin/g++-14 100 >/dev/null
				exec bash /scripts/'"$(basename "$0")"' --no-container --work /work --out /out \
					--version '"$VERSION"' --jobs '"$JOBS"' '"$([ "$KEEP" = true ] && echo --keep)"' '"${here[*]}"'
			'
	done
	exit 0
fi

# ---------------------------------------------------------------------------------------------------------------
# From here down we are on the machine (or in the container) that does the compiling.

TARBALL="ncbi-blast-$VERSION+-src.tar.gz"
URL="https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/$VERSION/$TARBALL"
SRCDIR="$WORK/$VERSION/$HOST_ARCH"
CPP="$SRCDIR/ncbi-blast-$VERSION+-src/c++"
BUILD="$CPP/ReleaseMT/build"

mkdir -p "$SRCDIR" "$OUT"

# The source, into a directory of its own, kept so that a second run of this script skips straight to stage 2.
if [ ! -d "$CPP" ]; then
	echo "== fetching $URL"
	curl -sSfL -o "$SRCDIR/$TARBALL" "$URL"
	SRC_SHA=$(sha256sum "$SRCDIR/$TARBALL" | cut -d' ' -f1)
	echo "   $TARBALL  sha256 $SRC_SHA"
	tar xzf "$SRCDIR/$TARBALL" -C "$SRCDIR"
	echo "$SRC_SHA" >"$SRCDIR/.source-sha256"
	[ -d "$CPP" ] || { echo "build-tuned-blastp: $TARBALL did not contain c++/; is $VERSION a real version?" >&2; exit 1; }
fi
SRC_SHA=$(cat "$SRCDIR/.source-sha256" 2>/dev/null || echo unknown)

# Stage 1: the ordinary build, whose only purpose is a working datatool and the C++ it generates. No -march here,
# so that everything this stage runs is runnable on the build machine.
CFGLOG="$WORK/configure-$VERSION-$HOST_ARCH.log"
# Whether stage 1 has been done is recorded OUTSIDE the tree, by the generic datatool it exists to produce. It
# cannot be judged from the tree itself: every target build replaces $CPP with the pristine copy, so a tree that
# has just been through stage 2 looks exactly like one that has never been built -- which sent stage 1 round again
# inside a half-built tree and failed there instead.
if [ ! -x "$SRCDIR/datatool-generic" ] || [ ! -d "$SRCDIR/pristine" ]; then
	if [ ! -f "$BUILD/Makefile.flat" ]; then
		echo "== stage 1: configure (ten minutes or so, and only when the tree is new)"
		# An interrupted configure leaves a lock behind, naming a process and a host that are both long gone --
		# in a container, a PID in a dead namespace. configure then waits on it for minutes and gives up. There
		# is no one else to race with here: the tree belongs to this script and this architecture.
		if [ -e "$CPP/configure.lock" ]; then
			echo "   clearing a stale configure.lock from an interrupted run"
			rm -rf "$CPP/configure.lock"   # it is a directory, not a file
		fi
		status=0
		(
			cd "$CPP"
			./configure --without-debug --with-optimization --with-mt --with-strip --with-flat-makefile \
				--without-gui --without-internal --with-projects=scripts/projects/blast/project.lst \
				CC="${CC:-gcc}" CXX="${CXX:-g++}" >"$CFGLOG" 2>&1
		) || status=$?
		# The toolkit's configure prints "CONFIGURATION SUCCESSFUL" and can still exit non-zero, so what it
		# produced is the evidence, not what it returned. A missing Makefile.flat is the real failure.
		if [ ! -f "$BUILD/Makefile.flat" ]; then
			echo "build-tuned-blastp: configure left no Makefile.flat (exit $status); tail of $CFGLOG:" >&2
			tail -20 "$CFGLOG" >&2
			exit 1
		fi
		[ "$status" -eq 0 ] || echo "   (configure exited $status but produced a complete tree; continuing)"
	else
		echo "== stage 1: reusing the configured tree in $CPP"
	fi

	# project_tree_builder drops any project whose third-party requirement is missing, says so only in its own
	# log, and leaves a Makefile.flat that builds happily for an hour before failing at the link with "No rule to
	# make target '.blastinput-static.dep'". blastinput, seqdb and sqlitewrapp all want SQLITE3, so a missing
	# libsqlite3-dev costs a whole build. Catch it here, while it is still cheap.
	for lib in blastinput seqdb; do
		grep -qE "^$lib\\.lib( |:)" "$BUILD/Makefile.flat" && continue
		echo "build-tuned-blastp: $lib is missing from the generated build -- blastp could not link." >&2
		grep -E "Excluded due to unmet requirement" "$BUILD/Flat.configuration_log" 2>/dev/null |
			sed -E 's|.*/([^/]+)": Warning[^E]*|  |' | sort -u | sed -n 1,20p >&2 || true
		echo "  Install the matching -dev packages (libsqlite3-dev above all) and delete $SRCDIR to start over." >&2
		exit 1
	done

	# A copy of the tree as configure left it, before anything is compiled. Every target build below starts from
	# this, because that is the state stage 1 is known to build cleanly from. Returning a built tree to this
	# state by deleting objects, archives and stamps does not work: the toolkit tracks "built" in several places
	# at once, and a sweep that misses one leaves make skipping compiles it then depends on -- or, if the sweep
	# is broad enough to catch them all, deleting the feature stamps configure wrote and breaking the tree.
	if [ ! -d "$SRCDIR/pristine" ]; then
		echo "== stage 1: keeping a copy of the configured tree for the target builds"
		cp -a "$CPP" "$SRCDIR/pristine"
	fi
	cp "$BUILD/Makefile.mk" "$BUILD/Makefile.mk.pristine"
	echo "== stage 1: generic build, so that datatool runs and leaves its generated sources"
	make -j"$JOBS" -C "$BUILD" -f Makefile.flat blastp.exe >"$WORK/stage1-$VERSION-$HOST_ARCH.log" 2>&1 ||
		{ echo "stage 1 build failed; see $WORK/stage1-$VERSION-$HOST_ARCH.log" >&2
		  tail -20 "$WORK/stage1-$VERSION-$HOST_ARCH.log" >&2; exit 1; }
	# datatool is the only thing stage 1 is really for: a code generator that runs on THIS machine, so that the
	# target builds can generate their C++ without executing anything built for the target.
	cp "$CPP/ReleaseMT/bin/datatool" "$SRCDIR/datatool-generic"
	echo "   generic blastp built; generic datatool kept for the target builds"
fi
[ -x "$SRCDIR/datatool-generic" ] || { echo "build-tuned-blastp: no generic datatool in $SRCDIR" >&2; exit 1; }
[ -d "$SRCDIR/pristine" ] || { echo "build-tuned-blastp: no pristine tree in $SRCDIR; delete $SRCDIR and rerun" >&2; exit 1; }
[ -f "$BUILD/Makefile.mk.pristine" ] || cp "$BUILD/Makefile.mk" "$BUILD/Makefile.mk.pristine"

# sed -n 1p, not head -1: head closes the pipe after the first line, the writer dies of SIGPIPE, and under
# "set -o pipefail" that non-zero status becomes the assignment's, which "set -e" then exits on -- silently,
# between stage 1 and stage 2. sed reads its input to the end, so nothing is left holding a closed pipe.
built=0 failed=0
GCC_V=$(${CXX:-g++} --version 2>/dev/null | sed -n 1p)
GLIBC_V=$(ldd --version 2>/dev/null | sed -n 1p)

# The nearest target this compiler does know, for a CPU it does not. gcc learns a core's name a release or two
# after the part ships, and the image is pinned to the runners' glibc, so it cannot simply be a newer gcc: Ubuntu
# 24.04 tops out at gcc 14, which knows neither znver5 under gcc 13 nor neoverse-v3 under either. Falling back is
# honest as long as it is recorded -- a V3 built as a V2 is still an Armv9 build tuned for the right family, and
# far closer than the baseline binary it is there to replace -- so the provenance file names what was actually
# used, and the report should not claim a V3 build when it has a V2 one.
fallback_for() {
	case $1 in
	neoverse-v3) echo neoverse-v2 ;;   # gcc 15 adds neoverse-v3
	neoverse-v2) echo neoverse-v1 ;;
	znver5) echo znver4 ;;             # gcc 14 adds znver5
	graniterapids | emeraldrapids) echo sapphirerapids ;;
	*) echo "" ;;
	esac
}

# The first of $want and its fallbacks that ${CXX} will actually accept.
usable_target() {
	local flag=$1 t=$2 tried=
	while [ -n "$t" ]; do
		tried="$tried $t"
		if echo 'int main(){return 0;}' | ${CXX:-g++} "$flag=$t" -x c++ - -o /dev/null 2>/dev/null; then
			echo "$t"
			return 0
		fi
		t=$(fallback_for "$t")
	done
	echo "build-tuned-blastp: ${CXX:-g++} accepts none of$tried" >&2
	return 1
}

# Stage 2, once per target.
for want in "${WANTED[@]}"; do
	row=
	for t in "${TARGETS[@]}"; do if [ "$(field "$t" 1)" = "$want" ]; then row=$t; fi; done
	[ -n "$row" ] || { echo "build-tuned-blastp: unknown target '$want' (try --list)" >&2; exit 2; }
	arch=$(field "$row" 2) flag=$(field "$row" 3)
	if [ "$arch" != "$HOST_ARCH" ]; then
		echo "!! skipping $want: it is $arch and this is $HOST_ARCH. The stage 1 tree was configured by probing" >&2
		echo "   this machine, so compiling it for another ISA would bake in the wrong answers (char signedness," >&2
		echo "   among others). Build it on an $arch machine." >&2
		continue
	fi

	# -O3 and the target, appended to the toolkit's own flags rather than replacing them: gcc takes the last
	# -O and the last -march on the line, so appending wins without having to understand what came before.
	built_as=$(usable_target "$flag" "$want") || continue
	tflags="-O3 $flag=$built_as"
	if [ "$flag" = -march ]; then tflags="$tflags -mtune=$built_as"; fi

	if [ "$built_as" != "$want" ]; then
		echo "== stage 2: $want  ($tflags)  -- gcc $(${CXX:-g++} -dumpversion) does not know $want, built as $built_as"
	else
		echo "== stage 2: $want  ($tflags)"
	fi
	# Start from the configured tree exactly as stage 1 found it, then put the generic datatool back. Nothing
	# built for $want is ever executed: datatool is the only built thing the compile needs to run, and this one
	# was compiled for the build machine.
	rm -rf "${CPP:?}"
	cp -a "$SRCDIR/pristine" "$CPP"

	# The delimiter is #, not |, because the pattern itself alternates on | -- with s|...| sed reads the first
	# alternation bar as the end of the pattern and fails with "unknown option to 's'".
	sed -E "s#^(CONF_CFLAGS|CONF_CXXFLAGS|FAST_CFLAGS|FAST_CXXFLAGS)( *)=(.*)#\\1\\2=\\3 $tflags#" \
		"$BUILD/Makefile.mk" >"$BUILD/Makefile.mk.tuned"
	mv "$BUILD/Makefile.mk.tuned" "$BUILD/Makefile.mk"
	grep -qE "^CONF_CXXFLAGS.*$built_as" "$BUILD/Makefile.mk" ||
		{ echo "build-tuned-blastp: the flags did not take in Makefile.mk; the toolkit's layout has changed" >&2; exit 1; }

	# PREBUILT_DATATOOL_EXE is the toolkit's own hook for exactly this: new_module.sh reads it from the
	# environment and generates the ASN.1 C++ with that binary instead of the one in the build tree. Without it
	# the build compiles its own datatool with $tflags and runs it, which on a machine that is not a $want dies
	# with "Illegal instruction (core dumped)" partway through generating biblio__.cpp -- the exact failure the
	# generic stage 1 exists to avoid. Pre-installing the generic binary into bin/ does not help, because make
	# rebuilds it; the path has to be one make has no rule for, which is why it lives outside the tree.
	PREBUILT_DATATOOL_EXE="$SRCDIR/datatool-generic" \
	make -j"$JOBS" -C "$BUILD" -f Makefile.flat blastp.exe >"$WORK/stage2-$VERSION-$want.log" 2>&1 ||
		{ echo "   FAILED; see $WORK/stage2-$VERSION-$want.log" >&2
		  grep -E "error:|Error 1|No rule to make target|failed to get attributes" "$WORK/stage2-$VERSION-$want.log" |
			sed -n 1,10p >&2 || true
		  failed=$((failed + 1)); continue; }

	dest="$OUT/$VERSION/$arch/$want"
	mkdir -p "$dest"
	cp "$CPP/ReleaseMT/bin/blastp" "$dest/blastp"
	strip "$dest/blastp" 2>/dev/null || true
	sha=$(sha256sum "$dest/blastp" | cut -d' ' -f1)
	size=$(stat -c %s "$dest/blastp")

	# A smoke test, where the build machine happens to be able to run what it just built. It usually cannot --
	# that is the point of the exercise -- so a skipped test is normal and is recorded as skipped rather than
	# passed. The measuring job runs its own check before it trusts a binary.
	if "$dest/blastp" -version >/dev/null 2>&1; then ran="yes, on $(uname -m) build host"; else ran="not on this host"; fi
	# The shared libraries the measuring machine has to have. The build links these dynamically, so a runner
	# without them gets "error while loading shared libraries" instead of a measurement.
	needed=$(objdump -p "$dest/blastp" 2>/dev/null | awk '$1 == "NEEDED" { printf "%s ", $2 }')

	cat >"$dest/provenance.txt" <<-EOF
		blastp built for a single CPU model, by .github/scripts/build-tuned-blastp.sh
		BLAST+ version   $VERSION
		source sha256    $SRC_SHA  ($TARBALL from ftp.ncbi.nlm.nih.gov)
		target           $want ($arch)
		built as         $built_as$([ "$built_as" != "$want" ] && echo "   <-- $GCC_V does not know $want")
		added flags      $tflags
		compiler         $GCC_V
		glibc            $GLIBC_V
		built            $(date -u +%Y-%m-%dT%H:%M:%SZ)
		binary sha256    $sha
		binary bytes     $size
		ran at build     $ran
		needs            $needed
	EOF
	built=$((built + 1))
	printf '   %s  %s MiB  sha256 %s\n' "$want" "$((size / 1048576))" "${sha:0:16}"
done

# One list of everything in the output tree, so that what is committed can be checked against what was built.
if [ -d "$OUT/$VERSION" ]; then
	(cd "$OUT/$VERSION" && find . -name blastp -type f -print0 | sort -z | xargs -0 sha256sum) >"$OUT/$VERSION/sha256sums.txt"
	echo "== $OUT/$VERSION"
	cat "$OUT/$VERSION/sha256sums.txt"
fi

if [ "$KEEP" != true ]; then
	echo "== build tree kept at $WORK (delete it to reclaim the space; --version reuses it)"
fi

# A run that built nothing is a failed run, whatever the loop did: without this the script ends 0 with an empty
# output tree, which is exactly how a broken stage 2 went unnoticed through several builds.
if [ "$built" -eq 0 ]; then
	echo "build-tuned-blastp: no binary was produced ($failed target(s) failed)" >&2
	exit 1
fi
echo "== built $built binary(s)$([ "$failed" -gt 0 ] && echo ", $failed failed")"
