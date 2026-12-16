#!/usr/bin/env bash
# Fetches the blastp built for this machine's own CPU model, from the release publish-tuned-blastp.sh made, and
# prints its path. Exits 3, quietly, when the fleet has never drawn this CPU and no binary was built for it: that
# is not a failure, it is a runner model the table does not cover yet, and the caller should simply measure without
# the tuned system rather than fail the job.
#
# Usage: .github/scripts/fetch-tuned-blastp.sh [options]
#     --version V     BLAST+ version (default 2.17.0)
#     --dest DIR      where to put it (default ~/.cache/blastp4j-tuned/<version>/<target>)
#     --tag TAG       release tag (default blast-bin-<version>)
#     --repo OWNER/R  repository (default the current one)
#     --model NAME    pretend this is the CPU model, for testing the mapping
#
# The binary's sha256 is checked against the one its own provenance.txt recorded at build time, so a truncated
# download or a replaced asset is caught before anything is timed with it, and then it is actually run. The sha256
# alone is not enough: these link libbz2, libsqlite3, liblzo2 and zlib dynamically, and a host that has the library
# under another soname -- Fedora's libbz2.so.1 against the libbz2.so.1.0 a Debian build asks for -- loads nothing,
# exits instantly and would otherwise have been timed as a very fast blastp.
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
VERSION=2.17.0
DEST=
TAG=
REPO=
MODEL=
while [ $# -gt 0 ]; do
	case $1 in
	--version) VERSION=$2; shift 2 ;;
	--dest) DEST=$2; shift 2 ;;
	--tag) TAG=$2; shift 2 ;;
	--repo) REPO=$2; shift 2 ;;
	--model) MODEL=$2; shift 2 ;;
	-h | --help) sed -n '2,/^set -euo/p' "$0" | sed 's/^# \?//;$d'; exit 0 ;;
	*) echo "fetch-tuned-blastp: unknown option $1 (try --help)" >&2; exit 2 ;;
	esac
done
TAG="${TAG:-blast-bin-$VERSION}"
[ -n "$MODEL" ] || MODEL=$(lscpu 2>/dev/null | sed -n 's/^Model name: *//p' | head -1)
[ -n "$MODEL" ] || { echo "fetch-tuned-blastp: lscpu gave no model name" >&2; exit 3; }

# The target table lives in one place, build-tuned-blastp.sh, and --match is its lookup: the same table that decided
# what to build decides what to download, so the two can never drift apart.
target=$("$HERE/build-tuned-blastp.sh" --match "$MODEL") || {
	echo "fetch-tuned-blastp: no tuned blastp for '$MODEL'; measuring without it" >&2
	exit 3
}
arch=$(uname -m)
asset="blastp-$VERSION-$arch-$target.tar.xz"
DEST="${DEST:-$HOME/.cache/blastp4j-tuned/$VERSION/$target}"

verify() { # the recorded sha256 must be the sha256 of the file beside it, and the file must then actually run
	local want
	want=$(sed -n 's/^binary sha256  *//p' "$1/provenance.txt" | awk '{print $1}')
	[ -n "$want" ] || { echo "fetch-tuned-blastp: $1/provenance.txt records no sha256" >&2; return 1; }
	echo "$want  $1/blastp" | sha256sum -c --status || return 1
	"$1/blastp" -version >/dev/null 2>&1
}

runnable_or_why() { # say what is missing, rather than leaving a silent instant exit to be timed as a fast blastp
	"$1/blastp" -version >/dev/null 2>&1 && return 0
	echo "fetch-tuned-blastp: $1/blastp does not run here" >&2
	ldd "$1/blastp" 2>/dev/null | grep -i "not found" >&2 || true
	return 1
}

if [ -x "$DEST/blastp" ] && [ -f "$DEST/provenance.txt" ] && verify "$DEST" 2>/dev/null; then
	echo "$DEST/blastp"
	exit 0
fi

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
if [ -n "$REPO" ]; then set -- --repo "$REPO"; else set --; fi
gh release download "$TAG" "$@" --pattern "$asset" --dir "$tmp" ||
	{ echo "fetch-tuned-blastp: $asset is not in release $TAG" >&2; exit 3; }
mkdir -p "$DEST"
tar -C "$DEST" -xJf "$tmp/$asset"
chmod +x "$DEST/blastp"
echo "$(sed -n 's/^binary sha256  *//p' "$DEST/provenance.txt" | awk '{print $1}')  $DEST/blastp" |
	sha256sum -c --status ||
	{ echo "fetch-tuned-blastp: $DEST/blastp does not match its recorded sha256" >&2; exit 1; }
# A binary that cannot start is not a measurement, so say so and let the caller measure without it rather than
# record rounds of an immediate failure.
runnable_or_why "$DEST" || exit 3
echo "$DEST/blastp"
