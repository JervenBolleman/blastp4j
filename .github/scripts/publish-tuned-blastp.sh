#!/usr/bin/env bash
# Publishes the per-CPU blastp binaries built by build-tuned-blastp.sh as the assets of a GitHub release.
#
# They go to a release rather than into the tree because they are ~36 MB each and there is a set of them per BLAST+
# version: in git history that is a few hundred megabytes that every clone and every CI checkout pays for ever after,
# and which no later commit can take back. A release holds them outside history, the measuring job pulls only the one
# asset its own CPU needs, and a version bump is a new tag rather than a new layer of permanent weight.
#
# Usage: .github/scripts/publish-tuned-blastp.sh [options]
#     --version V     BLAST+ version (default 2.17.0); names the tag and the assets
#     --out DIR       where build-tuned-blastp.sh put them (default ~/.cache/blastp4j-blast-out)
#     --tag TAG       release tag (default blast-bin-<version>)
#     --repo OWNER/R  repository (default the origin remote's)
#     --dry-run       say what would be uploaded, upload nothing
#
# Each asset is blastp-<version>-<arch>-<target>.tar.xz, holding blastp and the provenance.txt that records the
# source tarball's sha256, the exact flags, the compiler and the binary's own sha256. Re-running replaces the assets
# of an existing tag, so a rebuilt target can be corrected in place.
set -euo pipefail

VERSION=2.17.0
OUT="$HOME/.cache/blastp4j-blast-out"
TAG=
REPO=
DRY=false
while [ $# -gt 0 ]; do
	case $1 in
	--version) VERSION=$2; shift 2 ;;
	--out) OUT=$2; shift 2 ;;
	--tag) TAG=$2; shift 2 ;;
	--repo) REPO=$2; shift 2 ;;
	--dry-run) DRY=true; shift ;;
	-h | --help) sed -n '2,/^set -euo/p' "$0" | sed 's/^# \?//;$d'; exit 0 ;;
	*) echo "publish-tuned-blastp: unknown option $1 (try --help)" >&2; exit 2 ;;
	esac
done
TAG="${TAG:-blast-bin-$VERSION}"
SRC="$OUT/$VERSION"
[ -d "$SRC" ] || { echo "publish-tuned-blastp: nothing built in $SRC" >&2; exit 1; }
command -v gh >/dev/null || { echo "publish-tuned-blastp: gh is not installed" >&2; exit 1; }
if [ -z "$REPO" ]; then
	REPO=$(gh repo view --json nameWithOwner -q .nameWithOwner 2>/dev/null) ||
		{ echo "publish-tuned-blastp: no repository; pass --repo OWNER/REPO" >&2; exit 1; }
fi

# Pack first, so that a packing failure costs nothing: the release is only touched once every asset exists.
STAGE=$(mktemp -d)
trap 'rm -rf "$STAGE"' EXIT
assets=()
for dir in "$SRC"/*/*/; do
	[ -f "$dir/blastp" ] || continue
	target=$(basename "$dir")
	arch=$(basename "$(dirname "$dir")")
	name="blastp-$VERSION-$arch-$target.tar.xz"
	tar -C "$dir" -cJf "$STAGE/$name" blastp provenance.txt
	printf '   %-44s %5s MiB  (from %s MiB)\n' "$name" \
		"$(($(stat -c %s "$STAGE/$name") / 1048576))" "$(($(stat -c %s "$dir/blastp") / 1048576))"
	assets+=("$STAGE/$name")
done
[ ${#assets[@]} -gt 0 ] || { echo "publish-tuned-blastp: no blastp under $SRC" >&2; exit 1; }

# The notes carry the provenance of every asset, so that what a binary was built from can be read off the release
# page without downloading it.
notes="$STAGE/notes.md"
{
	echo "BLAST+ $VERSION \`blastp\`, built once per CPU model the runner fleet actually draws, by"
	echo "[.github/scripts/build-tuned-blastp.sh](../blob/main/.github/scripts/build-tuned-blastp.sh)."
	echo
	echo "NCBI ships one generic binary per architecture: baseline x86-64 (2003, SSE2) and baseline Armv8-A."
	echo "The JVM compiles for the machine it is running on. Comparing the two measures the build flags as much as"
	echo "the language, so these exist to hold the flags fixed: same source, same version, \`-O3 -march=\` the very"
	echo "CPU the measurement runs on. The measuring job picks its asset with \`build-tuned-blastp.sh --match\`."
	echo
	echo '| asset | target | built as | flags | compiler | sha256 |'
	echo '| --- | --- | --- | --- | --- | --- |'
	for dir in "$SRC"/*/*/; do
		[ -f "$dir/provenance.txt" ] || continue
		target=$(basename "$dir")
		arch=$(basename "$(dirname "$dir")")
		field() { sed -n "s/^$1  *//p" "$dir/provenance.txt" | head -1; }
		printf '| `%s` | %s | `%s` | `%s` | %s | `%s` |\n' \
			"blastp-$VERSION-$arch-$target.tar.xz" "$(field target)" "$(field 'built as')" \
			"$(field 'added flags')" "$(field compiler)" "$(field 'binary sha256' | cut -c1-16)…"
	done
	echo
	echo "Built against glibc 2.39 in \`ubuntu:24.04\`, to match the runners. Each needs \`libsqlite3-0\`,"
	echo "\`liblzo2-2\`, \`libbz2-1.0\` and \`zlib1g\` at run time."
} >"$notes"

if [ "$DRY" = true ]; then
	echo "== dry run: would publish ${#assets[@]} asset(s) to $REPO tag $TAG"
	cat "$notes"
	exit 0
fi
if gh release view "$TAG" --repo "$REPO" >/dev/null 2>&1; then
	echo "== updating release $TAG on $REPO"
	gh release edit "$TAG" --repo "$REPO" --notes-file "$notes" >/dev/null
else
	echo "== creating release $TAG on $REPO"
	gh release create "$TAG" --repo "$REPO" --title "BLAST+ $VERSION blastp, per CPU model" --notes-file "$notes"
fi
gh release upload "$TAG" --repo "$REPO" --clobber "${assets[@]}"
echo "== published ${#assets[@]} asset(s): $(gh release view "$TAG" --repo "$REPO" --json url -q .url)"
