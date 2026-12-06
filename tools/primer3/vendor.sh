#!/usr/bin/env bash
# Writes src/primer3 from a pinned commit of Primer3 and the changes kept here.
# Usage: tools/primer3/vendor.sh [update|check|verify]
#   update  (default) fetch the commit and write src/primer3 and SHA256SUMS
#   check   fetch the commit and compare with src/primer3, changing nothing
#   verify  compare src/primer3 with SHA256SUMS, without network access
# PRIMER3_REPOSITORY names another source of the commit, such as a local clone.
set -euo pipefail

commit=e23aa897caec630d62f2a270d0127ad34dd0644a
repository=${PRIMER3_REPOSITORY:-https://github.com/primer3-org/primer3.git}
# taken as they are or patched; thal_trace.c is replaced by the one kept here
files=(thal.c thal.h thal_internal.h thal_params.c thal_default_params.h
    thal_util.c thal_draw.c oligotm.c oligotm.h LICENSE)

here=$(cd "$(dirname "$0")" && pwd)
target=$(cd "$here/../.." && pwd)/src/primer3

sources_only() {
    (cd "$1" && find . -type f ! -name '*.o' ! -name '*.so' ! -name '*.dll' |
        sed 's|^\./||' | LC_ALL=C sort)
}

checksums() {
    local file
    while read -r file; do
        (cd "$1" && sha256sum "$file")
    done < <(sources_only "$1")
}

# build <directory>: the vendored files, made from the pinned commit
build() {
    local out=$1 file patch
    git clone -q --filter=blob:none --no-checkout "$repository" "$scratch/clone"
    for file in "${files[@]}"; do
        git -C "$scratch/clone" show "$commit:src/$file" >"$out/$file"
    done
    for patch in "$here"/patches/*.patch; do
        patch --quiet --no-backup-if-mismatch --fuzz=0 -d "$out" -p1 <"$patch"
    done
    cp "$here/thal_trace.c" "$out/thal_trace.c"
}

mode=${1:-update}
case $mode in
verify)
    diff <(checksums "$target") "$here/SHA256SUMS" ||
        { echo "src/primer3 differs from tools/primer3/SHA256SUMS"; exit 1; }
    ;;
update | check)
    scratch=$(mktemp -d)
    trap 'rm -rf "$scratch"' EXIT
    mkdir "$scratch/files"
    build "$scratch/files"
    if [[ $mode == update ]]; then
        mkdir -p "$target"
        rm -f "$target"/*.c "$target"/*.h "$target/LICENSE"
        cp "$scratch/files"/* "$target/"
        checksums "$target" >"$here/SHA256SUMS"
    else
        status=0
        for file in $( (sources_only "$target"; sources_only "$scratch/files") |
            LC_ALL=C sort -u); do
            cmp -s "$target/$file" "$scratch/files/$file" ||
                { echo "differs: $file"; status=1; }
        done
        diff <(checksums "$target") "$here/SHA256SUMS" >/dev/null ||
            { echo "differs: SHA256SUMS"; status=1; }
        [[ $status -eq 0 ]] && echo "src/primer3 is the pinned commit with our changes"
        exit $status
    fi
    ;;
*)
    echo "usage: $0 [update|check|verify]" >&2
    exit 2
    ;;
esac
