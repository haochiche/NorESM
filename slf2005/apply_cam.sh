#!/usr/bin/env bash
# Apply only to a clean checkout of the pinned CAM tag. --check is read-only.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
cam="$here/../components/cam"
base=d400bad84214704deb6b1b31ef482835c99d3292
patch="$here/CAM.patch"
if (( $# > 1 )) || [[ $# == 1 && $1 != --check ]]; then
    echo "Usage: $0 [--check]" >&2
    exit 2
fi
if [[ ! -d "$cam/.git" && ! -f "$cam/.git" ]]; then
    echo "Run ./manage_externals/checkout_externals first." >&2
    exit 1
fi
cd "$cam"
matches() {
    git diff --binary --full-index --no-color --no-ext-diff --no-renames "$base" -- | cmp -s - "$patch"
}
if ! matches; then
    if [[ $# == 1 || $(git rev-parse HEAD) != "$base" ]] || ! git diff --quiet HEAD --; then
        echo "CAM differs from the verified SLF sources. Check the baseline and local edits." >&2
        exit 1
    fi
    git apply --index --check "$patch"
    git apply --index "$patch"
    matches || { echo "CAM patch verification failed." >&2; exit 1; }
fi
echo "Verified CAM SLF changes against $base"
