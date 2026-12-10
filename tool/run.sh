#!/bin/sh
set -eu
if [ "$#" -ne 3 ]; then
    echo "Usage: $0 proteomes.tar out.tsv threads" >&2
    exit 2
fi
TOOL_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ ! -x "$TOOL_DIR/rootweave" ]; then "$TOOL_DIR/build.sh"; fi
export OMP_NUM_THREADS="$3"
export OMP_DYNAMIC=FALSE
exec "$TOOL_DIR/rootweave" "$1" "$2" "$3"
