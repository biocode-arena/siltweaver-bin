#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 5 ]]; then
    echo "Usage: run.sh contigs.fna depth.tsv bams out.tsv threads" >&2
    exit 2
fi
tool_dir=$(cd -- "$(dirname -- "$0")" && pwd)
if [[ ! -x "$tool_dir/siltweaver" ]]; then
    "$tool_dir/build.sh"
fi
export OMP_NUM_THREADS="$5"
export OMP_DYNAMIC=false
exec "$tool_dir/siltweaver" "$@"
