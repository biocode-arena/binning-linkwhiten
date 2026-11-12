#!/usr/bin/env bash
set -euo pipefail
if [ "$#" -ne 5 ]; then echo "Usage: $0 contigs.fna depth.tsv bams output.tsv threads" >&2; exit 2; fi
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS="$5"
export OPENBLAS_NUM_THREADS="$5"
export MKL_NUM_THREADS="$5"
export NUMEXPR_NUM_THREADS="$5"
TOOL_DIR="$(cd "$(dirname "$0")" && pwd)"
if [ ! -x "$TOOL_DIR/features" ]; then bash "$TOOL_DIR/build.sh"; fi
exec python3 "$TOOL_DIR/binner.py" "$@"
