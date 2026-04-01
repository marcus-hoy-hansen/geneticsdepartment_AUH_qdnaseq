#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
mkdir -p logs

PED_FILE="${1:-../samples/KGA/pedigree.ped}"
LINE_COUNT="${2:-20}"
PIPELINE_SCRIPT="${3:-$SCRIPT_DIR/qdna_pipeline_nosort.sh}"
RESOLVER_SCRIPT="${4:-$SCRIPT_DIR/../sample_id_to_path.py}"
EXT="${EXT:-.cram}"

if [[ ! -f "$PED_FILE" ]]; then
  echo "PED file not found: $PED_FILE" >&2
  exit 1
fi

if [[ ! -f "$PIPELINE_SCRIPT" ]]; then
  echo "Pipeline script not found: $PIPELINE_SCRIPT" >&2
  exit 1
fi

if [[ ! -f "$RESOLVER_SCRIPT" ]]; then
  echo "Resolver script not found: $RESOLVER_SCRIPT" >&2
  exit 1
fi

head -n "$LINE_COUNT" "$PED_FILE" \
  | awk '{split($2,a,"-"); print a[1]}' \
  | while read -r sample_id; do
      [[ -n "$sample_id" ]] || continue

      cram_path=$(python "$RESOLVER_SCRIPT" "$sample_id" --ext "$EXT" 2>/dev/null) || {
        echo "Skipping $sample_id: no matching $EXT file found" >&2
        continue
      }

      echo "Submitting $sample_id with $cram_path"
      sbatch --job-name="qdna_${sample_id}" --output="logs/qdna_${sample_id}.%j.out" --wrap="bash \"$PIPELINE_SCRIPT\" \"$cram_path\" \"$sample_id\""
    done
