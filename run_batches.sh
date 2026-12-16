#!/usr/bin/env bash
# Compatibility entry for the preserved Nextflow batch launcher.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
args=()
while (($#)); do
    if [[ "$1" == --pipeline && $# -ge 2 && -f "$2/legacy/nextflow/main.nf" ]]; then
        args+=(--pipeline "$2/legacy/nextflow"); shift 2
    else
        args+=("$1"); shift
    fi
done
exec bash "$root/legacy/nextflow/run_batches.sh" "${args[@]}"
