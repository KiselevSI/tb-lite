#!/usr/bin/env bash
# Explicit entry to the preserved scientific Nextflow implementation.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
entry=main.nf
case "${1:-}" in
    batches)
        shift
        args=()
        while (($#)); do
            if [[ "$1" == --pipeline && $# -ge 2 && -f "$2/legacy/nextflow/main.nf" ]]; then
                args+=(--pipeline "$2/legacy/nextflow"); shift 2
            else
                args+=("$1"); shift
            fi
        done
        exec bash "$root/legacy/nextflow/run_batches.sh" "${args[@]}" ;;
    main|reports|matrix)
        case "$1" in main) entry=main.nf;; reports) entry=batch_reports.nf;; matrix) entry=snp_matrix.nf;; esac
        shift ;;
esac
exec nextflow run "$root/legacy/nextflow/$entry" "$@"
