#!/usr/bin/env bash
# Explicit entry to the preserved scientific Nextflow implementation.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
entry=main.nf
case "${1:-}" in
    main|reports|matrix)
        case "$1" in main) entry=main.nf;; reports) entry=batch_reports.nf;; matrix) entry=snp_matrix.nf;; esac
        shift ;;
esac
exec nextflow run "$root/legacy/nextflow/$entry" "$@"
