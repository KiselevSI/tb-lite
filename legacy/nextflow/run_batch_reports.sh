#!/usr/bin/env bash
# Shared report implementation stays at the repository root.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd -P)"
exec bash "$root/run_batch_reports.sh" "$@"
