#!/usr/bin/env bash
# SIF только для автономного сборщика run_batch_reports.sh --profile singularity.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
singularity build --fakeroot containers/tb_platform_tables.sif containers/def/tb_platform_tables.def
