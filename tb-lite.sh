#!/usr/bin/env bash
# First independent TB-Lite entry point. Production batch runs already call
# the same report writer automatically.
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
case "${1:-}" in
    --reports-only)
        shift
        exec bash "$root/run_batch_reports.sh" "$@"
        ;;
    --status|--check|--dry-run)
        exec bash "$root/run_batch_reports.sh" "$@"
        ;;
    -h|--help|"")
        cat <<'HELP'
TB-Lite · отчёты без Nextflow

  ./tb-lite.sh --check [--profile conda|docker|singularity|local]
  ./tb-lite.sh --dry-run --input-dir DIR --outdir REPORTS
  ./tb-lite.sh --reports-only --input-dir DIR --outdir REPORTS [--resume] [--benchmark]
  ./tb-lite.sh --status --outdir REPORTS [--watch]

Панель      --progress auto|compact|detailed, --no-progress, --no-color
Бенчмарк    --benchmark [--benchmark-interval СЕК] · HTML и TSV в REPORTS/benchmark/

В обычном запуске run_batches.sh отчёты собираются автоматически.
Для всех параметров отчётов используйте ./tb-lite.sh --reports-only --help.
HELP
        ;;
    *)
        echo "Неизвестный режим $1. Доступные режимы перечислены в ./tb-lite.sh --help" >&2
        exit 2
        ;;
esac
