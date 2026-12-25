#!/usr/bin/env bash
# Preserve the report-only CLI while routing explicit engine runs to Python.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
if [[ "${1:-}" == versions ]]; then
    shift
    export PYTHONPATH="$root${PYTHONPATH:+:$PYTHONPATH}"
    exec "${TB_LITE_ENGINE_PYTHON:-python3}" -B -m engine.version_picker "$@"
fi
engine=0
reports=0
status=0
legacy=0
outdir=""
args=()
original=("$@")
while (($#)); do
    case "$1" in
        --reports-only) reports=1; shift ;;
        --workflow|--workflow=*|--conda-versions|--conda-versions=*|--tools-config|--tools-config=*|--input-mode|--config|--input|--machine-profile|--print-config|--version|--max-cpus|--max-memory|--max-jobs|--min-free-disk|--error-strategy|--max-retries|--keep-temp|--skip-reports)
            engine=1; args+=("$1"); shift ;;
        --config=*|--input=*|--machine-profile=*|--max-cpus=*|--max-memory=*|--max-jobs=*|--verify-content|--rehash-fastq|--rehash-results|--hash-workers|--hash-workers=*|--batch-verify|--batch-verify=*)
            engine=1; args+=("$1"); shift ;;
        --prepare-environments|--conda-cache|--conda-cache=*|--conda-cache-dir|--conda-cache-dir=*|--conda-executable|--conda-executable=*|--profiler-db|--profiler-db=*)
            engine=1; args+=("$1"); shift ;;
        --samples|--samples=*|--sra-ids|--sra-ids=*|--sra_ids|--sra_ids=*|--vcf-*|--vcf_*|--input-mode=*|--input_mode|--input_mode=*|--batch-size|--batch-size=*|--resume-from|--resume-from=*)
            engine=1; args+=("$1"); shift ;;
        --status) status=1; legacy=1; args+=("$1"); shift ;;
        --check|--dry-run|--input-dir) legacy=1; args+=("$1"); shift ;;
        --outdir) outdir="${2:?Нужен outdir}"; args+=("$1" "$2"); shift 2 ;;
        --outdir=*) outdir="${1#*=}"; args+=("$1"); shift ;;
        *) args+=("$1"); shift ;;
    esac
done
if (( reports )); then
    exec bash "$root/run_batch_reports.sh" "${args[@]}"
fi
if (( status )) && [[ -n "$outdir" && -f "$outdir/.tb-lite/engine.json" ]]; then
    engine=1
fi
if (( legacy && ! engine )); then
    exec bash "$root/run_batch_reports.sh" "${original[@]}"
fi
if ((${#args[@]} == 0)); then args=(--help); fi
export PYTHONPATH="$root${PYTHONPATH:+:$PYTHONPATH}"
engine_python="${TB_LITE_ENGINE_PYTHON:-python3}"
if ! "$engine_python" -c 'import yaml, rich' >/dev/null 2>&1; then
    echo "Для движка нужны PyYAML и Rich: $root/engine/requirements.txt. Выберите подготовленный Python через TB_LITE_ENGINE_PYTHON." >&2
    exit 2
fi
exec "$engine_python" -B -m engine.cli "${args[@]}"
