#!/usr/bin/env bash
# Один запуск на весь каталог опубликованных результатов, без Nextflow.
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
profile=local
input_dir=""
samplesheet=""
outdir=""
log_dir=""
check=0
scratch=""
options=()
while (($#)); do
    case "$1" in
        --profile) profile="${2:?Нужен профиль}"; shift 2 ;;
        --input-dir) input_dir="${2:?Нужен каталог с данными}"; shift 2 ;;
        --samplesheet) samplesheet="${2:?Нужен файл образцов}"; shift 2 ;;
        --samplesheet=*) samplesheet="${1#*=}"; : "${samplesheet:?Нужен файл образцов}"; shift ;;
        --outdir) outdir="${2:?Нужен outdir}"; shift 2 ;;
        --log-dir) log_dir="${2:?Нужен каталог журналов}"; shift 2 ;;
        --report-tmpdir) scratch="${2:?Нужен каталог для временных файлов}"; shift 2 ;;
        --check) check=1; options+=("--check"); shift ;;
        -h|--help) exec python3 "$root/bin/batch_reports.py" --help ;;
        *) options+=("$1"); shift ;;
    esac
done

report_directory() {
    local path
    path="$(realpath -m -- "$2")" || return 2
    if [[ "$path" == /tmp || "$path" == /tmp/* ]]; then
        echo "$1: каталог /tmp запрещён. Для временных файлов внутри --outdir уберите --report-tmpdir." >&2
        return 2
    fi
    printf '%s\n' "$path"
}

if [[ -n "$samplesheet" ]]; then
    [[ -f "$samplesheet" && -r "$samplesheet" ]] || { echo "Недоступен --samplesheet: $samplesheet" >&2; exit 2; }
    samplesheet="$(realpath -e -- "$samplesheet")"
    options+=(--samplesheet "$samplesheet")
fi
if [[ -n "$scratch" ]]; then
    scratch="$(report_directory --report-tmpdir "$scratch")"
    [[ -d "$scratch" && -w "$scratch" ]] || { echo "Недоступен --report-tmpdir: $scratch" >&2; exit 2; }
fi
if (( ! check )); then
    if [[ -z "$input_dir" || -z "$outdir" ]]; then
        echo "Нужны оба пути: --input-dir <готовые данные> --outdir <каталог отчётов>" >&2
        exit 2
    fi
    if [[ ! -d "$input_dir" ]]; then
        echo "Нет каталога --input-dir: $input_dir" >&2
        exit 2
    fi
    input_dir="$(cd "$input_dir" && pwd -P)"
    outdir="$(report_directory --outdir "$outdir")"
    mkdir -p -- "$outdir"
    scratch="${scratch:-$outdir}"
    options+=(--input-dir "$input_dir" --outdir "$outdir")
    if [[ -n "$log_dir" ]]; then
        log_dir="$(report_directory --log-dir "$log_dir")"
        mkdir -p -- "$log_dir"
        options+=(--log-dir "$log_dir")
    fi
fi
mounts=()
if [[ "$profile" == docker || "$profile" == singularity ]]; then
    mounts=("$root:$root:ro")
    if [[ -n "$samplesheet" ]]; then mounts+=("$samplesheet:$samplesheet:ro"); fi
    if [[ -n "$scratch" && "$scratch" != "$outdir" ]]; then
        scratch="$(mktemp -d "$scratch/.tb-lite-mount.XXXXXXXX")"
        trap 'rmdir "$scratch" 2>/dev/null || true' EXIT
        mounts+=("$scratch:$scratch")
    fi
    if (( ! check )); then
        if [[ "$input_dir" != "$outdir" ]]; then mounts+=("$input_dir:$input_dir:ro"); fi
        mounts+=("$outdir:$outdir")
        if [[ -n "$log_dir" && "$log_dir" != "$outdir" ]]; then mounts+=("$log_dir:$log_dir"); fi
    fi
fi
if [[ -n "$scratch" ]]; then
    export TMPDIR="$scratch" TMP="$scratch" TEMP="$scratch"
    options+=(--report-tmpdir "$scratch")
fi
reports=("$root/bin/batch_reports.py" "${options[@]}")

# A Nextflow cache can be relocated, or have no original YAML path in its history.
# Check the actual interpreter before selecting a cached report environment.
find_report_conda() {
    local cache="${NXF_CONDA_CACHEDIR:-$HOME/.nextflow_conda_cache/tb-lite}"
    local prefix meta
    local -a candidates=("$HOME/miniconda3/envs/tb-lite-reports" "$cache"/env-*)
    if [[ -r "$HOME/.conda/environments.txt" ]]; then
        while IFS= read -r prefix; do
            [[ "$prefix" == /* ]] && candidates+=("$prefix")
        done < "$HOME/.conda/environments.txt"
    fi
    declare -A seen=()
    for prefix in "${candidates[@]}"; do
        [[ -x "$prefix/bin/python" && -z "${seen[$prefix]:-}" ]] || continue
        seen[$prefix]=1
        meta="$prefix/conda-meta"
        if [[ "${prefix##*/}" != tb-lite-reports ]] &&
           ! grep -Eq '/reports/(tb_platform_tables|final_table)/environment.yml' "$meta/history" 2>/dev/null; then
            # Only consider other Nextflow cache entries with all dependencies.
            [[ "${prefix##*/}" == env-* ]] || continue
            compgen -G "$meta/pandas-*.json" >/dev/null &&
                compgen -G "$meta/biopython-*.json" >/dev/null &&
                compgen -G "$meta/openpyxl-*.json" >/dev/null &&
                compgen -G "$meta/xlsxwriter-*.json" >/dev/null || continue
        fi
        if "$prefix/bin/python" -c 'import sys, pandas, openpyxl, xlsxwriter, Bio; sys.exit(sys.version_info < (3, 10))' >/dev/null 2>&1; then
            printf '%s\n' "$prefix"
            return
        fi
    done
    return 1
}

case "$profile" in
    local)
        exec python3 "${reports[@]}" ;;
    conda)
        prefix="${TB_LITE_REPORT_CONDA:-}"
        if [[ -z "$prefix" ]] && ! prefix="$(find_report_conda)"; then
            echo "Среда отчётов Conda не найдена. Проверяю текущий python3 из PATH." >&2
            exec python3 "${reports[@]}"
        fi
        if [[ ! -x "$prefix/bin/python" ]]; then
            echo "Проверьте TB_LITE_REPORT_CONDA: не найден $prefix/bin/python" >&2
            exit 2
        fi
        export PATH="$prefix/bin:$PATH"
        exec "$prefix/bin/python" "${reports[@]}" ;;
    docker)
        tty=()
        if [[ -t 2 ]]; then tty=(-t); fi
        volumes=()
        for mount in "${mounts[@]}"; do volumes+=(-v "$mount"); done
        docker run --rm --pull=never "${tty[@]}" --user "$(id -u):$(id -g)" "${volumes[@]}" \
            tb-lite/tb-platform-tables:1.1 python3 "${reports[@]}" ;;
    singularity)
        runtime=singularity
        if command -v apptainer >/dev/null 2>&1; then runtime=apptainer; fi
        image="${TB_LITE_REPORT_SIF:-$root/containers/tb_platform_tables.sif}"
        if [[ ! -f "$image" ]]; then
            echo "Нет $image. Укажите готовый образ в TB_LITE_REPORT_SIF." >&2
            exit 2
        fi
        volumes=()
        for mount in "${mounts[@]}"; do volumes+=(--bind "$mount"); done
        "$runtime" exec "${volumes[@]}" \
            "$image" python3 "${reports[@]}" ;;
    *) echo "Неизвестный профиль: $profile" >&2; exit 2 ;;
esac
