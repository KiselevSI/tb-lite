#!/usr/bin/env bash
# Один запуск на весь каталог опубликованных результатов, без Nextflow.
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
profile=local
input_dir=""
outdir=""
log_dir=""
check=0
scratch="${TMPDIR:-/tmp}"
options=()
while (($#)); do
    case "$1" in
        --profile) profile="${2:?Нужен профиль}"; shift 2 ;;
        --input-dir) input_dir="${2:?Нужен каталог с данными}"; shift 2 ;;
        --outdir) outdir="${2:?Нужен outdir}"; shift 2 ;;
        --log-dir) log_dir="${2:?Нужен каталог журналов}"; shift 2 ;;
        --report-tmpdir) scratch="${2:?Нужен каталог для временных файлов}"; shift 2 ;;
        --check) check=1; options+=("--check"); shift ;;
        -h|--help) exec python3 "$root/bin/batch_reports.py" --help ;;
        *) options+=("$1"); shift ;;
    esac
done

if [[ ! -d "$scratch" ]]; then
    echo "Нет каталога --report-tmpdir: $scratch" >&2
    exit 2
fi
scratch="$(cd "$scratch" && pwd -P)"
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
    mkdir -p -- "$outdir"
    outdir="$(cd "$outdir" && pwd -P)"
    options+=(--input-dir "$input_dir" --outdir "$outdir")
    if [[ -n "$log_dir" ]]; then
        mkdir -p -- "$log_dir"
        log_dir="$(cd "$log_dir" && pwd -P)"
        options+=(--log-dir "$log_dir")
    fi
fi
mounts=()
if [[ "$profile" == docker || "$profile" == singularity ]]; then
    # Give the container its own scratch directory, never the entire host /tmp.
    scratch="$(mktemp -d "$scratch/tb-lite-mount.XXXXXXXX")"
    trap 'rmdir "$scratch" 2>/dev/null || true' EXIT
    mounts=("$root:$root:ro" "$scratch:$scratch")
    if (( ! check )); then
        if [[ "$input_dir" != "$outdir" ]]; then mounts+=("$input_dir:$input_dir:ro"); fi
        mounts+=("$outdir:$outdir")
        if [[ -n "$log_dir" && "$log_dir" != "$outdir" ]]; then mounts+=("$log_dir:$log_dir"); fi
    fi
fi
reports=("$root/bin/batch_reports.py" --report-tmpdir "$scratch" "${options[@]}")
case "$profile" in
    local)
        exec python3 "${reports[@]}" ;;
    conda)
        # Повторно используем среду процесса TB_PLATFORM_TABLES, если она уже создана.
        prefix="${TB_LITE_REPORT_CONDA:-}"
        if [[ -z "$prefix" ]]; then
            cache="${NXF_CONDA_CACHEDIR:-$HOME/.nextflow_conda_cache/tb-lite}"
            for history in "$cache"/env-*/conda-meta/history; do
                if [[ -f "$history" ]] && grep -Fq '/reports/tb_platform_tables/environment.yml' "$history"; then
                    prefix="${history%/conda-meta/history}"
                    break
                fi
            done
        fi
        if [[ -n "$prefix" ]]; then
            export PATH="$prefix/bin:$PATH"
            exec "$prefix/bin/python" "${reports[@]}"
        fi
        exec python3 "${reports[@]}" ;;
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
