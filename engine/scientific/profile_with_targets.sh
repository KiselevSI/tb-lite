#!/usr/bin/env bash
# Run in a fresh task directory. Preserve the target records actually used by
# TB-Profiler, including a valid header-only VCF if the sample has no calls.
set -euo pipefail

sample=$1
shift
scratch=$(mktemp -d .tb-profiler.XXXXXXXX)
trap 'rm -rf -- "$scratch"' EXIT

tb-profiler profile --prefix "$sample" --temp "$scratch" --no_clean "$@"

target="vcf/$sample.targets.vcf.gz"
source_vcf=$target
if [[ ! -e "$target" ]]; then
    # pathogen-profiler 5.5 names the profiling input with a per-run UUID.
    shopt -s nullglob
    candidates=("$scratch"/*.targets_for_profile.vcf.gz)
    if (( ${#candidates[@]} != 1 )); then
        printf 'TB-Profiler %s: missing %s, expected one targets_for_profile VCF, found %d\n' \
            "$sample" "$target" "${#candidates[@]}" >&2
        exit 1
    fi
    source_vcf=${candidates[0]}
fi
# Consume the entire stream so that pipefail also catches truncated gzip blocks.
if ! gzip -cd -- "$source_vcf" | LC_ALL=C awk '
    NR == 1 && /^##fileformat=VCFv/ { format = 1 }
    /^#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO(\t|$)/ { header = 1 }
    END { exit !(format && header) }
'; then
    printf 'TB-Profiler %s: invalid targets VCF: %s\n' "$sample" "$source_vcf" >&2
    exit 1
fi
if [[ "$source_vcf" != "$target" ]]; then
    mv -- "$source_vcf" "$target"
    printf 'TB-Profiler: retained the profiling input as %s\n' "$target"
fi
