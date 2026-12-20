#!/usr/bin/env python3

import argparse
import re
from pathlib import Path

from report_io import ordered_map, progress, status


PICARD_COLUMNS = [
    "MEAN_COVERAGE",
    "SD_COVERAGE",
    "MEDIAN_COVERAGE",
    "PCT_1X",
    "PCT_5X",
    "PCT_10X",
    "PCT_30X",
    "PCT_50X",
]

FINAL_COLUMNS = [
    "ID",
    "number_of_records",
    "number_of_SNPs",
    "number_of_indels",
    "MEAN_COVERAGE",
    "SD_COVERAGE",
    "MEDIAN_COVERAGE",
    "PCT_1X",
    "PCT_5X",
    "PCT_10X",
    "PCT_30X",
    "PCT_50X",
    "reads_mapped_percent",
]


def strip_suffix(name: str, patterns: list[str]) -> str:
    for pattern in patterns:
        stripped = re.sub(pattern, "", name)
        if stripped != name:
            return stripped
    return Path(name).stem


def parse_args():
    parser = argparse.ArgumentParser(
        description="Собрать таблицу основных QC/variant метрик без зависимости от MultiQC."
    )
    parser.add_argument("--wgs", nargs="*", default=[], help="Picard WGS metrics files")
    parser.add_argument("--wgs-list", help="Text file with one Picard WGS metrics path per line")
    parser.add_argument("--bcftools", nargs="*", default=[], help="bcftools stats files")
    parser.add_argument("--bcftools-list", help="Text file with one bcftools stats path per line")
    parser.add_argument("--flagstat", nargs="*", default=[], help="samtools flagstat files")
    parser.add_argument("--flagstat-list", help="Text file with one samtools flagstat path per line")
    parser.add_argument("-o", "--out", default="general.tsv", help="Output TSV path")
    parser.add_argument(
        "--round",
        action="store_true",
        help="Round numeric columns to 2 decimals",
    )
    parser.add_argument("--threads", type=int, default=1, help="Parallel metric file readers")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    return args


def read_input_list(path: str | None) -> list[str]:
    if not path:
        return []

    items: list[str] = []
    with Path(path).open(encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            items.append(line)

    return items


def merge_inputs(cli_items: list[str], list_path: str | None) -> list[str]:
    merged: list[str] = []
    seen: set[str] = set()

    for item in [*(cli_items or []), *read_input_list(list_path)]:
        if item in seen:
            continue
        seen.add(item)
        merged.append(item)

    return merged


def parse_picard(path: Path) -> dict:
    # The metrics row precedes a potentially large per-depth histogram.
    with path.open(encoding="utf-8") as stream:
        lines = (text for line in stream if (text := line.strip()))
        header = next((line for line in lines if line.startswith("GENOME_TERRITORY\t")), None)
        values = next(lines, None)
    if not header or not values:
        return {}
    row = dict(zip(header.split("\t"), values.split("\t")))
    sample = strip_suffix(
        path.name,
        [
            r"\.CollectWgsMetrics\.coverage_metrics$",
            r"\.wgs_metrics\.txt$",
        ],
    )

    parsed = {"ID": sample}
    for column in PICARD_COLUMNS:
        parsed[column] = row.get(column)
    return parsed


def parse_bcftools(path: Path) -> dict:
    sample = strip_suffix(
        path.name,
        [
            r"\.bcftools_stats\.txt$",
            r"\.bcftools\.txt$",
        ],
    )
    parsed = {"ID": sample}
    mapping = {
        "number of records": "number_of_records",
        "number of SNPs": "number_of_SNPs",
        "number of indels": "number_of_indels",
    }

    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.startswith("SN\t"):
            continue
        parts = line.split("\t")
        if len(parts) < 4:
            continue
        key = parts[2].rstrip(":")
        if key in mapping:
            parsed[mapping[key]] = parts[3]
    return parsed


def parse_flagstat(path: Path) -> dict:
    sample = strip_suffix(
        path.name,
        [
            r"\.flagstat$",
            r"\.flagstat\.txt$",
        ],
    )
    parsed = {"ID": sample}
    match = re.search(r"mapped \(([0-9.]+)%", path.read_text(encoding="utf-8"))
    if match:
        parsed["reads_mapped_percent"] = match.group(1)
    return parsed


def read_metrics(entries, parser, threads):
    yield from ordered_map(parser, map(Path, entries), threads)


def main():
    import pandas as pd

    args = parse_args()
    rows: dict[str, dict] = {}
    for items, manifest, parser, label, start, end in (
        (args.wgs, args.wgs_list, parse_picard, "Picard", 20, 45),
        (args.bcftools, args.bcftools_list, parse_bcftools, "bcftools", 45, 70),
        (args.flagstat, args.flagstat_list, parse_flagstat, "flagstat", 70, 90),
    ):
        entries = merge_inputs(items, manifest)
        parsed_rows = read_metrics(entries, parser, args.threads)
        for parsed in progress(parsed_rows, len(entries), start, end, label):
            if parsed:
                rows.setdefault(parsed["ID"], {}).update(parsed)

    status(90, "запись метрик")
    df = pd.DataFrame(rows.values()) if rows else pd.DataFrame(columns=["ID"])

    for column in FINAL_COLUMNS:
        if column not in df.columns:
            df[column] = pd.NA

    df = df[FINAL_COLUMNS].sort_values("ID", kind="stable")

    if args.round:
        for column in FINAL_COLUMNS:
            if column == "ID":
                continue
            df[column] = pd.to_numeric(df[column], errors="coerce").round(2)

    df.to_csv(
        args.out,
        sep="\t",
        index=False,
        float_format="%.2f" if args.round else None,
        decimal=",",
    )


if __name__ == "__main__":
    main()
