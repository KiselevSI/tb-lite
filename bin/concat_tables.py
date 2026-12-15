#!/usr/bin/env python3

import argparse
from pathlib import Path

from report_io import ordered_map, progress


def parse_args():
    parser = argparse.ArgumentParser(
        description="Concatenate text tables listed in a manifest file."
    )
    parser.add_argument(
        "--input-list",
        required=True,
        help="Text file with one input path per line.",
    )
    parser.add_argument(
        "-o",
        "--output",
        required=True,
        help="Output file path.",
    )
    parser.add_argument(
        "--keep-header",
        action="store_true",
        help="Keep the first line only from the first non-empty file.",
    )
    parser.add_argument(
        "--prepend-line",
        help="Write this line to the output before concatenating inputs.",
    )
    return parser.parse_args()


def read_input_list(path: Path) -> list[Path]:
    items: list[Path] = []
    seen: set[str] = set()

    with path.open(encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue

            key = str(Path(line))
            if key in seen:
                continue

            seen.add(key)
            items.append(Path(line))

    return items


def concatenate(inputs, output, *, keep_header=False, prepend_line=None, threads=1):
    def read(path):
        return path.read_text(encoding="utf-8", errors="replace")

    kept_header = False
    with Path(output).open("w", encoding="utf-8") as out_handle:
        if prepend_line is not None:
            out_handle.write(prepend_line + "\n")

        # The batch inputs are small per-sample TSVs. Keep the original streaming
        # path for CLI callers concatenating arbitrarily large individual files.
        if threads == 1:
            for path in progress(inputs, len(inputs), 20, 95, "файлы"):
                with path.open(encoding="utf-8", errors="replace") as src:
                    if keep_header:
                        first = src.readline()
                        if first and not kept_header:
                            out_handle.write(first)
                            kept_header = True
                    out_handle.writelines(src)
            return

        contents = ordered_map(read, inputs, threads)
        for text in progress(contents, len(inputs), 20, 95, "файлы"):
            if keep_header and text:
                if kept_header:
                    text = text.partition("\n")[2]
                kept_header = True
            out_handle.write(text)


def main():
    args = parse_args()
    concatenate(read_input_list(Path(args.input_list)), args.output,
                keep_header=args.keep_header, prepend_line=args.prepend_line)


if __name__ == "__main__":
    main()
