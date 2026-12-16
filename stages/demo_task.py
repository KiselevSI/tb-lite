#!/usr/bin/env python3
"""Artificial data only; no bioinformatics programs or scientific parameters."""
import csv
import json
import sys
import time
from pathlib import Path


def main(argv):
    action, record_path, inputs_path, work_path, settings_path, attempt = argv
    record = json.loads(Path(record_path).read_text())
    inputs = json.loads(Path(inputs_path).read_text())
    settings = json.loads(Path(settings_path).read_text())
    time.sleep(float(settings.get("delay", 0.1)))
    if record["id"] in settings.get("fail_ids", []) and action == settings.get("fail_action", "transform"):
        if int(attempt) <= int(settings.get("fail_attempts", 99999)):
            print(f"Synthetic failure: {record['id']} attempt {attempt}", file=sys.stderr)
            return 7
    out = Path(work_path)
    if action == "report":
        with (out / "summary.tsv").open("w", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(("id", "value"))
            for path in inputs["transformed"]:
                item = json.loads(Path(path).read_text())
                writer.writerow((item["id"], item["value"]))
    else:
        if action == "transform":
            record["value"] = record["value"].upper()
        elif action == "inspect":
            record["length"] = len(record["value"])
        (out / "record.json").write_text(json.dumps(record, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
