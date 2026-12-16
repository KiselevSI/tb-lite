"""Task checkpoints for the standalone report writer. No paths are trusted from JSON."""
import errno
import hashlib
import json
import os
import shutil
import sys
import tempfile
import uuid
from pathlib import Path

from report_io import status


# Bare names live in the private work directory and feed later tasks. Paths
# with a directory are staged reports. Never checkpoint an entire shared tree.
ARTIFACTS = {
    "samples": ("stats.list", "passed_samples.txt"),
    "fastp": ("all_samples.tsv",),
    "general": ("general.tsv", "tb-platform/general.tsv"),
    "profiler": ("general/drug_resist.xlsx", "tb-platform/drug_resist.xlsx",
                 "tb-platform/drug_resist_and_uncertain.xlsx"),
    "snp": tuple("tb-platform/snp/" + name for name in (
        "snp_sites.tsv.gz", "sample_snp_alleles.tsv.gz", "vcf_table.tsv.gz",
        "samples.txt", "snp_db_manifest.tsv", "import_snp.sql")),
    "is6110": tuple(f"tb-platform/is6110/{name}.tsv" for name in (
        "is_element", "is6110_site", "ismapper_run", "sample_is6110_site", "is6110_removed_hit",
        "is6110_sample_summary", "is6110_import_warnings", "duplicate_runs", "missing_samples", "import_stats")),
    "spoligo": ("spotyping.total.tsv", "tb-platform/spotyping.total.tsv",
                "tb-platform/spoligo_spacer_counts.tsv", "tb-platform/spotyping.full.tsv"),
    "rd": ("tb-platform/rd.tsv",),
    "tblg": ("tblg.total.tsv", "tb-platform/tblg.total.tsv"),
    "tbmix": ("tbmix.total.tsv", "tb-platform/tbmix.total.tsv"),
    "filter": ("filter.tbmix.tsv", "tb-platform/filter.tbmix.tsv"),
    "kraken": ("kraken.top_hits.tsv",),
    "final": ("general/FINAL_TABLE.xlsx",),
}


def checksum(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def code_signature():
    root = Path(__file__).resolve().parent
    scripts = ("batch_reports.py", "batch_report_tasks.py", "report_paths.py", "report_io.py", "report_registry.py",
               "report_resume.py", "build_metrics_table.py", "filter_table_by_samples.py",
               "profiler_parser.py", "merge_snp_shards.sh", "write_import_snp_sql.py",
               "build_is6110_tables.py", "build_spoligo_table.py", "concat_tables.py",
               "filter_tbmix.py", "kraken_top_hits.py", "build_final_table.py")
    return hashlib.sha256("".join(checksum(root / name) for name in scripts).encode()).hexdigest()


def _link_or_copy(source, target):
    # Normally the cache, staging area and public reports share one inode.
    # A user-specified scratch drive may be on another filesystem.
    try:
        os.link(source, target)
    except OSError as exc:
        if exc.errno not in (errno.EXDEV, errno.EPERM, errno.ENOTSUP, errno.EMLINK):
            raise
        shutil.copyfile(source, target)


def _fingerprint(c, key):
    deps = [(dep, Path(f"{dep}.done").read_text()) for dep in c.dependencies[key]]
    settings = [key, c.code_signature, sys.version, sys.executable, str(c.input_dir), str(c.outdir),
                c.report_layout, deps]
    digest = hashlib.sha256(json.dumps(settings).encode())
    for tag in sorted(c.signatures):
        digest.update(tag)
    return digest.hexdigest()


def run_checked(c, key, writer):
    """Validate all inputs and outputs first. Commit the task marker last."""
    cache = c.outdir / ".batch-reports-resume"
    marker = cache / f"{key}.json"
    files = {name: (Path(c.stage) / name if "/" in name else Path(name)) for name in ARTIFACTS[key]}
    saved = {name: cache / f"{key}.{i}.data" for i, name in enumerate(files)}
    fingerprint = _fingerprint(c, key)
    done = Path(f"{key}.done")
    if c.resume and marker.is_file() and not marker.is_symlink():
        status(-1, "проверка контрольной точки")
        try:
            record = json.loads(marker.read_text())
            valid = (isinstance(record, dict) and record.get("inputs") == fingerprint
                     and isinstance(record.get("generation"), str)
                     and isinstance(record.get("files"), dict)
                     and set(record["files"]) == set(files)
                     and all(not path.is_symlink() and path.is_file()
                             and checksum(path) == record["files"][name] for name, path in saved.items()))
        except (OSError, ValueError):
            valid = False
        if valid:
            for name, target in files.items():
                target.parent.mkdir(parents=True, exist_ok=True)
                _link_or_copy(saved[name], target)
            done.write_text(record["generation"])
            Path(f"{key}.restored").touch()
            print("Задача восстановлена из контрольной точки", flush=True)
            return
        print("Контрольная точка устарела или повреждена, выполняю заново", flush=True)

    writer(c)
    status(98, "сохранение контрольной точки")
    generation = uuid.uuid4().hex
    with tempfile.TemporaryDirectory(dir=cache, prefix=f".{key}-") as tmp:
        temp = Path(tmp)
        hashes = {}
        for name, source in files.items():
            if source.is_symlink() or not source.is_file():
                raise RuntimeError(f"Отсутствует результат задачи {key}: {source}")
            target = temp / saved[name].name
            _link_or_copy(source, target)
            hashes[name] = checksum(target)
        manifest = temp / marker.name
        manifest.write_text(json.dumps(dict(inputs=fingerprint, generation=generation, files=hashes)))
        for target in saved.values():
            (temp / target.name).replace(target)
        manifest.replace(marker)
    done.write_text(generation)
