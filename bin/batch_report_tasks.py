"""One isolated report job. The scheduler supplies a private shared working directory."""
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path
from types import SimpleNamespace

from report_io import ordered_map, progress, status
from report_paths import discover

BIN = Path(__file__).resolve().parent
ASSETS = BIN.parent / "assets"
GENERAL = "general.tsv"
MIX = "tbmix.total.tsv"
TBLG = "tblg.total.tsv"
SPOL = "spotyping.total.tsv"
FILTER = "filter.tbmix.tsv"


def script(name, *args):
    subprocess.run([sys.executable, BIN / name, *map(str, args)], check=True)


def required(paths, source):
    if not paths:
        raise ValueError(f"Нет входных файлов: {source}")
    # Nextflow staged the original lists by basename, then used LC_ALL=C sort -u.
    paths.sort(key=lambda p: p.name)
    for i in range(1, len(paths)):
        if paths[i].name == paths[i-1].name:
            raise ValueError(f"Повтор имени входного файла: {paths[i-1]} и {paths[i]}")
    return paths


def inputs(c, relative, suffix, *, nested=False, subdir="", start=0, end=20, threads=None):
    root = c.input_dir / relative
    paths = discover(root, suffix, c.scan_threads or threads or c.report_threads,
                     nested=nested, subdir=subdir, standard=c.report_layout == "standard",
                     index_dir=Path(c.log_dir) / "path-index", start=start, end=end)
    return required(paths, root)


def manifest(name, paths):
    with Path(name).open("w", encoding="utf-8") as handle:
        for path in paths:
            print(path, file=handle)
    return name


def restrict(source, column, output):
    script("filter_table_by_samples.py", "-i", source, "-s", "passed_samples.txt",
           "--id-column", column, "-o", output)


def samples(c):
    stats = inputs(c, "stats/bcftools", ".bcftools_stats.txt", end=90)
    status(95, "запись списка для сайта")
    manifest("stats.list", stats)
    manifest("passed_samples.txt", sorted(p.name.removesuffix(".bcftools_stats.txt") for p in stats))


def fastp(c):
    paths = inputs(c, "fastp", ".fastp.json", nested=True, end=90)
    status(95, "запись списка для Excel")
    ids = sorted(p.name.removesuffix(".fastp.json") for p in paths)
    manifest("all_samples.tsv", ["ID", *ids])


def general(c):
    threads = c.general_threads
    manifest("wgs.list", inputs(c, "stats/picard/wgs", ".CollectWgsMetrics.coverage_metrics",
                                nested=True, end=10, threads=threads))
    manifest("flagstat.list", inputs(c, "stats/samtools/flagstat", ".flagstat",
                                     nested=True, start=10, threads=threads))
    script("build_metrics_table.py", "--threads", threads, "--round", "--wgs-list", "wgs.list",
           "--bcftools-list", "stats.list", "--flagstat-list", "flagstat.list", "-o", GENERAL)
    status(95, "отбор для TB Platform")
    restrict(GENERAL, "ID", c.platform / GENERAL)


def concat(c, paths, output):
    from concat_tables import concatenate
    concatenate(paths, output, keep_header=True, threads=c.report_threads)


def rd(c):
    paths = inputs(c, "rd", ".rd.tsv", nested=True)
    concat(c, paths, c.platform / "rd.tsv")


def tblg(c):
    concat(c, inputs(c, "lineage", ".lg.tsv"), TBLG)
    shutil.copyfile(TBLG, c.platform / TBLG)


def tbmix(c):
    concat(c, inputs(c, "tb-mix", ".mix.tsv"), MIX)
    status(95, "отбор для TB Platform")
    restrict(MIX, "Sample", c.platform / MIX)


def filter_mix(c):
    status(10, "все образцы")
    script("filter_tbmix.py", "-f", MIX, "-t", TBLG, "-o", FILTER)
    status(55, "TB Platform")
    script("filter_tbmix.py", "-f", c.platform / MIX, "-t", TBLG, "-o", c.platform / FILTER)


def spoligo(c):
    from build_spoligo_table import read_codes, build_tables
    root = c.input_dir / "spotyping"
    paths = inputs(c, "spotyping", (".tsv", ".log"), nested=True)
    tables = required([p for p in paths if p.suffix == ".tsv"], root / "*/*.tsv")
    logs = required([p for p in paths if p.suffix == ".log"], root / "*/*.log")
    with Path(SPOL).open("w", encoding="utf-8") as out:
        out.write("Sample\tSpolBin\tSpol8\n")
        codes = read_codes(tables, c.report_threads, combined=out)
    shutil.copyfile(SPOL, c.platform / SPOL)
    build_tables(codes, logs, ASSETS / "spoldb4/spoldb4_reference.tsv", "tolerant",
                 c.platform / "spoligo_spacer_counts.tsv", c.platform / "spotyping.full.tsv", c.report_threads)


def profiler(c):
    from profiler_parser import write_batch_workbooks
    paths = inputs(c, "tb-profiler/drug-resist", ".results.json", nested=True, subdir="results")
    write_batch_workbooks(paths, ASSETS / "h37rv.gbk", c.profiler_jobs, c.platform, c.general)


def is6110(c):
    from build_is6110_tables import TABLE_RE, REMOVED_RE, write_tables

    def visit(directory):
        dirs, tables = [], []
        links = False
        # A single large directory can account for an entire level. Only
        # that one worker can publish counts without racing other workers.
        single = len(directories) == 1
        last = time.monotonic()
        with os.scandir(directory) as entries:
            for count, e in enumerate(entries, 1):
                if single and count % 128 == 0 and time.monotonic() - last >= 0.5:
                    status(-1, f"IS6110 {count:,} записей")
                    last = time.monotonic()
                if e.name.startswith("."):
                    continue
                links |= e.is_symlink()
                if e.is_dir(follow_symlinks=False):
                    dirs.append(e.path)
                elif (TABLE_RE.fullmatch(e.name) or REMOVED_RE.fullmatch(e.name)) and e.is_file():
                    tables.append(Path(e.path))
        return dirs, tables, links

    root = c.input_dir / "is6110"
    paths = []
    direct = not root.is_symlink()
    directories = [root] if root.is_dir() else []
    start = 0
    while directories:
        if len(directories) == 1:
            status(-1, "поиск IS6110")
        groups = ordered_map(visit, directories, c.scan_threads or c.report_threads)
        children = []
        end = min(start + 5, 20)
        for dirs, tables, links in progress(groups, len(directories), start, end, "поиск IS6110"):
            children.extend(dirs)
            paths.extend(tables)
            direct &= not links
        start, directories = end, children
    write_tables(paths, c.platform / "is6110", threads=c.report_threads, direct=direct)


def kraken(c):
    paths = inputs(c, "kraken2/combined", ".all_samples.txt")
    status(20, "объединение Kraken")
    script("kraken_top_hits.py", "--input-list", manifest("kraken.list", paths), "-o", "kraken.top_hits.tsv")


def snp(c):
    shards = c.input_dir / "snp_db/shards"
    output = c.platform / "snp"
    names = {p.name for p in shards.iterdir() if p.is_file()} if shards.is_dir() else set()

    def tags(prefix, suffix):
        return {name[len(prefix):-len(suffix)] for name in names
                if name.startswith(prefix) and name.endswith(suffix)}

    sites = tags("sites.", ".tsv.gz")
    if not sites:
        raise ValueError(f"Нет готовых шардов в {shards}. Для старых запусков есть batch_reports.nf -entry SNP_DB_ONLY.")
    for prefix, suffix in (("alleles.", ".tsv.gz"), ("vcfrows.", ".tsv.gz"),
                           ("samples.", ".txt"), ("counts.", ".tsv")):
        mismatch = sites ^ tags(prefix, suffix)
        if mismatch:
            raise ValueError(f"Неполный комплект шардов: проверьте sites и {prefix}{min(mismatch)}{suffix} в {shards}")
    os.environ["TBLITE_SORT_TMPDIR"] = str(Path.cwd())
    subprocess.run(["bash", BIN / "merge_snp_shards.sh", "--shard-dir", shards, "--out-dir", output,
                    "--threads", str(c.snp_threads), "--sort-mem", c.snp_sort_mem], check=True)
    status(98, "запись SQL")
    script("write_import_snp_sql.py", "--data-dir", c.outdir / "tb-platform/snp",
           "-o", output / "import_snp.sql")


def final(c):
    tables = [GENERAL, SPOL, FILTER, TBLG, MIX]
    if c.with_kraken:
        tables.append("kraken.top_hits.tsv")
    script("build_final_table.py", "--base-table", "all_samples.tsv", "--dr", c.general / "drug_resist.xlsx",
           "-t", *tables, "--join", "left", "--str-cols", "Spol8,SpolBin", "-o", c.general / "FINAL_TABLE.xlsx")


TASKS = {"samples": samples, "fastp": fastp, "general": general, "profiler": profiler, "snp": snp, "is6110": is6110,
         "rd": rd, "tblg": tblg, "tbmix": tbmix, "filter": filter_mix, "spoligo": spoligo,
         "kraken": kraken, "final": final}


if __name__ == "__main__":
    config = SimpleNamespace(**json.loads(Path("config.json").read_text()))
    config.input_dir = Path(config.input_dir)
    config.outdir = Path(config.outdir)
    config.platform = Path(config.stage) / "tb-platform"
    config.general = Path(config.stage) / "general"
    TASKS[sys.argv[1]](config)
