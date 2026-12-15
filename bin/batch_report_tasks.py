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
from report_paths import discover, file_tag
from report_resume import run_checked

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
                     index_dir=Path(c.log_dir) / "path-index", start=start, end=end,
                     sample_ids=c.ids if relative != "kraken2/combined" else None,
                     signatures=c.signatures)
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
    stats = c.paths
    status(95, "запись списка для сайта")
    manifest("stats.list", stats)
    manifest("passed_samples.txt", sorted(p.name.removesuffix(".bcftools_stats.txt") for p in stats))


def fastp(c):
    paths = c.paths
    status(95, "запись списка для Excel")
    ids = sorted(p.name.removesuffix(".fastp.json") for p in paths)
    manifest("all_samples.tsv", ["ID", *ids])


def general(c):
    threads = c.general_threads
    manifest("wgs.list", c.paths[0])
    manifest("flagstat.list", c.paths[1])
    script("build_metrics_table.py", "--threads", threads, "--round", "--wgs-list", "wgs.list",
           "--bcftools-list", "stats.list", "--flagstat-list", "flagstat.list", "-o", GENERAL)
    status(95, "отбор для TB Platform")
    restrict(GENERAL, "ID", c.platform / GENERAL)


def concat(c, paths, output):
    from concat_tables import concatenate
    concatenate(paths, output, keep_header=True, threads=c.report_threads)


def rd(c):
    concat(c, c.paths, c.platform / "rd.tsv")


def tblg(c):
    concat(c, c.paths, TBLG)
    shutil.copyfile(TBLG, c.platform / TBLG)


def tbmix(c):
    concat(c, c.paths, MIX)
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
    paths = c.paths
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
    write_batch_workbooks(c.paths, ASSETS / "h37rv.gbk", c.profiler_jobs, c.platform, c.general)


def is6110_inputs(c):
    from build_is6110_tables import TABLE_RE, REMOVED_RE

    def visit(directory):
        dirs, tables, tags = [], [], []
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
                    tags.append(file_tag(e.path, e.stat()))
        return dirs, tables, links, tags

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
        for dirs, tables, links, tags in progress(groups, len(directories), start, end, "поиск IS6110"):
            children.extend(dirs)
            paths.extend(tables)
            c.signatures.extend(tags)
            direct &= not links
        start, directories = end, children
    return paths, direct


def is6110(c):
    from build_is6110_tables import write_tables
    paths, direct = c.paths
    write_tables(paths, c.platform / "is6110", threads=c.report_threads, direct=direct)


def kraken(c):
    status(20, "объединение Kraken")
    script("kraken_top_hits.py", "--input-list", manifest("kraken.list", c.paths), "-o", "kraken.top_hits.tsv")


def shard_inputs(c):
    shards = c.input_dir / "snp_db/shards"
    names = set()
    allowed = set(c.ids) if c.ids else None
    if shards.is_dir():
        with os.scandir(shards) as entries:
            for entry in entries:
                if not entry.is_file():
                    continue
                names.add(entry.name)
                c.signatures.append(file_tag(entry.path, entry.stat()))
                if allowed and entry.name.startswith("samples.") and entry.name.endswith(".txt"):
                    with open(entry.path, encoding="utf-8") as handle:
                        for line in handle:
                            if line.strip() and line.strip() not in allowed:
                                raise ValueError(f"--samplesheet не содержит {line.strip()}. Нужен полный список запуска.")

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
    return shards


def snp(c):
    shards = c.paths
    output = c.platform / "snp"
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


def prepare(c, key):
    # Discovery and resume validation share the same metadata reads.
    assets = {"profiler": "h37rv.gbk", "spoligo": "spoldb4/spoldb4_reference.tsv"}
    if key in assets:
        asset = ASSETS / assets[key]
        c.signatures.append(file_tag(asset, asset.stat()))
    if key == "general":
        return (inputs(c, "stats/picard/wgs", ".CollectWgsMetrics.coverage_metrics",
                       nested=True, end=10, threads=c.general_threads),
                inputs(c, "stats/samtools/flagstat", ".flagstat",
                       nested=True, start=10, threads=c.general_threads))
    if key == "is6110":
        return is6110_inputs(c)
    if key == "snp":
        return shard_inputs(c)
    if key in ("filter", "final"):
        return None  # Only depend on completed report tasks.
    specs = {
        "samples": ("stats/bcftools", ".bcftools_stats.txt", dict(end=90)),
        "fastp": ("fastp", ".fastp.json", dict(nested=True, end=90)),
        "rd": ("rd", ".rd.tsv", dict(nested=True)),
        "tblg": ("lineage", ".lg.tsv", {}),
        "tbmix": ("tb-mix", ".mix.tsv", {}),
        "spoligo": ("spotyping", (".tsv", ".log"), dict(nested=True)),
        "profiler": ("tb-profiler/drug-resist", ".results.json", dict(nested=True, subdir="results")),
        "kraken": ("kraken2/combined", ".all_samples.txt", {}),
    }
    relative, suffix, options = specs[key]
    return inputs(c, relative, suffix, **options)


if __name__ == "__main__":
    key = sys.argv[1]
    config = SimpleNamespace(**json.loads(Path("config.json").read_text()))
    config.input_dir = Path(config.input_dir)
    config.outdir = Path(config.outdir)
    config.platform = Path(config.stage) / "tb-platform"
    config.general = Path(config.stage) / "general"
    config.ids = None
    if config.sheet_digest and key not in ("filter", "final", "kraken", "is6110"):
        config.ids = Path("samplesheet.ids").read_text(encoding="utf-8").splitlines()
    config.signatures = []
    config.paths = prepare(config, key)
    run_checked(config, key, TASKS[key])
