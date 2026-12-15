"""One isolated report job. The scheduler supplies a private shared working directory."""
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

from report_io import ordered_map, progress, status

BIN = Path(__file__).resolve().parent
ASSETS = BIN.parent / "assets"
GENERAL = "general.tsv"
MIX = "tbmix.total.tsv"
TBLG = "tblg.total.tsv"
SPOL = "spotyping.total.tsv"
FILTER = "filter.tbmix.tsv"


def script(name, *args):
    subprocess.run([sys.executable, BIN / name, *map(str, args)], check=True)


def scan(directory, suffixes):
    with os.scandir(directory) as entries:
        return [Path(e.path) for e in entries if not e.name.startswith(".")
                and e.name.endswith(suffixes) and e.is_file()]


def samples_in(directory):
    with os.scandir(directory) as entries:
        return [e.path for e in entries if not e.name.startswith(".") and e.is_dir()]


def required(paths, source):
    if not paths:
        raise ValueError(f"Нет входных файлов: {source}")
    # Nextflow staged the original lists by basename, then used LC_ALL=C sort -u.
    paths.sort(key=lambda p: p.name)
    for i in range(1, len(paths)):
        if paths[i].name == paths[i-1].name:
            raise ValueError(f"Повтор имени входного файла: {paths[i-1]} и {paths[i]}")
    return paths


def per_sample(root, suffix, threads, start=0, end=20, subdir=""):
    """Read each sample directory once. Do not glob recursively over outdir."""
    directories = samples_in(root)

    def visit(directory):
        try:
            return scan(os.path.join(directory, subdir), suffix)
        except FileNotFoundError:
            if subdir:
                return []
            raise

    listing = ordered_map(visit, directories, threads)
    entries = progress(listing, len(directories), start, end, root.name)
    return required([p for group in entries for p in group], root)


def manifest(name, paths):
    with Path(name).open("w", encoding="utf-8") as handle:
        for path in paths:
            print(path, file=handle)
    return name


def restrict(source, column, output):
    script("filter_table_by_samples.py", "-i", source, "-s", "passed_samples.txt",
           "--id-column", column, "-o", output)


def samples(c):
    root = c.input_dir / "stats/bcftools"
    stats = required(scan(root, ".bcftools_stats.txt"), root)
    manifest("stats.list", stats)
    manifest("passed_samples.txt", sorted(p.name.removesuffix(".bcftools_stats.txt") for p in stats))
    paths = per_sample(c.input_dir / "fastp", ".fastp.json", c.report_threads, 5, 95)
    ids = sorted(p.name.removesuffix(".fastp.json") for p in paths)
    manifest("all_samples.tsv", ["ID", *ids])


def general(c):
    threads = c.general_threads
    manifest("wgs.list", per_sample(c.input_dir / "stats/picard/wgs", ".CollectWgsMetrics.coverage_metrics",
                                    threads, 0, 10))
    manifest("flagstat.list", per_sample(c.input_dir / "stats/samtools/flagstat", ".flagstat", threads, 10, 20))
    script("build_metrics_table.py", "--threads", threads, "--round", "--wgs-list", "wgs.list",
           "--bcftools-list", "stats.list", "--flagstat-list", "flagstat.list", "-o", GENERAL)
    status(95, "отбор для TB Platform")
    restrict(GENERAL, "ID", c.platform / GENERAL)


def concat(c, paths, output):
    from concat_tables import concatenate
    concatenate(paths, output, keep_header=True, threads=c.report_threads)


def rd(c):
    paths = per_sample(c.input_dir / "rd", ".rd.tsv", c.report_threads)
    concat(c, paths, c.platform / "rd.tsv")


def tblg(c):
    root = c.input_dir / "lineage"
    concat(c, required(scan(root, ".lg.tsv"), root), TBLG)
    shutil.copyfile(TBLG, c.platform / TBLG)


def tbmix(c):
    root = c.input_dir / "tb-mix"
    concat(c, required(scan(root, ".mix.tsv"), root), MIX)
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
    paths = per_sample(root, (".tsv", ".log"), c.report_threads)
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
    paths = per_sample(c.input_dir / "tb-profiler/drug-resist", ".results.json", c.report_threads, subdir="results")
    write_batch_workbooks(paths, ASSETS / "h37rv.gbk", c.profiler_jobs, c.platform, c.general)


def is6110(c):
    from build_is6110_tables import TABLE_RE, REMOVED_RE, write_tables

    def visit(directory):
        dirs, tables = [], []
        links = False
        with os.scandir(directory) as entries:
            for e in entries:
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
        groups = ordered_map(visit, directories, c.report_threads)
        children = []
        end = min(start + 5, 20)
        for dirs, tables, links in progress(groups, len(directories), start, end, "поиск IS6110"):
            children.extend(dirs)
            paths.extend(tables)
            direct &= not links
        start, directories = end, children
    write_tables(paths, c.platform / "is6110", threads=c.report_threads, direct=direct)


def kraken(c):
    root = c.input_dir / "kraken2/combined"
    paths = required(scan(root, ".all_samples.txt"), root)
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


TASKS = {"samples": samples, "general": general, "profiler": profiler, "snp": snp, "is6110": is6110,
         "rd": rd, "tblg": tblg, "tbmix": tbmix, "filter": filter_mix, "spoligo": spoligo,
         "kraken": kraken, "final": final}


if __name__ == "__main__":
    config = SimpleNamespace(**json.loads(Path("config.json").read_text()))
    config.input_dir = Path(config.input_dir)
    config.outdir = Path(config.outdir)
    config.platform = Path(config.stage) / "tb-platform"
    config.general = Path(config.stage) / "general"
    TASKS[sys.argv[1]](config)
