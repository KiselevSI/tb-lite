"""Publication contracts for existing report functions, not a list of all outputs."""
import fnmatch
import json
import sys
from pathlib import Path

PATTERNS = {
    'samples': ['stats/bcftools/*.bcftools_stats.txt'],
    'fastp': ['fastp/*/*.fastp.json'],
    'wgs': ['stats/picard/wgs/*/*.CollectWgsMetrics.coverage_metrics'],
    'flagstat': ['stats/samtools/flagstat/*/*.flagstat'],
    'alignment': ['stats/picard/alignment/*/*.txt'],
    'samtools': ['stats/samtools/stats/*/*.stats'],
    'fastqc': ['fastqc/*/*_fastqc.zip'],
    'tbmix': ['tb-mix/*.mix.tsv'],
    'tblg': ['lineage/*.lg.tsv'],
    'spoligo': ['spotyping/*/*.tsv', 'spotyping/*/*.log'],
    'rd': ['rd/*/*.rd.tsv'],
    'profiler': ['tb-profiler/drug-resist/*/results/*.results.json'],
    'is6110': ['is6110/**/*__*_table', 'is6110/**/*__*_table.txt'],
    'kraken': ['kraken2/combined/*.all_samples.txt'],
    'kraken_reports': ['kraken2/kraken2/*/*/*.kraken2.report.txt'],
    'snp': ['snp_db/shards/sites.*.tsv.gz', 'snp_db/shards/alleles.*.tsv.gz',
            'snp_db/shards/vcfrows.*.tsv.gz', 'snp_db/shards/samples.*.txt', 'snp_db/shards/counts.*.tsv'],
    'annotated': ['annotate_vcf/*/*.annotated.ann.vcf'],
}


def inventory(root):
    if (root / '.tb-lite/engine.json').exists():
        from ..model import relative_path
        state = json.loads((root / '.tb-lite/run.json').read_text())
        if state.get('phase') != 'success':
            raise ValueError(f'Источник ещё не завершён успешно: {root}')
        manifest = json.loads((root / '.tb-lite/publications.json').read_text())
        names = [relative_path(name) for name in manifest['files']]
        return {key: sorted({str(root / name) for name in names if any(fnmatch.fnmatchcase(name, pattern) for pattern in patterns)})
                for key, patterns in PATTERNS.items()}
    result = {key: sorted({str(p.resolve()) for pattern in patterns for p in root.glob(pattern) if p.is_file()})
              for key, patterns in PATTERNS.items()}
    if (root / '.tb-lite/report-inputs.json').exists():
        from ..config import ROOT
        if str(ROOT / 'bin') not in sys.path:
            sys.path.insert(0, str(ROOT / 'bin'))
        from report_registry import snapshot, checked_paths, SOURCES
        registry = snapshot(root.resolve())  # Incomplete/corrupt generations must never fall back to a scan.
        if registry:
            for key in SOURCES:
                result[key] = sorted(str(path) for path, _ in checked_paths(root.resolve(), registry, key))
    return result


def from_tasks(task, tasks):
    result = {key: [] for key in PATTERNS}
    for key in task.needs:
        producer = tasks[key]
        if producer.module['adapter'] == 'source':
            for name, paths in producer.module['sources'].items():
                result[name].extend(paths)
        elif 'public' in producer.artifacts:
            part = inventory(Path(producer.artifacts['public']['path']))
            for name, paths in part.items():
                result[name].extend(paths)
    return {key: sorted(set(paths)) for key, paths in result.items()}
