"""Pinned environments and default resource requests from the legacy graph."""
from pathlib import Path
from ..docker_images import image_name

# The host executes control.py. Every scientific container has a matching
# reviewed Conda lock, including the two executables used by mapping.
ENVIRONMENTS = {'host': {'profile': 'local'}}
for _name in (
    'fastp', 'bbmap', 'fastqc', 'bwa', 'samtools', 'picard', 'tbmix', 'freebayes',
    'bcftools', 'snpeff', 'tblg', 'spotyping', 'rd', 'profiler', 'ismapper',
    'mosdepth', 'kraken', 'bracken', 'shell', 'reports', 'ann_table', 'multiqc',
    'sra', 'sra_dump',
):
    ENVIRONMENTS[_name] = {
        'image': image_name(_name),
        'environment_file': str(Path(__file__).resolve().parents[2] /
                                'environments/conda' / _name / 'environment.yaml'),
    }

TOOLS = {
    'fastp': ('fastp',), 'bbmap': ('repair.sh', 'bbversion.sh'), 'fastqc': ('fastqc',),
    'bwa': ('bwa', 'samtools'), 'samtools': ('samtools',), 'picard': ('picard',),
    'tbmix': ('tb_mix.py',), 'freebayes': ('freebayes', 'bgzip'), 'bcftools': ('bcftools',),
    'snpeff': ('snpEff',), 'tblg': ('tblg',), 'spotyping': ('SpoTyping.py',),
    'rd': ('rd_scan.py',), 'profiler': ('tb-profiler', 'samtools'), 'ismapper': ('ismap',),
    'mosdepth': ('mosdepth',), 'kraken': ('kraken2',), 'bracken': ('bracken', 'combine_bracken_outputs.py'),
    'sra': ('prefetch', 'fasterq-dump', 'vdb-config', 'vdb-validate', 'curl'),
    'sra_dump': ('fasterq-dump', 'pigz'), 'multiqc': ('multiqc',), 'shell': ('bash',),
    'reports': ('python', 'bash', 'sort', 'gzip', 'awk'), 'ann_table': ('python', 'bcftools', 'SnpSift'),
}

# env, CPU, RAM GiB, group. Commands live in commands.py, never in Nextflow.
PROGRAMS = {
    'validate_raw': ('host', 2, 6, 'Подготовка чтений'),
    'validate_trimmed': ('host', 2, 6, 'Подготовка чтений'),
    'validate_final': ('host', 2, 6, 'Подготовка чтений'),
    'fastp': ('fastp', 6, 8, 'Подготовка чтений'),
    'repair': ('bbmap', 1, 4, 'Подготовка чтений'),
    'fastqc': ('fastqc', 2, 6, 'Контроль качества'),
    'reference_index': ('bwa', 1, 4, 'Референс'),
    'reference_fai': ('samtools', 1, 4, 'Референс'),
    'mapping': ('bwa', 6, 8, 'Картирование'),
    'dedup': ('picard', 6, 8, 'Картирование'),
    'wgs_metrics': ('picard', 1, 4, 'Метрики и фильтр'),
    'alignment_metrics': ('picard', 6, 8, 'Метрики и фильтр'),
    'samtools_stats': ('samtools', 1, 4, 'Метрики и фильтр'),
    'flagstat': ('samtools', 1, 4, 'Метрики и фильтр'),
    'tbmix': ('tbmix', 1, 4, 'Метрики и фильтр'),
    'gate': ('host', 1, 1, 'Метрики и фильтр'),
    'diagnostics': ('host', 1, 1, 'Диагностика входов'),
    'freebayes': ('freebayes', 4, 8, 'Варианты'),
    'vcf_index': ('bcftools', 2, 6, 'Варианты'),
    'norm': ('bcftools', 6, 8, 'Варианты'),
    'view': ('bcftools', 6, 8, 'Варианты'),
    'variant_stats': ('bcftools', 1, 4, 'Варианты'),
    'count': ('bcftools', 2, 6, 'Варианты'),
    'rename_chromosome': ('bcftools', 2, 6, 'Аннотация'),
    'snpeff': ('snpeff', 6, 8, 'Аннотация'),
    'prepare_vcf': ('bcftools', 2, 6, 'Аннотация'),
    'tblg': ('tblg', 1, 4, 'Генотипирование'),
    'spotyping': ('spotyping', 2, 6, 'Генотипирование'),
    'mosdepth': ('mosdepth', 6, 8, 'Генотипирование'),
    'rd': ('rd', 1, 4, 'Генотипирование'),
    'profiler_bam': ('samtools', 1, 4, 'Генотипирование'),
    'profiler': ('profiler', 6, 8, 'Генотипирование'),
    'ismapper': ('ismapper', 6, 8, 'Генотипирование'),
    'kraken': ('kraken', 6, 8, 'Таксономия'),
    'bracken': ('bracken', 2, 6, 'Таксономия'),
    'unclassified': ('shell', 1, 4, 'Таксономия'),
    'combine_bracken': ('bracken', 2, 6, 'Таксономия'),
    'matrix_merge': ('bcftools', 6, 8, 'SNP-матрица'),
    'matrix_view': ('bcftools', 6, 8, 'SNP-матрица'),
    'matrix_table': ('ann_table', 2, 6, 'SNP-матрица'),
    'matrix_clean': ('ann_table', 2, 6, 'SNP-матрица'),
    'shards': ('reports', 6, 8, 'SNP DB'),
    'snp_finalize': ('reports', 6, 8, 'SNP DB'),
    'report': ('reports', 1, 4, 'Финальные отчёты'),
    'multiqc': ('multiqc', 1, 4, 'Финальные отчёты'),
    'source': ('host', 1, 1, 'Опубликованные входы'),
    'sra_settings': ('sra', 2, 6, 'SRA'),
    'sra_prefetch': ('sra', 2, 6, 'SRA'),
    'sra_layout': ('sra_dump', 2, 6, 'SRA'),
    'sra_dump': ('sra_dump', 6, 8, 'SRA'),
}
