"""Translate scientific tasks to quoted commands for prepared tool environments."""
import json
import shlex
from pathlib import Path

from ..config import ROOT
from ..model import GOOD
from ..storage import atomic_json
from .sources import from_tasks


def q(value):
    return shlex.quote(str(value))


def dependencies(task, tasks, *ops):
    return [tasks[key] for key in task.needs if tasks[key].state in GOOD and
            (not ops or tasks[key].module['adapter'] in ops)]


def fastqc_report_name(path):
    """Include the mate in the displayed FastQC name, even for IDs ending in _1 or _2."""
    sample = path.parent.name
    for suffix, label in (('_fastqc.zip', 'SE'), ('_1_fastqc.zip', 'R1'), ('_2_fastqc.zip', 'R2')):
        if path.name == sample + suffix:
            return f'{sample} [{label}]_fastqc.zip'
    return path.name


def files(task, pattern):
    result = set()
    for name in ('data', 'public'):
        artifact = task.artifacts.get(name)
        if not artifact or artifact.get('pruned'):
            continue
        root = Path(artifact['path'])
        if 'files' in artifact:
            result.update(root / member for member in artifact['files'] if Path(member).match(pattern))
        else:  # Older/manual fixtures without a declared tree manifest.
            result.update(p for p in root.rglob(pattern) if p.is_file())
    return sorted(result)


def one(task, pattern):
    matches = files(task, pattern)
    if len(matches) != 1:
        raise ValueError(f'{task.key}: expected one {pattern}, found {len(matches)}')
    return matches[0]


def dep(task, tasks, *ops):
    matches = dependencies(task, tasks, *ops)
    if len(matches) != 1:
        raise ValueError(f'{task.key}: expected one dependency {ops}, found {len(matches)}')
    return matches[0]


def reads_for(task, tasks):
    for producer in dependencies(task, tasks):
        if producer.module['adapter'] in ('validate_raw', 'validate_trimmed', 'validate_final'):
            return json.loads(one(producer, 'reads.json').read_text())
        if producer.module['adapter'] in ('fastp', 'repair', 'sra_dump'):
            manifest = files(producer, 'reads.json')
            if manifest:
                return json.loads(manifest[0].read_text())
            return [str(p) for p in files(producer, '*.fastq.gz')]
    return task.item.get('reads', [])


def matrix_vcfs(task, tasks):
    result = []
    for producer in dependencies(task, tasks, 'count', 'prepare_vcf'):
        if int(one(producer, '*.var_count.txt').read_text().strip()) < 5000:
            if producer.module['adapter'] == 'count':
                value = json.loads(one(producer, 'vcf.json').read_text())
            else:
                value = str(one(producer, '*.vcf.gz'))
            result.append((producer.item['id'], value))
    return sorted(result, key=lambda value: value[0] + '.ann_input.vcf.gz')


VERSIONS = {
    'fastp': ('fastp', "fastp --version 2>&1 | sed 's/fastp //g'"),
    'bbmap': ('bbmap', "bbversion.sh | grep -v 'Duplicate cpuset'"),
    'fastqc': ('fastqc', "fastqc --version | sed '/FastQC v/!d; s/.*v//'"),
    'bwa': ('bwa', "bwa 2>&1 | sed -n 's/^Version: //p'"),
    'samtools': ('samtools', "samtools --version | sed -n 's/^samtools //p' | head -1"),
    'bcftools': ('bcftools', "bcftools --version | sed -n 's/^bcftools //p' | head -1"),
    'freebayes': ('freebayes', "freebayes --version 2>&1 | sed 's/version:[[:space:]]*v//g'"),
    'snpeff': ('snpeff', r"snpEff -version 2>&1 | sed -n 's/^SnpEff[[:space:]]*\([^[:space:]]*\).*/\1/p' | head -1"),
    'tblg': ('tblg', "tblg --version 2>&1 | sed -n 's/^tblg, version //p' | head -1"),
    'spotyping': ('SpoTyping', "SpoTyping.py --version 2>&1 | sed -n 's/^SpoTyping.py[[:space:]]*//p' | head -1"),
    'mosdepth': ('mosdepth', "mosdepth --version | sed 's/mosdepth //g'"),
    'profiler': ('tb-profiler', "tb-profiler --version 2>&1 | sed -n 's/^.*version //p' | head -1"),
    'ismapper': ('ismapper', "ismap --version 2>&1 | sed -n 's/^.*ismap //p'"),
    'tbmix': ('tb-mix', r"tb_mix.py --help 2>&1 | sed -n 's/^usage: tb_mix v\([^ ]*\).*/\1/p' | head -1"),
    'kraken': ('kraken2', "kraken2 --version 2>&1 | head -1 | sed 's/^.*Kraken version //; s/ .*//'"),
    'bracken': ('bracken', "bracken -v | cut -f2 -d v"),
    'multiqc': ('multiqc', "multiqc --version | sed 's/.* //g'"),
    'sra': ('sratools', "prefetch --version 2>&1 | grep -Eo '[0-9.]+'"),
    'sra_dump': ('pigz', "pigz --version 2>&1 | sed 's/pigz //g'"),
}


class Script:
    def __init__(self, task, config, tasks):
        self.task, self.config, self.tasks = task, config, tasks
        self.p, self.s, self.n = config['pipeline'], task.item['id'], task.cpus
        self.lines = ['#!/usr/bin/env bash', 'set -euo pipefail',
                      f'export PATH={q(ROOT / "bin")}:"$PATH"',
                      'mkdir -p products public metadata', 'shopt -s nullglob']

    def raw(self, text):
        self.lines.append(text)

    def cmd(self, *args, stdout=None):
        text = ' '.join(map(q, args))
        self.raw(text + (' > ' + q(stdout) if stdout else ''))

    def link(self, source, target):
        self.cmd('ln', '-s', source, target)
        return str(target)

    def required(self, *names):
        for name in names:
            self.raw(f'test -f {q(name)} || {{ echo {q("Missing required output: " + str(name))} >&2; exit 1; }}')

    def collect(self, pattern, directory, required=True):
        self.cmd('mkdir', '-p', directory)
        self.raw(f'candidates=( {pattern} ); outputs=(); for candidate in "${{candidates[@]}}"; do [[ ! -e "$candidate" ]] || outputs+=("$candidate"); done')
        if required:
            self.raw('(( ${#outputs[@]} > 0 )) || { echo "Missing required output pattern" >&2; exit 1; }')
        self.raw(f'if (( ${{#outputs[@]}} )); then mv -- "${{outputs[@]}}" {q(directory)}/; fi')

    def reference(self):
        ref = Path(self.p['reference'])
        self.link(ref, ref.name)
        matches = dependencies(self.task, self.tasks, 'reference_fai')
        if matches:
            self.link(one(matches[0], '*.fai'), ref.name + '.fai')
        return ref.name

    def bam(self):
        producer = dep(self.task, self.tasks, 'dedup', 'mapping')
        bam = one(producer, '*.bam')
        self.link(bam, bam.name)
        indices = files(producer, '*.bai')
        if indices:
            self.link(indices[0], bam.name + '.bai')
        return bam.name

    def vcf(self, *ops):
        producer = dep(self.task, self.tasks, *ops)
        vcf = one(producer, '*.vcf.gz')
        self.link(vcf, vcf.name)
        if Path(str(vcf) + '.tbi').is_file():
            self.link(str(vcf) + '.tbi', vcf.name + '.tbi')
        return vcf.name

    def samtools_sorter(self):
        peer = self.environment.get('sort_environment')
        if not peer:
            return 'samtools'
        prefix = Path(peer['conda_prefix'])
        return (f'env CONDA_PREFIX={q(prefix)} PATH={q(prefix / "bin")}:"$PATH" '
                f'{q(prefix / "bin/samtools")}')

    def version(self):
        env = self.task.module['environment']
        if env == 'picard':
            command = {'dedup': 'MarkDuplicates', 'wgs_metrics': 'CollectWgsMetrics',
                       'alignment_metrics': 'CollectAlignmentSummaryMetrics'}[self.task.module['adapter']]
            probe = ('picard', f"picard {command} --version 2>&1 | sed -n 's/.*Version://p'")
        elif env == 'rd':
            probe = ('rd-scanner', 'printf 2.0')
        else:
            probe = VERSIONS.get(env)
        probes = [probe] if probe else []
        if self.task.module['adapter'] == 'mapping':
            tool = self.samtools_sorter()
            probes.append(('samtools', VERSIONS['samtools'][1].replace('samtools --version', tool + ' --version', 1)))
        if env == 'profiler' and not dependencies(self.task, self.tasks, 'profiler_bam'):
            probes.append(VERSIONS['samtools'])
        if env == 'kraken':
            probes.append(VERSIONS['sra_dump'])
        if self.task.module['adapter'] == 'sra_prefetch':
            probes.append(('curl', "curl --version | sed '1!d;s/^curl //;s/ .*//'"))
        if self.task.module['adapter'] == 'sra_dump':
            probes.append(('sratools', "fasterq-dump --version 2>&1 | grep -Eo '[0-9.]+'"))
        if self.task.module['adapter'] == 'combine_bracken':
            probes = [('combine_bracken_outputs', VERSIONS['bracken'][1])]
        for probe in probes:
            name, command = probe
            # Some tools intentionally return nonzero for their version/help query.
            # Record actual nonempty output, never infer a version from an image tag.
            self.raw(f'version=$( (set +o pipefail; {command}) || true )')
            self.raw(f'if [[ -n "$version" ]]; then version=$(printf "%s" "$version" | tr "\\t\\r\\n" "   "); printf "%s\\t%s\\n" {q(name)} "$version" >> metadata/versions.tsv; fi')


def prepare(task, config, tasks, environment):
    if task.module.get('pipeline_overrides'):
        config = dict(config, pipeline=dict(config['pipeline'], **task.module['pipeline_overrides']))
    for name in ('products', 'public', 'metadata'):
        (task.work / name).mkdir(exist_ok=True)
    op, p, sample = task.module['adapter'], config['pipeline'], task.item['id']
    task.external_inputs = list(task.item.get('vcfs', []))
    for source in dependencies(task, tasks, 'source'):
        task.external_inputs.extend(path for paths in source.module['sources'].values() for path in paths)
    payload = dict(op=op, sample=sample, pipeline=p)
    path = task.work / '.engine/scientific.json'
    if op.startswith('validate_'):
        payload['reads'] = reads_for(task, tasks)
    elif op == 'gate':
        payload['flagstat'] = str(one(dep(task, tasks, 'flagstat'), '*.flagstat'))
        payload['wgs'] = str(one(dep(task, tasks, 'wgs_metrics'), '*.coverage_metrics'))
    elif op == 'diagnostics':
        payload['decisions'] = [dict(op=t.module['adapter'], path=str(f)) for t in dependencies(task, tasks)
                                for f in files(t, 'decision.json')]
    elif op == 'source':
        payload['sources'] = task.module['sources']
    elif op == 'report':
        payload.update(key=task.module['report_key'], sources=from_tasks(task, tasks),
                       cpus=task.cpus, outdir=config['outdir'], input_dir=p['input_dir'] or config['outdir'],
                       dependencies=[dict(data=t.artifacts['data']['path'], public=t.artifacts['public']['path'],
                                          files=list(t.artifacts['public']['files']))
                                     for t in dependencies(task, tasks, 'report')])
        atomic_json(path, payload)
        return [environment.get('python', 'python3'), str(ROOT / 'engine/scientific/report_task.py'), str(path)]
    else:
        script = Script(task, config, tasks)
        script.environment = environment
        build_script(script)
        script.version()
        target = task.work / '.engine/scientific-command.sh'
        target.write_text('\n'.join(script.lines) + '\n')
        return ['bash', str(target)]
    atomic_json(path, payload)
    return [environment['python'], str(ROOT / 'engine/scientific/control.py'), str(path)]


def build_script(b):
    task, tasks, p, s, n = b.task, b.tasks, b.p, b.s, b.n
    op = task.module['adapter']
    if op == 'fastp':
        reads = reads_for(task, tasks)
        args = ['fastp', '--in1', reads[0], '--out1', f'{s}_R1.fastp.fastq.gz' if len(reads) == 2 else f'{s}.fastp.fastq.gz']
        if len(reads) == 2:
            args += ['--in2', reads[1], '--out2', f'{s}_R2.fastp.fastq.gz', '--detect_adapter_for_pe']
        b.cmd(*args, '--thread', n, '--json', f'{s}.fastp.json', '--html', f'{s}.fastp.html', *task.module['tool_args'])
        b.required(f'{s}.fastp.json')
        b.collect('*.fastq.gz', 'products')
        b.collect(q(s + '.fastp.json'), f'public/fastp/{s}')
    elif op == 'repair':
        reads = reads_for(task, tasks)
        if len(reads) == 1:
            atomic_json(task.work / 'products/reads.json', reads)
        else:
            b.cmd('repair.sh', f'-Xmx{task.memory // 1024**2}m', 'in=' + reads[0], 'in2=' + reads[1],
                  f'out={s}_1_repaired.fastq.gz', f'out2={s}_2_repaired.fastq.gz', f'outs={s}_singleton.fastq.gz', f'threads={n}')
            b.required(f'{s}_1_repaired.fastq.gz', f'{s}_2_repaired.fastq.gz')
            b.collect('*_repaired.fastq.gz', 'products')
    elif op == 'fastqc':
        reads = reads_for(task, tasks)
        staged = [b.link(read, f'{s}_{i + 1}.gz' if len(reads) > 1 else f'{s}.gz') for i, read in enumerate(reads)]
        b.cmd('fastqc', '--threads', n, '--memory', max(100, min(10000, task.memory // 1024**2 // n)), *staged)
        b.collect('*.html', f'public/fastqc/{s}')
        b.collect('*.zip', f'public/fastqc/{s}')
    elif op == 'reference_index':
        ref = b.reference()
        b.cmd('mkdir', 'bwa')
        b.cmd('bwa', 'index', '-p', 'bwa/' + Path(ref).stem, ref)
        for suffix in ('amb', 'ann', 'bwt', 'pac', 'sa'):
            b.required('bwa/' + Path(ref).stem + '.' + suffix)
        b.collect('bwa', 'products')
    elif op == 'reference_fai':
        ref = b.reference()
        b.cmd('samtools', 'faidx', ref)
        b.collect('*.fai', 'products')
        b.collect('*.gzi', 'products', False)
    elif op == 'mapping':
        index = dep(task, tasks, 'reference_index')
        prefix = str(Path(index.artifacts['data']['path']) / 'bwa' / Path(p['reference']).stem)
        rg = f'@RG\\tID:{s}\\tSM:{s}\\tLB:{s}\\tPL:ILLUMINA'
        b.raw(' '.join(map(q, ['bwa', 'mem', *task.module['tool_args'], '-R', rg, '-t', n, prefix, *reads_for(task, tasks)])) +
              ' | ' + b.samtools_sorter() + ' ' + ' '.join(map(q, ['sort', '--threads', n, '-o', f'{s}.bam', '-'])))
        b.collect(q(s + '.bam'), 'products')
    elif op == 'dedup':
        bam, ref = b.bam(), b.reference()
        b.cmd('picard', f'-Xmx{int(task.memory / 1024**2 * .8)}M', 'MarkDuplicates', '--ASSUME_SORTED', 'true',
              '--VALIDATION_STRINGENCY', 'SILENT', '--CREATE_INDEX', 'true', '--INPUT', bam,
              '--OUTPUT', f'{s}.dedup.bam', '--REFERENCE_SEQUENCE', ref, '--METRICS_FILE', f'{s}.dedup.metrics.txt')
        dest = f'public/bam/{s}' if 'bam' in p['publish_intermediates'] else 'products'
        b.collect(q(s + '.dedup.bam'), dest)
        b.collect('*.dedup*.bai', dest)
        b.collect(q(s + '.dedup.metrics.txt'), 'products')
    elif op in ('wgs_metrics', 'alignment_metrics', 'samtools_stats', 'flagstat', 'tbmix'):
        bam, ref = b.bam(), b.reference()
        if op in ('wgs_metrics', 'alignment_metrics'):
            program = 'CollectWgsMetrics' if op == 'wgs_metrics' else 'CollectAlignmentSummaryMetrics'
            name = s + ('.CollectWgsMetrics.coverage_metrics' if op == 'wgs_metrics' else '.txt')
            extra = ['--COVERAGE_CAP', '100000', '--COUNT_UNPAIRED', 'true'] if op == 'wgs_metrics' else []
            b.cmd('picard', f'-Xmx{int(task.memory / 1024**2 * .8)}M', program, *extra, '--INPUT', bam,
                  '--OUTPUT', name, '--REFERENCE_SEQUENCE', ref)
            dest = f'public/stats/picard/{"wgs" if op == "wgs_metrics" else "alignment"}/{s}'
        elif op == 'tbmix':
            name, dest = s + '.mix.tsv', 'public/tb-mix'
            b.cmd('tb_mix.py', '-i', bam, '-r', ref, '-l', p['levels'], '--mq', 30, '--bq', 20,
                  '-f', 0.04, '-p', s, '-o', name, '--mix-low', 0.05, '--mix-high', 0.95)
        else:
            command = 'stats' if op == 'samtools_stats' else 'flagstat'
            name, dest = s + '.' + command, f'public/stats/samtools/{command}/{s}'
            extra = ['--reference', ref] if command == 'stats' else []
            b.cmd('samtools', command, '--threads', n, *extra, bam, stdout=name)
        b.required(name)
        b.collect(q(name), dest)
    elif op in ('freebayes', 'vcf_index', 'norm', 'view', 'variant_stats', 'count', 'prepare_vcf', 'rename_chromosome', 'snpeff'):
        variant_script(b)
    elif op in ('tblg', 'spotyping', 'mosdepth', 'rd', 'profiler_bam', 'profiler', 'ismapper'):
        genotype_script(b)
    elif op in ('kraken', 'bracken', 'unclassified', 'combine_bracken'):
        kraken_script(b)
    elif op.startswith('matrix_'):
        matrix_script(b)
    elif op in ('shards', 'snp_finalize', 'multiqc'):
        cohort_script(b)
    elif op.startswith('sra_'):
        from .sra import script
        script(b)
    else:
        raise ValueError(f'Missing command adapter: {op}')


def runtime_versions(tasks):
    versions = set()
    for task in tasks.values():
        if task.state not in GOOD or 'meta' not in task.artifacts:
            continue
        path = Path(task.artifacts['meta']['path']) / 'versions.tsv'
        if path.is_file():
            for line in path.read_text().splitlines():
                if '\t' in line:
                    name, value = line.split('\t', 1)
                    if name and value:
                        versions.add((name, value.replace('\t', ' ').strip()))
    return versions


def variant_script(b):
    task, tasks, p, s, n = b.task, b.tasks, b.p, b.s, b.n
    op = task.module['adapter']
    if op == 'freebayes':
        bam, ref = b.bam(), b.reference()
        b.cmd('freebayes', '-f', ref, *task.module['tool_args'],
              bam, stdout=f'{s}.freebayes.vcf')
        b.cmd('bgzip', f'{s}.freebayes.vcf')
        b.collect(q(s + '.freebayes.vcf.gz'), 'products')
    elif op == 'vcf_index':
        source = one(dep(task, tasks, 'freebayes'), '*.vcf.gz')
        # An index is created beside a private copy, never beside a shared dependency.
        b.cmd('cp', source, source.name)
        b.cmd('bcftools', 'index', '-t', '--threads', n, source.name)
        b.collect('*.vcf.gz*', 'products')
    elif op == 'norm':
        source, ref = b.vcf('vcf_index'), b.reference()
        name = f'{s}.norm.vcf.gz'
        b.cmd('bcftools', 'norm', '--fasta-ref', ref, '--output', name, '-Oz', '--write-index=tbi', '--threads', n, source)
        b.required(name, name + '.tbi')
        b.collect(q(name) + '*', 'products')
    elif op == 'view':
        source, name = b.vcf('norm'), f'{s}.vcf.gz'
        b.cmd('bcftools', 'view', '--output', name, '-Oz', *task.module['tool_args'], '--write-index=tbi', '--threads', n, source)
        b.required(name, name + '.tbi')
        b.collect(q(name) + '*', f'public/vcf/{s}')
    elif op == 'variant_stats':
        source = b.vcf('view')
        b.cmd('bcftools', 'stats', source, stdout=s + '.bcftools_stats.txt')
        b.collect(q(s + '.bcftools_stats.txt'), 'public/stats/bcftools')
    elif op == 'count':
        source = one(dep(task, tasks, 'view'), '*.vcf.gz')
        atomic_json(task.work / 'products/vcf.json', str(source))
        # Preserve the legacy grep exit status, including its zero-variant exit 1.
        b.raw(f'gzip -cd {q(source)} | grep -cv \'^#\' > {q("products/" + s + ".var_count.txt")}')
    elif op == 'prepare_vcf':
        source = task.item['vcf']
        name = s + ('.snp_matrix.vcf.gz' if task.module['matrix'] else '.vcf_annotation_input.vcf.gz')
        b.raw(f'sample_count=$(bcftools query -l {q(source)} | wc -l)')
        b.raw('[[ "$sample_count" -eq 1 ]] || { echo "Input VCF must have exactly one sample" >&2; exit 1; }')
        b.cmd('printf', '%s\n', s, stdout='sample_name.txt')
        b.cmd('bcftools', 'view', '-Oz', '-o', 'normalized.vcf.gz', source)
        b.cmd('bcftools', 'reheader', '-s', 'sample_name.txt', '-o', name, 'normalized.vcf.gz')
        b.cmd('bcftools', 'index', '-t', name)
        if task.module['matrix']:
            b.raw(f'bcftools view -H {q(name)} | wc -l | tr -d \'[:space:]\' > {q("products/" + s + ".var_count.txt")}')
        b.required(name, name + '.tbi')
        b.collect(q(name) + '*', 'products')
    elif op == 'rename_chromosome':
        source = b.vcf('view', 'prepare_vcf', 'matrix_merge')
        name = f'{s}.renamed_chromosome.vcf.gz'
        b.cmd('bcftools', 'annotate', '-Oz', '--write-index=tbi', '--rename-chrs', p['chr_name'],
              '--output', name, '--threads', n, source)
        b.required(name, name + '.tbi')
        b.collect(q(name) + '*', 'products')
    elif op == 'snpeff':
        source = b.vcf('view', 'prepare_vcf', 'rename_chromosome', 'matrix_merge')
        b.link(p['snpeff_data_dir'], 'data')
        prefix = 'cohort' if task.module.get('matrix') else s + '.annotated'
        extra = [] if p['snpeff_db'] == 'Mycobacterium_tuberculosis_h37rv' else ['-c', str(task.work / 'data/snpEff.config')]
        b.cmd('snpEff', f'-Xmx{int(task.memory / 1024**2 * .8)}M', '-XX:-UsePerfData', p['snpeff_db'],
              '-noLog', '-nodownload', '-no-downstream', '-no-upstream', '-no-utr', *extra,
              '-csvStats', prefix + '.csv', '-dataDir', str(task.work / 'data'), source, stdout=prefix + '.ann.vcf')
        destination = 'public/Reports/snp_matrix' if task.module.get('matrix') else f'public/annotate_vcf/{s}'
        for pattern in (q(prefix + '.ann.vcf'), '*.csv', '*.html', '*.genes.txt'):
            b.collect(pattern, destination)


def genotype_script(b):
    task, tasks, p, s, n = b.task, b.tasks, b.p, b.s, b.n
    op = task.module['adapter']
    if op == 'tblg':
        source = b.vcf('view')
        b.cmd('tblg', source, '-o', s + '.lg.tsv')
        b.collect(q(s + '.lg.tsv'), 'public/lineage')
    elif op == 'spotyping':
        if b.environment.get('blast_environment'):
            # Only expose the two BLAST commands; a Python in the BLAST prefix
            # must never take precedence over the script's Python 2.7.
            from ..spotyping_runtime import BLAST_TOOLS
            b.cmd('mkdir', '-p', '.engine/spotyping-tools')
            for tool in BLAST_TOOLS:
                b.link(b.environment['executables'][tool]['path'], '.engine/spotyping-tools/' + tool)
            b.raw('export PATH="$PWD/.engine/spotyping-tools:$PATH"')
        b.cmd('SpoTyping.py', *reads_for(task, tasks), '--noQuery', '-o', s)
        b.raw(f"awk -F '\\t' -v OFS='\\t' -v S={q(s)} 'NR==1 {{print S, $2, $3}}' {q(s)} > {q(s + '.tsv')}")
        b.required(s, s + '.tsv', s + '.log')
        b.collect(q(s) + ' ' + q(s) + '.*', f'public/spotyping/{s}')
    elif op == 'mosdepth':
        bam, ref = b.bam(), b.reference()
        b.cmd('mosdepth', '--threads', n, '--fasta', ref, s, bam)
        b.required(s + '.mosdepth.global.dist.txt', s + '.mosdepth.summary.txt')
        # All declared optional mosdepth files, never the staged input BAM.
        patterns = [q(s + suffix) for suffix in ('.mosdepth.global.dist.txt', '.mosdepth.summary.txt',
                                               '.mosdepth.region.dist.txt', '.per-base.d4')]
        patterns += [q(s + '.' + kind) + '.bed.gz*' for kind in ('per-base', 'regions', 'quantized', 'thresholds')]
        b.collect(' '.join(patterns), f'public/stats/mosdepth/{s}')
    elif op == 'rd':
        source = one(dep(task, tasks, 'mosdepth'), '*.per-base.bed.gz')
        name = s + '.rd.tsv'
        b.cmd('rd_scan.py', '-i', source, '-k', p['rd_db'], '-o', name, '-j', 1, '--fresh', '--no-progress', '--log-level', 'INFO')
        b.required(name, name + '.errors.tsv')
        b.raw(f'if (( $(wc -l < {q(name + ".errors.tsv")}) > 1 )); then cat {q(name + ".errors.tsv")} >&2; exit 1; fi')
        b.collect(q(name) + ' ' + q(name + '.errors.tsv'), f'public/rd/{s}')
    elif op in ('profiler_bam', 'profiler'):
        name = s + '.dedup.chromosome.bam'
        if dependencies(task, tasks, 'profiler_bam'):
            source = dep(task, tasks, 'profiler_bam')
            b.link(one(source, '*.bam'), name)
            b.link(one(source, '*.bam.bai'), name + '.bai')
        else:
            bam = b.bam()
            b.raw(f"samtools view -H {q(bam)} | sed 's/SN:NC_000962\\.3/SN:Chromosome/' | samtools reheader - {q(bam)} > {q(name)}")
            b.cmd('samtools', 'index', name)
        if op == 'profiler_bam':
            b.required(name, name + '.bai')
            b.collect(q(name) + ' ' + q(name + '.bai'), 'products')
            return
        database = b.environment['tbdb']
        db_args = []
        if database.get('flat'):
            db_args = ['--db_dir', database['path'], '--external_db', str(Path(database['path']) / 'tbdb')]
        elif database.get('path'):
            db_args = ['--external_db', database['path']]
        b.cmd('bash', ROOT / 'engine/scientific/profile_with_targets.sh', s,
              '--threads', n, '--bam', name, '--txt', '--call_whole_genome', *db_args)
        b.required('results/' + s + '.results.json')
        b.cmd('python', ROOT / 'engine/scientific/verify_tbdb.py', 'results/' + s + '.results.json', database['commit'])
        b.collect('vcf', f'public/tb-profiler/drug-resist/{s}')
        b.collect(q('results/' + s + '.results.json'), f'public/tb-profiler/drug-resist/{s}/results')
    elif op == 'ismapper':
        reads = reads_for(task, tasks)
        renamed = [b.link(read, f'{s}_R{i + 1}.fastq.gz') for i, read in enumerate(reads)]
        b.cmd('ismap', '--bam', '--t', n, '--output_dir', 'results', '--queries', p['is6110'], '--reference', p['gbk'], '--reads', *renamed)
        b.cmd('python', ROOT / 'engine/scientific/collect_files.py', 'results', f'public/is6110/{s}',
              *([] if 'bam' in p['publish_intermediates'] else ['--exclude-bam']))


def kraken_script(b):
    task, tasks, p, s, n = b.task, b.tasks, b.p, b.s, b.n
    op, number = task.module['adapter'], task.module['db']
    database = p['kraken2_db' if number == 1 else 'kraken2_db_2']
    label = p['kraken2_db_label' if number == 1 else 'kraken2_db_label_2']
    dest = f'public/kraken2/bracken/{label}/{s}'
    if op == 'kraken':
        reads = reads_for(task, tasks)
        b.cmd('kraken2', '--db', database, '--threads', n, '--report', s + '.kraken2.report.txt',
              '--gzip-compressed', '--output', '/dev/null', *(['--paired'] if len(reads) == 2 else []),
              *task.module['tool_args'], *reads)
        b.collect(q(s + '.kraken2.report.txt'), f'public/kraken2/kraken2/{label}/{s}')
    elif op == 'bracken':
        source = one(dep(task, tasks, 'kraken'), '*.kraken2.report.txt')
        b.cmd('bracken', *task.module['tool_args'], '-d', database, '-i', source,
              '-o', s + '.tsv', '-w', s + '.kraken2.report_bracken.txt')
        b.required(s + '.tsv', s + '.kraken2.report_bracken.txt')
        b.collect(q(s + '.tsv') + ' ' + q(s + '.kraken2.report_bracken.txt'), dest)
    elif op == 'unclassified':
        table = one(dep(task, tasks, 'bracken'), '*.tsv')
        report = one(dep(task, tasks, 'kraken'), '*.kraken2.report.txt')
        b.cmd('bash', ROOT / 'bin/add_unclassified.sh', '-o', s + '.bracken.add_Unclassified.tsv', table, report)
        b.collect(q(s + '.bracken.add_Unclassified.tsv'), dest)
    else:
        inputs = [one(t, '*.add_Unclassified.tsv') for t in dependencies(task, tasks)]
        b.cmd('combine_bracken_outputs.py', '--files', *inputs, '-o', label + '.all_samples.txt')
        b.collect(q(label + '.all_samples.txt'), 'public/kraken2/combined')


def matrix_script(b):
    task, tasks, p, n = b.task, b.tasks, b.p, b.n
    op, dest = task.module['adapter'], 'public/Reports/snp_matrix'
    if op == 'matrix_merge':
        inputs = []
        for sample, path in matrix_vcfs(task, tasks):
            name = sample + '.ann_input.vcf.gz'
            b.link(path, name)
            b.link(path + '.tbi', name + '.tbi')
            inputs.append(name)
        b.cmd('bcftools', 'merge', '-Oz', '--write-index=tbi', '--threads', n, '--output', 'cohort.merge.vcf.gz', *inputs)
        b.required('cohort.merge.vcf.gz', 'cohort.merge.vcf.gz.tbi')
        b.collect('cohort.merge.vcf.gz*', dest)
    elif op == 'matrix_view':
        source = one(dep(task, tasks, 'snpeff'), '*.ann.vcf')
        b.cmd('bcftools', 'view', '--output', 'cohort.ann.vcf.gz', '-Oz', '--write-index=tbi', '--threads', n, source)
        b.required('cohort.ann.vcf.gz', 'cohort.ann.vcf.gz.tbi')
        b.collect('cohort.ann.vcf.gz*', dest)
    elif op == 'matrix_table':
        source = one(dep(task, tasks, 'matrix_view'), '*.vcf.gz')
        b.raw('SNPSIFT_BIN=$(command -v SnpSift || command -v snpSift || true)')
        b.raw('[[ -n "$SNPSIFT_BIN" ]] || { echo "SnpSift executable missing" >&2; exit 127; }')
        columns = ['CHROM', 'POS', 'REF', 'ALT', 'QUAL'] + ['ANN[*].' + name for name in
            ('EFFECT', 'IMPACT', 'GENE', 'GENEID', 'FEATUREID', 'BIOTYPE', 'RANK', 'HGVS_C', 'HGVS_P', 'CDS_POS', 'CDS_LEN', 'AA_POS', 'AA_LEN')]
        b.raw('"$SNPSIFT_BIN" extractFields -e . -s , ' + ' '.join(map(q, [source, *columns])) + ' > ann_core.withhdr.tsv')
        b.cmd('awk', '-F\t', '-v', 'OFS=\t', '-f', ROOT / 'engine/scientific/matrix_positions.awk',
              'ann_core.withhdr.tsv', stdout='ann_core.fixed.withhdr.tsv')
        b.raw('LEFT_HDR=$(head -n1 ann_core.fixed.withhdr.tsv)')
        b.raw(f'SAMPLES_TSV=$(bcftools query -l {q(source)} | paste -sd $\'\\t\' -)')
        b.raw('printf "%s\\t%s\\n" "$LEFT_HDR" "$SAMPLES_TSV" > ANNOTATION_TABLE.tsv')
        b.raw('tail -n +2 ann_core.fixed.withhdr.tsv > ann_core.tsv')
        b.raw(f'SAMPLES_CSV=$(bcftools query -l {q(source)} | paste -sd, -)')
        b.raw(f'bcftools query -s "$SAMPLES_CSV" -f \'[\\t%TGT]\\n\' {q(source)} | sed \'s/^\\t//\' > genotypes_only.tsv')
        b.raw('paste ann_core.tsv genotypes_only.tsv >> ANNOTATION_TABLE.tsv')
        b.collect('ANNOTATION_TABLE.tsv', dest)
        b.raw('version=$( (set +o pipefail; "$SNPSIFT_BIN" 2>&1 | sed -n "s/^SnpSift version \\([^ ]*\\).*/\\1/p" | head -1) || true )')
        b.raw('[[ -z "$version" ]] || printf "SnpSift\\t%s\\n" "$version" > metadata/versions.tsv')
    else:
        source = one(dep(task, tasks, 'matrix_table'), 'ANNOTATION_TABLE.tsv')
        b.cmd('awk', '-v', 'OFS=\t', 'BEGIN{FS="\t"} {for(i=1;i<=NF;i++) if($i==".") $i=""; print}', source,
              stdout='FINAL_ANNOTATION_TABLE_1.tsv')
        b.cmd('python', ROOT / 'bin/add_name_strand.py', '-i', 'FINAL_ANNOTATION_TABLE_1.tsv', '-t', p['h37rv_feature_table'], '-o', 'FINAL_ANNOTATION_TABLE_2.tsv')
        b.cmd('python', ROOT / 'bin/dedup_ann_columns.py', '-i', 'FINAL_ANNOTATION_TABLE_2.tsv', '-o', 'FINAL_ANNOTATION_TABLE.tsv')
        b.collect('FINAL_ANNOTATION_TABLE.tsv', dest)


def cohort_script(b):
    task, tasks, p, n = b.task, b.tasks, b.p, b.n
    op = task.module['adapter']
    if op == 'shards':
        vcfs = task.item.get('vcfs') or [str(one(t, '*.ann.vcf')) for t in dependencies(task, tasks, 'snpeff')]
        vcfs = sorted(vcfs, key=lambda x: Path(x).name)
        tag = task.item.get('tag') or p['batch_tag'] or f'batch_{Path(vcfs[0]).name.split(".")[0]}_{len(vcfs)}'
        (task.work / '.engine/vcfs.list').write_text(''.join(v + '\n' for v in vcfs))
        b.cmd('python', ROOT / 'bin/vcf_to_snp_shards.py', '--file-list', task.work / '.engine/vcfs.list', '--tag', tag, '-o', '.', '-j', n)
        b.cmd('python', ROOT / 'engine/scientific/verify_shards.py', task.work / '.engine/vcfs.list', f'samples.{tag}.txt')
        for prefix, suffix in (('sites', 'tsv.gz'), ('alleles', 'tsv.gz'), ('vcfrows', 'tsv.gz'), ('samples', 'txt'), ('counts', 'tsv')):
            b.collect(q(f'{prefix}.{tag}.{suffix}'), 'public/snp_db/shards')
    elif op == 'snp_finalize':
        paths = []
        for producer in dependencies(task, tasks):
            paths.extend(producer.module['sources']['snp'] if producer.module['adapter'] == 'source'
                         else [str(p) for p in files(producer, 'snp_db/shards/*')])
        b.cmd('mkdir', 'shards')
        names = set()
        for path in paths:
            name = Path(path).name
            if name in names:
                raise ValueError(f'Duplicate SNP shard {name}')
            names.add(name)
            b.link(path, 'shards/' + name)
        def tags(prefix, suffix):
            return {v[len(prefix):-len(suffix)] for v in names if v.startswith(prefix) and v.endswith(suffix)}
        expected = tags('sites.', '.tsv.gz')
        if not expected or any(tags(prefix, suffix) != expected for prefix, suffix in
                               (('alleles.', '.tsv.gz'), ('vcfrows.', '.tsv.gz'), ('samples.', '.txt'), ('counts.', '.tsv'))):
            raise ValueError('Incomplete SNP shard set')
        dest = 'public/Reports/tb-platform/snp'
        b.cmd('mkdir', '-p', dest)
        b.raw('export TBLITE_SORT_TMPDIR="$PWD/tmp"')
        b.cmd('bash', ROOT / 'bin/merge_snp_shards.sh', '--shard-dir', 'shards', '--out-dir', dest,
              '--threads', n, '--sort-mem', p['snp_sort_mem'])
        b.cmd('python', ROOT / 'bin/write_import_snp_sql.py', '--data-dir', Path(b.config['outdir']) / 'Reports/tb-platform/snp', '-o', dest + '/import_snp.sql')
        b.required(*(dest + '/' + name for name in ('snp_sites.tsv.gz', 'sample_snp_alleles.tsv.gz',
                   'vcf_table.tsv.gz', 'samples.txt', 'snp_db_manifest.tsv', 'import_snp.sql')))
    else:
        sources = from_tasks(task, tasks)
        paths = sorted(set(path for name in ('wgs', 'alignment', 'fastp', 'fastqc', 'samples', 'samtools', 'flagstat', 'kraken_reports')
                           for path in sources[name]))
        b.cmd('mkdir', 'multiqc_inputs')
        fastqc_paths = set(sources['fastqc'])
        for i, path in enumerate(paths):
            directory = f'multiqc_inputs/{i}'
            b.cmd('mkdir', directory)
            filename = (fastqc_report_name(Path(path)) if task.module.get('qc_overview') and path in fastqc_paths
                        else Path(path).name)
            b.link(path, directory + '/' + filename)
        args = ['--config', p['multiqc_config']] if p['multiqc_config'] else []
        if task.module.get('qc_overview'):
            overview_inputs = task.work / '.engine/multiqc-overview.json'
            atomic_json(overview_inputs, {name: sources[name] for name in ('wgs', 'flagstat')})
            overlay = '.engine/multiqc-header.yaml'
            b.cmd('python3', ROOT / 'bin/multiqc_overview.py', overview_inputs, overlay)
            args.extend(['--config', overlay])
        b.cmd('multiqc', '--force', '--title', 'TB-Lite QC', *args, '.')
        b.collect('*.html', 'public/multiqc')
        b.collect('*_data', 'public/multiqc')
        b.collect('*_plots', 'public/multiqc', False)
