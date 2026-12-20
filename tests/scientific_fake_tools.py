#!/usr/bin/env python3
"""Deterministic external-tool fixtures. Never used by production engine code."""
import gzip
import json
import os
import shutil
import sys
from pathlib import Path

name, args = Path(sys.argv[0]).name, sys.argv[1:]


def option(flag, default=None):
    return args[args.index(flag) + 1] if flag in args else default


def put(path, text='synthetic\n'):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if str(path).endswith('.gz'):
        with gzip.open(path, 'wt') as stream:
            stream.write(text)
    else:
        path.write_text(text)


def read(path):
    return gzip.open(path, 'rt').read() if str(path).endswith('.gz') else Path(path).read_text()


def vcf(samples):
    return ('##fileformat=VCFv4.2\n##contig=<ID=NC_000962.3,length=1000>\n'
            '##INFO=<ID=ANN,Number=.,Type=String,Description="Annotation">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + '\t'.join(samples) + '\n'
            'NC_000962.3\t10\t.\tA\tT\t100\tPASS\tDP=30;ANN=T|missense_variant|MODERATE|gene|Rv0001|transcript|Rv0001|protein_coding|1/1|c.1A>T|p.K1N|1/3|1/3|1/1||\tGT\t' + '\t'.join('1' for _ in samples) + '\n')


def sample(path):
    return Path(path).name.split('.')[0]


if any(flag in args for flag in ('--version', '-version', '-v')) or name in ('bbversion.sh',) or (not args and name in ('bwa', 'SnpSift')):
    print({'bwa': 'Version: 0.test', 'snpEff': 'SnpEff 0.test', 'SnpSift': 'SnpSift version 0.test',
           'tblg': 'tblg, version 0.test', 'fastqc': 'FastQC v0.test'}.get(name, name + ' 0.test'))
elif name in ('prefetch', 'fasterq-dump') and '--help' in args:
    print('synthetic help')
elif name == 'vdb-config':
    print('NCBI_SETTINGS = ""')
elif name == 'prefetch':
    sid = args[-1]
    calls = None
    if os.environ.get('FAKE_PREFETCH_LOG'):
        calls = Path(os.environ['FAKE_PREFETCH_LOG'])
        with calls.open('a') as stream:
            stream.write(sid + '\n')
    if sid == 'SRR7' and not (calls and os.environ.get('FAKE_PREFETCH_FAIL_FIRST') == '1'
                             and calls.read_text().splitlines().count(sid) > 1):
        sys.exit(1)
    Path(sid).mkdir(exist_ok=True)
    if sid != 'SRR8':
        put(sid + '/' + sid + '.sra')
elif name == 'vdb-validate':
    print('checksums complete')
elif name == 'fasterq-dump':
    sid = Path(args[-1]).stem
    if sid == 'SRR3':
        print('READ.len(100) != QUALITY.len(90)', file=sys.stderr)
        sys.exit(3)
    if sid == 'SRR6':
        print('synthetic I/O failure', file=sys.stderr)
        sys.exit(4)
    count = {'SRR1': 1, 'SRR2': 2, 'SRR4': 3, 'SRR5': 0}[sid]
    folder = Path(option('--outdir', '.'))
    for i in range(count):
        name = sid + (f'_{i + 1}' if count > 1 else '') + '.fastq'
        put(folder / name, '@synthetic\nACGT\n+\nIIII\n')
elif name == 'pigz':
    for source in [Path(value) for value in args if value.endswith('.fastq')]:
        put(str(source) + '.gz', source.read_text())
        source.unlink()
elif name == 'sleep':
    pass  # The real retry delays are not needed in a deterministic failure fixture.
elif name == 'fastp':
    if os.environ.get('FAKE_FAIL_SAMPLE') == sample(option('--out1')):
        sys.exit(23)
    for inp, out in (('--in1', '--out1'), ('--in2', '--out2')):
        if option(inp):
            shutil.copyfile(option(inp), option(out))
    put(option('--json'), '{}')
    put(option('--html'), '<html>fastp</html>')
elif name == 'repair.sh':
    options = dict(a.split('=', 1) for a in args if '=' in a)
    shutil.copyfile(options['in'], options['out'])
    shutil.copyfile(options['in2'], options['out2'])
    put(options['outs'], '')
elif name == 'fastqc':
    for value in args:
        if value.endswith('.gz'):
            prefix = Path(value).stem
            put(prefix + '_fastqc.html', '<html>fastqc</html>')
            put(prefix + '_fastqc.zip')
elif name == 'bwa':
    if args[0] == 'index':
        for suffix in ('amb', 'ann', 'bwt', 'pac', 'sa'):
            put(option('-p') + '.' + suffix)
    else:
        print('synthetic alignment')
elif name == 'samtools':
    if args[0] == 'faidx':
        put(args[1] + '.fai', 'NC_000962.3\t1000\t12\t1000\t1001\n')
    elif args[0] == 'sort':
        sys.stdin.read()
        put(option('-o'))
    elif args[0] == 'index':
        put(args[-1] + '.bai')
    elif args[0] == 'flagstat':
        pct = '80.0' if sample(args[-1]) == 'D' else '90.0' if sample(args[-1]) == 'C' else '99.0'
        print(f'100 + 0 in total\n90 + 0 mapped ({pct}% : N/A)')
    elif args[0] == 'reheader':
        sys.stdin.read()
        print('synthetic alignment')
    elif args[0] == 'view':
        print('@SQ\tSN:NC_000962.3\tLN:1000')
    elif args[0] == 'version':
        print('samtools 0.test')
    else:
        print('SN\traw total sequences:\t100')
elif name == 'picard':
    output = option('--OUTPUT')
    if 'MarkDuplicates' in args:
        put(output)
        put(str(Path(output).with_suffix('.bai')))
        put(option('--METRICS_FILE'))
    elif 'CollectWgsMetrics' in args:
        put(output, 'GENOME_TERRITORY\tMEAN_COVERAGE\tSD_COVERAGE\tMEDIAN_COVERAGE\n1000\t40\t1\t40\n')
    else:
        put(output, 'CATEGORY\tTOTAL_READS\nPAIR\t100\n')
elif name == 'tb_mix.py':
    if '--help' in args:
        print('usage: tb_mix v0.test synthetic')
    else:
        put(option('-o'), 'Sample\tLvl1\tLvl2\tLvl3\tLvl4\tLvl5\n' + option('-p') + '\t-\t-\t-\t-\t-\n')
elif name == 'freebayes':
    print(vcf([sample(args[-1])]), end='')
elif name == 'bgzip':
    source = Path(args[-1])
    put(str(source) + '.gz', source.read_text())
    source.unlink()
elif name == 'bcftools':
    cmd = args[0]
    if cmd == 'index':
        put(args[-1] + ('.tbi' if '-t' in args else '.csi'))
    elif cmd == 'stats':
        print('SN\t0\tnumber of records:\t1')
    elif cmd == 'query':
        text = read(args[-1])
        samples = next(line for line in text.splitlines() if line.startswith('#CHROM')).split('\t')[9:]
        print('\n'.join(samples) if '-l' in args else '\t' + '\t'.join('T' for _ in samples))
    elif cmd == 'merge':
        inputs = args[args.index('--output') + 2:]
        samples = [next(line for line in read(v).splitlines() if line.startswith('#CHROM')).split('\t')[9] for v in inputs]
        output = option('--output')
        put(output, vcf(samples)); put(output + '.tbi')
    elif cmd == 'view' and '-H' in args:
        print('\n'.join(line for line in read(args[-1]).splitlines() if not line.startswith('#')))
    else:
        output = option('--output') or option('-o')
        text = read(args[-1])
        if cmd == 'reheader':
            sid = Path(option('-s')).read_text().strip()
            lines = text.splitlines()
            for i, line in enumerate(lines):
                if line.startswith('#CHROM'):
                    lines[i] = '\t'.join(line.split('\t')[:9] + [sid])
            text = '\n'.join(lines) + '\n'
        put(output, text)
        if '--write-index=tbi' in args:
            put(output + '.tbi')
elif name == 'snpEff':
    print(read(args[-1]), end='')
    put(option('-csvStats'), 'synthetic,stats\n')
    put('snpEff_summary.html', '<html>synthetic</html>')
    put('snpEff.genes.txt', 'gene\n')
elif name == 'tblg':
    put(option('-o'), 'Sample\tlevel_1\n' + sample(args[0]) + '\t-\n')
elif name == 'SpoTyping.py':
    output = option('-o')
    put(output, 'reads\t0000\t0123\n')
    put(output + '.log', 'Spacer1 0 2\n')
    put(output + '.extra.txt', 'preserve this unconsumed output\n')
elif name == 'mosdepth':
    prefix = args[-2]
    put(prefix + '.mosdepth.global.dist.txt')
    put(prefix + '.mosdepth.summary.txt')
    put(prefix + '.per-base.bed.gz', 'NC_000962.3\t0\t1000\t40\n')
    put(prefix + '.per-base.bed.gz.csi')
elif name == 'tb-profiler':
    bam = Path(option('--bam'))
    assert bam.is_file() and Path(str(bam) + '.bai').is_file(), 'missing prepared BAM/index'
    prefix = option('--prefix')
    database = json.loads((Path(option('--external_db')) / 'variables.json').read_text())
    put('results/' + prefix + '.results.json', json.dumps({'drtype': 'test', 'pipeline': {'db_version': database['version']}}))
    put('vcf/' + prefix + '.vcf.gz', vcf([prefix]))
    assert '--no_clean' in args
    put(Path(option('--temp')) / 'fixture-uuid.targets_for_profile.vcf.gz', vcf([prefix]))
elif name == 'ismap':
    sid = sample(args[args.index('--reads') + 1]).removesuffix('_R1')
    put(f'results/{sid}/{sid}__REF_table.txt', 'header\n')
    put(f'results/{sid}/retained.bam')
    put(f'results/{sid}/nested/retained.log')
elif name == 'kraken2':
    put(option('--report'), '100.0\t100\t100\tR\t1\troot\n0.0\t0\t0\tU\t0\tunclassified\n')
elif name == 'bracken':
    put(option('-o'), 'name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\nMTB\t1773\tS\t100\t0\t100\t1\n')
    put(option('-w'))
elif name == 'combine_bracken_outputs.py':
    paths = args[args.index('--files') + 1:args.index('-o')]
    put(option('-o'), 'name\t' + '\t'.join(Path(p).name + '_frac' for p in paths) + '\nMTB\t' + '\t'.join('1' for _ in paths) + '\n')
elif name == 'multiqc':
    put('multiqc_report.html', '<html>synthetic</html>')
    put('multiqc_data/nested/summary.txt')
    put('multiqc_plots/plot.txt')
elif name == 'SnpSift':
    columns = args[6:]
    print('\t'.join(columns))
    values = {'CHROM': 'NC_000962.3', 'POS': '10', 'REF': 'A', 'ALT': 'T', 'QUAL': '100', 'ANN[*].GENEID': 'Rv0001'}
    print('\t'.join(values.get(c, '1' if c.endswith(('_POS', '_LEN')) else '.') for c in columns))
else:
    raise SystemExit('Unsupported fake executable: ' + name + ' ' + repr(args))
