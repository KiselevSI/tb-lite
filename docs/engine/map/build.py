"""Generate the standalone pipeline audit page without executing scientific tasks."""
import ast
import csv
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / 'bin')]

from engine.docker_images import package_versions
from engine.config import load_config, read_yaml
from engine.scientific.catalog import ENVIRONMENTS, PROGRAMS
from engine.scientific.graph import build
from engine.scientific.inputs import ASSETS
from engine.tool_settings import ADAPTER_PROGRAM, OPTIONS
from report_resume import ARTIFACTS


SCENARIOS = [
    ('sra', 'WGS · SRA', 'wgs'),
    ('fastq', 'WGS · FASTQ', 'wgs'),
    ('extended', 'WGS · все ветви', 'wgs'),
    ('annotation', 'Аннотация VCF', 'annotation'),
    ('annotation_alt', 'Аннотация VCF · переименование', 'annotation'),
    ('matrix', 'Матрица из VCF', 'matrix'),
    ('matrix_alt', 'Матрица VCF · переименование', 'matrix'),
    ('reports', 'Отчёты из результатов', 'reports'),
    ('snp', 'SNP DB · из шардов', 'snp-db'),
    ('rebuild', 'SNP DB · из аннотаций', 'snp-db'),
]
REPORT_LABELS = dict(samples='Список прошедших образцов', fastp='Список для Excel',
    general='Общая таблица метрик', profiler='Таблицы TB-Profiler', is6110='Таблицы IS6110',
    spoligo='Сводка сполиготипов', rd='Сводка RD', tblg='Сводка линий', tbmix='Сводка TB-Mix',
    filter='Фильтрация TB-Mix', kraken='Сводка Kraken', final='Итоговый Excel')
REPORT_INPUTS = dict(samples='bcftools stats', fastp='fastp JSON', general='WGS metrics, flagstat и список прошедших образцов',
    profiler='JSON TB-Profiler', is6110='Таблицы ISMapper', spoligo='Таблицы и логи SpoTyping',
    rd='Таблицы RD', tblg='Таблицы линий', tbmix='TB-Mix и список прошедших образцов',
    filter='Таблицы TB-Mix и линий', kraken='Объединённые таблицы Kraken', final='Подготовленные списки и таблицы отчётов')


def plans(profile, variant, workflow):
    # Only the graph builder reads these filenames. No tool or solver is run.
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp)
        for file in ('read.fastq.gz', 'input.vcf', 'resource'):
            (root / file).touch()
        sheet = root / 'inputs.csv'
        if variant in ('sra', 'extended'):
            sheet.write_text('SRR1\nSRR2\n')
        elif workflow == 'wgs':
            sheet.write_text(f'sample,fastq_1,fastq_2\nA,{root}/read.fastq.gz,{root}/read.fastq.gz\n')
        else:
            sheet.write_text(f'sample,vcf\nA,{root}/input.vcf\nB,{root}/input.vcf\n')
        paths = {k: str(root / k) for k in ASSETS if k not in ('kraken2_db', 'kraken2_db_2', 'profiler_db')}
        for path in paths.values():
            Path(path).touch()
        pipeline = dict(paths, input_mode='sra' if variant in ('sra', 'extended') else 'fastq')
        if variant == 'extended':
            pipeline.update(batch_size=1, snp_matrix=True, kraken2_db=str(root), kraken2_db_label='DB1',
                            kraken2_db_2=str(root/'resource'), kraken2_db_label_2='DB2',
                            snpeff_db='Mycobacterium_tuberculosis_h37rv')
        if variant.endswith('_alt'):
            pipeline['snpeff_db'] = 'Mycobacterium_tuberculosis_h37rv'
        if workflow in ('reports', 'snp-db'):
            pipeline['input_dir'] = str(root)
            for path in (['annotate_vcf/A/A.annotated.ann.vcf'] if variant == 'rebuild' else
                         ['snp_db/shards/sites.example.tsv.gz', 'kraken2/combined/example.all_samples.txt']):
                file = root/path
                file.parent.mkdir(parents=True, exist_ok=True)
                file.touch()
        config = load_config(overrides=dict(profile=profile, workflow=workflow, input=str(sheet), pipeline=pipeline))
        tasks = build(config)
        nodes = {}
        for task in tasks.values():
            m = task.module
            node = nodes.setdefault(m['name'], dict(op=m['adapter'], env=m['environment'], group=m['group'],
                cpu=task.cpus, ram=m['resources']['memory']//2**30, needs=[], wait=[], scope=[], assets=[],
                when=m['condition'][1] if m.get('condition') else None, paired=m.get('paired_only', False)))
            for key, items in [('needs', task.needs), ('wait', m.get('wait_for', []))]:
                node[key] = sorted(set(node[key]) | {tasks[k].module['name'] for k in items})
            node['scope'] = sorted(set(node['scope']) | {m['scope']})
            node['assets'] = sorted(set(node['assets']) | {k for k in ASSETS if config['pipeline'][k] in m['external']})
        return nodes


def source(adapter):
    if adapter.startswith('sra_'):
        return 'engine/scientific/sra.py'
    if adapter.startswith('validate_') or adapter in ('diagnostics', 'source', 'gate'):
        return 'engine/scientific/control.py'
    return 'engine/scientific/commands.py'


def implementation(adapter, path):
    """Show the matching adapter branch, including implicit final else branches."""
    text = (ROOT/path).read_text()
    lines = text.splitlines()
    funcs = {n.name:n for n in ast.parse(text).body if isinstance(n, ast.FunctionDef)}
    if path.endswith('control.py'):
        func = funcs.get('validate' if adapter.startswith('validate_') else adapter, funcs['run'])
        return func.lineno, ast.get_source_segment(text, func)
    if path.endswith('/sra.py'):
        func = funcs['script']
    else:
        func = funcs['build_script']
        for fn, members in {
            'variant_script':'freebayes vcf_index norm view variant_stats count prepare_vcf rename_chromosome snpeff',
            'genotype_script':'tblg spotyping mosdepth rd profiler_bam profiler ismapper',
            'kraken_script':'kraken bracken unclassified combine_bracken',
            'matrix_script':'matrix_merge matrix_view matrix_table matrix_clean',
            'cohort_script':'shards snp_finalize multiqc',
        }.items():
            if adapter in members.split():
                func = funcs[fn]
    final_else = {'sra_dump':'sra_layout','matrix_clean':'matrix_table',
                  'multiqc':'snp_finalize','combine_bracken':'unclassified'}
    target = final_else.get(adapter, adapter)
    for branch in ast.walk(func):
        if not isinstance(branch,ast.If) or not isinstance(branch.test,ast.Compare):
            continue
        test=branch.test
        if not isinstance(test.left,ast.Name) or test.left.id!='op':
            continue
        vals={n.value for n in ast.walk(test.comparators[0]) if isinstance(n,ast.Constant)}
        if target not in vals or not isinstance(test.ops[0],(ast.Eq,ast.In)):
            continue
        body=branch.orelse if adapter in final_else else branch.body
        start=body[0].lineno
        return start, '\n'.join(lines[start-1:body[-1].end_lineno])
    raise ValueError(f'No implementation mapped for {adapter}')



def main():
    with (HERE/'modules.tsv').open() as f:
        meta = {r.pop('adapter'): r for r in csv.DictReader(f, delimiter='\t')}
    if set(meta) != set(PROGRAMS):
        raise ValueError(f'Update module descriptions: {set(meta) ^ set(PROGRAMS)}')
    for key, m in meta.items():
        m['source'] = source(key)
        m['option'] = ADAPTER_PROGRAM.get(key)
        if key != 'report':
            m['line'],m['snippet'] = implementation(key,m['source'])
    reports = {}
    code = (ROOT/'bin/batch_report_tasks.py').read_text()
    functions = {n.name: n for n in ast.parse(code).body if isinstance(n, ast.FunctionDef)}
    for key, label in REPORT_LABELS.items():
        func = 'filter_mix' if key == 'filter' else key
        reports['report_'+key] = dict(title=label, input=REPORT_INPUTS[key],
            output=' · '.join(('Reports/' + p if '/' in p else p + ' → кэш') for p in ARTIFACTS[key]),
            calls='report_task.py → batch_report_tasks.' + func, source='bin/batch_report_tasks.py',
            line=functions[func].lineno, snippet=ast.get_source_segment(code, functions[func]))
    recipes = {name:read_yaml(defn['environment_file'])['dependencies'] for name,defn in ENVIRONMENTS.items() if 'environment_file' in defn}
    recipes['spotyping_blast'] = read_yaml(ROOT/'environments/conda/spotyping/blast.yaml')['dependencies']
    scenarios = {id: dict(label=label, workflow=workflow, conda=plans('conda', id, workflow),
                           docker=plans('docker', id, workflow), local=plans('local', id, workflow)) for id,label,workflow in SCENARIOS}
    visible = {node['op'] for sc in scenarios.values() for node in sc['conda'].values()}
    if visible != set(PROGRAMS):
        raise ValueError(f'Uncovered adapters: {visible ^ set(PROGRAMS)}')
    version_snapshot = json.loads((HERE/'conda-snapshot.json').read_text())
    for name, old_hash in version_snapshot['recipe_sha256'].items():
        if old_hash != hashlib.sha256((ROOT/'environments/conda'/name/'environment.yaml').read_bytes()).hexdigest():
            raise ValueError(f'Solver snapshot no longer matches {name}: refresh or label as historical')
    for file, old_hash in version_snapshot.get('companion_recipe_sha256', {}).items():
        if old_hash != hashlib.sha256((ROOT/'environments/conda'/file).read_bytes()).hexdigest():
            raise ValueError(f'Solver snapshot no longer matches {file}')
    if version_snapshot['policy'] != read_yaml(ROOT/'examples/tools.yaml'):
        raise ValueError('examples/tools.yaml differs from solver snapshot')
    revision = subprocess.check_output(['git', 'log', '-1', '--format=%h', '--','engine','environments/conda','environments/docker/linux-64','environments/docker/Dockerfile','environments/docker/tblg-requirements.txt','config','bin'], cwd=ROOT, text=True).strip()
    payload = dict(meta=meta,reports=reports,scenarios=scenarios,recipes=recipes,
        images={n:e.get('image') for n,e in ENVIRONMENTS.items()},
        docker_versions={n:package_versions(n) for n in ENVIRONMENTS if n!='host'},
        version_catalog=read_yaml(ROOT / 'config/conda-versions.yaml'),
        snapshot=version_snapshot, policy=read_yaml(ROOT/'examples/tools.yaml'),
        options={k:{opt:[t.__name__,v] for opt,(t,v) in opts.items()} for k,opts in OPTIONS.items()},
        revision=revision)
    text = json.dumps(payload,ensure_ascii=False,separators=(',',':')).replace('<','\\u003c')
    template = (HERE/'page.template.html').read_text()
    (ROOT/'PIPELINE_MAP.html').write_text(template.replace('@@DATA@@',text))


if __name__ == '__main__':
    main()
