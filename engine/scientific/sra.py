"""SRA adapters, including the legacy download retry and supported-layout rules."""
import json

from .commands import dep, one, q


def script(b):
    task, tasks, s, n = b.task, b.tasks, b.s, b.n
    op = task.module['adapter']
    if op == 'sra_settings':
        b.raw('settings=$(vdb-config -o n NCBI_SETTINGS | sed -n \'s/^NCBI_SETTINGS[ =]*"*\\([^" ]*\\)"*.*/\\1/p\')')
        b.raw('if [[ -n "$settings" && -f "$settings" ]]; then\n'
              '  [[ "$settings" == *.mkfg ]] || { echo "Invalid NCBI_SETTINGS suffix" >&2; exit 1; }\n'
              '  prefetch --help > /dev/null\n'
              '  fasterq-dump --help > /dev/null\n'
              '  cp "$settings" products/user-settings.mkfg\n'
              'else\n'
              '  guid=$(cat /proc/sys/kernel/random/uuid)\n'
              '  printf \'/LIBS/GUID = "%s"\\n/libs/cloud/report_instance_identity = "true"\\n\' "$guid" > products/user-settings.mkfg\n'
              'fi')
        return
    settings = one(dep(task, tasks, 'sra_settings'), '*.mkfg')
    b.cmd('cp', settings, 'user-settings.mkfg')
    b.raw('export NCBI_SETTINGS="$PWD/user-settings.mkfg"')
    if op == 'sra_prefetch':
        b.raw('delay=30; ok=0\nfor attempt in {1..8}; do\n'
              f'  if prefetch {q(s)}; then ok=1; break; fi\n'
              '  if (( attempt < 8 )); then sleep "$delay"; delay=$((delay * 2)); ((delay <= 300)) || delay=300; fi\n'
              'done\n((ok)) || exit 1')
        b.raw(f'vdb-validate {q(s)} > vdb-validate_result.txt 2>&1 || {{ cat vdb-validate_result.txt >&2; exit 1; }}')
        b.raw('if grep -q "checksums missing" vdb-validate_result.txt; then\n'
              f'  curl --silent --fail --location --retry 3 --retry-delay 60 {q("https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?filetype=run&acc=" + s)} > expected.json\n'
              f'  md5sum {q(s)}/* | cut -d " " -f 1 > actual.md5\n'
              '  grep -q -F -f actual.md5 expected.json || { echo "SRA checksum mismatch" >&2; exit 1; }\nfi')
        b.collect(q(s), 'products')
        return
    prefetched = dep(task, tasks, 'sra_prefetch')
    sras = list(__import__('pathlib').Path(prefetched.artifacts['data']['path']).rglob('*.sra'))
    if not sras:
        if op != 'sra_layout':
            raise ValueError(f'{s}: no SRA file')
        b.cmd('printf', '%s\n', json.dumps(dict(supported=False, diagnostic=[s, 'sra_file_not_found', 0])), stdout='products/decision.json')
        return
    source = sorted(sras)[0]
    if op == 'sra_layout':
        b.cmd('mkdir', 'preview')
        b.raw('set +e')
        b.raw(f'fasterq-dump --threads 1 --split-files --skip-technical --outdir preview {q(source)} 2>fasterq.stderr')
        b.raw('code=$?; set -e')
        b.raw('if ((code)); then\n'
              '  if [[ "$code" -eq 3 ]] && grep -Eq \'READ[.]len[(][0-9]+[)] != QUALITY[.]len[(][0-9]+[)]\' fasterq.stderr; then\n'
              f'    printf \'%s\\n\' {q(json.dumps(dict(supported=False, diagnostic=[s, "read_quality_length_mismatch", 0])))} > products/decision.json\n'
              '    exit 0\n'
              '  fi\n  cat fasterq.stderr >&2; exit "$code"\nfi')
        b.raw('reads=(preview/*.fastq); count=${#reads[@]}')
        b.raw('if ((count == 1)); then printf \'{"supported":true,"layout":"single"}\\n\' > products/decision.json\n'
              'elif ((count == 2)); then printf \'{"supported":true,"layout":"paired"}\\n\' > products/decision.json\n'
              f'else printf \'{{"supported":false,"diagnostic":["{s}","unsupported_layout",%s]}}\\n\' "$count" > products/decision.json\nfi')
    else:
        layout = json.loads(one(dep(task, tasks, 'sra_layout'), 'decision.json').read_text())['layout']
        b.cmd('fasterq-dump', '--split-files', '--skip-technical', '--threads', n, '--outfile', s + '.fastq', source)
        if layout == 'paired':
            b.raw(f'if [[ -f {q(s + ".fastq")} ]]; then mv {q(s + ".fastq")} singleton.fastq.excluded; fi')
            b.required(s + '_1.fastq', s + '_2.fastq')
        else:
            b.required(s + '.fastq')
        b.raw(f'pigz --no-name --processes {n} *.fastq')
        b.collect('*.fastq.gz', 'products')
