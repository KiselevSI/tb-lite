"""Local WGS entry-point benchmark with fake tools; run explicitly, outside unittest discovery."""
import argparse
from contextlib import closing
import gzip
import json
import os
from pathlib import Path
import shutil
import signal
import sqlite3
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
BASE = '178fcc9a'


def instrument():
    """Observe the real owner/worker dispatch. Do not substitute scheduler or checksum results."""
    import shlex
    from engine import executor, storage
    from engine.scientific.commands import Script
    from engine.state import State

    def emit(**data):
        with open(os.environ['TB_PROBE_LOG'], 'a') as log:
            log.write(json.dumps(data) + '\n')

    script_init = Script.__init__
    def use_fixture_path(self, *args):
        script_init(self, *args)
        self.lines.insert(3, 'export PATH=' + shlex.quote(os.environ['FAKE_TOOLS']) + ':"$PATH"')
    Script.__init__ = use_fixture_path

    raw = os.environ['TB_PROBE_READS'] + '/'
    opened = set()
    def trace(event, args):
        if event == 'open' and isinstance(args[0], str) and args[0].startswith(raw):
            opened.add(args[0])
    sys.addaudithook(trace)
    # Byte counters cover content verification, independent of OS page cache.
    byte_counts = dict(raw=0, results=0, assets=0)
    original_hash = storage.stream_digest
    def measure(stream, path, progress=None):
        name = str(path)
        key = ('raw' if name.startswith(raw) else 'results' if name.startswith(os.environ['TB_PROBE_OUT'] + '/')
               else 'assets' if name.startswith(os.environ['TB_PROBE_ASSETS'] + '/') else None)
        def chunk(p, n):
            if key:
                byte_counts[key] += n
            if progress:
                progress(p, n)
        return original_hash(stream, path, chunk)
    storage.stream_digest = measure
    import engine.fastq_cache as old_fastq
    old_fastq.stream_digest = measure

    start, seen = executor.start, set()
    def dispatch(task, *args):
        start(task, *args)
        for tag in ('first_task', 'first_sample' if task.module['scope'] == 'item' else 'first_shared'):
            if tag not in seen:
                seen.add(tag)
                emit(event=tag, task=task.key, seconds=(time.monotonic_ns()-int(os.environ['TB_PROBE_T0']))/1e9,
                     raw_opened=len(opened), verification_bytes=byte_counts.copy())
    executor.start = dispatch

    save = State.save
    def task_saved(state, task):
        save(state, task)
        if os.environ.get('TB_PROBE_STOP') == 'sample' and task.key.startswith('validate_raw:') and task.state == 'success':
            emit(event='validated', task=task.key)
            os.kill(os.getpid(), signal.SIGTERM)
    State.save = task_saved
    if os.environ.get('TB_PROBE_STOP') in ('legacy', 'legacy_closed'):
        from engine.scientific.batch_cache import BatchCache
        complete = BatchCache.complete
        def before_receipt(cache, *args):
            if os.environ['TB_PROBE_STOP'] == 'legacy' and all(t.state in ('success', 'restored', 'skipped') for t in cache.groups[1]):
                os.kill(os.getpid(), signal.SIGTERM)
            done = complete(cache, *args)
            if os.environ['TB_PROBE_STOP'] == 'legacy_closed' and 1 in done:
                os.kill(os.getpid(), signal.SIGTERM)
            return done
        BatchCache.complete = before_receipt
    import atexit
    atexit.register(lambda: emit(event='exit', raw_opened=len(opened), verification_bytes=byte_counts))


def invoke(fixture, repo, env, args, stop=''):
    probe = fixture.root / 'probe.jsonl'
    probe.unlink(missing_ok=True)
    env = dict(env, TB_PROBE_LOG=str(probe), TB_PROBE_STOP=stop, TB_PROBE_T0=str(time.monotonic_ns()))
    command = [str(repo / 'tb-lite.sh'), *args]
    if stop == 'sample':
        import errno
        import fcntl
        import pty
        import select
        import struct
        import termios
        master, slave = pty.openpty()
        try:
            fcntl.ioctl(slave, termios.TIOCSWINSZ, struct.pack('HHHH', 42, 155, 0, 0))
            with subprocess.Popen(command, cwd=repo, env=dict(env, TERM='xterm-256color'),
                                  stdin=slave, stdout=slave, stderr=slave, start_new_session=True) as proc:
                os.close(slave)
                slave = None
                captured = bytearray()
                deadline = time.monotonic() + 180
                while time.monotonic() < deadline:
                    if not select.select([master], [], [], .25)[0]:
                        continue
                    try:
                        chunk = os.read(master, 65536)
                    except OSError as exc:
                        if exc.errno != errno.EIO:
                            raise
                        break
                    if not chunk:
                        break
                    captured.extend(chunk)
                if time.monotonic() >= deadline:
                    proc.terminate()
                code = proc.wait(timeout=10)
                output = captured.decode(errors='replace')
                assert 'Чтение списка образцов' in output and 'FASTQ · по атрибутам' in output
        finally:
            os.close(master)
            if slave is not None:
                os.close(slave)
    else:
        result = subprocess.run(command, cwd=repo, env=env, capture_output=True, text=True, timeout=180)
        code, output = result.returncode, result.stderr
    if code != (130 if stop else 0):
        raise RuntimeError(f'exit {code}: {output[-3000:]}')
    return [json.loads(line) for line in probe.read_text().splitlines()]


def scenario(count, legacy, *, closed=False):
    from test_scientific import ScientificExecutableGraph
    f = ScientificExecutableGraph()
    f.setUp()
    try:
        reads = f.root / 'reads'
        reads.mkdir()
        compressed = gzip.compress(b'@synthetic\nACGT\n+\nIIII\n', mtime=0)
        with f.csv.open('w') as stream:
            stream.write('sample,fastq_1\n')
            for n in range(count):
                sample = f'S{n:06}'
                path = reads / (sample + '.fq.gz')
                path.write_bytes(compressed)
                stream.write(f'{sample},{path}\n')
        opts = f.options
        opts['display']['enabled'] = not legacy
        opts['pipeline'].update(batch_size=1 if legacy else 1000, skip_kraken=True, skip_multiqc=True,
                                snp_sort_mem='1M', publish_intermediates=['bam'])
        argv, env = f.external_tools(opts)
        hook = f.root / 'instrument'
        hook.mkdir()
        (hook/'sitecustomize.py').write_text("import sys\nif 'engine.cli' in sys.orig_argv:\n"
                                            "    from bench_wgs_start import instrument\n    instrument()\n")
        out = Path(opts['outdir'])
        env.update(PYTHONDONTWRITEBYTECODE='1', TB_LITE_ENGINE_PYTHON=sys.executable,
                   TB_PROBE_READS=str(reads), TB_PROBE_OUT=str(out), TB_PROBE_ASSETS=str(f.assets),
                   PYTHONPATH=os.pathsep.join([str(hook),str(ROOT/'tests'),env.get('PYTHONPATH','')]))
        args = argv[3:]
        if not legacy:
            events = invoke(f, ROOT, env, args, 'sample')
            first = next(ev for ev in events if ev['event'] == 'first_sample')
            assert first['raw_opened'] == 0 and not first['verification_bytes']['raw']
            assert any(ev['event'] == 'validated' for ev in events)
            resumed = invoke(f, ROOT, env, ['--resume','--outdir',str(out)], 'sample')
            first = next(ev for ev in resumed if ev['event'] == 'first_sample')
            assert first['raw_opened'] == 0 and not any(first['verification_bytes'].values()), resumed
            return dict(samples=count, cold=events, resumed=resumed)
        repo = f.root / 'replica'
        repo.mkdir()
        archive = f.root / 'old.tar'
        with archive.open('wb') as stream:
            subprocess.run(['git','archive',BASE,'engine','bin','config','stages','tb-lite.sh','environments','assets/multiqc'],
                           cwd=ROOT,stdout=stream,check=True)
        subprocess.run(['tar','-xf',str(archive),'-C',str(repo)],check=True)
        invoke(f, repo, env, args, 'legacy_closed' if closed else 'legacy')
        with closing(sqlite3.connect(out/'.tb-lite/state.sqlite')) as db:
            prior = {row[0] for row in db.execute("SELECT key FROM attempts WHERE status='success'")}
            assert 'shards:batch_1' in prior and bool(db.execute('SELECT number FROM batch_checkpoints').fetchall()) == closed
        shutil.copytree(ROOT/'engine', repo/'engine', dirs_exist_ok=True,ignore=shutil.ignore_patterns('__pycache__'))
        shutil.copy2(ROOT/'tb-lite.sh', repo/'tb-lite.sh')
        resume = ['--resume','--outdir',str(out)]
        upgraded = invoke(f, repo, env, resume)
        run_id = json.loads((out/'.tb-lite/run.json').read_text())['id']
        with closing(sqlite3.connect(out/'.tb-lite/state.sqlite')) as db:
            launched = {row[0] for row in db.execute('SELECT key FROM attempts WHERE run=?',(run_id,))}
        assert not prior & launched and 'fastp:S000001' in launched, (prior & launched, launched)
        recovery = json.loads((out/'.tb-lite/recovery.json').read_text())
        assert recovery['result_bytes_read'] == 0 and not upgraded[-1]['verification_bytes']['raw']
        warm = invoke(f, repo, env, resume)
        assert not any(e['event']=='first_task' for e in warm)
        assert not any(warm[-1]['verification_bytes'].values()), warm
        assert upgraded[-1]['verification_bytes']['results'] == 0, upgraded

        # Default private files have no historical byte digest. A first strict
        # resume can rebuild those tasks; the next strict resume must be verifiable.
        invoke(f, repo, env, [*resume,'--verify-content'])
        strict = invoke(f, repo, env, [*resume,'--verify-content'])
        assert not any(e['event']=='first_task' for e in strict), strict
        assert strict[-1]['verification_bytes']['raw'] > 0 and strict[-1]['verification_bytes']['results'] > 0
        return dict(previous=BASE, closed=closed, earlier_tasks=len(prior), repeated=len(prior & launched), recovery=recovery,
                    upgrade=upgraded, warm=warm, strict_bytes=strict[-1]['verification_bytes'])
    finally:
        f.doCleanups()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--samples', type=int, default=200000)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument('--legacy-only', action='store_true')
    modes.add_argument('--large-only', action='store_true')
    parser.add_argument('--closed', action='store_true', help='Interrupt legacy after the first receipt')
    args = parser.parse_args()
    if not args.legacy_only:
        print(json.dumps(scenario(args.samples, False),ensure_ascii=False),flush=True)
    if not args.large_only:
        print(json.dumps(scenario(2, True, closed=args.closed), ensure_ascii=False), flush=True)
