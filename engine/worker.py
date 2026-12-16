#!/usr/bin/env python3
"""Own descendants and inherited output locks even when the scheduler is killed."""
import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path


def remove_container(command):
    result = subprocess.run(command, capture_output=True, timeout=15)
    absent = lambda message: b'No such container' in message or b'No such object' in message
    if result.returncode and not absent(result.stderr) and b'is already in progress' not in result.stderr:
        raise RuntimeError(result.stderr.decode(errors='replace'))
    # Docker --rm and explicit rm -f can race. Confirm disappearance before releasing the guard.
    deadline = time.monotonic() + 10
    while True:
        check = subprocess.run([command[0], 'container', 'inspect', command[-1]], capture_output=True, timeout=5)
        if check.returncode and absent(check.stderr):
            return
        if check.returncode or time.monotonic() >= deadline:
            raise RuntimeError(check.stderr.decode(errors='replace') or 'container removal not confirmed')
        time.sleep(0.1)


def main(path):
    config = json.load(open(path))
    interrupted = False

    def stop(signum, frame):
        nonlocal interrupted
        interrupted = True

    signal.signal(signal.SIGTERM, stop)
    signal.signal(signal.SIGINT, stop)
    if os.getppid() != config['parent']:
        return 130
    process = subprocess.Popen(config['argv'], start_new_session=True, pass_fds=tuple(config['locks']))
    meter = None
    code = None
    try:
        if config.get('measure'):
            from task_usage import TaskUsage
            meter = TaskUsage(process, config['measure'])
        while process.poll() is None and not interrupted:
            if meter:
                meter.sample()
            time.sleep(0.03)
        code = process.poll()
    finally:
        # Also stop descendants left behind by a tool whose direct process exited.
        try:
            os.killpg(process.pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
        try:
            process.wait(timeout=2)
        except subprocess.TimeoutExpired:
            pass
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        process.wait()
        if meter:
            try:
                meter.finish()
            except OSError as exc:
                print(f'Task telemetry unavailable: {exc}', file=sys.stderr)
        if config['cleanup']:
            try:
                remove_container(config['cleanup'])
                Path(config['cleanup_guard']).unlink(missing_ok=True)
            except BaseException as exc:
                reason = 'Не удалось удалить управляемый контейнер: ' + str(exc)
                Path(config['failure']).write_text(json.dumps({'fatal': reason}))
                print(reason, file=sys.stderr)
                code = 125
    return 130 if interrupted else (code if code is not None and code >= 0 else 128 + abs(code or 1))


if __name__ == '__main__':
    sys.exit(main(sys.argv[1]))
