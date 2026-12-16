#!/usr/bin/env python3
"""Own descendants and inherited output locks even when the scheduler is killed."""
import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path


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
    code = None
    try:
        while process.poll() is None and not interrupted:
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
        if config['cleanup']:
            try:
                result = subprocess.run(config['cleanup'], capture_output=True, timeout=15)
                if result.returncode and b'No such container' not in result.stderr:
                    raise RuntimeError(result.stderr.decode(errors='replace'))
                Path(config['cleanup_guard']).unlink(missing_ok=True)
            except BaseException as exc:
                reason = 'Не удалось удалить управляемый контейнер: ' + str(exc)
                Path(config['failure']).write_text(json.dumps({'fatal': reason}))
                print(reason, file=sys.stderr)
                code = 125
    return 130 if interrupted else (code if code is not None and code >= 0 else 128 + abs(code or 1))


if __name__ == '__main__':
    sys.exit(main(sys.argv[1]))
