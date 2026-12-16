"""Append-only run and task diagnostics; task stdout/stderr stays in its own file."""
import csv
import shutil
from datetime import datetime, timezone

from .storage import safe_path


def stamp():
    return datetime.now(timezone.utc).isoformat(timespec='seconds')


def clean(value):
    return ' '.join(str(value).replace('\x1b', '').split())


class Logger:
    def __init__(self, path, run):
        self.path, self.run = safe_path(path), run
        self.path.mkdir(exist_ok=True)
        for name in ('pipeline.log', 'error.log', 'errors.tsv', 'warnings.log', 'timings.tsv'):
            safe_path(self.path / name).touch(exist_ok=True)
        self.tasks = safe_path(self.path / 'tasks' / run)
        self.tasks.mkdir(parents=True, exist_ok=True)

    def event(self, key, status, message=''):
        with (self.path / 'pipeline.log').open('a') as stream:
            stream.write(f'{stamp()} {self.run} {key} {status} {clean(message)}\n')

    def warning(self, message):
        with (self.path / 'warnings.log').open('a') as stream:
            stream.write(f'{stamp()} {self.run} {clean(message)}\n')

    def error(self, task, strategy, maximum):
        logfile = getattr(task, 'log_path', self.tasks)
        with (self.path / 'error.log').open('a') as stream:
            stream.write(f'\nДата {stamp()}\nЗапуск {self.run}\nИдентификатор {task.item["id"]}\n'
                         f'Этап {task.module["group"]}\nПрограмма {task.module["label"]}\n'
                         'Версия: .tb-lite/versions.json\n'
                         f'Код выхода {task.exit_code}\nПопытка {task.attempt}/{maximum}\n'
                         f'Стратегия {strategy}\nСтатус {task.state}\nПричина {task.reason}\nПолный вывод {logfile}\n')
            if logfile.is_file():
                stream.write('Сообщение программы\n' + '-' * 54 + '\n')
                with logfile.open(errors='replace') as diagnostic:
                    shutil.copyfileobj(diagnostic, stream, length=65536)
                stream.write('\n' + '-' * 54 + '\n')
        self.tsv('errors.tsv', ('time', 'run', 'task', 'attempt', 'exit_code', 'strategy', 'reason', 'log'),
                 (stamp(), self.run, task.key, task.attempt, task.exit_code, strategy, task.reason, logfile))

    def engine_error(self, message):
        with (self.path / 'error.log').open('a') as stream:
            stream.write(f'\n{stamp()} {self.run} ENGINE ERROR {message}\n')
        self.tsv('errors.tsv', ('time', 'run', 'task', 'attempt', 'exit_code', 'strategy', 'reason', 'log'),
                 (stamp(), self.run, 'engine', 0, '', 'terminate', message, 'pipeline.log'))

    def tsv(self, name, fields, row):
        path = self.path / name
        with path.open('a', newline='') as stream:
            writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
            if stream.tell() == 0:
                writer.writerow(fields)
            writer.writerow([("'" + clean(v)) if clean(v).startswith(('=', '+', '-', '@')) else clean(v) for v in row])
