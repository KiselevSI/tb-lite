"""Report maintenance progress without writing a snapshot for each file or chunk."""
import time


class BatchProgress:
    def __init__(self, notify=None):
        self.notify = notify
        self.current = {}
        self.started = 0

    def step(self, number, phase, done, total, item=''):
        changed = (number, phase) != (self.current.get('number'), self.current.get('phase'))
        if changed:
            self.started = time.monotonic()
            self.current = dict(number=number, phase=phase, bytes_read=0)
        self.current.update(done=done, total=total, item=item)
        if self.notify:
            self.notify(self.current, changed)

    def reading(self, path, count):
        if self.current and self.notify:
            self.current['item'] = path.name
            self.current['bytes_read'] += count
            self.current['seconds'] = time.monotonic() - self.started
            self.notify(self.current, False)
