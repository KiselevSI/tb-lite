"""Terminal-only regressions: synthetic snapshots, pipes and a real local PTY."""
import fcntl
import io
import os
import pty
import re
import select
import struct
import subprocess
import sys
import termios
import time
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from rich.cells import cell_len
from rich.console import Console
from engine.config import load_config
from engine.progress import Display, TerminalInput, counts, keyboard, render, render_panel


def example():
    groups = []
    for i, state in enumerate(('success', 'running', 'failed', 'restored', 'pending', 'retry', 'skipped', 'blocked')):
        programs = [dict(label=f'program_{i}_{j}', state=state, counts=counts([state] * 1000), elapsed=j + 2)
                    for j in range(7)]
        groups.append(dict(label=f'Этап {i}', state=state, counts=counts([state] * 1000), programs=programs))
    return dict(resources=dict(cpus=2, max_cpus=12, jobs=1, max_jobs=4, memory=1024**3, max_memory=24 * 1024**3),
                actual=dict(cpu_percent=12.3, host_ram=4 * 1024**3, disk_free=30 * 1024**3),
                profile='conda', machine_profile='local', phase='running', elapsed=123,
                benchmark=True, benchmark_path='benchmark/test/benchmark.html', resume=False, recovery=None,
                records=counts(['running'] * 1000), tasks=counts(['success'] * 997 + ['failed'] * 3),
                groups=groups, events=['FRAME-0'])


class ProgressLayoutTests(unittest.TestCase):
    def test_batch_maintenance_in_terminal_and_observer(self):
        data = example()
        data['batches'] = dict(done=1, total=3, active=2)
        data['batch_operation'] = dict(number=1, phase='clean', done=3, total=10,
                                       item='fastp:A', bytes_read=0)
        for observer in (False, True):
            panel = render_panel(data, 90, keyboard=True, observer=observer, height=20).plain
            self.assertIn('Батч 1 · очистка каталогов · 3/10 · fastp:A', panel)
            self.assertNotIn('текущий 2', panel)
        data['batch_operation'].update(phase='verify', bytes_read=2**30, seconds=4)
        self.assertIn('SHA-256 1.00 GiB · 256 MiB/s', render(data, 160))
        data['batch_operation'].update(number=None, phase='final_verify')
        self.assertIn('Проверка итоговых результатов', render(data, 160))

    def test_cells_and_columns_align_at_all_widths(self):
        data = example()
        data['groups'][0]['label'] = 'Очень длинное имя этапа 界界'
        for width in (42, 64, 80, 110, 200):
            with self.subTest(width=width):
                lines = render(data, width, 'detailed').splitlines()
                self.assertTrue(all(cell_len(line) == width for line in lines))
                starts, metric_starts = set(), set()
                for line in lines:
                    bar = re.search('[█░]+', line)
                    if bar:
                        starts.add(cell_len(line[:bar.start()]))
                        metric_starts.add(cell_len(line[:bar.end()]))
                self.assertEqual(len(starts), 1)
                self.assertEqual(len(metric_starts), 1)

    def test_pagination_covers_every_program_and_bounds_resizes(self):
        data = example()
        for width, height in ((42, 16), (80, 24), (120, 35), (200, 60), (20, 8)):
            with self.subTest(width=width, height=height):
                first = render(data, width, 'detailed', True, height=height)
                match = re.search(r'Страница 1/(\d+)', first)
                self.assertIsNotNone(match)
                pages = int(match[1])
                text = ''
                for page in range(pages):
                    frame = render(data, width, 'detailed', True, height=height, page=page)
                    self.assertLessEqual(len(frame.splitlines()), height)
                    self.assertTrue(all(cell_len(line) <= width for line in frame.splitlines()))
                    text += frame
                if width >= 80:
                    for group in data['groups']:
                        for program in group['programs']:
                            self.assertIn(program['label'], text)
                self.assertEqual(render(data, width, 'detailed', True, height=height, page=pages), first)

    def test_tiny_window_and_unknown_totals(self):
        data = example()
        data['groups'][0]['counts']['total'] = None
        text = render(data, 100, 'compact')
        line = next(line for line in text.splitlines() if 'Этап 0' in line)
        self.assertIn('/?', line)
        self.assertNotIn('100%', line)
        for width, height in ((1, 1), (12, 2), (25, 4)):
            text = render(data, width, height=height)
            self.assertLessEqual(len(text.splitlines()), height)
            self.assertTrue(all(cell_len(line) <= width for line in text.splitlines()))

    def test_pending_group_exposes_failed_program(self):
        data = example()
        data['groups'][2]['state'] = 'pending'
        data['groups'][2]['counts'] = counts(['pending'])
        text = render(data, 120, 'auto')
        self.assertIn('✗ Этап 2', text)
        self.assertIn('program_2_0', text)

    def test_colors_no_color_and_pipe_do_not_repeat_frames(self):
        data = example()
        output = io.StringIO()
        console = Console(file=output, force_terminal=True, color_system='standard', no_color=False, width=120)
        console.print(render_panel(data, 120), soft_wrap=True)
        self.assertRegex(output.getvalue(), r'\x1b\[[0-9;]*31m')
        self.assertRegex(output.getvalue(), r'\x1b\[[0-9;]*32m')
        self.assertRegex(output.getvalue(), r'\x1b\[[0-9;]*36m')
        for no_color in (False, True):
            output = io.StringIO()
            config = load_config(overrides={'display': {'colors': not no_color}})
            with patch('engine.progress.Console', return_value=Console(file=output, width=120)), Display(config) as display:
                for i in range(30):
                    data['events'] = [f'event {i}']
                    display.update(data, final=True)  # scheduler also forces its first running snapshot
                data['phase'] = 'success'
                display.update(data, final=True)
                display.update(data, final=True)
            self.assertEqual(output.getvalue().count('╭'), 1)
            self.assertNotIn('\x1b[', output.getvalue())
            data['phase'] = 'running'

    def test_observer_final_state_visible_while_browsing_history(self):
        data, output = example(), io.StringIO()
        data['phase'] = 'success'
        with patch('engine.progress.Console', return_value=Console(file=output, width=120)), Display(load_config(), observer=True) as display:
            display.history = True
            display.update(data)
        self.assertIn('TB-Lite', output.getvalue())
        self.assertIn('success', output.getvalue())


class TerminalInputTests(unittest.TestCase):
    def test_burst_is_drained_without_changing_shared_stdin_flags(self):
        master, slave = pty.openpty()
        self.addCleanup(os.close, master)
        self.addCleanup(os.close, slave)
        original = termios.tcgetattr(slave)
        with os.fdopen(os.dup(slave)) as stdin, patch('sys.stdin', stdin):
            with keyboard(True) as reader:
                os.write(master, b'deb')
                self.assertEqual(reader.read(), ['d', 'e', 'b'])
                self.assertEqual(reader.read(), [])
                self.assertTrue(os.get_blocking(stdin.fileno()))
        self.assertEqual(termios.tcgetattr(slave), original)

    def test_fragmented_arrows_and_wheel_reports(self):
        reader = TerminalInput(-1)
        self.assertEqual(reader.feed(b'\x1b['), [])
        self.assertEqual(reader.feed(b'Ad\x1b[B\x1b[6~'), ['p', 'd', 'n', 'n'])
        self.assertEqual(reader.feed(b'\x1b[<64;10;20M\x1b[<65;10;20M'), ['p', 'n'])
        self.assertEqual(reader.feed(b'\x1b[<0;10;20Me'), ['e'])

    def test_extended_keyboard_ignores_releases_and_ctrl_shortcuts(self):
        reader = TerminalInput(-1)
        self.assertEqual(reader.feed(b'\x1b[100;1:1u\x1b[100;1:3u\x1b[101;1u\x1b[98;5u'), ['d', 'e'])

    def test_paste_and_terminal_responses_are_not_shortcuts(self):
        reader = TerminalInput(-1)
        self.assertEqual(reader.feed(b'\x1b[200~qdeb\x1b[201~s'), ['s'])
        self.assertEqual(reader.feed(b'\x1b]title qdeb\x07e'), ['e'])
        self.assertEqual(reader.feed(b'\x1b]title qdeb\x1b\\b'), ['b'])

    def test_fragmented_utf8_and_uppercase(self):
        reader = TerminalInput(-1)
        value = 'вуи'.encode()
        self.assertEqual(reader.feed(value[:1]), [])
        self.assertEqual(reader.feed(value[1:] + b'DEB'), ['d', 'e', 'b', 'd', 'e', 'b'])


class ProgressPtyTests(unittest.TestCase):
    def exercise(self, ending='normal', no_color=False):
        master, slave = pty.openpty()
        self.addCleanup(os.close, master)
        self.addCleanup(os.close, slave)
        original = termios.tcgetattr(slave)
        fcntl.ioctl(slave, termios.TIOCSWINSZ, struct.pack('HHHH', 24, 80, 0, 0))
        command_r, command_w = os.pipe()
        self.addCleanup(os.close, command_r)
        self.addCleanup(os.close, command_w)
        code = '''
import os
from engine.config import load_config
from engine.progress import Display
from test_progress import example
config = load_config()
data = example()
try:
    with Display(config, observer=ENDING == 'observer') as display:
        for i in range(ROUNDS):
            if i:
                os.read(CONTROL, 1)
            data['events'] = [f'FRAME-{i}']
            keep = display.update(data)
            if i == 3 and ENDING == 'exception':
                raise KeyboardInterrupt
            if not keep:
                break
except KeyboardInterrupt:
    print('INTERRUPTED')
if ENDING in ('normal', 'history', 'burst'):
    data['phase'] = 'success'
    with Display(config) as display:
        display.update(data, final=True)
print('RESTORED')
'''.replace('ENDING', repr(ending)).replace('CONTROL', str(command_r)).replace('ROUNDS', '6' if ending == 'history' else '4')
        env = dict(os.environ, TERM='xterm-256color',
                   PYTHONPATH=os.pathsep.join((str(ROOT), str(ROOT / 'tests'), os.environ.get('PYTHONPATH', ''))))
        env.pop('NO_COLOR', None)
        if no_color:
            env['NO_COLOR'] = '1'
        process = subprocess.Popen([sys.executable, '-c', code], cwd=ROOT, env=env, stdin=slave,
                                   stdout=slave, stderr=slave, pass_fds=(command_r,))
        self.addCleanup(lambda: process.poll() is None and (process.kill(), process.wait()))
        output = bytearray()

        def until(marker):
            deadline = time.monotonic() + 10
            def arrived():
                start = output.find(marker)
                # FRAME is an event row above the view footer. A PTY read can
                # end there, before BENCHMARK and the rest of the same frame.
                return start >= 0 and (not marker.startswith(b'FRAME-') or '╯'.encode() in output[start:])
            while not arrived():
                if time.monotonic() > deadline:
                    self.fail(f'PTY timeout: {output.decode(errors="replace")}')
                if select.select([master], [], [], .1)[0]:
                    output.extend(os.read(master, 65536))

        def send_keys(keys):
            os.write(master, keys)
            # The control pipe and PTY are independent: wait until the entire
            # key sequence reaches the slave before allowing the next frame.
            deadline = time.monotonic() + 10
            while struct.unpack('I', fcntl.ioctl(slave, termios.FIONREAD, struct.pack('I', 0)))[0] < len(keys):
                if time.monotonic() > deadline:
                    self.fail('PTY input delivery timeout')
                time.sleep(.005)
            os.write(command_w, b'1')

        until(b'FRAME-0')
        send_keys(b'deb' if ending == 'burst' else b'd')
        until(b'FRAME-1')
        if ending == 'burst':
            self.assertIn('BENCHMARK'.encode(), output)
            self.assertIn(b'program_0_', output)
        # Resize while a frame taller than the viewport is selected.
        fcntl.ioctl(slave, termios.TIOCSWINSZ, struct.pack('HHHH', 16, 64, 0, 0))
        send_keys(b'\x1b[B' if ending == 'burst' else b'n')
        until(b'FRAME-2')
        if ending == 'history':
            send_keys(b's')
            until('История терминала'.encode())
            send_keys(b's')
            until(b'FRAME-4')
            send_keys(b'e')
        elif ending in ('hidden', 'observer'):
            send_keys(b'q')
        else:
            send_keys(b'p')
        until(b'RESTORED')
        self.assertEqual(process.wait(timeout=5), 0)
        self.assertEqual(termios.tcgetattr(slave), original)
        text = output.decode()
        self.assertEqual(text.count('\x1b[?1049h'), 2 if ending == 'history' else 1)
        self.assertEqual(text.count('\x1b[?1049l'), 2 if ending == 'history' else 1)
        self.assertIn('\x1b[?25h', text)
        main_screen = re.sub(r'\x1b\[\?1049h.*?\x1b\[\?1049l', '', text, flags=re.S)
        self.assertEqual(main_screen.count('TB-Lite'), int(ending in ('normal', 'history', 'burst')))
        if ending in ('normal', 'history', 'burst'):
            self.assertIn('Этап 7', main_screen)  # Final summary must not leave inaccessible pages.
        self.assertIn('Страница 2/', text)
        if no_color:
            self.assertNotRegex(text, r'\x1b\[[0-9;]+m')
        else:
            self.assertRegex(text, r'\x1b\[[0-9;]*36m')

    def test_live_resize_keys_and_one_final_frame(self):
        self.exercise()

    def test_no_color_restores_terminal(self):
        self.exercise(no_color=True)

    def test_q_hides_producer_and_closes_observer(self):
        for ending in ('hidden', 'observer'):
            with self.subTest(ending=ending):
                self.exercise(ending)

    def test_exception_restores_terminal(self):
        self.exercise('exception')

    def test_burst_keys_and_kitty_wheel_arrow(self):
        self.exercise('burst')

    def test_history_and_return_to_panel(self):
        self.exercise('history')
