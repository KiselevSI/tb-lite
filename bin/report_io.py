"""Small, ordered I/O windows and optional status updates for report writers."""
import os
import time
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from itertools import islice
from pathlib import Path


def excel_options():
    """Pin XlsxWriter to the report job directory even if tempfile would fall back."""
    return {"tmpdir": os.getcwd()} if os.environ.get("TBLITE_REPORT_STATUS") else {}


def ordered_map(func, items, threads):
    """Keep order without creating a Future for every file in the cohort."""
    if threads == 1:
        yield from map(func, items)
        return
    items = iter(items)
    with ThreadPoolExecutor(max_workers=threads) as pool:
        waiting = deque(pool.submit(func, item) for item in islice(items, threads * 4))
        for item in items:
            yield waiting.popleft().result()
            waiting.append(pool.submit(func, item))
        for future in waiting:
            yield future.result()


def status(percent, message):
    target = os.environ.get("TBLITE_REPORT_STATUS")
    if target:
        temp = Path(target + ".tmp")
        temp.write_text(f"{int(percent)}\t{message}", encoding="utf-8")
        temp.replace(target)


def progress(items, total, start, end, label):
    """Report completed items, with a bounded number of writes even for tiny files."""
    if not os.environ.get("TBLITE_REPORT_STATUS") or not total:
        yield from items
        return
    last = 0
    for i, item in enumerate(items, 1):
        yield item
        now = time.monotonic()
        if i == total or now - last >= 0.5:
            status(start + (end - start) * i / total, f"{label} {i:,}/{total:,}")
            last = now
